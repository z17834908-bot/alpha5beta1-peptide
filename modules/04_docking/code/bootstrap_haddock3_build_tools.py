"""Download and extract Ubuntu compiler packages without installing system packages.

Uses the existing signed APT package index and pins each simulated dependency.
All archives and extracted files stay below --output. No sudo or dpkg install.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shlex
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=args.resume)
    if (root/'acceptance.json').exists():
        raise FileExistsError('A completed toolchain is immutable; choose a new output directory')
    archives, prefix, wrappers = root/'debs', root/'prefix', root/'bin'
    for path in [archives, prefix, wrappers]:
        path.mkdir(exist_ok=args.resume)
    plan = subprocess.check_output(['apt-get', '-s', '--no-install-recommends', 'install',
                                    'gcc', 'g++', 'make', 'libc6-dev', 'binutils'], text=True)
    (root/'apt_simulation.txt').write_text(plan, encoding='utf-8')
    if not re.search(r'^0 upgraded, \d+ newly installed, 0 to remove', plan, re.M):
        raise RuntimeError('Unexpected dependency plan; refusing to infer runtime changes')
    packages = {name: version for name, version in re.findall(r'^Inst (\S+) \((\S+)', plan, re.M)}
    # Include installed runtime packages inside the private sysroot as well.
    for name in ['libc6', 'libstdc++6', 'libgcc-s1', 'zlib1g']:
        packages[name] = subprocess.check_output(['dpkg-query', '-W', '-f=${Version}', name], text=True).strip()
    command = ['apt-get', 'download', *[f'{name}={version}' for name, version in sorted(packages.items())]]
    (root/'packages.json').write_text(json.dumps(packages, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'stage': 'download', 'package_count': len(packages)}), flush=True)
    with (root/'download.log').open('w') as log:
        download = subprocess.run(command, cwd=archives, stdout=log, stderr=subprocess.STDOUT, timeout=600)
    if download.returncode:
        found = {}
        for archive in archives.glob('*.deb'):
            name, version = subprocess.check_output(['dpkg-deb', '--show', '--showformat=${Package} ${Version}', str(archive)], text=True).split()
            found[name] = version
        missing = {name for name, version in packages.items() if found.get(name) != version}
        if missing != {'libc6', 'libc6-dev', 'libc-dev-bin'} or '404' not in (root/'download.log').read_text():
            raise RuntimeError(f'Download failed; unhandled missing packages: {sorted(missing)}')
        # Security micro-releases can disappear from stale system indexes. Read
        # fresh signed indexes privately, without changing /var/lib/apt/lists.
        repair = root/'private_apt'
        for path in [repair, repair/'lists', repair/'lists/partial', repair/'cache']:
            path.mkdir(exist_ok=True)
        sources = repair/'sources.list'
        sources.write_text('deb [signed-by=/usr/share/keyrings/ubuntu-archive-keyring.gpg] https://security.ubuntu.com/ubuntu resolute-security main\n'
                           'deb [signed-by=/usr/share/keyrings/ubuntu-archive-keyring.gpg] https://archive.ubuntu.com/ubuntu resolute-updates main\n', encoding='utf-8')
        options = ['-o', f'Dir::Etc::sourcelist={sources}', '-o', 'Dir::Etc::sourceparts=-',
                   '-o', f'Dir::State::lists={repair/"lists"}', '-o', f'Dir::Cache={repair/"cache"}',
                   '-o', 'Debug::NoLocking=true']
        with (repair/'update.log').open('w') as log:
            subprocess.run(['apt-get', *options, 'update'], stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
        for name in sorted(missing):
            policy = subprocess.check_output(['apt-cache', *options, 'policy', name], text=True)
            candidate = re.search(r'^\s*Candidate: (\S+)', policy, re.M)
            if not candidate or not candidate.group(1).startswith('2.43-'):
                raise RuntimeError(f'Unexpected glibc micro-release for private sysroot: {policy}')
            packages[name] = candidate.group(1)
        repair_command = ['apt-get', *options, 'download', *[f'{name}={packages[name]}' for name in sorted(missing)]]
        with (repair/'download.log').open('w') as log:
            subprocess.run(repair_command, cwd=archives, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
        (root/'packages.json').write_text(json.dumps(packages, indent=2)+'\n', encoding='utf-8')
    rows = []
    for archive in sorted(archives.glob('*.deb')):
        subprocess.run(['dpkg-deb', '--extract', str(archive), str(prefix)], check=True, timeout=120)
        rows.append({'file': archive.name, 'bytes': archive.stat().st_size,
                     'sha256': hashlib.sha256(archive.read_bytes()).hexdigest()})
    (root/'archive_hashes.json').write_text(json.dumps(rows, indent=2)+'\n', encoding='utf-8')
    # Ubuntu's merged-/usr root aliases normally come from base-files, which is
    # already installed and therefore absent from the downloaded dependency set.
    for name in ['lib', 'lib64', 'bin', 'sbin']:
        alias = prefix/name
        if not alias.exists() and not alias.is_symlink():
            alias.symlink_to(f'usr/{name}', target_is_directory=True)
    library_dirs = [prefix/'usr/lib/x86_64-linux-gnu', prefix/'lib/x86_64-linux-gnu']
    library_path = ':'.join(map(str, library_dirs))
    for name, driver in [('gcc', 'gcc'), ('g++', 'g++'), ('clang', 'gcc'), ('clang++', 'g++'), ('cc', 'gcc'), ('c++', 'g++')]:
        path = wrappers/name
        executable = prefix/f'usr/bin/x86_64-linux-gnu-{driver}-15'
        if not executable.is_file():
            raise RuntimeError(f'Compiler driver missing: {executable}')
        path.write_text('#!/bin/sh\n' +
                        f'export LD_LIBRARY_PATH={shlex.quote(library_path)}${{LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}}\n' +
                        f'exec {shlex.quote(str(executable))} --sysroot={shlex.quote(str(prefix))} -B{shlex.quote(str(prefix/"usr/bin"))} "$@"\n', encoding='utf-8')
        path.chmod(0o755)
    source = root/'compiler_smoke.cpp'
    source.write_text('#include <iostream>\nint main(){std::cout << "local-compiler-ok\\n";return 0;}\n', encoding='utf-8')
    command = [str(wrappers/'g++'), '-std=c++17', str(source), '-o', str(root/'compiler_smoke')]
    with (root/'compile.log').open('w') as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120)
    result = subprocess.check_output([str(root/'compiler_smoke')], text=True, timeout=15)
    report = {'private_compiler_ready': result.strip() == 'local-compiler-ok',
              'system_packages_installed_or_updated': False, 'wrappers': str(wrappers),
              'smoke_output': result.strip(), 'package_count': len(rows)}
    (root/'acceptance.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
