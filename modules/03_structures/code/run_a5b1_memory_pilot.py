"""Supervise one offline allocator pilot on Windows/WSL, with device telemetry.

Runs the frozen plan without changing the inference adapter or installed packages.
Artifact validation is deliberately separate from biological interpretation.
"""
import argparse
import ctypes
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import time


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


def linux(path):
    path = Path(path).resolve()
    return '/mnt/' + path.drive[0].lower() + path.as_posix()[2:]


def input_sequences(path):
    lines = path.read_text(encoding='utf-8').splitlines()
    lengths, copies = lines[0][1:].split('\t')
    lengths = [int(n) for n in lengths.split(',')]
    if any(int(n) != 1 for n in copies.split(',')):
        raise ValueError('This pilot expects distinct chains with one copy each')
    query = lines[2]
    if len(query) != sum(lengths):
        raise ValueError('A3M query length mismatch')
    offsets = [0]
    for length in lengths:
        offsets.append(offsets[-1] + length)
    return [query[a:b] for a, b in zip(offsets, offsets[1:])]


AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
              'ARNDCQEGHILKMFPSTWYV'))


def validate(output, expected):
    files = sorted(output.glob('*_scores_rank_*.json'))
    if not files or not list(output.glob('*.done.txt')):
        return {'passed': False, 'reason': 'missing_done_or_scores'}
    models = []
    for score_file in files:
        score = json.loads(score_file.read_text())
        n = sum(map(len, expected))
        plddt, pae = score['plddt'], score['pae']
        if len(plddt) != n or len(pae) != n or any(len(row) != n for row in pae):
            raise ValueError('Confidence dimensions do not match the query')
        if not all(math.isfinite(x) for x in plddt) or not all(math.isfinite(x) for row in pae for x in row):
            raise ValueError('Non-finite confidence value')
        if not all(math.isfinite(score[k]) for k in ('ptm', 'iptm', 'max_pae')):
            raise ValueError('Non-finite global score')
        pdb_file = score_file.with_name(score_file.name.replace('_scores_', '_unrelaxed_')).with_suffix('.pdb')
        chains, residues, atoms = {}, set(), 0
        for line in pdb_file.read_text().splitlines():
            if not line.startswith('ATOM  '):
                continue
            atoms += 1
            if not all(math.isfinite(float(line[a:b])) for a, b in ((30,38),(38,46),(46,54),(60,66))):
                raise ValueError('Non-finite PDB coordinate or confidence')
            chain, resid = line[21], line[22:27]
            if (chain, resid) not in residues:
                chains.setdefault(chain, '')
                chains[chain] += AA[line[17:20]]
                residues.add((chain, resid))
        if list(chains.values()) != expected:
            raise ValueError('PDB chains do not match frozen input sequences/order')
        offsets, per_chain = 0, {}
        for chain, sequence in chains.items():
            values = plddt[offsets:offsets + len(sequence)]
            per_chain[chain] = {'length': len(sequence), 'mean_plddt': sum(values)/len(values), 'min_plddt': min(values)}
            offsets += len(sequence)
        models.append({'scores': str(score_file), 'pdb': str(pdb_file), 'scores_sha256': digest(score_file),
                       'pdb_sha256': digest(pdb_file), 'atoms': atoms, 'chains': per_chain,
                       'mean_plddt': sum(plddt)/n, 'iptm': score['iptm'], 'ptm': score['ptm'],
                       'confidence_dimensions': [n, n], 'finite_values': True, 'exact_chain_sequences': True})
    return {'passed': True, 'models': models}


class MemoryStatus(ctypes.Structure):
    _fields_ = [('length', ctypes.c_ulong), ('load', ctypes.c_ulong)] + [
        (key, ctypes.c_ulonglong) for key in ('total', 'available', 'total_page', 'available_page', 'total_virtual', 'available_virtual', 'extended')]


def sample():
    memory = MemoryStatus()
    memory.length = ctypes.sizeof(memory)
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(memory))
    gpu = subprocess.run(['nvidia-smi', '--query-gpu=memory.used,memory.free,utilization.gpu', '--format=csv,noheader,nounits'],
                         capture_output=True, text=True, timeout=10, creationflags=subprocess.CREATE_NO_WINDOW)
    row = {'at': dt.datetime.now(dt.timezone.utc).isoformat(), 'host_available_bytes': memory.available}
    if gpu.returncode == 0:
        used, free, util = gpu.stdout.strip().split(',')
        row.update(gpu_used_MiB=float(used), gpu_free_MiB=float(free), gpu_utilization_percent=float(util))
    else:
        row['gpu_sample_error'] = gpu.stderr
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workspace', type=Path, required=True)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--allocator', choices=['cuda_async', 'platform'], required=True)
    p.add_argument('--kind', choices=['control', 'full', 'target'], required=True)
    p.add_argument('--seed', type=int, default=20261112)
    p.add_argument('--dump-hlo', action='store_true', help='Collect XLA buffers with a fresh per-pilot cache')
    p.add_argument('--adapter', type=Path, help='Independent experimental adapter; defaults to the validated base adapter')
    p.add_argument('--timeout-minutes', type=int, default=20, choices=range(1, 36), metavar='1..35')
    p.add_argument('--recycles', type=int, default=3, choices=range(0, 21), metavar='0..20')
    p.add_argument('--recycle-early-stop-tolerance', type=float, default=None)
    p.add_argument('--float32', action='store_true', help='Explicitly disable BF16 for numerical diagnostics')
    p.add_argument('--save-recycles', action='store_true', help='Save every intermediate PDB using the installed callback')
    p.add_argument('--trace-backend', choices=['original', 'compact'], help='Use run_colabfold_trace.py for per-recycle confidence')
    args = p.parse_args()
    if args.recycle_early_stop_tolerance is not None and (not math.isfinite(args.recycle_early_stop_tolerance) or args.recycle_early_stop_tolerance < 0):
        p.error('--recycle-early-stop-tolerance must be finite and nonnegative')
    if args.trace_backend and (not args.adapter or args.adapter.name != 'run_colabfold_trace.py' or not args.save_recycles):
        p.error('--trace-backend requires the trace adapter and --save-recycles')
    workspace, root = args.workspace.resolve(), args.root.resolve()
    root.mkdir(parents=True, exist_ok=False)
    stage = workspace/'peptide_runs/a5b1-stage3-20261112'
    source = stage/{'control':'quality_control/official_control.a3m',
                    'full':'full_size_calibrated/a5_head_s2.a3m',
                    'target':'quality_control/target_RGDNP_headpiece/reference_control.a3m'}[args.kind]
    sequences = input_sequences(source)
    if args.kind == 'full':
        manifest = json.loads((stage/'manifest.json').read_text(encoding='utf-8'))
        matches = [job for job in manifest['jobs'] if [chain['sequence'] for chain in job['chains']] == sequences]
        if len(matches) != 1 or list(map(len, sequences)) != [954, 708, 15]:
            raise ValueError('Full pilot does not match exactly one frozen manifest job')
    if args.kind == 'target':
        target_control = json.loads((stage/'quality_control/target_RGDNP_headpiece/control.json').read_text(encoding='utf-8'))
        if sequences != [chain['sequence'] for chain in target_control['chains']]:
            raise ValueError('Target control does not match its frozen construct record')
    frozen_input = root/source.name
    shutil.copyfile(source, frozen_input)
    adapter = args.adapter.resolve() if args.adapter else workspace/'Script/scripts/run_colabfold_offline.py'
    shutil.copyfile(adapter, root/'adapter_snapshot.py')
    shutil.copyfile(__file__, root/'supervisor_snapshot.py')
    for dependency in ['run_colabfold_offline.py', 'run_colabfold_compact_outputs.py']:
        shutil.copyfile(workspace/'Script/scripts'/dependency, root/dependency)
    python = linux(workspace/'peptide_envs/structure-py311/python/bin/python3.11')
    runtime_env = ['XLA_PYTHON_CLIENT_ALLOCATOR='+args.allocator]
    if args.dump_hlo:
        runtime_env.append('XLA_FLAGS=--xla_dump_to='+linux(root/'hlo')+' --xla_dump_hlo_as_text --xla_dump_hlo_module_re=jit_.*apply.*')
    command = ['wsl.exe', '-d', 'Ubuntu', '--exec', 'env', '-u', 'XLA_CLIENT_MEM_FRACTION', '-u', 'TF_GPU_ALLOCATOR',
               *runtime_env, 'timeout', '--signal=TERM', '--kill-after=30s', f'{args.timeout_minutes}m',
               python, linux(adapter), '--low-memory-chunks', '--unfused-weights', '--memory-fraction', '0.90',
               *(['--float32'] if args.float32 else []),
               *(['--trace-backend', args.trace_backend, '--trace-dir', linux(root/'trace')] if args.trace_backend else []),
               '--data-dir', linux(workspace/'小肽设计资源包/models/AlphaFold'),
               '--cache-dir', linux(root/'cache' if args.dump_hlo else workspace/'peptide_envs/cache'), '--receipt', linux(root/'receipt.json'), '--',
               linux(frozen_input), linux(root/'output'), '--model-type', 'alphafold2_multimer_v3',
               '--msa-mode', 'mmseqs2_uniref_env', '--num-models', '1', '--model-order', '1',
               '--num-seeds', '1', '--random-seed', str(args.seed), '--num-recycle', str(args.recycles), '--max-msa', '64:128',
               '--no-use-fast-kernels', '--compile-mode', 'fast', '--recompile-padding', '0',
               *(['--recycle-early-stop-tolerance', str(args.recycle_early_stop_tolerance)] if args.recycle_early_stop_tolerance is not None else []),
               *(['--save-recycles'] if args.save_recycles else [])]
    job = {'allocator': args.allocator, 'kind': args.kind, 'seed': args.seed, 'hlo_diagnostics': args.dump_hlo,
           'source': str(source), 'input_sha256': digest(source), 'input_chain_lengths': list(map(len, sequences)),
           'adapter_sha256': digest(adapter), 'command': command, 'start_utc': dt.datetime.now(dt.timezone.utc).isoformat(),
           'timeout_seconds': args.timeout_minutes*60, 'num_recycles': args.recycles,
           'bfloat16': not args.float32, 'save_recycles': args.save_recycles, 'trace_backend': args.trace_backend,
           'recycle_early_stop_tolerance': args.recycle_early_stop_tolerance,
           'supervisor_sha256': digest(__file__),
           'dependency_sha256': {name: digest(root/name) for name in ['run_colabfold_offline.py', 'run_colabfold_compact_outputs.py']},
           'telemetry_scope': '5-second whole-device samples, not exact per-process peak'}
    if args.kind == 'full':
        job['frozen_manifest_job'] = matches[0]['job_label']
        job['peptide_sequence'] = sequences[-1]
    if args.kind == 'target':
        job['target_control_id'] = target_control['control_id']
        job['construct_limitations'] = target_control['limitations']
    write_json(root/'job.json', job)
    # OS-scoped sleep inhibition is automatically released when this process exits.
    ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)
    started = time.monotonic()
    rows = []
    print(json.dumps({'started': str(root), 'allocator': args.allocator, 'kind': args.kind}), flush=True)
    try:
        with (root/'stdout.log').open('wb') as stdout, (root/'stderr.log').open('wb') as stderr, (root/'telemetry.jsonl').open('w', encoding='utf-8') as telemetry:
            proc = subprocess.Popen(command, stdout=stdout, stderr=stderr, creationflags=subprocess.CREATE_NO_WINDOW)
            while True:
                row = sample()
                rows.append(row)
                telemetry.write(json.dumps(row)+'\n')
                telemetry.flush()
                if proc.poll() is not None:
                    break
                time.sleep(5)
            exit_code = proc.wait()
        validation = validate(root/'output', sequences)
        summary = {'exit_code': exit_code, 'elapsed_seconds': time.monotonic()-started, 'validation': validation,
                   'gpu_sampled_peak_MiB': max((r.get('gpu_used_MiB', 0) for r in rows), default=0),
                   'host_available_min_GiB': min(r['host_available_bytes'] for r in rows)/2**30,
                   'source_unchanged': digest(source) == job['input_sha256'],
                   'adapter_unchanged': digest(adapter) == job['adapter_sha256'],
                   'dependencies_unchanged': all(digest(workspace/'Script/scripts'/name) == value
                                               for name, value in job['dependency_sha256'].items()),
                   'end_utc': dt.datetime.now(dt.timezone.utc).isoformat()}
        write_json(root/'supervision.json', summary)
        print(json.dumps(summary, ensure_ascii=False), flush=True)
    finally:
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000)


if __name__ == '__main__':
    main()
