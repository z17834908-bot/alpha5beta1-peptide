"""Run a tiny CPU-only HADDOCK software test, never a project hit screen."""
import argparse
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import subprocess
import signal
import shutil
import time

from Bio.PDB import PDBIO, PDBParser, Select
from Bio.SeqUtils import seq1


def sequence(chain):
    mapping = {'HID': 'H', 'HIE': 'H', 'HIP': 'H', 'HSD': 'H', 'HSE': 'H', 'HSP': 'H'}
    return ''.join(mapping.get(res.resname, seq1(res.resname)) for res in chain if res.id[0] == ' ')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--scratch-root', type=Path, help='ASCII execution directory required by HADDOCK path validation')
    args = parser.parse_args()
    root = args.root.resolve()
    root.mkdir(parents=True, exist_ok=False)
    work = args.scratch_root.resolve() if args.scratch_root else root
    if work != root:
        work.mkdir(parents=True, exist_ok=False)
    model = PDBParser(QUIET=True).get_structure('known_generic_prediction', args.source)[0]
    expected = [sequence(chain) for chain in model]
    if len(expected) != 2 or list(map(len, expected)) != [93, 87]:
        raise ValueError('Expected the existing generic 180-aa two-chain fixture')
    io = PDBIO()
    io.set_structure(model)
    inputs = []
    for chain in model:
        class OneChain(Select):
            def accept_chain(self, value):
                return value.id == chain.id
        path = work/f'chain_{chain.id}.pdb'
        io.save(str(path), OneChain())
        inputs.append(path.name)
    config = work/'smoke.cfg'
    config.write_text('run_dir = "run"\n'
                      'mode = "local"\nncores = 2\npostprocess = false\nclean = false\n'
                      f'molecules = {json.dumps(inputs, ensure_ascii=False)}\n\n'
                      '[topoaa]\n\n[rigidbody]\nsampling = 2\ncmrest = true\n', encoding='utf-8')
    command = [str(args.executable), str(config)]
    metadata = {'kind': 'haddock3_generic_smoke',
                'purpose': 'Generic software test using an existing AlphaFold prediction, not a native pose benchmark.',
                'source': str(args.source), 'source_sha256': hashlib.sha256(args.source.read_bytes()).hexdigest(),
                'command': command, 'expected_chain_lengths': list(map(len, expected)),
                'haddock3_version': importlib.metadata.version('haddock3'), 'ncores': 2,
                'sampling': 2, 'candidate_binding_or_activity_validated': False,
                'restraint_mode': 'center-of-mass, software smoke only; not a native-pose benchmark',
                'execution_directory': str(work),
                'a5b1_reference_calibration_passed': False}
    (root/'job.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               PATH=str(args.executable.resolve().parent)+os.pathsep+os.environ.get('PATH', ''))
    started = time.monotonic()
    error, exit_code = None, None
    with (root/'stdout.log').open('w') as out, (root/'stderr.log').open('w') as err:
        try:
            proc = subprocess.Popen(command, cwd=work, env=env, stdout=out, stderr=err, start_new_session=True)
            exit_code = proc.wait(timeout=300)
        except subprocess.TimeoutExpired:
            error = '300-second software-test deadline reached'
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                exit_code = proc.wait(timeout=15)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                exit_code = proc.wait(timeout=15)
    if work != root:
        for path in [config, *[work/name for name in inputs]]:
            shutil.copyfile(path, root/path.name)
        if (work/'run').is_dir():
            shutil.copytree(work/'run', root/'run')
    files = sorted((root/'run').glob('*rigidbody/*.pdb'))
    rows = []
    for path in files:
        parsed = PDBParser(QUIET=True).get_structure('model', path)[0]
        actual = [sequence(chain) for chain in parsed]
        if actual != expected:
            raise ValueError(f'HADDOCK output chain sequence changed: {path}')
        if not all(math.isfinite(float(value)) for atom in parsed.get_atoms() for value in atom.coord):
            raise ValueError('Nonfinite coordinates in HADDOCK software test')
        rows.append({'file': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
                     'chain_lengths': list(map(len, actual)), 'finite_coordinates': True})
    summary = dict(metadata, exit_code=exit_code, error=error, elapsed_seconds=time.monotonic()-started,
                   models=rows, software_smoke_passed=exit_code == 0 and len(rows) == 2)
    (root/'acceptance.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'exit_code': exit_code, 'model_count': len(rows),
                      'software_smoke_passed': summary['software_smoke_passed']}))


if __name__ == '__main__':
    main()
