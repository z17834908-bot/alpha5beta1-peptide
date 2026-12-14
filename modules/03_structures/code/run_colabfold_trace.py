"""Record per-recycle confidence without changing the installed prediction loop.

The original backend calls the installed RunModel.predict unchanged, adding a
read-only callback before ColabFold's callback. The compact backend additionally
installs the existing experimental output boundary. Neither backend changes the
input, MSA, model weights, recycling count, or installed packages.
"""
import argparse
import hashlib
import inspect
import json
from pathlib import Path
import sys

import run_colabfold_offline as offline


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_trace(result, feat, root, call_number, seed, recycle):
    import numpy as np

    plddt = np.asarray(result['plddt'], dtype=float)
    pae = np.asarray(result['predicted_aligned_error'], dtype=float)
    asym = np.asarray(feat['asym_id']).reshape(-1)
    if plddt.ndim != 1 or pae.shape != (plddt.size, plddt.size) or asym.size != plddt.size:
        raise ValueError('Trace dimensions differ from the recorded multimer input')
    if not np.isfinite(plddt).all() or not np.isfinite(pae).all():
        raise ValueError('Non-finite confidence in recycle trace')
    scores = {'plddt': np.around(plddt, 2).tolist(),
              'pae': np.around(pae, 2).tolist(), 'max_pae': float(pae.max())}
    for key in ('ptm', 'iptm'):
        scores[key] = float(result[key])
    stem = f'call{call_number:03d}_seed{seed}_r{recycle}'
    with (root / f'{stem}_scores.json').open('x', encoding='utf-8') as handle:
        json.dump(scores, handle, allow_nan=False, separators=(',', ':'))
        handle.write('\n')
    summary = {'trace': stem, 'seed': seed, 'recycle': recycle,
               'mean_plddt': float(plddt.mean()),
               'chain_confidence': {str(int(chain)): {
                   'length': int((asym == chain).sum()),
                   'mean_plddt': float(plddt[asym == chain].mean())}
                   for chain in dict.fromkeys(asym.tolist())},
               'ptm': scores['ptm'], 'iptm': scores['iptm'],
               'tol': float(result['tol']) if 'tol' in result else None}
    with (root / 'recycles.jsonl').open('a', encoding='utf-8') as handle:
        handle.write(json.dumps(summary, allow_nan=False) + '\n')


def install_trace(run_model_class, root):
    """Preserve all arguments, outputs, exceptions and the existing callback."""
    original_predict = run_model_class.predict
    signature = inspect.signature(original_predict)
    calls = 0

    def predict(self, *args, **kwargs):
        nonlocal calls
        calls += 1
        call_number = calls
        bound = signature.bind(self, *args, **kwargs)
        bound.apply_defaults()
        previous_callback = bound.arguments.get('callback')
        feat = bound.arguments['feat']
        seed = bound.arguments['random_seed']

        def callback(result, recycle):
            write_trace(result, feat, root, call_number, seed, recycle)
            if previous_callback is not None:
                previous_callback(result, recycle)

        bound.arguments['callback'] = callback
        return original_predict(*bound.args, **bound.kwargs)

    run_model_class.predict = predict


def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--trace-backend', choices=['original', 'compact'], required=True)
    parser.add_argument('--trace-dir', type=Path, required=True)
    args, remaining = parser.parse_known_args()
    args.trace_dir.mkdir(parents=True, exist_ok=False)
    sys.argv = [sys.argv[0], *remaining]
    receipt = Path(remaining[remaining.index('--receipt') + 1])
    configure_original = offline.low_memory_config
    metadata = {'diagnostic_only': True, 'trace_backend': args.trace_backend,
                'trace_adapter_sha256': digest(__file__),
                'base_adapter_sha256': digest(offline.__file__),
                'installed_packages_modified': False,
                'prediction_loop_replaced': False}
    installed = False

    def configure(config):
        nonlocal installed
        if not installed:
            from alphafold.model import model
            import colabfold.batch as batch
            metadata.update(installed_model_py_sha256=digest(model.__file__),
                            installed_batch_py_sha256=digest(batch.__file__))
            if args.trace_backend == 'compact':
                import run_colabfold_compact_outputs as compact
                metadata['compact_adapter_sha256'] = digest(compact.__file__)
                compact.install_compact_output_boundary()
            install_trace(model.RunModel, args.trace_dir)
            installed = True
        return configure_original(config)

    offline.low_memory_config = configure
    try:
        offline.main()
    finally:
        if receipt.exists():
            report = json.loads(receipt.read_text(encoding='utf-8'))
            report.update(metadata)
            receipt.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
