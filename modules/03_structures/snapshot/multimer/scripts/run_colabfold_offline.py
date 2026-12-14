"""Run installed ColabFold with hash-verified local weights and bounded GPU memory.

Only replaces the runtime downloader with a strict local hash gate; installed
upstream files and weight directories are never modified. All ColabFold CLI
arguments after -- are forwarded verbatim.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import sys
import time


EXPECTED_WEIGHTS = {
    'params_model_1_multimer_v3.npz': '611da8fc7478928f68de12e8b226260ef1f4ce62bcc29b008572e52f4f212959',
    'params_model_2_multimer_v3.npz': '51362b0844382ae0f5720c59b81dd13a43eea40fbf9995dd2573bdab88865378',
    'params_model_3_multimer_v3.npz': '46d9bcad288edc7ad5a6362ee8e5f84307a69712e00e6c36b1ef9daf96ebc9ce',
    'params_model_4_multimer_v3.npz': '59bdabd2d69c07fe26b37882d544acbd1b9f89f196828f4220da49e0610b572c',
    'params_model_5_multimer_v3.npz': '917742be5a105d6b80f13f1f13f20459f27ec3fdcd34ea088b359f4502d6177f',
}


def verify_weights(data_dir):
    receipts = []
    for name, expected in EXPECTED_WEIGHTS.items():
        path = Path(data_dir)/'params'/name
        h = hashlib.sha256()
        with path.open('rb') as handle:
            for block in iter(lambda: handle.read(2**20), b''):
                h.update(block)
        if h.hexdigest() != expected:
            raise ValueError(f'Local weight checksum mismatch: {name}')
        receipts.append({'file': name, 'sha256': expected, 'bytes': path.stat().st_size})
    return receipts


def require_output_artifacts(output_dir, labels):
    """ColabFold can log a per-query OOM and still return process exit code zero."""
    output_dir = Path(output_dir)
    for label in labels:
        if not (output_dir/f'{label}.done.txt').is_file():
            raise RuntimeError(f'ColabFold returned without a completed query: {label}; inspect log.txt')
        scores = list(output_dir.glob(f'{label}_scores_rank_*.json'))
        if not scores:
            raise RuntimeError(f'ColabFold returned without scores: {label}')
        for score in scores:
            coordinate = score.with_name(score.name.replace('_scores_', '_unrelaxed_')).with_suffix('.pdb')
            if not coordinate.is_file() or coordinate.stat().st_size == 0:
                raise RuntimeError(f'ColabFold returned without coordinates: {coordinate.name}')
    return True


def low_memory_config(config):
    """Change execution chunk sizes, preserving sequences, model and weights."""
    config.model.global_config.subbatch_size = 1
    evoformer = config.model.embeddings_and_evoformer
    # AlphaFold-ColabFold shares this block configuration with the extra-MSA stack.
    evoformer.evoformer.outer_product_mean.chunk_size = 16
    return config


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', required=True)
    parser.add_argument('--cache-dir', required=True)
    parser.add_argument('--receipt', required=True)
    parser.add_argument('--low-memory-chunks', action='store_true')
    parser.add_argument('--unfused-weights', action='store_true', help='Use original unfused projection parameterization for numerical calibration')
    parser.add_argument('--float32', action='store_true', help='Disable bfloat16 for a numerical calibration')
    parser.add_argument('--memory-fraction',type=float,default=0.90,help='GPU allocator fraction below 1; no oversubscription')
    parser.add_argument('colabfold_args', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if not 0 < args.memory_fraction < 1:
        raise ValueError('GPU memory fraction must be strictly between 0 and 1')
    forwarded = args.colabfold_args
    if forwarded and forwarded[0] == '--':
        forwarded = forwarded[1:]
    if len(forwarded) < 2 or '--data' in forwarded or '--disable-unified-memory' in forwarded:
        raise ValueError('Provide input/output arguments; data/memory are owned by this wrapper')
    cache = Path(args.cache_dir).resolve()
    for key, folder in {'MPLCONFIGDIR': 'matplotlib', 'JAX_COMPILATION_CACHE_DIR': 'jax',
                        'TMPDIR': 'tmp-linux', 'XDG_CACHE_HOME': 'xdg'}.items():
        (cache/folder).mkdir(parents=True, exist_ok=True)
        os.environ[key] = str(cache/folder)
    # Prevent the upstream default of 4x GPU oversubscription on this workstation.
    os.environ.update(XLA_PYTHON_CLIENT_PREALLOCATE='false', XLA_PYTHON_CLIENT_MEM_FRACTION=str(args.memory_fraction),
                      TF_FORCE_UNIFIED_MEMORY='0', JAX_PLATFORMS='cuda', PYTHONUNBUFFERED='1')
    started = time.monotonic()
    receipt_path = Path(args.receipt)
    receipt_path.parent.mkdir(parents=True, exist_ok=True)
    weights = verify_weights(args.data_dir)
    report = {'weights_verified': weights, 'downloads_permitted': False,
              'unified_memory_oversubscription': False, 'argv': forwarded,
              'memory_fraction':args.memory_fraction,
              'adapter_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'packages': {n: importlib.metadata.version(n) for n in ['colabfold', 'jax', 'jaxlib', 'alphafold-colabfold']},
              'status': 'starting'}
    report['execution_chunks'] = {'subbatch_size': 1, 'outer_product_chunk_size': 16} if args.low_memory_chunks else 'upstream_defaults'
    report.update(fused_projections=not args.unfused_weights, bfloat16=not args.float32)
    receipt_path.write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    import colabfold.batch as batch
    if args.unfused_weights or args.float32:
        original_run = batch.run

        def calibrated_run(*positional, **keywords):
            if args.unfused_weights:
                keywords['use_fuse'] = False
            if args.float32:
                keywords['use_bfloat16'] = False
            return original_run(*positional, **keywords)

        batch.run = calibrated_run
    if args.low_memory_chunks:
        from alphafold.model import config as af_config
        original_config = af_config.model_config

        def configured_model(name):
            return low_memory_config(original_config(name))

        af_config.model_config = configured_model

    def local_only(model_type, data_dir):
        if model_type != 'alphafold2_multimer_v3' or Path(data_dir).resolve() != Path(args.data_dir).resolve():
            raise ValueError('Only the verified local Multimer v3 backend is allowed')

    batch.download_alphafold_params = local_only
    sys.argv = ['colabfold_batch', *forwarded, '--data', str(Path(args.data_dir).resolve())]
    try:
        batch.main()
        queries, _ = batch.get_queries(forwarded[0], 'none')
        require_output_artifacts(forwarded[1], [batch.safe_filename(q[0]) for q in queries])
        report['status'] = 'artifacts_present'  # sequence/chain/PAE checks still required
    except BaseException as exc:
        report.update(status='failed', error=repr(exc))
        raise
    finally:
        report['elapsed_seconds'] = time.monotonic()-started
        receipt_path.write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')


if __name__ == '__main__':
    main()
