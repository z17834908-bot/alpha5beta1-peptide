"""Experimental adapter: compact outputs and recycle host-input GPU buffers.

The installed RunModel.predict converts each returned array to numpy.float16
before either recycling or downstream analysis. This adapter moves the floating
array conversion inside the compiled apply boundary, reducing live-out buffers.
Only argument 2 (the host feature batch) is donated; model parameters and the
random key are retained. Device-array feature batches are rejected to prevent
invalidation of arrays retained by callers. Requires a fresh control comparison.
No installed package is modified.
"""
import hashlib
import inspect
import json
from pathlib import Path
import sys

import run_colabfold_offline as offline


def install_compact_output_boundary():
    import jax
    import jax.numpy as jnp
    from alphafold.model import model

    original_init = model.RunModel.__init__

    def init(self, *args, **kwargs):
        bound = inspect.signature(original_init).bind(self, *args, **kwargs)
        jit_options = bound.arguments.get('jit_kwargs') or {}
        original_init(self, *args, **kwargs)
        # Keep compiler options on the outermost JIT; nested JIT options are
        # rejected by JAX 0.10.2. __wrapped__ is the original Haiku apply function.
        original_apply = self.apply.__wrapped__

        def compact_apply(*positional, **keywords):
            result = original_apply(*positional, **keywords)
            return jax.tree_util.tree_map(
                lambda x: x.astype(jnp.float16) if jnp.issubdtype(x.dtype, jnp.floating) else x,
                result)

        if 'donate_argnums' in jit_options or 'donate_argnames' in jit_options:
            raise ValueError('Unexpected pre-existing donation configuration')
        compiled_apply = jax.jit(compact_apply, donate_argnums=(2,), **jit_options)

        def host_batch_apply(params, key, batch):
            if any(isinstance(value, jax.Array) for value in jax.tree_util.tree_leaves(batch)):
                raise ValueError('Experimental donation requires a host-only feature batch')
            return compiled_apply(params, key, batch)

        self.apply = host_batch_apply

    model.RunModel.__init__ = init


def main():
    # Install only after offline.main has set the environment and imported batch.
    base_config = offline.low_memory_config
    installed = False

    def configure(config):
        nonlocal installed
        if not installed:
            install_compact_output_boundary()
            installed = True
        return base_config(config)

    offline.low_memory_config = configure
    receipt_path = Path(sys.argv[sys.argv.index('--receipt')+1])
    metadata = {'experimental_output_boundary': 'device_float16_before_host_transfer',
                'experimental_adapter_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                'base_adapter_sha256': hashlib.sha256(Path(offline.__file__).read_bytes()).hexdigest(),
                'upstream_host_float16_cast_preserved': True,
                'donated_argument': 'host_feature_batch_only_argument_2',
                'model_parameters_donated': False,
                'installed_packages_modified': False}
    try:
        offline.main()
    finally:
        if receipt_path.exists():
            report = json.loads(receipt_path.read_text(encoding='utf-8'))
            report.update(metadata)
            receipt_path.write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')


if __name__ == '__main__':
    main()
