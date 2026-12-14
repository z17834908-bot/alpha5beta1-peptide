"""Offline Linux/WSL environment gate; does not perform model inference."""
from __future__ import annotations

import argparse
import hashlib
import importlib
import importlib.metadata
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path


def check(output: Path, params_dir: Path | None = None) -> dict:
    cache = output.resolve().parent.parent / "cache"
    for key, folder in {"HF_HOME": "huggingface", "TORCH_HOME": "torch", "MPLCONFIGDIR": "matplotlib",
                        "JAX_COMPILATION_CACHE_DIR": "jax", "TMPDIR": "tmp-linux"}.items():
        path = cache / folder
        path.mkdir(parents=True, exist_ok=True)
        os.environ[key] = str(path)
    os.environ.update(HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1", HF_DATASETS_OFFLINE="1",
                      XLA_PYTHON_CLIENT_PREALLOCATE="false", JAX_PLATFORMS="cuda")
    report = {"schema_version": 1, "checked_at": datetime.now(timezone.utc).isoformat(),
              "executable": sys.executable, "python": platform.python_version(),
              "platform": platform.platform(), "imports": {}, "environment_ready": False,
              "weights_loadable": False, "inference_verified": False}
    report["resources"] = {"logical_cpus": os.cpu_count(),
                           "disk_free_bytes": shutil.disk_usage(output.parent).free,
                           "meminfo": Path("/proc/meminfo").read_text() if Path("/proc/meminfo").exists() else None}
    for name in ("numpy", "scipy", "pandas", "jax", "haiku", "alphafold.model.data", "colabfold.batch"):
        try:
            importlib.import_module(name)
            report["imports"][name] = {"passed": True}
        except Exception as exc:
            report["imports"][name] = {"passed": False, "error": repr(exc)}
    report["packages"] = {dist.metadata["Name"]: dist.version for dist in importlib.metadata.distributions()}
    result = subprocess.run([sys.executable, "-m", "pip", "check"], capture_output=True, text=True)
    report["pip_check"] = {"returncode": result.returncode, "stdout": result.stdout, "stderr": result.stderr}
    try:
        import jax
        import jax.numpy as jnp
        start = time.monotonic()
        devices = jax.devices("gpu")
        a = jax.device_put(jnp.ones((1024, 1024), dtype=jnp.float32), devices[0])
        value = jax.jit(lambda x: x @ x)(a).block_until_ready()
        finite = bool(jnp.isfinite(value).all()) and float(value[0, 0]) == 1024.0
        report["gpu"] = {"passed": finite, "devices": [str(d) for d in devices],
                         "backend": devices[0].platform, "tensor_shape": list(value.shape),
                         "elapsed_seconds": time.monotonic() - start,
                         "memory_stats": devices[0].memory_stats()}
    except Exception as exc:
        report["gpu"] = {"passed": False, "error": repr(exc)}
    if params_dir is not None:
        report["weights"] = []
        for index in range(1, 6):
            name = f"model_{index}_multimer_v3"
            entry = {"model": name, "passed": False}
            try:
                from alphafold.model.data import get_model_haiku_params
                path = params_dir / f"params_{name}.npz"
                digest = hashlib.sha256()
                with path.open("rb") as handle:
                    for block in iter(lambda: handle.read(1024 * 1024), b""):
                        digest.update(block)
                params = get_model_haiku_params(name, str(params_dir.parent))
                import numpy as np
                arrays = [array for group in params.values() for array in group.values()]
                entry.update(sha256=digest.hexdigest(), parameter_groups=len(params),
                             array_count=len(arrays), total_elements=sum(a.size for a in arrays),
                             passed=bool(arrays) and all(np.isfinite(a).all() for a in arrays))
                del arrays, params
            except Exception as exc:
                entry["error"] = repr(exc)
            report["weights"].append(entry)
        report["weights_loadable"] = all(e["passed"] for e in report["weights"])
    report["environment_ready"] = (all(v["passed"] for v in report["imports"].values())
                                    and result.returncode == 0 and report["gpu"]["passed"])
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--params-dir", type=Path)
    args = parser.parse_args()
    data = check(args.output, args.params_dir)
    print(json.dumps({key: data[key] for key in ("environment_ready", "imports", "gpu")}, indent=2))
    raise SystemExit(0 if data["environment_ready"] else 1)
