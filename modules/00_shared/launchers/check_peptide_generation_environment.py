#!/usr/bin/env python3
"""Check the isolated peptide generation stack and run a small CUDA op."""

from __future__ import annotations

import importlib
import importlib.metadata
import json
import os
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
ENV_ROOT = ROOT.parent / "peptide_envs" / "generation-py311"
EXPECTED = {
    "torch": "2.7.1+cu128",
    "torchvision": "0.22.1+cu128",
    "transformers": "4.56.2",
    "fair-esm": "2.0.0",
    "xgboost": "3.0.5",
    "pytorch-lightning": "2.5.5",
    "peft": "0.17.1",
    "datasets": "4.8.5",
}
IMPORT_NAMES = {
    "torch": "torch",
    "torchvision": "torchvision",
    "transformers": "transformers",
    "fair-esm": "esm",
    "xgboost": "xgboost",
    "pytorch-lightning": "pytorch_lightning",
    "peft": "peft",
    "datasets": "datasets",
}


def main() -> int:
    # Prevent implicit model or dataset downloads during environment checks.
    os.environ.setdefault("HF_HUB_OFFLINE", "1")
    os.environ.setdefault("TRANSFORMERS_OFFLINE", "1")
    os.environ.setdefault("HF_DATASETS_OFFLINE", "1")
    os.environ.setdefault("HF_HOME", str(ROOT.parent / "peptide_envs" / "cache" / "huggingface"))
    os.environ.setdefault("TORCH_HOME", str(ROOT.parent / "peptide_envs" / "cache" / "torch"))

    errors: list[str] = []
    versions: dict[str, str] = {}
    imports: dict[str, bool] = {}
    if sys.version_info[:2] != (3, 11):
        errors.append(f"Expected Python 3.11, got {sys.version.split()[0]}")
    try:
        Path(sys.prefix).resolve().relative_to(ENV_ROOT.resolve())
    except ValueError:
        errors.append(f"Interpreter prefix is outside {ENV_ROOT}: {sys.prefix}")

    for package, expected in EXPECTED.items():
        try:
            installed = importlib.metadata.version(package)
            versions[package] = installed
            if installed != expected:
                errors.append(f"{package}: expected {expected}, found {installed}")
        except importlib.metadata.PackageNotFoundError:
            errors.append(f"{package}: package is not installed")
            continue
        module_name = IMPORT_NAMES[package]
        try:
            importlib.import_module(module_name)
            imports[module_name] = True
        except Exception as exc:
            imports[module_name] = False
            errors.append(f"Import {module_name} failed: {exc}")

    cuda: dict[str, object] = {
        "available": False,
        "tensor_operation": "not_run",
    }
    try:
        import torch

        cuda["torch_cuda_build"] = torch.version.cuda
        cuda["cudnn_version"] = torch.backends.cudnn.version()
        cuda["available"] = torch.cuda.is_available()
        if not cuda["available"]:
            errors.append("PyTorch cannot access a CUDA device")
        else:
            device = torch.cuda.get_device_properties(0)
            a = torch.randn((1024, 1024), device="cuda", dtype=torch.float32)
            b = torch.randn((1024, 1024), device="cuda", dtype=torch.float32)
            product = a @ b
            torch.cuda.synchronize()
            finite = bool(torch.isfinite(product).all().item())
            cuda.update(
                {
                    "device": device.name,
                    "compute_capability": list(torch.cuda.get_device_capability(0)),
                    "total_memory_bytes": device.total_memory,
                    "compiled_architectures": torch.cuda.get_arch_list(),
                    "tensor_operation": "passed" if finite else "failed",
                    "tensor_shape": list(product.shape),
                    "max_memory_allocated_bytes": torch.cuda.max_memory_allocated(),
                }
            )
            if not finite:
                errors.append("CUDA matrix multiplication returned non-finite values")
    except Exception as exc:
        cuda["error"] = f"{type(exc).__name__}: {exc}"
        errors.append(f"CUDA check failed: {exc}")

    pip_check = subprocess.run(
        [sys.executable, "-m", "pip", "check"],
        capture_output=True,
        text=True,
        check=False,
    )
    if pip_check.returncode:
        errors.append(pip_check.stdout.strip() or pip_check.stderr.strip())

    result = {
        "ok": not errors,
        "python": sys.version.split()[0],
        "executable": str(Path(sys.executable).resolve()),
        "prefix": str(Path(sys.prefix).resolve()),
        "versions": versions,
        "imports": imports,
        "cuda": cuda,
        "pip_check": {
            "returncode": pip_check.returncode,
            "stdout": pip_check.stdout.strip(),
            "stderr": pip_check.stderr.strip(),
        },
        "weights_loadable": False,
        "inference_verified": False,
        "errors": errors,
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
