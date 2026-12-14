#!/usr/bin/env python3
"""Check the interpreter that explicitly launches this script."""

from __future__ import annotations

import importlib
import importlib.metadata
import json
import subprocess
import sys
from pathlib import Path

from packaging.version import Version


ROOT = Path(__file__).resolve().parents[1]
REQUIREMENTS = ROOT / "environments" / "peptide_core_requirements.txt"
ENV_ROOT = ROOT.parent / "peptide_envs"
IMPORT_NAMES = {
    "biopython": "Bio",
    "gemmi": "gemmi",
    "jsonschema": "jsonschema",
    "matplotlib": "matplotlib",
    "numpy": "numpy",
    "openpyxl": "openpyxl",
    "pandas": "pandas",
    "pytest": "pytest",
    "pyyaml": "yaml",
    "rdkit": "rdkit",
    "requests": "requests",
    "scikit-learn": "sklearn",
    "scipy": "scipy",
}


def read_requirements() -> dict[str, str]:
    expected: dict[str, str] = {}
    for line in REQUIREMENTS.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        name, separator, version = line.partition("==")
        if not separator or not name or not version:
            raise ValueError(f"Invalid pinned requirement: {line}")
        expected[name.lower().replace("_", "-")] = version
    return expected


def main() -> int:
    errors: list[str] = []
    expected = read_requirements()
    actual: dict[str, str] = {}
    imports: dict[str, bool] = {}

    if sys.version_info[:2] != (3, 11):
        errors.append(f"Expected Python 3.11, got {sys.version.split()[0]}")
    try:
        Path(sys.prefix).resolve().relative_to(ENV_ROOT.resolve())
    except ValueError:
        errors.append(f"Interpreter prefix is outside {ENV_ROOT}: {sys.prefix}")

    for name, expected_version in expected.items():
        try:
            installed = importlib.metadata.version(name)
            actual[name] = installed
            if Version(installed) != Version(expected_version):
                errors.append(
                    f"{name}: expected {expected_version}, found {installed}"
                )
        except importlib.metadata.PackageNotFoundError:
            errors.append(f"{name}: package is not installed")
            continue

        module_name = IMPORT_NAMES.get(name)
        if module_name:
            try:
                importlib.import_module(module_name)
                imports[module_name] = True
            except Exception as exc:
                imports[module_name] = False
                errors.append(f"Import {module_name} failed: {exc}")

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
        "requirements_file": str(REQUIREMENTS),
        "versions": actual,
        "imports": imports,
        "pip_check": {
            "returncode": pip_check.returncode,
            "stdout": pip_check.stdout.strip(),
            "stderr": pip_check.stderr.strip(),
        },
        "errors": errors,
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
