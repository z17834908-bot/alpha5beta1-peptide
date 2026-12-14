"""Run a frozen, auditable PepMLM campaign from the 2026-11-06 handoff pack.

This driver does not alter the handoff pack.  It materializes immutable runtime
configs in the campaign directory, invokes the packaged generator one arm at a
time, and preserves a per-command log plus a machine-readable summary.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def atomic_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(value, ensure_ascii=False, indent=2) + "\n"
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(payload, encoding="utf-8")
    temporary.replace(path)


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def fasta_sequence(path: Path) -> str:
    lines = [line.strip() for line in path.read_text(encoding="utf-8-sig").splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">") or sum(line.startswith(">") for line in lines) != 1:
        raise ValueError(f"Expected exactly one FASTA record: {path}")
    sequence = "".join(lines[1:])
    if not sequence:
        raise ValueError(f"Empty FASTA sequence: {path}")
    return sequence


def materialize_config(manifest: dict, arm: dict, catalog: dict[str, dict], config_dir: Path) -> Path:
    package_dir = Path(manifest["package_dir"]).resolve()
    output_root = Path(manifest["output_root"]).resolve()
    if arm["arm_id"] == "__demo__":
        fasta = package_dir / "shared" / "demo" / "target.fasta"
        config = {
            "schema_version": 1,
            "member_id": "A",
            "model_dir": str(Path(manifest["model_dir"]).resolve()),
            "device": "cuda",
            "length_aa": 15,
            "top_k": 3,
            "round_id": "method_demo_20261112",
            "project_mode": "method_demo",
            "input_status": "reference_unconfirmed",
            "target_version": "upstream-pepnn-test-row1",
            "target_fasta": str(fasta.resolve()),
            "target_sha256": "b20dada3657d45e5cc883ff8a357bccbed361d16d9fade1a5e501206941f78e7",
            "count": 5,
            "seed": 42,
            "output_dir": str((output_root / "method_demo").resolve()),
        }
        filename = "method_demo.json"
    else:
        row = catalog[arm["arm_id"]]
        fasta = package_dir / row["fasta"].removeprefix("shared/")
        # input_catalog.json paths are rooted at the handoff package's shared directory.
        if not fasta.is_file():
            fasta = package_dir / row["fasta"]
        sequence = fasta_sequence(fasta)
        if len(sequence) != row["length_aa"] or sha256_text(sequence) != row["sequence_sha256"]:
            raise ValueError(f"Catalog/FASTA mismatch for {arm['arm_id']}")
        config = {
            "schema_version": 1,
            "member_id": arm["member_id"],
            "model_dir": str(Path(manifest["model_dir"]).resolve()),
            "device": "cuda",
            "length_aa": manifest["peptide_length_aa"],
            "top_k": manifest["top_k"],
            "round_id": manifest["round_id"],
            "project_mode": "research",
            "input_status": "ready",
            "target_version": row["target_version"],
            "target_fasta": str(fasta.resolve()),
            "target_sha256": row["sequence_sha256"],
            "approval_record": str(Path(manifest["approval_record"]).resolve()),
            "approved_by": manifest["approved_by"],
            "approved_date": manifest["approved_date"],
            "protocol_version": manifest["protocol_version"],
            "count": arm["count"],
            "seed": arm["seed"],
            "output_dir": str((output_root / "arms" / arm["arm_id"] / "pilot").resolve()),
            "arm_id": arm["arm_id"],
            "cell_model": "HUVEC",
            "species": "Homo sapiens",
            "wet_material_match": arm["wet_material_match"],
            "computational_receptor_reference": manifest["computational_receptor_reference"],
            "interpretation_scope": arm["interpretation_scope"],
        }
        filename = f"{arm['arm_id']}.json"
    path = config_dir / filename
    if path.exists() and read_json(path) != config:
        raise ValueError(f"Frozen runtime config differs from requested config: {path}")
    atomic_json(path, config)
    return path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--mode", required=True, choices=("check", "run"))
    args = parser.parse_args()

    manifest_path = args.manifest.resolve()
    manifest = read_json(manifest_path)
    package_dir = Path(manifest["package_dir"]).resolve()
    output_root = Path(manifest["output_root"]).resolve()
    approval_record = Path(manifest["approval_record"]).resolve()
    if not approval_record.is_file():
        raise ValueError(f"Missing approval record: {approval_record}")
    runner = package_dir / "shared" / "code" / "run_generation.py"
    catalog_path = package_dir / "shared" / "inputs_20261106" / "input_catalog.json"
    if not runner.is_file() or not catalog_path.is_file():
        raise ValueError("The handoff pack is incomplete")
    rows = read_json(catalog_path)["rows"]
    catalog = {row["arm_id"]: row for row in rows}

    config_dir = output_root / "runtime_configs"
    log_dir = output_root / "command_logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    results = []
    for arm in manifest["arms"]:
        arm_id = arm["arm_id"]
        started = time.monotonic()
        config_path = materialize_config(manifest, arm, catalog, config_dir)
        command = [sys.executable, str(runner), "--config", str(config_path)]
        if args.mode == "check":
            command.append("--check")
        environment = os.environ.copy()
        environment["PYTHONUTF8"] = "1"
        completed = subprocess.run(command, text=True, capture_output=True, encoding="utf-8", env=environment)
        elapsed = time.monotonic() - started
        log_path = log_dir / f"{args.mode}_{arm_id}.log"
        log_path.write_text(
            "$ " + subprocess.list2cmdline(command) + "\n\nSTDOUT\n" + completed.stdout + "\nSTDERR\n" + completed.stderr,
            encoding="utf-8",
        )
        result = {
            "arm_id": arm_id,
            "mode": args.mode,
            "status": "passed" if completed.returncode == 0 else "failed",
            "exit_code": completed.returncode,
            "elapsed_seconds": elapsed,
            "config_path": str(config_path),
            "log_path": str(log_path),
        }
        if completed.returncode == 0:
            try:
                payload = json.loads(completed.stdout)
                result["result"] = payload
            except json.JSONDecodeError:
                result["stdout"] = completed.stdout
        else:
            result["error"] = completed.stderr.strip() or completed.stdout.strip()
        results.append(result)
        print(json.dumps(result, ensure_ascii=False), flush=True)

    summary = {
        "campaign_id": manifest["campaign_id"],
        "mode": args.mode,
        "manifest_path": str(manifest_path),
        "passed": sum(row["status"] == "passed" for row in results),
        "failed": sum(row["status"] == "failed" for row in results),
        "results": results,
    }
    atomic_json(output_root / f"{args.mode}_summary.json", summary)
    return 0 if summary["failed"] == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
