"""Compare the original peptide 1 across two screens, in the fixed 4WK2 receptor frame."""

import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np


RUNS = Path(__file__).resolve().parents[2] / "peptide_runs"
SEQUENCE = "RCRRDLKRGLQAACT"
BACKBONE = [(i, atom) for i in range(1, 16) for atom in ("N", "CA", "C", "O")]


def load_pose(row):
    # Archived paths use WSL drive mounts. Resolve the portable part of each path.
    path = RUNS / row["output"].split("/peptide_runs/", 1)[1]
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == row["output_sha256"]
    peptide, receptor = {}, {}
    for line in data.decode("ascii").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        chain, atom = line[21], line[12:16].strip()
        if not (chain == "A" and atom == "CA" or chain == "B" and atom in ("N", "CA", "C", "O")):
            continue
        key = (int(line[22:26]), atom)
        target = peptide if chain == "B" else receptor
        assert key not in target
        target[key] = [float(line[i:i + 8]) for i in (30, 38, 46)]
    assert set(peptide) == set(BACKBONE)
    contacts = {(c["receptor_residue"], c["peptide_residue"]) for c in row["contacts"] if c["protein"]}
    assert len(contacts) == row["protein_pairs"]
    assert row["protein_qualified"] == (row["geometry_passed"] and len(contacts) >= 3)
    return dict(job=row["job"], shape=row["shape"], region=row["region"],
                qualified=row["protein_qualified"], contacts=contacts,
                backbone=np.array([peptide[k] for k in BACKBONE])), receptor


def main():
    archive = RUNS / "a5b1-candidate-robustness-20261117" / "all_metrics.json"
    jobs = RUNS / "a5b1-candidate-diagnostics-20261121" / "native" / "jobs"
    old = [r for r in json.loads(archive.read_text(encoding="utf-8")) if r["index"] == 1]
    new = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(jobs.glob("native01_*/metrics.json"))]
    assert len(old) == 48 and len(new) == 24
    assert len({r["output_sha256"] for r in old + new}) == 72
    reference = None
    max_shift = 0.0
    qualified = {}
    for label, rows in (("archive", old), ("new", new)):
        qualified[label] = []
        for row in rows:
            assert row["sequence"] == SEQUENCE
            pose, receptor = load_pose(row)
            if reference is None:
                reference = receptor
                assert len(reference) > 500
            assert receptor.keys() == reference.keys()
            shift = np.linalg.norm(np.array([receptor[k] for k in reference]) -
                                   np.array(list(reference.values())), axis=1).max()
            max_shift = max(max_shift, shift)
            if pose["qualified"]:
                qualified[label].append(pose)
        print(label, "protein-qualified poses per shape:", [
            sum(pose["shape"] == s for pose in qualified[label]) for s in range(1, 5)])
    assert max_shift < 0.01, "Receptor frames differ; re-align before comparing the peptide"
    print("Receptor CA count, maximum displacement (A):", len(reference), max_shift)

    comparisons = []
    for a, b in product(qualified["archive"], qualified["new"]):
        rmsd = np.sqrt(np.mean(np.sum((a["backbone"] - b["backbone"]) ** 2, axis=1)))
        overlap = len(a["contacts"] & b["contacts"]) / len(a["contacts"] | b["contacts"])
        comparisons.append((float(rmsd), overlap, a["job"], b["job"], a["region"] == b["region"]))

    for label, subset in (("all", comparisons), ("same starting region", [c for c in comparisons if c[4]])):
        matches = [c for c in subset if c[0] <= 4 and c[1] >= 0.30]
        print(label, "pairs:", len(subset), "matches:", len(matches), "closest:", min(subset))
        print("Matches:", matches)


if __name__ == "__main__":
    main()
