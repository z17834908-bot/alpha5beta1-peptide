"""Apply the pinned BindCraft 4 A contact calculation to archived external controls."""
import csv
import hashlib
import json
import sys
from io import StringIO
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1] / "a5b1-external-pair-20261125"
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent / "sequence"))
from biopython_utils import hotspot_residues


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_csv(name, rows):
    with (HERE / name).open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def contacts(pdb, sequence):
    lines = pdb.read_text(encoding="ascii").splitlines(keepends=True)
    atoms = [l for l in lines if l.startswith(("ATOM  ", "HETATM"))]
    assert {l[21] for l in atoms} == {"A", "B"}
    assert any(l[76:78].strip() == "H" for l in atoms)
    all_atoms = hotspot_residues(str(pdb))
    # Preserve cofactor/ion atoms; remove only hydrogen isotopes for sensitivity.
    heavy_atoms = hotspot_residues(StringIO("".join(
        l for l in atoms if l[76:78].strip() not in {"H", "D", "T"}
    )))
    for resnum, aa in all_atoms.items():
        assert aa == sequence[resnum - 1]
    assert heavy_atoms.items() <= all_atoms.items()
    return all_atoms, heavy_atoms


def main():
    assert sha(HERE.parent / "sequence" / "biopython_utils.py") == (
        "9f9ac4c128dbbb9f6e87de1938da4719c076dc1db267789f71cb64ab4c5e2db5"
    )
    rows = []
    summaries = []
    for receptor, predicted in read(ARCHIVE / "predictions.json").items():
        folder = ARCHIVE / receptor
        measured = folder / "measured.json"
        assert sha(measured) == predicted["measured_sha256"]
        endpoints = read(measured)
        for seed, record in predicted["seeds"].items():
            for label, stats in record["scores"].items():
                selected = []
                for shape, minimum in enumerate(stats["best_by_shape"], 1):
                    eligible = [p for p in endpoints if p["passed"] and p["seed"] == int(seed)
                                and p["shape"] == shape and p["label"] == label]
                    assert min(p["score"] for p in eligible) == minimum
                    pose, = [p for p in eligible if p["score"] == minimum]
                    sequence = pose["sequence"]
                    job = folder / str(len(sequence)) / "jobs" / pose["job"]
                    pdb = job / "aligned_complex.pdb"
                    checksum = sha(pdb)
                    assert checksum == read(job / "result.json")["output_sha256"]
                    all_atoms, heavy_atoms = contacts(pdb, sequence)
                    counts = {"all_atoms_n": len(all_atoms), "heavy_atoms_n": len(heavy_atoms)}
                    rows.append(dict(receptor=receptor, seed=seed, label=label, sequence=sequence,
                                     shape=shape, job=pose["job"], region=pose["region"],
                                     frozen_score=minimum, **counts,
                                     all_atoms_residues=" ".join(map(str, sorted(all_atoms))),
                                     heavy_atoms_residues=" ".join(map(str, sorted(heavy_atoms))),
                                     pdb=str(pdb.relative_to(ARCHIVE).as_posix()), sha256=checksum))
                    selected.append(counts)
                for atoms in ("all_atoms_n", "heavy_atoms_n"):
                    hits = [row[atoms] for row in selected]
                    summaries.append(dict(receptor=receptor, seed=seed, label=label,
                                          sequence=sequence, atom_set=atoms, poses=len(hits),
                                          counts_by_shape=" ".join(map(str, hits)), median=median(hits),
                                          median_fraction=round(median(hits)/len(sequence), 4),
                                          at_least_3=sum(x >= 3 for x in hits),
                                          at_least_4=sum(x >= 4 for x in hits)))
    assert len(rows) == 48
    write_csv("selected_poses.csv", rows)
    write_csv("seed_summary.csv", summaries)


if __name__ == "__main__":
    main()
