"""Evaluate two fixed BindCraft geometry rules on the archived uPAR control pair."""
import csv
import hashlib
import sys
from collections import Counter
from io import StringIO
from pathlib import Path

HERE = Path(__file__).resolve().parent
ASSESSMENT = HERE.parent / "a5b1-bindcraft-assessment-20261202"
ARCHIVE = HERE.parent / "a5b1-external-pair-20261125"
sys.dont_write_bytecode = True
sys.path.insert(0, str(ASSESSMENT / "sequence"))
from biopython_utils import calculate_clash_score, hotspot_residues, three_to_one_map


def main():
    source = ASSESSMENT / "sequence/biopython_utils.py"
    assert hashlib.sha256(source.read_bytes()).hexdigest() == (
        "9f9ac4c128dbbb9f6e87de1938da4719c076dc1db267789f71cb64ab4c5e2db5"
    )
    with (ASSESSMENT / "control_pair/selected_poses.csv").open(encoding="utf-8-sig") as f:
        poses = list(csv.DictReader(f))
    assert len(poses) == len({r["pdb"] for r in poses}) == 48
    rows = []
    for pose in poses:
        coords = (ARCHIVE / pose["pdb"]).read_bytes()
        assert hashlib.sha256(coords).hexdigest() == pose["sha256"]
        # Standard amino-acid heavy atoms mirror the protein-only AF2 coordinate convention.
        atoms = [line for line in coords.decode("ascii").splitlines(keepends=True)
                 if line.startswith("ATOM  ") and line[17:20].strip() in three_to_one_map
                 and line[76:78].strip().upper() not in {"H", "D", "T"}]
        assert {line[21] for line in atoms} == {"A", "B"}
        ca = [line for line in atoms if line[21] == "B" and line[12:16].strip() == "CA"]
        assert "".join(three_to_one_map[line[17:20]] for line in ca) == pose["sequence"]
        text = "".join(atoms)
        clashes = calculate_clash_score(StringIO(text), threshold=2.5, only_ca=True)
        contacts = len(hotspot_residues(StringIO(text), binder_chain="B", atom_distance_cutoff=4.0))
        rows.append({key: pose[key] for key in ("receptor", "seed", "label", "shape", "pdb", "sha256")}
                    | dict(contacting_peptide_residues=contacts, ca_clashes=clashes,
                           geometry_pass=int(contacts >= 3 and clashes == 0)))
    with (HERE / "geometry_results.csv").open("w", encoding="utf-8-sig", newline="") as dest:
        writer = csv.DictWriter(dest, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(Counter((r["receptor"], r["label"], r["geometry_pass"]) for r in rows))


if __name__ == "__main__":
    main()
