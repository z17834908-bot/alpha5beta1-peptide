"""Replay BindCraft geometry on archived fixed-sequence predictions and 3VI4."""
import csv
import hashlib
import json
from io import StringIO
from pathlib import Path

import Bio
import numpy as np
import scipy
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
UPSTREAM_HASH = "9f9ac4c128dbbb9f6e87de1938da4719c076dc1db267789f71cb64ab4c5e2db5"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


if digest(HERE / "biopython_utils.py") != UPSTREAM_HASH:
    raise ValueError("Archived BindCraft function file differs from the pinned commit")
from biopython_utils import calculate_clash_score, hotspot_residues


def sources():
    stage = ROOT / "peptide_runs/a5b1-stage3-20261112"
    fasta = ROOT / "Script/config/a5b1_retained_candidates_20261114.fasta"
    ids = {seq.id: (i, str(seq.seq)) for i, seq in enumerate(SeqIO.parse(fasta, "fasta"), 1)}
    with (stage / "reports/model_metrics.csv").open(encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 18 and len(ids) == 9
    assert {(r["candidate_id"], r["seed"]) for r in rows} == {
        (key, seed) for key in ids for seed in ("20261112", "20261113")
    }
    for r in rows:
        number, sequence = ids[r["candidate_id"]]
        assert sequence == r["sequence"]
        yield ("single_subunit_prediction", f"original_{number}", sequence, r["seed"],
               "A", "B", [stage / "local_subunit_calibrated" / r["pdb_file"]])

    rerun = ROOT / "peptide_runs/a5b1-memory-rerun-20261112"
    third = next(seq for number, seq in ids.values() if number == 3)
    for directory, name, sequence, seed, kind in [
        ("compact-cuda_async-v3-full", "original_3", third, "20261112", "ectodomain_prediction"),
        ("compact-cuda_async-v3-full-seed20261113", "original_3", third, "20261113", "ectodomain_prediction"),
        ("compact-cuda_async-v3-target", "RGDNP", "RGDNP", "20261112", "reference_prediction")
    ]:
        [path] = (rerun / directory / "output").glob("*_unrelaxed_*.pdb")
        yield kind, name, sequence, seed, "AB", "C", [path]

    native = ROOT / "peptide_runs/a5b1-calibration-20261114/native_context_reference_v2"
    for copy in json.loads((native / "reference_context_manifest.json").read_text())["copies"]:
        yield ("experimental_coordinates", "3VI4_" + copy["ligand_chain"], copy["resolved_ligand_sequence"],
               "", "".join(copy["receptor_chains"]), copy["ligand_chain"],
               [native / copy["receptor_file"], native / copy["ligand_file"]])


def chain_lines(paths):
    # ATOM records only. Excludes metals, solvent, and glycans from the experimental comparator.
    by_chain = {}
    for path in paths:
        for line in path.read_text().splitlines(keepends=True):
            if line.startswith("ATOM  ") and line[76:78].strip() not in ("H", "D"):
                by_chain.setdefault(line[21], []).append(line)
    return by_chain


def pair_metrics(by_chain, receptor, peptide, expected_sequence):
    # Change chain labels only. Upstream hotspot_residues explicitly reads target chain A.
    lines = [line[:21] + label + line[22:]
             for chain, label in [(receptor, "A"), (peptide, "B")] for line in by_chain[chain]]
    pair = "".join(lines)
    contacts = hotspot_residues(StringIO(pair), binder_chain="B", atom_distance_cutoff=4.0)
    clashes = calculate_clash_score(StringIO(pair), threshold=2.4, only_ca=False)
    # Independent dense-distance check protects against accidental inclusion of receptor-receptor pairs.
    model = PDBParser(QUIET=True).get_structure("pair", StringIO(pair))[0]
    assert "".join(seq1(res.resname) for res in model["B"]) == expected_sequence
    lig_atoms = list(model["B"].get_atoms())
    distances = cdist([a.coord for a in lig_atoms], [a.coord for a in model["A"].get_atoms()])
    close = {a.parent.id[1] for a, is_close in zip(lig_atoms, (distances <= 4.0).any(axis=1)) if is_close}
    assert close == set(contacts) and clashes == int((distances <= 2.4).sum())
    return contacts, clashes


def main():
    records = []
    for kind, name, sequence, seed, receptors, peptide, paths in sources():
        by_chain = chain_lines(paths)
        per_chain = {}
        all_contacts = set()
        clash_total = 0
        for receptor in receptors:
            contacts, clashes = pair_metrics(by_chain, receptor, peptide, sequence)
            per_chain[receptor] = {"peptide_residue_ids_at_4A": sorted(contacts), "clash_pairs_at_2p4A": clashes}
            all_contacts.update(contacts)
            clash_total += clashes
        records.append(dict(
            structure_kind=kind, identity=name, sequence_in_coordinates=sequence, seed=seed,
            receptor_chains=receptors, peptide_chain=peptide, peptide_residues_at_4A=len(all_contacts),
            peptide_residue_ids_at_4A=json.dumps(sorted(all_contacts)), interfacial_atom_pairs_at_2p4A=clash_total,
            by_receptor_chain=json.dumps(per_chain), input_files="|".join(str(p.relative_to(ROOT)) for p in paths),
            input_sha256="|".join(digest(p) for p in paths)))
    assert len(records) == 23
    with (HERE / "geometry.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    print(f"{len(records)} structures checked; Bio {Bio.__version__}, numpy {np.__version__}, scipy {scipy.__version__}.")


if __name__ == "__main__":
    main()
