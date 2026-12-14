"""Compare frozen proposal pools and selected starts with the experimental core."""

import csv
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

import repair_a5b1_pose_recovery as repair


def pool_rows(receptor):
    folder = repair.ROOT / receptor
    repair.verify(folder)
    starts = repair.read(folder / "starts.json")
    _, ref, native_pairs, _ = repair.reference(receptor)
    _, rec = repair.receptor_atoms(receptor)
    rec_keys = [k for k in rec if k[0] < 3000]
    tree = cKDTree([rec[k] for k in rec_keys])
    shape = repair.ensemble.ensembles()["GRGDSP"][0]
    core_heavy = [i for i in shape["heavy"] if int(shape["lines"][i][22:26]) in (2, 3, 4)]
    core_residues = [int(shape["lines"][i][22:26]) for i in core_heavy]
    report = {}
    for seed in repair.RULE["seeds"]:
        chosen = {p["pool_index"]: p["job"] for p in starts if p["seed"] == seed}
        counts = np.zeros(5, dtype=int)
        near, hits = [], []
        minimum, selected_minimum = np.inf, np.inf
        for path in sorted((folder / "pools").glob(f"{seed}_*.npz")):
            with np.load(path) as z:
                xyz, mg = z["xyz"], z["asp_mg"]
                core_rmsd = repair.gate.rmsd(xyz[:, shape["core"]], ref[4:16])
                minimum = min(minimum, core_rmsd.min(initial=np.inf))
                chosen_here = [i for i in range(len(xyz)) if counts[4] + i in chosen]
                selected_minimum = min(selected_minimum, core_rmsd[chosen_here].min(initial=np.inf))
                for i in np.flatnonzero(core_rmsd <= 2.5):
                    neighbors = tree.query_ball_point(xyz[i, core_heavy], 5)
                    pairs = {(rec_keys[j][0], lig) for lig, ids in zip(core_residues, neighbors, strict=True) for j in ids}
                    recall = len(pairs & native_pairs) / len(native_pairs)
                    global_index = int(counts[4] + i)
                    row = dict(pool_index=global_index, job=chosen.get(global_index), core_rmsd_A=float(core_rmsd[i]),
                               contact_recall=recall, asp_mg_A=float(mg[i]))
                    near.append(row)
                    if recall >= .5 and 1.6 <= mg[i] <= 3:
                        hits.append(row)
                counts += z["counts"]
        report[str(seed)] = dict(valid_torsion_variants=int(counts[0]), attempted=int(counts[1]),
                                 feasible=int(counts[2]), other_oxygen_clear=int(counts[3]),
                                 eligible=int(counts[4]), near_core=len(near), joint=len(hits),
                                 min_core_rmsd_A=float(minimum), min_selected_core_rmsd_A=float(selected_minimum),
                                 selected=len(chosen), selected_near=sum(r["job"] is not None for r in near),
                                 selected_joint=sum(r["job"] is not None for r in hits), near_rows=near)
    return report


def verify_queue():
    repo = repair.pilot.ex.REPO
    path = repo / "docs/a5b1_reserve_queue_20261121.csv"
    source = repair.RUNS / "a5b1-stage2-20261112-final/candidate_review.csv"
    with source.open(encoding="utf-8-sig", newline="") as f:
        raw = {r["candidate_id"]: r for r in csv.DictReader(f) if r["disposition"] == "eligible_for_structure_review"}
    fasta = (repo / "config/a5b1_retained_candidates_20261114.fasta").read_text().splitlines()
    with path.open(encoding="utf-8-sig", newline="") as f:
        queue = [r for r in csv.DictReader(f) if r["status"].startswith("queued_")]
    assert len(raw) == 27 and len(queue) == 6 and len(fasta) == 18
    for r in queue:
        candidate = r["candidate_id"]
        assert raw[candidate]["sequence"] == r["sequence"] and "RGD" not in r["sequence"]
        if r["original_number"]:
            i = 2 * (int(r["original_number"]) - 1)
            assert fasta[i:i + 2] == [">" + candidate, r["sequence"]]
    return dict(source_sha256=repair.sha(source), queue_sha256=repair.sha(path), queued=queue)


def template_coverage():
    import retest_a5b1_recovery_template_search as search

    lines = repair.pilot.atom_lines(search.TOPOLOGY / "peptide.pdb")
    keys = [(int(l[22:26]), l[12:16].strip()) for l in lines]
    core = [keys.index((i, n)) for i in (2, 3, 4) for n in repair.pilot.BACKBONE]
    contact = [i for i, (res, name) in enumerate(keys) if res in (2, 3, 4) and not name.startswith(("H", "D"))]
    oxy = [keys.index((4, n)) for n in ("OD1", "OD2")]
    result = {}
    for receptor in repair.RECEPTORS:
        folder = search.ROOT / receptor
        repair.verify(folder)
        _, ref, expected, _ = repair.reference(receptor)
        _, rec = repair.receptor_atoms(receptor)
        mg = rec[repair.RECEPTORS[receptor][3], "MG+2"]
        protein = [(k, x) for k, x in rec.items() if k[0] < 3000]
        tree = cKDTree([x for _, x in protein])
        result[receptor] = {}
        for seed in search.RULE["seeds"]:
            with np.load(folder / f"pool_{seed}.npz") as z:
                xyz = z["coords"]
                rmsd = repair.gate.rmsd(xyz[:, core], ref[4:16])
                mg_gap = np.linalg.norm(xyz[:, oxy] - mg, axis=2).min(axis=1)
                pairs = []
                for pose in xyz:
                    hits = tree.query_ball_point(pose[contact], 5)
                    pairs.append(len({(protein[j][0][0], keys[i][0])
                                      for i, near in zip(contact, hits, strict=True) for j in near} & expected))
                joint = (rmsd <= 2.5) & (np.array(pairs) >= 11) & (mg_gap >= 1.6) & (mg_gap <= 3)
                result[receptor][str(seed)] = dict(eligible=len(z["eligible"]), selected=len(z["selected"]),
                                                    eligible_joint=int(joint[z["eligible"]].sum()),
                                                    selected_joint=int(joint[z["selected"]].sum()))
    repair.dump(search.ROOT / "start_joint_coverage.json", result)
    print(result, flush=True)


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["template"]:
        template_coverage()
        sys.exit()
    sources = {r: pool_rows(r) for r in repair.RECEPTORS}
    repair.dump(repair.ROOT / "start_coverage.json", sources)
    repair.dump(repair.ROOT / "queue_audit.json", verify_queue())
    for receptor, groups in sources.items():
        for seed, row in groups.items():
            print(receptor, seed, {k: v for k, v in row.items() if k != "near_rows"}, flush=True)
