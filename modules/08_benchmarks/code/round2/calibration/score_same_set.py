"""Recalculate the archived HADDOCK ordering and fixed-sequence BindCraft geometry.

Run with the project's Windows core-py311 Python, passing "calibration", "external" or "capped".
Each region, shape, seed and receptor is checked against the protocol. Writes separate CSVs.
"""
import csv
import hashlib
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from io import StringIO
from itertools import product
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2]
UPAR = RUNS / "a5b1-external-pair-20261125"
VI = RUNS / "a5b1-recovery-repair-20261122/nonrgd_recurrence"
EXTERNAL = HERE / "external_run"
PINNED = RUNS / "a5b1-bindcraft-assessment-20261202/sequence"
sys.dont_write_bytecode = True
sys.path.insert(0, str(PINNED))
from biopython_utils import calculate_clash_score, hotspot_residues, three_to_one_map

RECEPTORS = ("7NXD", "4WK2")
SEEDS = (3719, 7021, 9817)
REGIONS = ("alpha5_glycan", "beta1_glycan", "head_interface")
CALIBRATION = [("pair_A", "pair_B"), ("Vi_WT", "Vi_H46A"), ("Vi_WT", "Vi_R48A")]
PENDING = [("X01", "X02"), ("X01", "X03"), ("L08", "L09")]


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_table(name, rows):
    with (HERE / name).open("w", newline="", encoding="utf-8-sig") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def measured(mode):
    if mode == "capped":
        for receptor in RECEPTORS:
            for archive, labels in ((EXTERNAL, {"X02"}), (HERE / "caps_av", {"X01", "X03"}),
                                    (HERE / "caps_ccn", {"L08", "L09"})):
                for p in read(archive / receptor / "measured.json"):
                    if p["label"] in labels:
                        yield archive, p
        return
    if mode == "external":
        for receptor in RECEPTORS:
            for p in read(EXTERNAL / receptor / "measured.json"):
                yield EXTERNAL, p
        return
    for receptor in RECEPTORS:
        path = UPAR / receptor / "measured.json"
        assert sha(path) == read(UPAR / "predictions.json")[receptor]["measured_sha256"]
        for p in read(path):
            yield UPAR, p
    for part in read(VI / "poses.json").values():
        for p in part:
            if p["label"] in {"Vi_WT", "Vi_H46A", "Vi_R48A"}:
                yield VI, p


def score_pose(task):
    archive, p = task
    folder = archive / p["receptor"] / str(len(p["sequence"])) / "jobs" / p["job"]
    pdb = folder / "aligned_complex.pdb"
    checksum = sha(pdb)
    receipt = read(folder / "result.json")
    assert checksum == receipt["output_sha256"]
    assert all(receipt[key] == p[key] for key in ("sequence", "job", "score", "shape", "region", "label", "seed"))
    assert p["passed"] == (p["geometry"] and p["min_heavy_A"] >= 1.6 and p["receptor_shift_A"] <= .003
                           and not p["mask_hits"] and len(p["contacts"]) >= 3)
    lines = pdb.read_text(encoding="ascii").splitlines(keepends=True)
    assert float(next(s for s in lines if s.startswith("REMARK HADDOCK score:")).split()[-1]) == p["score"]
    atoms = [s for s in lines if s.startswith("ATOM  ") and s[17:20].strip() in three_to_one_map
             and s[76:78].strip().upper() not in {"H", "D", "T"}]
    assert {s[21] for s in atoms} == {"A", "B"}
    sequence = "".join(three_to_one_map[s[17:20]] for s in atoms if s[21] == "B" and s[12:16].strip() == "CA")
    assert sequence == p["sequence"]
    text = "".join(atoms)
    clashes = calculate_clash_score(StringIO(text), threshold=2.5, only_ca=True)
    hits = len(hotspot_residues(StringIO(text), binder_chain="B", atom_distance_cutoff=4.0))
    return {k: p[k] for k in ("receptor", "seed", "label", "sequence", "shape", "region", "job")} | {
        "pdb_from_peptide_runs": pdb.relative_to(RUNS).as_posix(), "sha256": checksum,
        "haddock_score": p["score"], "legacy_pass": int(p["passed"]),
        "contacting_residues": hits, "ca_clashes": clashes, "geometry_pass": int(hits >= 3 and clashes == 0)}


def peptide_score(poses, receptor, seed, label):
    rows = [p for p in poses if (p["receptor"], p["seed"], p["label"]) == (receptor, seed, label)]
    assert len(rows) == 12 and {(p["shape"], p["region"]) for p in rows} == set(product(range(1, 5), REGIONS))
    selected = []
    for shape in range(1, 5):
        eligible = [r for r in rows if r["shape"] == shape and r["legacy_pass"]]
        if eligible:
            best = min(r["haddock_score"] for r in eligible)
            ties = [r for r in eligible if r["haddock_score"] == best]
            assert len(ties) == 1, (label, receptor, seed, shape, "multiple best poses")
            selected.append(ties[0])
    return {"receptor": receptor, "seed": seed, "label": label,
            "legacy_pass": sum(r["legacy_pass"] for r in rows), "geometry_pass": sum(r["geometry_pass"] for r in rows),
            "selected_shapes": len(selected), "legacy_median": median(r["haddock_score"] for r in selected)
            if len(selected) == 4 else None, "geometry_selected": sum(r["geometry_pass"] for r in selected)
            if len(selected) == 4 else None}


def direction(scores, a, b, field):
    x, y = scores[a][field], scores[b][field]
    if x is None or y is None or x == y:
        return "abstain"
    better = x < y if field == "legacy_median" else x > y
    return a if better else b


def summarize(per_seed, contrasts):
    votes, overall = [], []
    for a, b in contrasts:
        for field in ("legacy_median", "geometry_pass", "geometry_selected"):
            winners = []
            for receptor in RECEPTORS:
                directions = []
                for seed in SEEDS:
                    scores = {r["label"]: r for r in per_seed if (r["receptor"], r["seed"]) == (receptor, seed)}
                    winner = direction(scores, a, b, field)
                    votes.append({"a": a, "b": b, "method": field, "receptor": receptor, "seed": seed,
                                  "score_a": scores[a][field], "score_b": scores[b][field], "prediction": winner})
                    directions.append(winner)
                counts = Counter(directions)
                winners.append(next((k for k in (a, b) if counts[k] >= 2), "abstain"))
            overall.append({"a": a, "b": b, "method": field, "7NXD": winners[0], "4WK2": winners[1],
                            "prediction": winners[0] if winners[0] == winners[1] else "abstain"})
    return votes, overall


def main(mode):
    assert mode in {"calibration", "external", "capped"}
    assert sha(PINNED / "biopython_utils.py") == "9f9ac4c128dbbb9f6e87de1938da4719c076dc1db267789f71cb64ab4c5e2db5"
    assert sha(HERE / "scoring_lock.md") == "63a29c98b32cd8c4253bf1e7830add5b86779c8df19928307ed85af2600c2237"
    contrasts = CALIBRATION if mode == "calibration" else PENDING
    labels = sorted({k for pair in contrasts for k in pair})
    with ProcessPoolExecutor(max_workers=4) as pool:
        poses = list(pool.map(score_pose, measured(mode), chunksize=4))
    assert len(poses) == len({p["pdb_from_peptide_runs"] for p in poses}) == 72 * len(labels)
    per_seed = [peptide_score(poses, r, s, l) for r, s, l in product(RECEPTORS, SEEDS, labels)]
    votes, overall = summarize(per_seed, contrasts)
    for name, rows in (("poses", poses), ("seed_scores", per_seed), ("votes", votes), ("overall", overall)):
        write_table(f"{mode}_{name}.csv", rows)
    print(json.dumps(overall, indent=2))


if __name__ == "__main__":
    main(sys.argv[1])
