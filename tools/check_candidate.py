"""Read-only checks for the original candidate, using only files in a fresh clone."""
from collections import Counter
from pathlib import Path
from statistics import mean, median
import csv
import json

ROOT = Path(__file__).resolve().parents[1] / "modules"
SEQ = "RCRRDLKRGLQAACT"


def read(name):
    return json.loads((ROOT / name).read_bytes().decode("utf-8-sig"))


def table(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def check(found, expected):
    if found != expected:
        raise ValueError(f"Expected {expected}, found {found}")


def main():
    generation = "01_pepmlm/results/a5b1-20261112/"
    samples = [json.loads(p.read_bytes()) for p in
               (ROOT / generation / "arms").glob("*/pilot/sample_*.json")]
    sequences = {s["sequence"] for s in samples if s["status"] == "generated"}
    source = read(generation + "arms/a5_ecto/pilot/sample_00000.json")
    check((len(samples), len(sequences), source["sequence"], source["seed"]),
          (80, 65, SEQ, 31000))
    review = "02_triage/results/a5b1-stage2-20261112-final/"
    triage = table(review + "candidate_review.csv")
    check({row["sequence"] for row in triage}, sequences)
    check(Counter(row["disposition"] for row in triage), {
        "eligible_for_structure_review": 27, "conditional_site_review": 12,
        "properties_review_hold": 16, "intracellular_hold": 10})
    pool = table(review + "primary_structure_review.csv")
    first = pool[0]
    check((len(pool), first["sequence"], first["arm_id"]), (9, SEQ, "a5_ecto"))
    fasta = (ROOT / "02_triage/config/a5b1_retained_candidates_20261114.fasta")
    check(fasta.read_text().splitlines()[:2], [">" + first["candidate_id"], SEQ])
    print("PepMLM   80 -> 65 -> 27 -> 9 |", SEQ, "PPL", round(source["pseudo_perplexity"], 4))
    path = "03_structures/results/a5b1-stage3-20261112/"
    models = table(path + "reports/model_metrics.csv")
    scores = []
    for model in models:
        if model["candidate_id"] != first["candidate_id"]:
            continue
        s = read(path + "local_subunit_calibrated/" + model["scores_file"])
        scores.append(round(mean(s["plddt"][-len(SEQ):]), 4))
    check((len(models), sorted(scores)), (18, [18.6867, 30.9487]))
    print("ColabFold   18 single-subunit predictions | peptide pLDDT", scores)
    scores = table("04_docking/results/a5b1-candidate-robustness-20261117/candidate_comparison.csv")
    ordered = sorted(scores, key=lambda row: float(row["primary_median_score"]))
    check((sum(int(m["completed"]) for m in scores), ordered[4]["sequence"]), (432, SEQ))
    print("4WK2   432 poses | median score rank 5 of 9")
    panel = read("05_controls/reports/a5b1_c01_shuffle_panel_20261121.json")
    base = panel["native01"]["protein_qualified"]["scores"]
    check(panel["native01"]["sequence"], SEQ)
    check(panel["shuffle01"]["sequence"], "RCAQKARLRLGDRCT")
    wins = []
    for key, item in panel.items():
        check(Counter(item["sequence"]), Counter(SEQ))
        if key.startswith("perm"):
            scores = item["protein_qualified"]["scores"]
            wins.extend(a < b for a, b in zip(base, scores) if a is not None and b is not None)
    check((len(wins), sum(wins), round(median(base), 4)), (27, 24, -18.3416))
    print("Shuffles   lower score in 24/27 comparable backbone pairs")
    data = read("06_recurrence/reports/a5b1_c01_7nxd_recurrence_20261121.json")
    qualified = [r for r in data["poses"] if r["eligible"]]
    check((len(data["poses"]), len(qualified)), (72, 66))
    counts = Counter(x["region"] for x in qualified)
    for group, n in counts.items():
        within = data["regions"][group]["all_pairs"]
        check((n, within["tested"], within["matches"]), (22, n * (n - 1) // 2, []))
    cross = list(data["cross_structure"].values())
    check((sum(s["tested"] for s in cross), sum(len(s["matches"]) for s in cross)), (374, 0))
    print("Archived recurrence   0/693 within 7NXD | 0/374 across receptors")
    geom = table("07_bindcraft/results/geometry/geometry.csv")
    records = [int(m["interfacial_atom_pairs_at_2p4A"]) for m in geom if m["identity"] == "original_1"]
    check(sorted(records), [20, 63])
    ext = table("08_benchmarks/results/round2/calibration/capped_overall.csv")
    check({r["method"]: r["prediction"] for r in ext if r["a"] == "L08" and
           r["b"] == "L09" and r["method"] != "geometry_selected"},
          {"legacy_median": "L08", "geometry_pass": "abstain"})
    print("BindCraft   geometry recheck | CCN2: legacy P2, geometry abstained")
    print("OK. Computational records only. No measured binding affinity.")


if __name__ == "__main__":
    main()
