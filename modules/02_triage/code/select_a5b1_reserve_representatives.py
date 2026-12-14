"""Choose sequence-diverse reserves, preserving stable source IDs and original numbering."""

import csv
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
POOL = REPO.parent / "peptide_runs/a5b1-stage2-20261112-final"


def selection():
    with (POOL / "candidate_review.csv").open(encoding="utf-8-sig") as f:
        pool = [r for r in csv.DictReader(f) if r["disposition"] == "eligible_for_structure_review"]
    fasta = (REPO / "config/a5b1_retained_candidates_20261114.fasta").read_text().splitlines()
    originals = {fasta[i][1:]: (i // 2 + 1, fasta[i+1]) for i in range(0, len(fasta), 2)}
    assert len(pool) == 27 and len(originals) == 9 and all(len(r["sequence"]) == 15 for r in pool)
    assert all(originals[r["candidate_id"]][1] == r["sequence"] for r in pool if r["candidate_id"] in originals)
    anchors = [s for _, s in originals.values()]
    reserve = [r for r in pool if r["candidate_id"] not in originals]
    assert len(reserve) == 18
    selected, seen_arms = {}, set()
    def distance(row):
        return min(sum(x != y for x, y in zip(row["sequence"], s)) for s in anchors)
    for order in range(1, 5):
        available = [r for r in reserve if "RGD" not in r["sequence"] and r["arm_id"] not in seen_arms]
        best = min(available, key=lambda r: (-distance(r), int(r["ppl_rank_within_arm"]), r["candidate_id"]))
        selected[best["candidate_id"]] = (order, distance(best))
        anchors.append(best["sequence"])
        seen_arms.add(best["arm_id"])
    outfile = REPO / "docs/a5b1_reserve_queue_20261121.csv"
    fields = ["original_number", "status", "diversity_order", "min_mismatches_at_selection",
              "arm_id", "sample_index", "sequence", "candidate_id", "ppl_rank_within_arm",
              "chemistry_assumption", "cysteine_positions_1based"]
    with outfile.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for r in pool:
            key = r["candidate_id"]
            number = originals[key][0] if key in originals else ""
            if number and number not in (4, 6):
                continue
            order, mismatch = selected.get(key, ("", ""))
            if number:
                status = "queued_original"
            elif key in selected:
                status = "queued_diversity_representative"
            else:
                status = "separate_RGD" if "RGD" in r["sequence"] else "remaining_reserve"
            writer.writerow(dict(original_number=number, status=status, diversity_order=order,
                                 min_mismatches_at_selection=mismatch, **{k: r[k] for k in fields[4:]}))


if __name__ == "__main__":
    selection()
