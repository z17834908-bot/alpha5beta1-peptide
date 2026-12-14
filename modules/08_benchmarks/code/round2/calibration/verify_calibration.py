"""Cross-check current summaries against earlier archived scores and model outputs."""
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2]


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def verify():
    up = load(RUNS / "a5b1-external-pair-20261125/predictions.json")
    vi = load(RUNS / "a5b1-recovery-repair-20261122/nonrgd_recurrence/recurrence.json")["viability_controls"]
    seeds = rows(HERE / "calibration_seed_scores.csv")
    for r in seeds:
        label, receptor, seed = r["label"], r["receptor"], r["seed"]
        archived = (up[receptor]["seeds"][seed]["scores"][label]["median"] if label.startswith("pair_")
                    else vi[receptor][seed]["scores"][label])
        assert (r["legacy_median"] == "" and archived is None or
                archived is not None and math.isclose(float(r["legacy_median"]), archived, abs_tol=1e-8))
    references = rows(HERE.parents[1] / "geometry_results.csv")
    by_sha = {r["sha256"]: r for r in rows(HERE / "calibration_poses.csv")}
    for r in references:
        now = by_sha[r["sha256"]]
        assert (r["contacting_peptide_residues"], r["ca_clashes"], r["geometry_pass"]) == (
            now["contacting_residues"], now["ca_clashes"], now["geometry_pass"])
    models = rows(RUNS / "a5b1-bindcraft-assessment-20261202/archived_peptide_plddt.csv")
    ref, = [r for r in models if r["group"] == "headpiece_control" and r["sequence"] == "RGDNP"]
    path = RUNS.parent / ref["scores_path"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ref["scores_sha256"]
    conf = load(path)["plddt"]
    assert len(conf) == sum(int(n) for n in ref["length_by_chain"].split(","))
    assert math.isclose(mean(conf[-5:]), float(ref["peptide_plddt_100"]), abs_tol=1e-6)
    print(json.dumps({"matched_legacy_medians": len(seeds), "matched_selected_upar_geometry": len(references),
                      "RGDNP_model_sha256": ref["scores_sha256"], "plddt_last_5": conf[-5:],
                      "peptide_mean": mean(conf[-5:])}, indent=2))


if __name__ == "__main__":
    verify()
