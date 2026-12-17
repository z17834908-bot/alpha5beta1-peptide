"""Run from the repository root using python tools/test_review_batch.py."""
import csv
import json
import tempfile
import unittest
from pathlib import Path

from review_batch import MODULES, assess, load, review

ROOT = MODULES.parent
CONFIG = ROOT / 'workflows/alpha5beta1.json'
ARCHIVE = MODULES / '02_triage/results/a5b1-stage2-20261112-final'


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


class TestReview(unittest.TestCase):
    def test_full_history(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            info = review(CONFIG, out)
            self.assertEqual([info[k] for k in ("attempts", "valid", "invalid", "unique_identities")],
                             [80, 65, 15, 65])
            idx = lambda row: (row["arm_id"], row["candidate_id"])
            before = {idx(r): r for r in records(ARCHIVE / "candidate_review.csv")}
            after = {idx(r): r for r in records(out / "review.csv")}
            self.assertEqual(before.keys(), after.keys())
            status = {"primary": "eligible_for_structure_review",
                      "reserve": "conditional_site_review", "hold": "intracellular_hold",
                      "flagged": "properties_review_hold"}
            for key, row in after.items():
                self.assertEqual(status[row["disposition"]], before[key]["disposition"])
                self.assertEqual(json.loads(row["flags"]), json.loads(before[key]["review_flags"]))
            self.assertEqual({idx(r) for r in records(out / "representatives.csv")},
                             {idx(r) for r in records(ARCHIVE / "primary_structure_review.csv")})
            actual = {r["scenario"]: r for r in info["scenarios"]}
            for old in records(ARCHIVE / "sensitivity_summary.csv"):
                new = actual[old["scenario"]]
                for k, original in [("primary", "extracellular_eligible"),
                                    ("reserve", "conditional_reserve"),
                                    ("representatives", "primary_representatives")]:
                    self.assertEqual(new[k], int(old[original]))
            with self.assertRaisesRegex(ValueError, "new output"):
                review(CONFIG, out)

    def test_template_and_renamed_arm(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            protocol = ROOT / "workflows/template/rules.json"
            run = CONFIG.parent / load(CONFIG)["runs"]["a5_ecto"]
            plan = load(ROOT / "workflows/template/review.json")
            plan.update(protocol=str(protocol), runs={"domain_a": str(run)})
            path = folder / "review.json"
            path.write_text(json.dumps(plan), encoding="utf-8")
            result = review(path, folder / "out")
            self.assertEqual(result["attempts"], 10)
            self.assertEqual(result["scenarios"][0]["representatives"], 2)
            plan["runs"]["domain_b"] = plan["runs"]["domain_a"]
            path.write_text(json.dumps(plan), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "branch names"):
                review(path, folder / "bad")

    def test_boundaries_and_repeated_attempts(self):
        cfg = load(ROOT / "workflows/template/rules.json")
        row = dict(shannon_entropy_bits=2.5, max_single_residue_fraction=.4,
                   max_homopolymer_run=3, hydrophobic_fraction_AVILMFWY=.6,
                   gravy_kyte_doolittle=1., charge_pH7_4=-5., arm_id="domain_a",
                   candidate_id="first", sequence="0123456789", pseudo_perplexity=1.)
        data = [row, row, dict(row, candidate_id="second", sequence="01234567xx"),
                dict(row, candidate_id="third", max_homopolymer_run=4)]
        rows, chosen, stats = assess(data, cfg["arm_scopes"], cfg, cfg["rules"])
        self.assertEqual(rows[0]["flags"], [])
        self.assertTrue(rows[1]["repeated_in_arm"])
        self.assertEqual(rows[-1]["flags"], ["homopolymer_run"])
        self.assertEqual(stats["primary"], 2)
        self.assertEqual([x["candidate_id"] for x in chosen], ["first"])


if __name__ == "__main__":
    unittest.main()
