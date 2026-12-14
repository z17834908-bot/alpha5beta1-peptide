"""Apply BindCraft's sequence notes to the frozen library and index the available evidence."""
import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

from Bio.SeqUtils.ProtParam import ProteinAnalysis

HERE = Path(__file__).resolve().parent
RUN = HERE.parent
ROOT = RUN.parents[1]
sys.dont_write_bytecode = True
assert hashlib.sha256((HERE / "biopython_utils.py").read_bytes()).hexdigest() == (
    "9f9ac4c128dbbb9f6e87de1938da4719c076dc1db267789f71cb64ab4c5e2db5"
)
from biopython_utils import validate_design_sequence


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def data(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def main():
    candidates = table(ROOT / "peptide_runs/a5b1-stage2-20261112-final/candidate_review.csv")
    original = (ROOT / "Script/config/a5b1_retained_candidates_20261114.fasta").read_text().splitlines()
    original_ids = {key.removeprefix(">"): (i + 1, seq)
                    for i, (key, seq) in enumerate(zip(original[::2], original[1::2], strict=True))}
    recurrence = data(ROOT / "peptide_runs/a5b1-recovery-repair-20261122/nonrgd_recurrence/recurrence.json")
    cross_results = {}
    labels = {}
    for key, regions in recurrence["regions"].items():
        seq = recurrence["sequences"][key]
        cross_results[seq] = (sum(r["cross_tested"] for r in regions.values()),
                              sum(len(r["cross_matches"]) for r in regions.values()))
        if key.startswith("reserve_"):
            labels[seq] = "储备代表 " + key.split("_")[1]
    first_seq = original[1]
    first_cross = data(ROOT / "Script/docs/a5b1_c01_7nxd_recurrence_20261121.json")["cross_structure"]
    cross_results[first_seq] = (sum(r["tested"] for r in first_cross.values()),
                                sum(len(r["matches"]) for r in first_cross.values()))

    history = defaultdict(list)
    for model in table(RUN / "archived_peptide_plddt.csv"):
        history[model["sequence"], model["group"]].append(model["peptide_plddt_100"])
    settings = data(HERE / "peptide_3stage_multimer.json")
    buckets = {"eligible_for_structure_review": "胞外结构审阅池",
               "conditional_site_review": "全亚基输入，位点可达性待核对",
               "properties_review_hold": "性质暂缓",
               "intracellular_hold": "胞内递送暂缓"}
    assert len(candidates) == len({r["candidate_id"] for r in candidates}) == len({r["sequence"] for r in candidates}) == 65
    results = []
    for row in candidates:
        seq, key = row["sequence"], row["candidate_id"]
        assert len(seq) == int(row["length_aa"]) == 15
        # Pass zero for the structure argument to obtain sequence notes only.
        notes = validate_design_sequence(seq, 0, settings)
        cys_note = "Contains: C!" in notes
        assert cys_note == ("C" in seq)
        reduced_epsilon = ProteinAnalysis(seq).molar_extinction_coefficient()[0]
        label = labels.get(seq, "")
        decision = buckets[row["disposition"]]
        if key in original_ids:
            number, expected = original_ids[key]
            assert seq == expected
            label = f"原 {number} 号"
        if seq == first_seq:
            decision = "优先与同组成打乱肽配对测直接结合"
        elif seq in cross_results:
            decision = "已查双受体头部姿态，保留待测"
        elif key in original_ids:
            decision = "已有单亚基建模，保留待测"
        elif row["disposition"] == "eligible_for_structure_review":
            decision = "胞外储备，含 RGD 单列" if "RGD" in seq else "胞外储备"
        tested, matches = cross_results.get(seq, ("", ""))
        results.append({
            "已有身份": label, "候选ID": key, "原序列": seq, "来源分支": row["arm_id"],
            "原分组": buckets[row["disposition"]], "Cys数": seq.count("C"),
            "官方新设计预设提示含C": "是" if cys_note else "否",
            "还原肽理论280nm摩尔消光系数_M-1cm-1": reduced_epsilon,
            "官方序列检查提示弱紫外吸收": "是" if "Absorption value" in notes else "否",
            "单亚基模型肽pLDDT_0至100_逐种子": " / ".join(history[seq, "single_subunit"]),
            "双亚基模型肽pLDDT_0至100_逐种子": " / ".join(history[seq, "full_heterodimer"]),
            "历史同区域跨受体姿态对数": tested, "历史跨受体姿态联合达标对数": matches,
            "复核后用途": decision,
        })
    with (RUN / "现有65条候选复核.csv").open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)
    print(Counter(r["复核后用途"] for r in results))
    print("Reduced epsilon280 = 0:", sum(r["还原肽理论280nm摩尔消光系数_M-1cm-1"] == 0 for r in results))


if __name__ == "__main__":
    main()
