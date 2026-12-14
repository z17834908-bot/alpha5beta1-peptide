"""Join the locked two-method predictions to assay directions at peptide-pair level."""
import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
NEW_ASSAYS = {
    ("L08", "L09"): ("CCN2", "L09", "同剂量可溶竞争", "US20080125352A1 Fig 6C FN"),
    ("X01", "X02"): ("AV", "X01", "次级：竞争者剂量倍数未分别确认", "CA3002956A1 Fig 12A"),
    ("X01", "X03"): ("AV", "", "线性肽间缺可辨实验方向", "Mardhian thesis Ch 5 Fig 3D"),
}
CALIBRATION = {
    ("pair_A", "pair_B"): ("uPAR", "pair_B", "已披露校准", "10.1074/jbc.M512311200 Fig 1D"),
    ("Vi_WT", "Vi_H46A"): ("Vi", "Vi_WT", "已披露校准", "10.1016/j.jbc.2025.110978 Fig 1E"),
    ("Vi_WT", "Vi_R48A"): ("Vi", "Vi_WT", "已披露校准", "10.1016/j.jbc.2025.110978 Fig 1E"),
}
METHODS = {"legacy_median": "HADDOCK", "geometry_pass": "BindCraft固定序列几何"}


def classify(prediction, measured):
    if not measured:
        return "缺实验方向"
    if prediction == "abstain":
        return "弃权"
    return "符合方向" if prediction == measured else "与方向相反"


def main():
    results = []
    for form in ("calibration", "external", "capped"):
        assays = CALIBRATION if form == "calibration" else NEW_ASSAYS
        seen = set()
        with (ROOT / "calibration" / f"{form}_overall.csv").open(encoding="utf-8-sig", newline="") as src:
            for row in csv.DictReader(src):
                if row["method"] not in METHODS:
                    continue
                a, b = row["a"], row["b"]
                key = a, b, row["method"]
                assert key not in seen
                seen.add(key)
                family, measured, tier, source = assays[a, b]
                predicted = row["prediction"]
                assert predicted in (a, b, "abstain")
                if form == "external":
                    tier = "游离端代理；" + tier
                elif form == "capped" and (a, b) == ("X01", "X02"):
                    tier += "；X02端基按游离假设"
                results.append((form, family, a, b, tier, source, measured, METHODS[row["method"]],
                                row["7NXD"], row["4WK2"], predicted, classify(predicted, measured)))
        assert seen == {(a, b, m) for a, b in assays for m in METHODS}
    with (ROOT / "判定结果.tsv").open("w", encoding="utf-8-sig", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(("计算分支", "家族", "肽A", "肽B", "判读范围", "来源", "实验较强者",
                         "方法", "7NXD", "4WK2", "跨受体预测", "方向核对"))
        writer.writerows(results)


if __name__ == "__main__":
    main()
