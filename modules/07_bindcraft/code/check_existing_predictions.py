"""Recompute descriptive sequence and pLDDT summaries from archived project data."""

import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from statistics import mean


OUT = Path(__file__).resolve().parent
RUNS = OUT.parent
REPO = RUNS.parent / "Script"
STAGE3 = RUNS / "a5b1-stage3-20261112"
FULL = RUNS / "a5b1-memory-rerun-20261112"
ELIGIBLE = "eligible_for_structure_review"
SHA = "7713aa0d0d351e4117a8befeb8541f3a8ebd3368"
UPSTREAM = f"https://github.com/martinpacesa/BindCraft/blob/{SHA}"
REFERENCE_VALUE = 0.8


def write_csv(name, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8-sig") as dest:
        writer = csv.DictWriter(dest, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def load_json(path):
    return json.loads(path.read_bytes())


def check_model(path, seq, group, label, seed, expected_mean, expected_sha=None):
    a3m = path.with_name(path.name.split("_scores_")[0] + ".a3m")
    with a3m.open(encoding="utf-8") as src:
        lengths, copies = src.readline().strip().removeprefix("#").split()
        chain_lengths = [int(x) for x in lengths.split(",")]
        assert all(x == "1" for x in copies.split(","))
        assert src.readline().startswith(">")
        query = src.readline().strip()
    assert len(query) == sum(chain_lengths)
    assert chain_lengths[-1] == len(seq) and query.endswith(seq), path
    raw = path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    if expected_sha:
        assert sha == expected_sha, path
    scores = json.loads(raw)["plddt"]
    assert len(scores) == sum(chain_lengths) and all(0 <= v <= 100 for v in scores)
    peptide_plddt = mean(scores[-len(seq):])
    assert math.isclose(peptide_plddt, expected_mean, abs_tol=1e-5), path
    return dict(group=group, identity=label, sequence=seq, seed=seed,
                length_by_chain=lengths, peptide_plddt_100=round(peptide_plddt, 6),
                peptide_plddt_1=round(peptide_plddt / 100, 8),
                at_least_0_80=peptide_plddt / 100 >= REFERENCE_VALUE,
                scores_path=path.relative_to(RUNS.parent).as_posix(), scores_sha256=sha)


def main():
    table = RUNS / "a5b1-stage2-20261112-final/candidate_review.csv"
    fasta = (REPO / "config/a5b1_retained_candidates_20261114.fasta").read_text().splitlines()
    original = {header[1:]: (i, seq) for i, (header, seq) in
                enumerate(zip(fasta[::2], fasta[1::2]), 1)}
    assert len(original) == 9
    with table.open(newline="", encoding="utf-8-sig") as src:
        candidates = list(csv.DictReader(src))
    assert len({r["candidate_id"] for r in candidates}) == len(candidates) == 65
    assert len({r["sequence"] for r in candidates}) == 65
    composition = []
    for row in candidates:
        seq = row["sequence"]
        count = seq.count("C")
        assert len(seq) == int(row["length_aa"]) == 15
        assert count == int(row["cysteine_count"])
        composition.append(dict(candidate_id=row["candidate_id"], sequence=seq,
                                disposition=row["disposition"], cys_count=count))
    pool = [r for r in composition if r["disposition"] == ELIGIBLE]
    assert len(pool) == 27

    models = []
    for m in load_json(STAGE3 / "reports/models.json"):
        number, seq = original[m["candidate_id"]]
        assert seq == m["sequence"]
        models.append(check_model(STAGE3 / "local_subunit_calibrated" / m["scores_file"],
                                  seq, "single_subunit", str(number), m["seed"],
                                  m["peptide_mean_plddt"], m["scores_sha256"]))
    assert Counter(r["identity"] for r in models) == {str(i): 2 for i in range(1, 10)}
    third = next(seq for number, seq in original.values() if number == 3)
    for m in load_json(FULL / "full_structure_review.json")["models"]:
        is_full = m["kind"] == "full"
        assert m["kind"] in {"full", "target"}
        path = FULL / m["pilot"] / "output" / Path(m["scores"]).name
        models.append(check_model(path, third if is_full else "RGDNP",
                                  "full_heterodimer" if is_full else "headpiece_control",
                                  "3" if is_full else "RGDNP", m["seed"],
                                  m["metrics"]["peptide_mean_plddt"]))
    assert len(models) == 21
    write_csv("candidate_cysteines.csv", composition)
    write_csv("archived_peptide_plddt.csv", models)
    bins = sorted({r["cys_count"] for r in composition})
    summary = ["# 现有 15 肽与 BindCraft 肽预设的适配性", "",
               "本次复核沿用已归档的序列和 ColabFold 模型。所有模型的肽序列、链长度和 pLDDT 均与各自的 A3M 输入及既有结构记录交叉核对。", "",
               "## 半胱氨酸组成", "",
               "| 队列 | 条数 | " + " | ".join(f"{b} 个 Cys" for b in bins) + " | 至少 1 个 Cys |",
               "|---|" + "---:|" * (len(bins) + 2)]
    for label, rows in [("全部候选", composition), ("胞外结构审阅池", pool)]:
        counts = Counter(r["cys_count"] for r in rows)
        summary.append("| " + " | ".join(map(str, [label, len(rows)] + [counts[b] for b in bins]
                                                  + [len(rows) - counts[0]])) + " |")
    summary += ["", "官方三阶段肽预设指定省略 C，并开启强制排除。设计和 ProteinMPNN 的输入都会接收省略残基设置，代码还在 ProteinMPNN 序列去重和筛选前检查新生成的肽段，含有 C 的设计不会进入后续验证。此规则反映新序列的设计选择，不能说明存量含 C 肽无活性。"
                + f" [设计预设]({UPSTREAM}/settings_advanced/peptide_3stage_multimer.json#L2-L3) · [MPNN 序列筛选]({UPSTREAM}/bindcraft.py#L177-L193) · [设计输入]({UPSTREAM}/functions/colabdesign_utils.py#L33-L38) · [MPNN 输入]({UPSTREAM}/functions/colabdesign_utils.py#L355-L365)",
                "", "## 复合物中的肽链 pLDDT", "",
                "| 已归档的模型 | 模型数 | 肽链均值范围（0–1） | 达到 0.80 的模型数 |",
                "|---|---:|---:|---:|"]
    for label, group in [("原 1–9 号，分别与一个亚基建模", "single_subunit"),
                         ("原 3 号，完整胞外异二聚体", "full_heterodimer"),
                         ("RGDNP，异二聚体头部参考", "headpiece_control")]:
        values = [r["peptide_plddt_1"] for r in models if r["group"] == group]
        span = f"{min(values):.5f}–{max(values):.5f}" if len(values) > 1 else f"{values[0]:.5f}"
        summary.append(f"| {label} | {len(values)} | {span} | {sum(x >= REFERENCE_VALUE for x in values)} |")
    summary += ["", "每一行模型值取 scores JSON 中最后一条链的逐残基 pLDDT 均值，再除以 100。18 个单亚基模型来自 9 条肽各两个种子，完整胞外模型为原 3 号的两个种子，RGDNP 为同批紧凑推理设置下的一份头部参考。不同种子共享序列，不能视作独立样本。",
                "", "0.80 取自官方 peptide_filters 的 Average_pLDDT，仅用于并排列示。官方按自身复合物重预测协议汇总模型指标，并另设游离结合肽预测、界面与能量等门槛。这里没有运行 BindCraft，也未测量游离肽的 Average_Binder_pLDDT；现有模型与官方协议的受体模板、模型和验证设置有别。已知 RGDNP 参考同样低于 0.80，资料不足以用这一数值判定项目肽是否结合。"
                + f" [官方过滤配置]({UPSTREAM}/settings_filters/peptide_filters.json#L10-L13) · [复合物预测]({UPSTREAM}/functions/colabdesign_utils.py#L241-L269) · [游离肽预测]({UPSTREAM}/functions/colabdesign_utils.py#L310-L340)",
                "", "复算命令为 `python check_existing_predictions.py`。逐候选、逐模型结果分别见 [序列组成](candidate_cysteines.csv) 和 [模型明细](archived_peptide_plddt.csv)。", ""]
    (OUT / "assessment.md").write_text("\n".join(summary), encoding="utf-8")


if __name__ == "__main__":
    main()
