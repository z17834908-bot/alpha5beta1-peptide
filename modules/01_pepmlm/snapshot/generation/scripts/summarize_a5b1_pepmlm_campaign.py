"""Summarize a completed alpha5beta1 PepMLM campaign without global PPL ranking."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import statistics


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8-sig"))


def read_jsonl(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line]


def write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def composition(sequence: str) -> dict:
    counts = Counter(sequence)
    entropy = -sum((count / len(sequence)) * math.log2(count / len(sequence)) for count in counts.values())
    longest = 1
    run = 1
    for left, right in zip(sequence, sequence[1:]):
        run = run + 1 if left == right else 1
        longest = max(longest, run)
    return {
        "acidic_count_DE": counts["D"] + counts["E"],
        "basic_count_KRH": counts["K"] + counts["R"] + counts["H"],
        "hydrophobic_count_AVILMFWY": sum(counts[aa] for aa in "AVILMFWY"),
        "gly_pro_count_GP": counts["G"] + counts["P"],
        "cysteine_count_C": counts["C"],
        "max_single_residue_fraction": max(counts.values()) / len(sequence),
        "max_homopolymer_run": longest,
        "shannon_entropy_bits": entropy,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    args = parser.parse_args()
    manifest = read_json(args.manifest.resolve())
    output_root = Path(manifest["output_root"]).resolve()
    report_dir = output_root / "reports"
    report_dir.mkdir(parents=True, exist_ok=True)

    candidates: list[dict] = []
    invalid: list[dict] = []
    arm_rows: list[dict] = []
    arm_configs = {arm["arm_id"]: arm for arm in manifest["arms"] if arm["arm_id"] != "__demo__"}
    for arm_id, manifest_arm in arm_configs.items():
        run_dir = output_root / "arms" / arm_id / "pilot"
        member = read_json(run_dir / "member_record.json")
        config = member["config"]
        candidate_records = {row["sequence"]: row for row in read_jsonl(run_dir / "candidates" / "candidates.jsonl")}
        filter_records = {
            row["input"]["sequence"]: row for row in read_json(run_dir / "filters.json")["records"]
        }
        generated_for_arm = []
        invalid_for_arm = []
        for sample_path in sorted(run_dir.glob("sample_*.json")):
            sample = read_json(sample_path)
            if sample["status"] == "generated":
                candidate = candidate_records[sample["sequence"]]
                filter_record = filter_records[sample["sequence"]]
                row = {
                    "arm_id": arm_id,
                    "member_id": config["member_id"],
                    "target_version": config["target_version"],
                    "target_length_aa": len("".join(
                        line.strip() for line in Path(config["target_fasta"]).read_text(encoding="utf-8-sig").splitlines()
                        if line.strip() and not line.startswith(">")
                    )),
                    "sample_index": sample["index"],
                    "seed": sample["seed"],
                    "sequence": sample["sequence"],
                    "length_aa": len(sample["sequence"]),
                    "pseudo_perplexity": sample["pseudo_perplexity"],
                    "candidate_id": candidate["candidate_id"],
                    "identity_hash": candidate["identity_hash"],
                    "basic_filter_status": filter_record["status"],
                    "wet_material_match": config.get("wet_material_match", ""),
                    "interpretation_scope": config.get("interpretation_scope", ""),
                    **composition(sample["sequence"]),
                }
                generated_for_arm.append(row)
                candidates.append(row)
            else:
                sequence = sample.get("sequence", "")
                positions = [str(index + 1) for index, residue in enumerate(sequence) if residue not in set("ACDEFGHIKLMNPQRSTVWY")]
                row = {
                    "arm_id": arm_id,
                    "sample_index": sample["index"],
                    "seed": sample["seed"],
                    "status": sample["status"],
                    "raw_sequence": sequence,
                    "nonstandard_residues": "".join(sorted(set(sequence) - set("ACDEFGHIKLMNPQRSTVWY"))),
                    "nonstandard_positions_1based": ";".join(positions),
                    "token_ids": ";".join(map(str, sample.get("token_ids", []))),
                }
                invalid_for_arm.append(row)
                invalid.append(row)
        generated_for_arm.sort(key=lambda row: row["pseudo_perplexity"])
        for rank, row in enumerate(generated_for_arm, start=1):
            row["ppl_rank_within_arm"] = rank
        ppl = [row["pseudo_perplexity"] for row in generated_for_arm]
        execution = read_json(run_dir / "last_execution.json")
        arm_rows.append({
            "arm_id": arm_id,
            "target_length_aa": generated_for_arm[0]["target_length_aa"] if generated_for_arm else "",
            "attempts": manifest_arm["count"],
            "generated_valid": len(generated_for_arm),
            "invalid_output": len(invalid_for_arm),
            "unique_identity": len({row["identity_hash"] for row in generated_for_arm}),
            "ppl_min": min(ppl) if ppl else "",
            "ppl_median": statistics.median(ppl) if ppl else "",
            "ppl_max": max(ppl) if ppl else "",
            "inference_seconds": execution["elapsed_seconds"],
            "peak_cuda_memory_bytes": execution["peak_cuda_memory_bytes"],
            "wet_material_match": config.get("wet_material_match", ""),
        })

    identities = defaultdict(list)
    for row in candidates:
        identities[row["identity_hash"]].append(row)
    exact_cross_arm = [rows for rows in identities.values() if len({row["arm_id"] for row in rows}) > 1]

    near_pairs = []
    for left_index, left in enumerate(candidates):
        for right in candidates[left_index + 1:]:
            if len(left["sequence"]) != len(right["sequence"]):
                continue
            matches = sum(a == b for a, b in zip(left["sequence"], right["sequence"]))
            identity = matches / len(left["sequence"])
            if identity >= 0.8:
                near_pairs.append({
                    "arm_id_1": left["arm_id"],
                    "sequence_1": left["sequence"],
                    "candidate_id_1": left["candidate_id"],
                    "arm_id_2": right["arm_id"],
                    "sequence_2": right["sequence"],
                    "candidate_id_2": right["candidate_id"],
                    "position_identity": identity,
                    "matching_positions": matches,
                    "length_aa": len(left["sequence"]),
                    "same_arm": left["arm_id"] == right["arm_id"],
                })

    candidate_fields = [
        "arm_id", "member_id", "target_version", "target_length_aa", "sample_index", "seed",
        "sequence", "length_aa", "pseudo_perplexity", "ppl_rank_within_arm", "candidate_id", "identity_hash",
        "basic_filter_status", "acidic_count_DE", "basic_count_KRH", "hydrophobic_count_AVILMFWY",
        "gly_pro_count_GP", "cysteine_count_C", "max_single_residue_fraction", "max_homopolymer_run",
        "shannon_entropy_bits", "wet_material_match", "interpretation_scope",
    ]
    write_csv(report_dir / "candidates.csv", sorted(candidates, key=lambda row: (row["arm_id"], row["ppl_rank_within_arm"])), candidate_fields)
    write_csv(report_dir / "arm_summary.csv", arm_rows, list(arm_rows[0]))
    write_csv(report_dir / "invalid_outputs.csv", invalid, list(invalid[0]) if invalid else ["arm_id"])
    near_fields = list(near_pairs[0]) if near_pairs else [
        "arm_id_1", "sequence_1", "candidate_id_1", "arm_id_2", "sequence_2", "candidate_id_2",
        "position_identity", "matching_positions", "length_aa", "same_arm",
    ]
    write_csv(report_dir / "near_duplicate_pairs.csv", near_pairs, near_fields)

    top_rows = []
    for arm_id in arm_configs:
        top_rows.extend(sorted((row for row in candidates if row["arm_id"] == arm_id), key=lambda row: row["pseudo_perplexity"])[:3])
    summary = {
        "campaign_id": manifest["campaign_id"],
        "formal_attempts": sum(arm["count"] for arm in arm_configs.values()),
        "valid_generated": len(candidates),
        "invalid_output": len(invalid),
        "unique_chemical_identities": len(identities),
        "cross_arm_exact_identity_groups": len(exact_cross_arm),
        "near_duplicate_pairs_at_position_identity_ge_0_8": len(near_pairs),
        "arms": arm_rows,
        "top3_by_pseudo_perplexity_within_each_arm": top_rows,
        "interpretation": {
            "ppl": "Lower is preferred only within the same target arm; PPL is not KD and is not a global affinity score.",
            "near_duplicate": "Equal-length position identity >=0.8 is a diversity-review heuristic, not evidence of equivalent binding.",
            "basic_filter": "Retained means standard linear L-amino-acid identity and requested length only; efficacy and safety are unverified.",
        },
    }
    (report_dir / "campaign_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# α5β1 PepMLM 首轮生成摘要",
        "",
        f"- 正式尝试：{summary['formal_attempts']}；合法输出：{summary['valid_generated']}；无效输出：{summary['invalid_output']}。",
        f"- 独立化学身份：{summary['unique_chemical_identities']}；跨分支完全重复组：{summary['cross_arm_exact_identity_groups']}。",
        f"- 按等长逐位一致率 ≥0.8 标记的近重复对：{summary['near_duplicate_pairs_at_position_identity_ge_0_8']}（仅作多样性审阅）。",
        "- 所有合法输出都通过当前基础格式/化学身份筛选；这不代表结合、激活、溶解性、安全性或 HUVEC 功能有效。",
        "",
        "## 各分支结果",
        "",
        "| 分支 | 尝试 | 合法 | 无效 | PPL 中位数 | 峰值显存 MiB |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in arm_rows:
        lines.append(
            f"| {row['arm_id']} | {row['attempts']} | {row['generated_valid']} | {row['invalid_output']} | "
            f"{row['ppl_median']:.4f} | {row['peak_cuda_memory_bytes'] / 1024 / 1024:.1f} |"
        )
    lines.extend([
        "",
        "## 每个分支 PPL 最低的 3 条（仅供下一步审阅）",
        "",
        "| 分支 | 分支内名次 | 序列 | PPL |",
        "|---|---:|---|---:|",
    ])
    for row in top_rows:
        lines.append(f"| {row['arm_id']} | {row['ppl_rank_within_arm']} | `{row['sequence']}` | {row['pseudo_perplexity']:.4f} |")
    lines.extend([
        "",
        "PPL 只能在同一靶序列分支内解释，不能把不同长度、不同 α5/β1 区段合成一个全局排名。胞内尾候选不具备默认的胞外可达性；全亚基候选也不等同于针对采购胞外异源二聚体的候选。",
    ])
    (report_dir / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
