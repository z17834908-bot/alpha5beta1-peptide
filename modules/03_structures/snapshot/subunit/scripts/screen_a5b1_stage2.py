"""Audit first-round PepMLM records, review properties, and export review queues.

Run with Python 3.11 + Biopython + jsonschema. Original inputs are read-only.
An existing output directory is rejected; revised protocols require a new run.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import sys
from zoneinfo import ZoneInfo

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from peptide_design.properties import (ReviewRules, chemistry_notes, choose_representatives,
                                       position_identity, review_flags, sequence_properties)


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def write_json(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+'\n', encoding='utf-8')


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_csv(path, rows, columns=None):
    columns = columns or list(rows[0])
    with Path(path).open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction='ignore')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: 'NA' if v is None else json.dumps(v, ensure_ascii=False) if isinstance(v, (list, dict)) else v
                             for k, v in row.items() if k in columns})


def audit_inputs(root, manifest, expected_length):
    """Cross-check every source occurrence against raw identity, sample and filter."""
    with (root/'reports/candidates.csv').open(encoding='utf-8-sig', newline='') as handle:
        rows = list(csv.DictReader(handle))
    formal = {a['arm_id']: a for a in manifest['arms'] if a['arm_id'] != '__demo__'}
    if len(formal) != len(manifest['arms'])-1:
        raise ValueError('Manifest must have unique formal arms and exactly one method demo')
    if set(r['arm_id'] for r in rows)-set(formal):
        raise ValueError('Unexpected arm or method demo in formal candidate table')
    arm_cache = {}
    for arm_id, arm in formal.items():
        folder = root/'arms'/arm_id/'pilot'
        candidates = [json.loads(line) for line in (folder/'candidates/candidates.jsonl').read_text(encoding='utf-8').splitlines() if line.strip()]
        by_id = {c['candidate_id']: c for c in candidates}
        if len(by_id) != len(candidates):
            raise ValueError(f'Duplicate registry identity in {arm_id}')
        samples = [read_json(p) for p in sorted(folder.glob('sample_*.json'))]
        generated = [s for s in samples if s['status'] == 'generated']
        invalid = [s for s in samples if s['status'] == 'invalid_output']
        if len(samples) != arm['count'] or len(samples) != len(generated)+len(invalid):
            raise ValueError(f'Incomplete/unknown sample states: {arm_id}')
        if {s['index'] for s in samples} != set(range(arm['count'])):
            raise ValueError(f'Duplicate/missing sample indices: {arm_id}')
        if any(s['seed'] != arm['seed']+s['index'] for s in samples):
            raise ValueError(f'Seed provenance mismatch: {arm_id}')
        filters = read_json(folder/'filters.json')
        retained = {r['candidate_id'] for r in filters['records'] if r['status'] == 'retained'}
        if len(generated) != sum(r['arm_id'] == arm_id for r in rows):
            raise ValueError(f'Candidate table does not cover every generated occurrence: {arm_id}')
        arm_cache[arm_id] = (by_id, {s['index']: s for s in generated}, retained)
    result, seen = [], set()
    for source in rows:
        arm = source['arm_id']
        index = int(source['sample_index'])
        if (arm, index) in seen:
            raise ValueError('Duplicate source occurrence')
        seen.add((arm, index))
        by_id, samples, retained = arm_cache[arm]
        candidate = by_id[source['candidate_id']]
        sample = samples[index]
        if (candidate['sequence'] != source['sequence'] or candidate['identity_hash'] != source['identity_hash']
                or sample['sequence'] != source['sequence'] or int(source['seed']) != sample['seed']
                or source['candidate_id'] not in retained or source['basic_filter_status'] != 'retained'
                or len(source['sequence']) != expected_length or int(source['length_aa']) != expected_length):
            raise ValueError(f'Source identity/filter mismatch: {arm}/{index}')
        ppl = float(source['pseudo_perplexity'])
        if not math.isfinite(ppl) or ppl <= 0 or not math.isclose(ppl, sample['pseudo_perplexity'], rel_tol=1e-12):
            raise ValueError(f'Invalid/mismatched PPL: {arm}/{index}')
        properties = sequence_properties(candidate)
        result.append({
            'arm_id': arm, 'member_id': source['member_id'], 'sample_index': index,
            'seed': sample['seed'], 'target_version': source['target_version'],
            'candidate_id': candidate['candidate_id'], 'identity_hash': candidate['identity_hash'],
            'sequence': candidate['sequence'], 'length_aa': candidate['length_aa'],
            'pseudo_perplexity': ppl, 'ppl_rank_within_arm': int(source['ppl_rank_within_arm']),
            'wet_material_match': source['wet_material_match'],
            'raw_sample': f'arms/{arm}/pilot/sample_{index:05d}.json',
            **properties,
        })
    for arm in formal:
        ordered = sorted((r for r in result if r['arm_id'] == arm),
                         key=lambda r: (r['pseudo_perplexity'], r['sample_index']))
        if any(row['ppl_rank_within_arm'] != rank for rank, row in enumerate(ordered, 1)):
            raise ValueError(f'Incorrect within-arm PPL rank: {arm}')
    return result


def apply_review(rows, rules, protocol):
    result = []
    for original in rows:
        row = dict(original)
        scope = protocol['arm_scopes'][row['arm_id']]
        flags = review_flags(row, rules)
        if scope == 'intracellular_delivery_unresolved':
            status = 'intracellular_hold'
        elif flags:
            status = 'properties_review_hold'
        elif scope == 'whole_subunit_site_unresolved':
            status = 'conditional_site_review'
        elif scope == 'extracellular':
            status = 'eligible_for_structure_review'
        else:
            raise ValueError(f'Unknown scope: {scope}')
        row.update(scope=scope, review_flags=flags, chemistry_notes=chemistry_notes(row), disposition=status)
        result.append(row)
    return result


def pick(rows, protocol, disposition):
    return choose_representatives([r for r in rows if r['disposition'] == disposition],
                                  max_per_arm=protocol['max_representatives_per_arm'],
                                  identity_threshold=protocol['position_identity_threshold'])


def render_report(rows, queues, summary, protocol):
    labels = {'eligible_for_structure_review': '可进入胞外结构审阅池',
              'conditional_site_review': '全亚基条件储备（位点待确认）',
              'properties_review_hold': '性质风险暂缓', 'intracellular_hold': '胞内递送/验证体系待解决'}
    lines = ['# α5β1 第二轮：序列性质与实验可达性筛选', '',
             f"执行时间：{summary['created_at']}。协议：`{protocol['protocol_id']}`。", '',
             f"核对首轮 {summary['formal_attempts']} 次正式尝试，审阅 {len(rows)} 条合法输出、"
             f"{summary['unique_chemical_identities']} 个独立身份。原有 {summary['invalid_outputs']} 次无效输出未纳入性质计算，方法例未混入。", '',
             '本轮完成理化描述符、低复杂度/重复、合成化学提示、实验可达性分流及阈值敏感性审阅。',
             '所有输入保留；hold 是暂缓推进，不代表无活性或永久淘汰。来源区段不等于已预测结合位点。', '',
             '## 结果分流', '', '| 去向 | 条数 |', '|---|---:|']
    lines += [f'| {label} | {summary["dispositions"].get(key, 0)} |' for key, label in labels.items()]
    lines += ['', '## 进入后续审阅的代表', '',
              '每个分支最多 2 条；在无性质暂缓标记的分支内按 PPL 选择，并避免逐位一致率 ≥0.8 的直接近重复。',
              '不强制凑满配额，不跨分支比较 PPL，不用风险标记数构造综合分。含 Cys 的代表仍须确认游离巯基、氧化和批间化学一致性。', '',
              '| 队列 | 分支 | 序列 | 分支内PPL名次 | 净电荷 pH7.4 | GRAVY | Cys数 |',
              '|---|---|---|---:|---:|---:|---:|']
    for name, queue in queues.items():
        for r in queue:
            lines.append(f"| {name} | {r['arm_id']} | `{r['sequence']}` | {r['ppl_rank_within_arm']} | {r['charge_pH7_4']:.2f} | {r['gravy_kyte_doolittle']:.2f} | {r['cysteine_count']} |")
    lines += ['', f"胞外代表中 {summary['primary_with_cysteine']}/{len(queues['胞外优先审阅'])} 条含 Cys。需先定义并验证线性还原态或其他化学形式，"
              '否则同一氨基酸序列可能以不同化学物种进入测定；不能直接把本队列当成采购清单。', '',
              'β1 head 分支是否进入队列以逐条记录为准，低 PPL 不会豁免低复杂度审阅。', '',
              '## 规则及证据边界', '',
              '这些数值是本轮分析者设定的探索性管理阈值，在本次计算前冻结；不是既有预注册阈值，也不是经实验验证的生物学合格线。',
              '阈值不追溯改变首轮格式筛选结果。阈值敏感性见 `sensitivity_summary.csv` 和每条候选的 `sensitivity_candidates.csv`。', '',
              '| 暂缓标记 | 明确比较规则 |', '|---|---|',
              f"| 低组成熵 | Shannon bits < {protocol['rules']['entropy_min']} |",
              f"| 单残基富集 | 最大单残基比例 > {protocol['rules']['max_residue_fraction']} |",
              f"| 连续重复 | 最长同残基串 ≥ {protocol['rules']['homopolymer_min']} |",
              f"| 疏水残基富集 | AVILMFWY 比例 > {protocol['rules']['hydrophobic_fraction_max']} |",
              f"| 平均疏水性偏高 | Kyte–Doolittle GRAVY > {protocol['rules']['gravy_max']} |",
              f"| 净电荷绝对值偏大 | abs(电荷 pH7.4) > {protocol['rules']['absolute_charge_max']} |", '',
              '质量按游离 N/C 端、线性、还原、标准 L 肽计算；同时报告平均与单同位素质量。盐、反离子和氧化/成环不计入。',
              '净电荷采用 Biopython/Bjellqvist 的可电离基团模型，包含端基；pI 在 0–14 范围二分查找。溶剂、盐度、端基修饰和局部环境可改变实测值。',
              'Cys 只作化学风险提示，偶数 Cys 不等于已经形成分子内二硫键；任何成环/端基改变必须另建化学身份并重算。',
              'GRAVY、局部窗口疏水性和组成熵仅是描述符。未用蛋白不稳定指数作为 15 aa 肽半衰期或合成排除依据。', '',
              '## 敏感性与未完成项目', '']
    for name, item in summary['sensitivity'].items():
        lines.append(f"- {name}：胞外可推进池 {item['extracellular_eligible']} 条；全亚基条件储备 {item['conditional_reserve']} 条；胞外代表 {item['primary_representatives']} 条。")
    lines += ['', '严格与宽松阈值下的去向会变化；本轮代表是计算审阅队列，不是实验合成推荐或确定命中。',
              '溶解度、聚集、毒性、溶血、亲和力、选择性、复合物结构、受体激活和 HUVEC 功能未计算或未测；JSON 为 null，CSV 为 NA。',
              '低 PPL 不是 KD。全亚基输出可能涉及跨膜/胞内区；没有位点证据前不能认定胞外可达。胞内尾来源单列保留。',
              '单链生成无法建立完整 α5β1 界面、糖基化、离子依赖、构象状态、配体竞争或激动/拮抗结论。',
              '后续先验收保留 α5 与 β1 背景的结构流程，再评估肽界面、遮挡及跨种子一致性；不要为了显存静默截短受体。',
              '合成前还需确认端基/纯度、含 Cys 的化学状态、对照肽、受体及实验体系和实际报价；本轮没有生成未经询价的费用数字。', '',
              '## 文件', '',
              '- `candidate_review.csv/jsonl`：全部候选、来源、性质、标记、去向及代表选择。',
              '- `primary_structure_review.csv/fasta`：胞外优先审阅代表；`conditional_site_reserve.csv/fasta`：全亚基条件储备代表。',
              '- `review_holds.csv`：全部暂缓候选及理由；`arm_summary.csv`：各分支计数。',
              '- `position_identity_matrix.csv`、`near_duplicate_pairs.csv`：全池多样性记录。',
              '- `protocol.json`、`INPUT_RECEIPTS.json`、`audit.json`、`summary.json`：规则、输入哈希、完整性与运行环境。', '',
              '## 方法来源', '',
              '项目方法顺序依据本地三人协作手册步骤 5；本轮阈值由分析者明确设定。',
              '- [Biopython ProtParam 1.85](https://biopython.org/docs/1.85/api/Bio.SeqUtils.ProtParam.html)',
              '- [Biopython IsoelectricPoint 1.85](https://biopython.org/docs/1.85/api/Bio.SeqUtils.IsoelectricPoint.html)', '']
    return '\n'.join(lines)


def run(manifest_path, protocol_path, output, input_root=None):
    import Bio
    manifest_path, protocol_path, output = map(lambda p: Path(p).resolve(), (manifest_path, protocol_path, output))
    manifest, protocol = read_json(manifest_path), read_json(protocol_path)
    root = Path(input_root or manifest['output_root']).resolve()
    if output == root or root in output.parents:
        raise ValueError('Output must be outside the immutable first-round input tree')
    rules = ReviewRules(**protocol['rules'])
    for config in protocol['sensitivity_rules'].values():
        ReviewRules(**config)
    # Freeze protocol and raw receipts before descriptor calculation.
    output.mkdir(parents=True, exist_ok=False)
    write_json(output/'protocol.json', protocol)
    input_paths = sorted(p for p in (root/'arms').rglob('*') if p.is_file())
    input_paths += sorted((root/'reports').glob('*'))
    input_paths = [p for p in input_paths if p.is_file()]
    input_paths += [root/'campaign_manifest.json', root/'decision_freeze.md', root/'run_summary.json']
    before = {p.relative_to(root).as_posix(): digest(p) for p in input_paths}
    write_json(output/'INPUT_RECEIPTS.json', before)
    rows = audit_inputs(root, manifest, protocol['expected_peptide_length'])
    rows = apply_review(rows, rules, protocol)
    primary = pick(rows, protocol, 'eligible_for_structure_review')
    reserve = pick(rows, protocol, 'conditional_site_review')
    primary_keys = {(r['arm_id'], r['sample_index']) for r in primary}
    reserve_keys = {(r['arm_id'], r['sample_index']) for r in reserve}
    for row in rows:
        key = (row['arm_id'], row['sample_index'])
        row['selected_queue'] = 'primary_structure_review' if key in primary_keys else 'conditional_site_reserve' if key in reserve_keys else None
        row['selection_reason'] = ('within_arm_PPL_and_direct_pair_diversity' if row['selected_queue'] else
                                   'hold_with_recorded_scope_or_flags' if row['disposition'].endswith('hold') else
                                   'eligible_backup_outside_per_arm_budget_or_near_duplicate')
    primary = [r for r in rows if r['selected_queue'] == 'primary_structure_review']
    reserve = [r for r in rows if r['selected_queue'] == 'conditional_site_reserve']
    sensitivity_rows, sensitivity = [], {}
    for scenario, config in {'base': protocol['rules'], **protocol['sensitivity_rules']}.items():
        reviewed = apply_review(rows, ReviewRules(**config), protocol)
        selected = pick(reviewed, protocol, 'eligible_for_structure_review')
        selected_keys = {(r['arm_id'], r['sample_index']) for r in selected}
        for row in reviewed:
            sensitivity_rows.append({k: row[k] for k in ('arm_id', 'sample_index', 'candidate_id', 'sequence', 'disposition', 'review_flags')} |
                                    {'scenario': scenario, 'primary_selected': (row['arm_id'], row['sample_index']) in selected_keys})
        sensitivity[scenario] = {
            'extracellular_eligible': sum(r['disposition'] == 'eligible_for_structure_review' for r in reviewed),
            'conditional_reserve': sum(r['disposition'] == 'conditional_site_review' for r in reviewed),
            'primary_representatives': len(selected),
        }
    try:
        now = datetime.now(ZoneInfo('Asia/Shanghai')).isoformat()
    except Exception:
        # Windows installations may lack tzdata; fixed UTC+08 is correct here.
        from datetime import timedelta
        now = datetime.now(timezone(timedelta(hours=8))).isoformat()
    summary = {
        'protocol_id': protocol['protocol_id'], 'created_at': now,
        'campaign_id': manifest['campaign_id'],
        'formal_attempts': sum(a['count'] for a in manifest['arms'] if a['arm_id'] != '__demo__'),
        'reviewed_occurrences': len(rows), 'unique_chemical_identities': len({r['identity_hash'] for r in rows}),
        'dispositions': dict(Counter(r['disposition'] for r in rows)),
        'primary_representatives': len(primary), 'conditional_representatives': len(reserve),
        'primary_with_cysteine': sum(r['cysteine_count'] > 0 for r in primary),
        'sensitivity': sensitivity,
        'runtime': {'python': platform.python_version(), 'biopython': Bio.__version__, 'execution': 'CPU sequential; no model inference or public MSA calls'},
        'script_sha256': digest(__file__), 'properties_sha256': digest(Path(__file__).resolve().parents[1]/'src/peptide_design/properties.py'),
    }
    summary['invalid_outputs'] = summary['formal_attempts']-len(rows)
    write_csv(output/'candidate_review.csv', rows)
    with (output/'candidate_review.jsonl').open('w', encoding='utf-8') as handle:
        for row in rows:
            handle.write(json.dumps(row, ensure_ascii=False, allow_nan=False)+'\n')
    for name, queue in [('primary_structure_review', primary), ('conditional_site_reserve', reserve)]:
        write_csv(output/f'{name}.csv', queue, list(rows[0]))
        (output/f'{name}.fasta').write_text(''.join(f">{r['candidate_id']} arm={r['arm_id']} queue={name}\n{r['sequence']}\n" for r in queue), encoding='utf-8')
    write_csv(output/'review_holds.csv', [r for r in rows if r['disposition'].endswith('hold')], list(rows[0]))
    arms = []
    for arm in sorted({r['arm_id'] for r in rows}):
        group = [r for r in rows if r['arm_id'] == arm]
        arms.append({'arm_id': arm, 'total': len(group), **{s: sum(r['disposition'] == s for r in group) for s in
                     ['eligible_for_structure_review', 'conditional_site_review', 'properties_review_hold', 'intracellular_hold']},
                     'selected_primary': sum(r['selected_queue'] == 'primary_structure_review' for r in group),
                     'selected_reserve': sum(r['selected_queue'] == 'conditional_site_reserve' for r in group)})
    write_csv(output/'arm_summary.csv', arms)
    write_csv(output/'sensitivity_candidates.csv', sensitivity_rows)
    write_csv(output/'sensitivity_summary.csv', [{'scenario': k, **v} for k, v in sensitivity.items()])
    pair_rows = []
    matrix = []
    # Use occurrence labels so cross-arm identical identities would retain all provenance.
    labels = [f"{r['arm_id']}:{r['sample_index']}" for r in rows]
    for i, row in enumerate(rows):
        matrix.append({'occurrence': labels[i], **{labels[j]: position_identity(row['sequence'], r['sequence']) for j, r in enumerate(rows)}})
        for other in rows[i+1:]:
            identity = position_identity(row['sequence'], other['sequence'])
            if identity >= protocol['position_identity_threshold']:
                pair_rows.append({'left_arm': row['arm_id'], 'left_id': row['candidate_id'], 'left_sequence': row['sequence'],
                                  'right_arm': other['arm_id'], 'right_id': other['candidate_id'], 'right_sequence': other['sequence'], 'position_identity': identity})
    write_csv(output/'position_identity_matrix.csv', matrix)
    write_csv(output/'near_duplicate_pairs.csv', pair_rows, ['left_arm', 'left_id', 'left_sequence', 'right_arm', 'right_id', 'right_sequence', 'position_identity'])
    after = {p.relative_to(root).as_posix(): digest(p) for p in input_paths}
    if before != after:
        raise RuntimeError('First-round inputs changed during this run')
    write_json(output/'summary.json', summary)
    (output/'README.md').write_text(render_report(rows, {'胞外优先审阅': primary, '全亚基条件储备': reserve}, summary, protocol), encoding='utf-8')
    write_json(output/'audit.json', {'status': 'passed', 'raw_input_files_unchanged': True,
               'input_files_hashed': len(before), 'all_formal_occurrences_reconciled': True,
               'source_manifest_sha256': digest(manifest_path), 'protocol_sha256': digest(protocol_path),
               'no_candidate_deleted_or_modified': True, 'method_demo_excluded': True,
               'no_global_PPL_ranking': True, 'missing_predictions_preserved_as_null': True})
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', required=True)
    parser.add_argument('--protocol', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--input-root', help='Relocate an unchanged first-round input tree (for portable reproduction)')
    args = parser.parse_args()
    summary = run(args.manifest, args.protocol, args.output, args.input_root)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
