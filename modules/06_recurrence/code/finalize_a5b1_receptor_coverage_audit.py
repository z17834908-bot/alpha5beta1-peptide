"""Verify provenance and write the coverage audit without new docking."""
from collections import Counter
import csv
import json
from pathlib import Path
import a5b1_receptor_coverage_audit as a


def main():
    root=a.ROOT;summary=a.read(root/'summary.json');cs=summary['candidates'];hist=a.read(root/'historical_contact_audit.json')
    inventory=a.read(root/'experimental_inventory.json');head=a.read(root/'current_head_mapping.json')
    production_path=a.BASE/'α5β1_第三步筛选_核心代码_20261112/production/manifest.json'
    production={j['candidate_id']:j for j in a.read(production_path)['jobs']}
    raw_head=a.BASE/'peptide_runs/a5b1-4WK2-ranking-20261115/4WK2.cif'
    raw=a.MMCIF2Dict(raw_head)
    keys=[k for k in raw if k.startswith('_struct_ref_seq_dif.')]
    differences=[dict(zip([k.split('.',1)[1] for k in keys],values)) for values in zip(*(raw[k] for k in keys))]
    clarification=dict(reason='Audit found original design arm and later prediction receptor are different for six candidates. This is an audited provenance finding, not a changed scientific acceptance threshold.',
        initial_assumption_in_protocol='historical receptor must exactly equal target input',
        correction='Original PepMLM target and actual historical receptor are mapped independently. All actual historical receptors must exactly match production manifest and canonical full ectodomain sequence.',
        experimental_mapping='Use deposited UniProt/author numbering; sequence alignment is a cross-check and its gap ambiguities are recorded.',
        sequence_hash_note='runtime target_sha256 hashes sequence text, not FASTA file bytes; frozen file hashes are checked separately.',
        additional_sources={str(p):a.sha(p) for p in (production_path,raw_head,a.BASE/'peptide_runs/a5b1-4WK2-ranking-20261115/inputs/input_manifest.json')},
        current_head_declared_sequence_differences=differences)
    a.dump(root/'mapping_clarification.json',clarification)
    original=a.read(root/'frozen_sources.json');mismatches=[p for p,h in original.items() if a.sha(Path(p))!=h]
    preservation=a.read(a.BASE/'peptide_runs/a5b1-healthcheck-preserve-20261114/preservation_hashes.json')
    fasta={r.id:str(r.seq) for r in a.SeqIO.parse(a.REPO/'config/a5b1_retained_candidates_20261114.fasta','fasta')}
    manifest={c['candidate_id']:c for c in a.read(a.MANIFEST)['candidates']}
    def actual_prediction_matches(row):
        j=production[row['candidate_id']];r=next(c for c in j['chains'] if c['chain_id']=='A')
        return (r['canonical_start']==row['actual_receptor_start'] and r['canonical_end']==row['actual_receptor_end'] and j['sequence']==row['sequence'])
    declared={(('a5' if d['pdbx_pdb_strand_id']=='A' else 'b1'),int(d['pdbx_seq_db_seq_num']),a.seq1(d['mon_id'])) for d in differences}
    measured={(d['role'],d['canonical'],d['actual']) for d in head['sequence_differences']}
    exp_conditions=[x for h in hist for x in h['contexts'] if x['context'] in a.PDB_IDS]
    valid_conditions=[x for x in exp_conditions if x['status']=='conditional_location_check']
    checks=dict(all_1799_frozen_files_unchanged=not mismatches,
        original_26_preserved=len(preservation)==26 and all(a.sha(Path(r['file']))==r['sha256'] for r in preservation),
        nine_original_ids_and_sequences=len(cs)==9 and all(c['candidate_id'] in fasta and fasta[c['candidate_id']]==c['sequence'] for c in cs),
        two_histories_each=Counter(r['index'] for r in hist)=={i:2 for i in range(1,10)},
        actual_prediction_scope_matches_production_manifest=all(actual_prediction_matches(r) for r in hist),
        three_experimental_entries=len(inventory)==3 and {i['pdb'] for i in inventory}==set(a.PDB_IDS),
        downloads_match_receipts=all(a.sha(Path(r['path']))==r['sha256'] for r in a.read(root/'download_receipts.json')),
        deposited_residue_mappings_checked=all(ch['deposited_UniProt_mapping_verified'] for i in inventory for ch in i['chains']),
        assemblies_identity=all(i['assembly_metadata']['_pdbx_struct_assembly_gen.oper_expression']==['1'] for i in inventory),
        head_sequence_differences_match_deposition=declared==measured,
        each_context_count_is_bounded=all(0<=x['contact_residues_covered']<=x['contact_residues_total'] for h in hist for x in h['contexts']),
        obstruction_only_interpreted_in_qualified_frame=all(x['anchor_count']>=8 and x['local_CA_RMSD_A']<=2 and x['contact_residues_covered']==x['contact_residues_total'] for x in valid_conditions),
        missing_context_not_called_accessible=all('additional_protein_minimum_A' not in x for x in exp_conditions if x['status']!='conditional_location_check'),
        no_docking_MD_or_prediction_runs=summary['new_docking_runs']==summary['new_MD_runs']==summary['new_predictions']==0,
        method_not_promoted=not summary['method_validated'] and all(c['no_new_binding_rank'] for c in cs))
    verification=dict(checks=checks,all_passed=all(checks.values()),frozen_files_checked=len(original),hash_mismatches=mismatches,
        scripts={str(p):a.sha(p) for p in (Path(a.__file__),Path(__file__),a.REPO/'tests/test_a5b1_receptor_coverage_audit.py')})
    a.dump(root/'final_verification.json',verification)
    assert verification['all_passed'],checks
    # Flattened tables retain full IDs and sequences in the archive.
    for name,rows in [('candidate_coverage',cs),('historical_contact_audit',hist)]:
        with (root/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader()
            w.writerows({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in r.items()} for r in rows)
    whole=Counter(x['status'] for x in exp_conditions)
    overlap=sum(x['additional_pairs_lt2_A']>0 for x in valid_conditions)
    no_overlap=len(valid_conditions)-overlap
    plddts=[h['peptide_mean_plddt'] for h in hist]
    paired_conditions={(h['index'],h['seed']):next(x for x in h['contexts'] if x['context']=='7NXD') for h in hist}
    body_missing={'a5':set(range(665,996)),'b1':set(range(466,729))}
    nxd=next(i for i in inventory if i['pdb']=='7NXD')
    unresolved={ch['role']:a.ranges(body_missing[ch['role']]-{r['canonical'] for r in ch['residue_mapping']}) for ch in nxd['chains']}
    lines=['# α5β1：9条候选的来源、接触位置与受体覆盖审计','',
        '日期：2026-11-18。当前任务只核读旧文件、下载公开实验结构、进行编号映射和条件性位置检查。新增对接、动力学、结构预测均为0。','',
        '**核心结论：需要补充受体覆盖，但不能把此前未收敛全部解释成“搜错区段”。** 原设计范围与历史预测输入不是同一回事：全部18份历史预测实际都使用相应亚基的完整胞外链；后续612个计算终点则来自固定头部模型的局部搜索。','',
        '## 对上一轮建议的修正','',
        '5、6号最初由α5非头部665–995设计，8、9号由β1非头部466–728设计，当前4WK2头部不包含这两段，这一事实成立。但历史生产清单和PDB序列同时证明：这些候选后来的两链预测已扩大为完整胞外单亚基＋肽。8、9号两次预测接触都在β1头部，没有落入原来的非头部设计区段。因此“非头部来源”不是“已知非头部结合位点”，也不能据此断定头部对接无关。','',
        '本轮把原始PepMLM设计输入、历史预测实际输入、历史预测接触位置、当前局部搜索位置四件事分开。既有单亚基预测也缺少另一亚基、完整糖链和膜环境；它们的接触位置只是待检验假设。','',
        '## 逐候选对应表','',
        '以下均为UniProt canonical编号。头部覆盖按实际有坐标的残基计数，内部缺口不补齐。“历史接触覆盖”依次按种子20261112／20261113列出；0/0表示该次原预测没有5 Å内接触，不是模型已充分覆盖。','',
        '| 原编号 | 原设计区段 | 当前头部覆盖原区段 | 历史预测实际输入 | 历史接触覆盖 | 原设计区段内历史接触 |',
        '|---|---|---:|---|---|---|']
    for c in cs:
        hs=sorted(c['historical_sites'],key=lambda h:h['seed']);label='α5' if c['role']=='a5' else 'β1'
        lines.append(f"| {c['index']} | {label} {c['target_start']}–{c['target_end']} | {c['current_head_covered']}/{c['target_length']} | {label} {hs[0]['actual_receptor_range'][0]}–{hs[0]['actual_receptor_range'][1]} | {'；'.join(str(h['head_covered'])+'/'+str(h['count']) for h in hs)} | {'；'.join(str(h['within_original_design']) for h in hs)} |")
    lines+=['',
        '1–6号历史输入都是α5 42–995（954 aa）；7–9号都是β1 21–728（708 aa）。所有历史接触中，只有6号第二种子接触到当前头部外的α5 978、980；该次肽平均pLDDT仅19.72，不能据此确认远端结合位点。2、5号第二种子没有5 Å内受体接触。','',
        '当前4WK2的实际覆盖是α5 42–103、107–125、127–493，共448残基；β1 25–54、61–97、105–464，共427残基。CNS中的β1编号另加1000，不是另一条天然序列。','',
        '两处构建体序列差异已追溯至4WK2原始mmCIF：α5 I492V标注为engineered mutation；β1 S215T标注为conflict。不能把二者都称为人工突变，也不是本轮改坏文件。本轮没有改动这两个位点。','',
        '## 历史位置的可信度与完整背景检查','',
        f"18份历史肽平均pLDDT范围为{min(plddts):.2f}–{max(plddts):.2f}。7、8、9号两种子的接触残基集合重合率分别为{cs[6]['contact_site_Jaccard']:.3f}、{cs[7]['contact_site_Jaccard']:.3f}、{cs[8]['contact_site_Jaccard']:.3f}，但其肽pLDDT仍只有约22–26。位置重复不等于可信结合，更不等于Gal-3样功能。方向性的接触PAE和全部接触残基对另存于机器记录。",'',
        '对每个历史位置，用接触附近10 Å内的共同受体Cα进行拟合；至少8个锚点且局部偏差≤2 Å、接触残基全部有坐标时，才解释补回另一亚基后的重叠。这个2 Å阈值只限制坐标转移质量，不是新的候选通过门槛。原肽未修整，过去已发现17/18历史肽几何不合格，因此这里只检查位置假设，不能生成可用复合物。','',
        f"18份历史姿态×3份实验结构共54个位置检查。其中{len(valid_conditions)}个满足上述坐标框架要求，{overlap}个出现与补回的另一亚基重原子距离<2 Å，{no_overlap}个没有这类重叠；其余因没有历史接触、缺失残基或局部框架不一致而不作可接近性判断。这些不是54次独立验证，也不能把未见重叠称为可结合。",'',
        '| 原编号 | 7NXD下种子20261112 | 7NXD下种子20261113 |',
        '|---|---|---|']
    def describe(x):
        if x['contact_residues_total']==0:return '原预测无接触'
        if x['status']!='conditional_location_check':return '框架不合格／覆盖不足，不判读'
        return f"新增亚基<2 Å原子对{x['additional_pairs_lt2_A']}；局部偏差{x['local_CA_RMSD_A']:.2f} Å"
    for c in cs:lines.append(f"| {c['index']} | {describe(paired_conditions[c['index'],20261112])} | {describe(paired_conditions[c['index'],20261113])} |")
    lines+=['',
        '1、2、4、5、6号多个α5侧历史位置补回β1后发生大量重叠，提示单亚基预测可能利用了被对侧亚基占据的界面。7、8号部分位置重叠较少，但局部拟合误差、原肽坏几何和低置信度仍限制解释，不能据此新增候选排名。已解析糖片段与共同结合蛋白的重叠单独记录；完整天然糖链和膜遮挡尚未建立。','',
        '## 哪些受体结构值得保留','',
        '| 实验结构 | 分辨率 | 实际α5坐标 | 实际β1坐标 | 可补的缺口 |',
        '|---|---:|---|---|---|']
    desc={'7NXD':'半弯曲双亚基，覆盖大部分腿部；缺失区仍保留为空', '7NWL':'开放头部＋纤连蛋白＋TS2/16；不能补非头部腿区', '9P6S':'较高分辨率头部＋纤连蛋白；不能补非头部腿区'}
    for i in inventory:
        x,y=i['chains'];lines.append(f"| [{i['pdb']}](https://www.rcsb.org/structure/{i['pdb']}) | {i['resolution_A'][0]} Å | {x['observed_canonical_ranges']}（{x['observed_count']}） | {y['observed_canonical_ranges']}（{y['observed_count']}） | {desc[i['pdb']]} |")
    lines+=['',
        f"7NXD覆盖α5非头部282/331、β1非头部247/263残基；对应未解析区分别为α5 {unresolved['a5']}、β1 {unresolved['b1']}。它提供了可用的几何背景，但4.6 Å分辨率限制精细侧链判断。7NWL虽然来自全长受体实验，坐标仍主要是头部；序列构建体长度不能代替坐标覆盖。这里检查了3份人源结构，并非穷尽数据库。",'',
        '本地完整胞外AF预测两个种子也已复核：种子20261112的α5／β1平均pLDDT为84.11／75.12；另一种子仅24.93／35.08。前者只作附加的无糖预测背景，后者保留为不稳定性证据。它们都不补成实验结构，也不改变此前完整体系方法未通过的结论。','',
        '## 本次形成的下一步决策','',
        '1. 以7NXD作为补充胞外范围的首选实验背景，保留现有4WK2作为历史比较；开放头部结构用于状态差异检查。先制作含对侧亚基、现有糖片段／离子和缺失区清单的受体副本，完成连通性、构建体差异与几何审计后才允许新对接。新受体不能直接套用旧4WK2 PSF。',
        '2. 搜索区域同时保留两个独立假设：原设计非头部区段，以及历史预测提示的头部区域。历史预测位置不能作强制距离约束，且要检查另一亚基占位。所有9条仍保留，不依此淘汰或重排。',
        '3. 下一轮实际计算前固定全9条同等机会、较大幅骨架采样及组成匹配打乱序列对照；比较时保持同一受体条件和预算。补齐范围、采样或评分中的任一项，都不能自动证明结合、激活或Gal-3功能。',
        '4. 不把这次下载的受体背景当成新的独立肽对接验证。7NWL与9P6S有已结合纤连蛋白，移除配体后的模型也不是实验观察到的游离开放态。','',
        '## 保存与核验','',
        f"4项针对性测试通过，{len(checks)}项批次核验通过。1799份冻结原文件及原保存清单26份哈希未变，原ID、序列、18份历史预测和612份计算终点均保留。数据库文件有下载URL、时间和SHA256；编号差异、输入范围修正均有记录。方法仍未验证，没有新排名。",'',
        '审计归档：`E:/生物信息学/peptide_runs/a5b1-receptor-coverage-audit-20261118/`。其中：',
        '- `candidate_coverage.csv/json`：逐候选设计范围、实际输入与覆盖情况，含完整ID及序列。',
        '- `historical_contact_audit.csv/json`：18份历史接触、置信度、PAE及72份背景检查（54实验＋18预测背景）。',
        '- `experimental_inventory.json`、`current_head_mapping.json`：实际坐标范围和逐残基编号表。',
        '- `mapping_clarification.json`：设计来源标签不能等同于历史预测输入，以及两处构建体差异。',
        '- `sources/`、`download_receipts.json`、`frozen_sources.json`、`final_verification.json`：公开原件与来源核验。','',
        '代码分支：`codex/a5b1-receptor-coverage-audit-20261118`。未合并、未推送。']
    report=a.REPO/'docs/a5b1_receptor_coverage_audit_report_20261118.md'
    report.write_text('\n'.join(lines)+'\n',encoding='utf-8')
    for name in ('summary','final_verification','mapping_clarification'):
        (a.REPO/'docs'/f'a5b1_receptor_coverage_audit_{name}_20261118.json').write_bytes((root/(name+'.json')).read_bytes())
    (a.REPO/'config/a5b1_receptor_coverage_audit_protocol_20261118.json').write_bytes((root/'protocol.json').read_bytes())
    print(json.dumps(dict(report=str(report),checks=checks,experimental_status=dict(whole),interpretable=len(valid_conditions),overlap=overlap,no_overlap=no_overlap)),flush=True)


if __name__=='__main__':main()
