"""Write the Chinese report from archived candidate results, without running CNS."""
import csv
import json
from pathlib import Path
import numpy as np
import a5b1_candidate_explore as ex
from audit_a5b1_restraint_metal import dump,sha


def main():
    root=ex.ROOT;summary=ex.read(root/'summary.json');verify=ex.read(root/'final_verification.json')
    assert verify['all_passed']
    rows=ex.read(root/'all_metrics.json');audit=ex.read(root/'input_audit.json');byjob={r['job']:r for r in rows}
    labels={'alpha5_glycan':'α5糖链邻域','beta1_glycan':'β1糖链邻域','head_interface':'头部交界邻域'}
    headers=['编号','原序列','完成','蛋白接触达标','达标姿态最低分','最佳区域','两形状最佳姿态偏差(Å)','接触重合率']
    table=['| '+' | '.join(headers)+' |','|---|---|---:|---:|---:|---|---:|---:|']
    detailed=[]
    for c in summary['candidates']:
        s=c['stability'];best=byjob.get(c['best_job'])
        table.append(f'| {c["index"]} | {c["sequence"]} | {c["completed"]}/12 | {c["qualified_count"]}/12 | '
            +(f'{c["best_score"]:.2f}' if best else '无')+' | '+labels.get(c['best_region'],'无')+' | '
            +(f'{s["two_shape_winner_receptor_frame_backbone_RMSD_A"]:.2f}' if s else '无')+' | '
            +(f'{s["contact_Jaccard"]:.3f}' if s else '无')+' |')
        if best:
            comp=best['components'];aa=ex.atoms(Path(best['output']))
            ions=[a for k,a in aa.items() if k[0]=='A' and a.parent.resname in ('MG2','CA2')]
            lig=[a for k,a in aa.items() if k[0]=='B' and a.element not in ('H','D')]
            mind=min(float(np.linalg.norm(i.coord-a.coord)) for i in ions for a in lig)
            detailed.append(dict(index=c['index'],candidate_id=c['candidate_id'],best_job=c['best_job'],
                vdw=comp['vdw'],elec=comp['elec'],weighted_elec=.2*comp['elec'],desolv=comp['desolv'],score=c['best_score'],
                protein_pairs=best['protein_contact_pairs'],glycan_pairs=best['glycan_contact_pairs'],
                min_interheavy_A=best['minimum_interheavy_A'],min_ion_peptide_heavy_A=mind,
                receptor_max_shift_A=best['context_max_atom_shift_A']))
    dump(root/'representative_details.json',detailed)
    with (root/'representative_score_components.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(detailed[0]));writer.writeheader();writer.writerows(detailed)
    hist=[h for c in audit['candidates'] for h in c['history']]
    bad=sum(not h['passed'] for h in hist)
    good=sum(r['qualified'] for r in rows)
    geometry_good=sum(r['geometry']['passed'] for r in rows)
    glycan_near_without_protein=sum(r['protein_contact_pairs']<3 and r['glycan_contact_pairs']>0 for r in rows)
    raw_order=sorted(summary['candidates'],key=lambda c:c['raw_top_score'])
    dump(root/'all_geometry_passed_score_comparison.json',dict(rule='supplementary descriptive raw score order; original protein-contact-gated priority unchanged',
        order=[c['index'] for c in raw_order],rows=[dict(index=c['index'],candidate_id=c['candidate_id'],job=c['raw_top_job'],score=c['raw_top_score']) for c in raw_order]))
    region_rows=[]
    for c in summary['candidates']:
        for reg in labels:
            subset=sorted([r for r in rows if r['index']==c['index'] and r['region']==reg],key=lambda r:r['score'])
            r=subset[0]
            region_rows.append(dict(index=c['index'],candidate_id=c['candidate_id'],region=reg,raw_best_score=r['score'],job=r['job'],
                protein_contact_pairs=r['protein_contact_pairs'],glycan_contact_pairs=r['glycan_contact_pairs'],protein_contact_rule_passed=r['qualified']))
    with (root/'region_comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(region_rows[0]));writer.writeheader();writer.writerows(region_rows)
    failedchecks={name:sum(not r['geometry']['checks'].get(name,False) for r in rows) for name in rows[0]['geometry']['checks']}
    priority='、'.join(str(i)+'号' for i in summary['exploratory_priority_indices'])
    text=f'''# 原9条α5β1候选肽：首次有限探索性对接结果

本轮完成9条候选、每条12个起点，共108份实际对接输出；{geometry_good}份全部通过肽链几何检查、没有严重受体重叠，其中{good}份另达到事前设定的“至少3对蛋白残基接触”标准。清单编号、原序列和完整ID全部保留。以下是固定小范围下的探索性比较，不是可靠亲和力排名。

按达到蛋白接触门槛的姿态最低分排列的本轮顺序：**{priority}**。分数越低在此评分中越靠前，数值不是Kd，也不能跨计算条件直接比较。所有未达到蛋白接触门槛的姿态及未经过该门槛筛选的第一名均保存在逐候选记录中。

## 逐候选结果

{chr(10).join(table)}

“蛋白接触达标”同时要求原子/序列正确、L手性、肽键长度及反式几何合理、无严重内部挤压、受体背景不变、肽与受体重原子间无小于1.6 Å的严重重叠，且5 Å内至少有3对蛋白残基接触。它只表示满足本轮对蛋白表面接触的管理标准，不等于结合已证实。

**需要单独指出这一门槛的偏向：其余92份不是坏结构，都是蛋白接触不足，其中{glycan_near_without_protein}份有糖片段接触。β1糖链邻域的36份全部接触糖片段，但都未达到3对蛋白接触。** 这既与糖链遮挡、初始放置方式及有限局部搜索有关，也说明蛋白接触门槛不能当作所有Gal-3相关候选的通用筛选规则。不能把这些结果写成“β1区域无效”或“糖链结合失败”。本轮不事后更改门槛；完整保留未经过该门槛筛选的分数和糖接触，另交付 `region_comparison.csv` 与 `all_geometry_passed_score_comparison.json` 供核对。

“两形状最佳姿态偏差”在受体对齐后比较肽骨架；接触重合率使用Jaccard。两份历史形状来自日期种子标签，不是独立科学重复。偏差大或接触重合率低，说明本轮没有收敛到同一个姿态；不得只展示单个好分数而隐去这一点。

## 输入核对与化学形式

- 原18份历史肽链均与FASTA一致，重原子种类完整、原始L手性通过，但其中{bad}/18未通过本轮原始几何标准。历史链缺少末端OXT时由新拓扑补齐，不改原文件。
- 本轮假设：标准L氨基酸（Gly无手性）、线性、Cys还原态、N端NH3+、C端COO−；Asp/Glu负电，Lys/Arg正电，His统一设为中性的NE2带氢形式。这是近中性条件的固定模型，不是已确认实验样品，也没有做pKa计算。
- 1、2号各有两个Cys，但本轮均没有自动形成二硫键；其余含一个Cys的候选也保持还原态。全部18份候选专用拓扑均检查到14条肽键、0条二硫键，电荷符合各自序列。
- 每份历史副本最初统一做2000步肽内部最小化，17份通过、8号第二形状仍有问题。在未开展任何对接评分前，方案有一次明确的输入准备修订：全部18份从各自拓扑输出统一做500步仅键几何修整，再做2000步全力场修整。最终18/18通过；初次输出、修订原因及未使用的旧起点均在 `preparation_v1_superseded/` 和各候选的 `audit_v1.json` 留存。
- 已读取原设计冻结记录，人源α5β1及HUVEC方向有项目依据；封端、环化、二硫键及准确结合位点没有被这些记录指定。

## 受体与搜索区域

直接复用4WK2已审计的头部受体PDB及PSF，含875个蛋白残基、23个糖残基（16 NAG、2 BMA、5 MAN）、6个Ca和1个Mg。原始PDB作者编号范围为α5链A 1–452、β1链B 5–444，中间未解析残基仍以实际清单为准；这不是完整胞外α5β1，更不是完整细胞膜受体。

三个探索区域的固定地标（PDB作者编号）：α5 Asn141的糖链邻域、β1 Asn386的糖链邻域、α5 Asp227附近的两亚基头部交界。前两处按“该亚基已解析糖链连接Asn中最朝外的位置”确定；第三处借用已知头部界面地标，仅决定初始放置位置。完整编号映射、坐标、邻近残基和计算后的真实接触分别见 `regions.json`、原 `input_manifest.json` 和每个作业的 `metrics.json`。

4WK2自身的UniProt对照表确认α5作者编号加41对应P08648、β1作者编号加20对应P05556。因此上述三个地标分别对应UniProt α5 Asn182、β1 Asn406、α5 Asp268；不要把PDB编号直接当成前体蛋白编号。CNS合并受体中的β1编号另加1000（如1386），该映射也保留在接触记录里。

这些位置都是探索假设，不是9条肽已知的结合位点，也不是已验证的Gal-3接触位点。原机制论文支持Gal-3作用与受体N-糖链及凝聚过程有关，但不提供这9条肽的结构答案。[机制原文](https://www.nature.com/articles/s41467-025-62320-w)

现有23个糖残基只有已解析的NAG/BMA/MAN部分，没有完整天然糖链及末端半乳糖。因此“糖链邻域搜索”仅用于保留现有结构背景、探索附近表面，不能解释成完整复现Gal-3糖识别。

## 固定计算条件

每条均使用两份修整后的历史形状 × 三处区域 × 两个平面方向（0°、90°），共12个起点。不先按粗分数筛掉任何起点。每个起点沿表面外方向平移至所有肽/受体重原子相距至少2.6 Å；该平移只消除初始挤压。

每个起点使用两阶段、每阶段最多500步局部能量最小化，0步动力学、4个CPU作业并行。受体所有原子（含糖、金属和氢）固定，肽可以局部调整。CNS默认的最终整体系主轴重定向会改变坐标系，因此保留原输出，并用受体拟合转换回共同坐标系；共同坐标文件为每个作业的 `aligned_complex.pdb`。

HADDOCK评分还包含其内部的游离组分能量计算；它没有生成额外候选搜索起点。

评分固定为 `vdw + 0.2 × elec + desolv`，按分数再按作业ID排序。无肽—受体距离约束、无RGD双接触点、无Asp—Mg规则，自动离子距离约束也关闭；9条分别新建15残基拓扑。参考肽的6残基拓扑完全未用于候选。

每条均同时保存原始分数第一名和满足蛋白接触门槛的第一名；后者用于本轮预设比较。没有根据结果增添搜索名额或调整分数权重。当前只是三个局部区域、每形状两个方向的稀疏探索，未覆盖完整受体表面或充分的肽构象空间。带电侧链、固定His形式、缺少溶液与完整糖链、固定受体及有限局部步数都可能影响顺序。

## 实际运行与异常记录

108份生产输出最终齐全，参考计算新增0份。一次恢复时，旧的两小时墙上截止时间把跨用户回合的空闲间隔计入，导致后续107份作业在约半秒时被终止、没有输出。已逐一验证这些是启动阶段超时，并保存在 `infrastructure_timeout_attempts/`；修正为累计实际运行时间后才继续相同输入。首份已完成的CNS结果直接收集，没有重算。`timeout_recovery.json` 记录恢复原因和全部旧运行日志。

另一次仅修正结果收集器对CNS整体系坐标旋转的判断；未改变物理输入、起点或分数。此前代码和冻结记录保留在 `execution_source_before_alignment_fix.py` 等文件。

这两项是工程修复，不能隐藏成从未出现过失败；也没有把旧中断任务包装成额外独立重复。

## 验证与文件入口

- 26份原保存文件哈希全部匹配，18份历史链及其原始预测哈希已核对；原FASTA、参考汇总、受体输入和原方法许可状态均未改动。
- 6项针对性测试通过；`final_verification.json` 的{len(verify['checks'])}项批次检查全部通过，包括108份相同CNS输入、15残基拓扑、评分复算、0步动力学及受体背景保持。
- 原4WK2参考仅只读核对归档：第一名通过原门槛；没有重跑参考。旧的通用方法验证和可靠排名许可状态仍为false。
- 全部运行：[结果目录](E:/生物信息学/peptide_runs/a5b1-candidate-explore-20261117/)。
- [逐候选比较CSV](E:/生物信息学/peptide_runs/a5b1-candidate-explore-20261117/candidate_comparison.csv)、[分数分项CSV](E:/生物信息学/peptide_runs/a5b1-candidate-explore-20261117/representative_score_components.csv)、[汇总JSON](E:/生物信息学/peptide_runs/a5b1-candidate-explore-20261117/summary.json)。
- [代表复合物和肽坐标](E:/生物信息学/peptide_runs/a5b1-candidate-explore-20261117/representatives/)；逐起点的完整ID、序列、输入形状、接触、原输出、对齐后输出、CNS输入、运行日志均在 `jobs/`。

下一轮若继续，最有信息量的是在所有9条仍享有相同预算的前提下扩大方向和形状覆盖，并检查同一区域的结果是否稳定；本轮好分数先作为电脑复核顺序。结合、受体激活及Gal-3功能是三个不同问题，本轮没有把它们合并成一个结论。
'''
    (ex.REPO/'docs/a5b1_candidate_explore_report_20261117.md').write_text(text,encoding='utf-8')
    (root/'README.md').write_text(text,encoding='utf-8')
    dump(root/'geometry_failure_counts.json',dict(geometry_checks=failedchecks,qualified=good,total=108))
    print(json.dumps(dict(priority=summary['exploratory_priority_indices'],qualified=good,representatives=detailed,geometry_failures=failedchecks),ensure_ascii=False))


if __name__=='__main__':main()
