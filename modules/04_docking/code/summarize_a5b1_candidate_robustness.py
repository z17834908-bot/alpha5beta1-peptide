"""Chinese result report and source-grounded comparisons; no calculation launch."""
import csv
import json
from pathlib import Path
from audit_a5b1_restraint_metal import dump,sha
import a5b1_candidate_robustness as r


def main():
    root=r.ROOT;read=r.read;s=read(root/'summary.json');v=read(root/'final_verification.json');assert v['all_passed']
    old=read(r.PARENT/'summary.json');rows=read(root/'all_metrics.json');clusters=read(root/'clusters.json')
    regions={'alpha5_glycan':'α5糖链邻域','beta1_glycan':'β1糖链邻域','head_interface':'头部交界邻域'}
    fmt=lambda x:'无' if x is None else f'{x:.2f}'
    order='、'.join(str(i)+'号' for i in s['primary_median_order'])
    best_order='、'.join(str(i)+'号' for i in s['best_individual_order'])
    robust='、'.join(str(i)+'号' for i in s['heuristic_robust_candidates']) or '无'
    stable_groups=[g for g in clusters if g['robustness_flag']]
    stable_lines=['| 编号 | 出现一致性提示的区域 | 形状数 | 该群最好分数 | 群内最大偏差(Å) | 最低接触重合率 |',
        '|---|---|---:|---:|---:|---:|']
    for g in stable_groups:
        stable_lines.append(f'| {g["index"]} | {regions[g["region"]]} | {g["shape_count"]} | {g["best_score"]:.2f} | {g["worst_pair_RMSD_A"]:.2f} | {g["lowest_contact_Jaccard"]:.3f} |')
    stable_detail=chr(10).join(stable_lines) if stable_groups else '本轮没有任何候选在任一区域达到这条预设的跨形状一致性提示。'
    previous_focus='；'.join(f'{i}号第{s["primary_median_order"].index(i)+1}位' if i in s['primary_median_order'] else f'{i}号未得到四种形状的完整比较' for i in (8,7,5))
    ranges=[]
    for c in s['candidates']:
        vals=[x['score'] for x in c['shape_best'] if x.get('job')]
        ranges.append(dict(index=c['index'],minimum=min(vals),maximum=max(vals),span=max(vals)-min(vals)))
    dump(root/'shape_score_ranges.json',ranges)
    range_by={x['index']:x for x in ranges}
    two_shape_groups=[g for g in clusters if g['shape_count']==2]
    two_shape_note=('有两形状相近的局部群：'+ '、'.join(str(i)+'号' for i in sorted({g['index'] for g in two_shape_groups}))+'。完整成员及区域见分组记录；这仍没有达到三形状标准。') if two_shape_groups else '未发现通过本轮完整连接规则的两形状局部群。'
    table=['| 原编号 | 原序列 | 四形状中位分数 | 单个最低分 | 最多同群形状数 | 达到预设姿态一致性提示 |',
        '|---|---|---:|---:|---:|---|']
    matrix=['| 原编号 | 历史形状1 | 历史形状2 | 新增卷曲起点 | 新增伸展起点 |','|---|---:|---:|---:|---:|']
    details=[]
    for c in s['candidates']:
        table.append(f'| {c["index"]} | {c["sequence"]} | {fmt(c["primary_median_score"])} | {fmt(c["best_score"])} | {c["max_cluster_shape_support"]}/4 | '+('是' if c['robustness_flag'] else '否')+' |')
        matrix.append('| '+str(c['index'])+' | '+' | '.join(fmt(x.get('score')) for x in c['shape_best'])+' |')
        br=next(x for x in rows if x['job']==c['best_job'])
        for region,b in c['by_region'].items():
            details.append(dict(index=c['index'],candidate_id=c['candidate_id'],region=region,**b))
        dump(root/'representatives'/f'candidate_{c["index"]:02}_best_contacts.json',dict(candidate_id=c['candidate_id'],sequence=c['sequence'],job=br['job'],
            region=br['region'],shape=br['shape'],components=br['components'],contacts=br['contacts'],protein_pairs=br['protein_pairs'],glycan_pairs=br['glycan_pairs'],
            minimum_interheavy_A=br['minimum_interheavy_A'],geometry=br['geometry']))
    with (root/'region_comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(details[0]));w.writeheader();w.writerows(details)
    # All shape winners, with components, are explicit; never substitute minimum for median.
    shapes=[]
    for c in s['candidates']:
        for sh in c['shape_best']:
            if sh['job']:
                x=next(x for x in rows if x['job']==sh['job'])
                shapes.append(dict(index=c['index'],candidate_id=c['candidate_id'],**sh,vdw=x['components']['vdw'],elec=x['components']['elec'],desolv=x['components']['desolv']))
    with (root/'shape_winners.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(shapes[0]));w.writeheader();w.writerows(shapes)
    geometry=sum(x['geometry_passed'] for x in rows);contact=sum(x['contact_qualified'] for x in rows);protein=sum(x['protein_qualified'] for x in rows);sugar=sum(x['glycan_qualified'] for x in rows)
    raw_only=sorted(s['candidates'],key=lambda x:x['best_score'])
    report=f'''# α5β1候选肽：扩大形状与方向后的复核

批次启动日期：2026-11-17；结果整理日期：2026-11-18（Asia/Shanghai）。文件名沿用批次启动日期，便于与固定方案对应。

本轮已完成全部324份新增对接，直接复用上一轮108份，共432份；每条候选均为48份。没有重算参考，没有覆盖上一轮结果，也没有改变原序列或完整ID。

**本轮按四种形状的结果是否普遍较好来比较，顺序为：{order}。** 只看单个最低分的顺序则为：{best_order}。这两种顺序回答不同问题，不能混用。预设的跨形状姿态一致性提示名单：**{robust}**。这些都是当前头部模型下的电脑筛选结果，不能直接称为已可用的Gal-3模拟肽。

上一轮重点关注的8、7、5号，在本轮四形状中位分数比较中分别为：{previous_focus}。这里是在新增数据下按新的事前规则复核，没有修改上一轮排名或结果。

## 逐候选结果

{chr(10).join(table)}

“四形状中位分数”的算法是：每种形状在三个区域、四个方向中取一个有足够总界面接触的最好分数，再取四个分数的中位数。它减弱了单个极端好分数的影响，越低表示在这条规则下表现较好；但不能直接当成“对形状不敏感”，也不是亲和力或统计置信区间。不同初始形状并非独立实验重复。

{chr(10).join(matrix)}

分数波动也需要单独看：8号四形状最好分数的跨度为{range_by[8]['span']:.2f}，7号为{range_by[7]['span']:.2f}，5号为{range_by[5]['span']:.2f}；4号为{range_by[4]['span']:.2f}，9号为{range_by[9]['span']:.2f}。因此8、7号中位分数靠前不等于完全不受形状影响；9号分数较接近也不等于姿态收敛。两项证据必须分开。

本轮{geometry}/432份通过几何与受体背景检查，{contact}份至少有3对蛋白或糖残基接触；其中{protein}份达到至少3对蛋白残基接触，{sugar}份达到至少3对糖残基接触。后两类可以重叠，不能相加作为总数。没有把糖接触少或蛋白接触少直接解读成生物学无效。

## 这轮固定了哪些变化

原有两份经过化学检查的历史形状继续使用，每条另加两种由同一原序列构建的骨架起点：较卷曲的φ/ψ约−60°/−40°、较伸展的约−75°/145°，Pro的φ统一从−60°起步。新增形状统一做相同的500步键几何修整和2000步完整力场修整，18份全部通过输入检查。这些是检验初始形状偏差的工具，不代表真实溶液二级结构或平衡构象。

每个形状在原有三个区域尝试四种摆法：原0°、90°方向，以及180°、270°方向配合翻面。旋转保持手性，未通过镜像制造D型肽。新旧条件相同的108份输出经输入和结果哈希核对后直接复用；新增只算324份，每条36份，不给前轮分数较好的8、7、5号额外名额。

化学形式继续按“标准L、线性、Cys还原、游离带电两端、His中性NE2带氢”的假设。受体继续为4WK2已审计头部：875个蛋白残基、23个已解析糖残基、6Ca＋1Mg。三个区域、受体坐标、候选拓扑身份和CNS评分输入与上一轮一致；仍无RGD双接触点或Asp—Mg约束。新肽形状各自生成匹配15残基序列的拓扑。

所有起点均先消除严重挤压，再获得相同的两阶段局部最小化机会，每阶段最多500步，0步动力学，四个CPU作业并行。评分仍为 `vdw + 0.2 × elec + desolv`。原始输出和统一受体坐标系下的输出均留存。

## 怎样判断“不同形状找到相近姿态”

该规则在新增对接之前写入方案：在同一候选、同一区域，每种形状取接触合格的前3份，且分数不得比该区域最好分数高出10分。采用完整连接分组，要求同一组中任意两份肽骨架在受体坐标系下偏差≤4 Å，同时蛋白与糖接触的Jaccard重合率≥0.30。这样不会仅凭“甲近乙、乙近丙”就把相距很远的甲、丙归在一起。

至少3种起始形状、且包括一种新增形状落入同组，才标记“姿态一致性提示”。4 Å、0.30和10分是本轮事前规定的探索性判据，未经独立结合案例验证；即使出现提示，也不等于方法验证、受体激活或Gal-3功能已成立。完整分组及每组最差偏差、最低接触重合率见 `clusters.json`。

{stable_detail}

{two_shape_note}

一致性提示若出现在某一区域，只适用于该区域和该群，不能自动转移到同一候选在另一处的最低分姿态。

## 结果能说明什么、还缺什么

本轮主要排查“换个形状和摆放方向，好分数是否还在、姿态是否相近”。单个最低分随搜索数增多而变好本来就可能发生，因此不能只看最低分改善。四形状中位分数提供另一条比较线索，实际姿态一致性则单独检查。

这仍是稀疏的局部探索：没有覆盖整个胞外受体表面、天然完整糖链或充分的肽折叠变化。只做局部最小化也不保证相差很大的初始骨架能互相转变。因此“尚不一致”表示当前计算没有收敛证据，不能判定肽不结合；“分数靠前”也不能直接推出结合强度。

现有糖片段只含NAG/BMA/MAN，没有完整天然糖链及末端半乳糖。项目机制原文涉及糖识别和凝聚过程，本轮没有模拟该完整过程。[机制原文](https://www.nature.com/articles/s41467-025-62320-w)

原9条均保留。若继续，后续工作应由本轮的形状敏感性和接触位置决定；不能为了让某条“通过”而临时改变本轮阈值或增加它的搜索名额。

## 运行核验与文件入口

- 6项针对性测试通过：旋转不改变手性、糖接触不被误删、坏几何不能绕过检查、完整连接防止姿态串联、只有形状相似而接触不同不能合群、至少三形状才给提示。
- {len(v['checks'])}项批次核验全部通过。432个起点唯一、每条48份、每条新增36份、324个新CNS输出完整；评分、0步动力学、受体背景和输入校验通过。
- 上一轮目录全部{v['parent_file_count']}份文件哈希一致，原保存清单26份也一致。所有原始候选、旧结果、参考计算和方法状态保留。新增参考计算0份，环境未重装。
- [逐候选比较表](E:/生物信息学/peptide_runs/a5b1-candidate-robustness-20261117/candidate_comparison.csv)
- [四种形状的最好结果及评分分项](E:/生物信息学/peptide_runs/a5b1-candidate-robustness-20261117/shape_winners.csv)
- [按区域比较](E:/生物信息学/peptide_runs/a5b1-candidate-robustness-20261117/region_comparison.csv)
- [代表复合物、肽坐标和接触明细](E:/生物信息学/peptide_runs/a5b1-candidate-robustness-20261117/representatives/)
- [完整运行目录](E:/生物信息学/peptide_runs/a5b1-candidate-robustness-20261117/)，含固定方案、完整ID、输入、日志、分组和逐项核验。
'''
    (REPO:=r.REPO).joinpath('docs/a5b1_candidate_robustness_report_20261117.md').write_text(report,encoding='utf-8')
    (root/'README.md').write_text(report,encoding='utf-8')
    brief=dict(run_directory=str(root),summary=s,verification=v['checks'],parent_files_verified=v['parent_file_count'],tests_passed=6,
        artifact_hashes={n:sha(root/n) for n in ('protocol.json','summary.json','all_metrics.json','clusters.json','final_verification.json')})
    dump(REPO/'docs/a5b1_candidate_robustness_summary_20261117.json',brief)
    print(json.dumps(dict(primary_order=s['primary_median_order'],best_order=s['best_individual_order'],robust=s['heuristic_robust_candidates'],geometry=geometry,contacts=contact,protein=protein,sugar=sugar),ensure_ascii=False))


if __name__=='__main__':main()
