"""Render the completed diagnostic with explicit limits; never revise selection."""
import csv
import json
from pathlib import Path
import numpy as np
import a5b1_backbone_diagnostic as d


def main():
    root=d.ROOT;display_root=str(root).replace('/mnt/e/','E:/');s=d.read(root/'summary.json');diag=d.read(root/'archive_diagnosis.json')
    verify=d.read(root/'final_verification.json');assert verify['all_passed']
    paired=d.read(root/'paired_metrics.json');rows=d.read(root/'all_metrics.json');byjob={r['job']:r for r in rows}
    valid=[r for r in paired if r['contact_qualified'] and r['control_contact_qualified']]
    # Supplementary description using the already fixed 2 A boundary. This was
    # not an additional prospective decision gate and changes no classifications.
    onset=[]
    for p in paired:
        initial=d.backbone(byjob[p['job']]['path']);control=d.backbone(byjob[p['control_job']]['output'])
        initial_rms=float(np.sqrt(np.mean(np.sum((initial-control)**2,axis=1))))
        onset.append(dict(job=p['job'],initial_frame_RMSD_to_control_A=initial_rms,
            initially_outside_2A=initial_rms>2,endpoint_local_return=p['local_return']))
    extra=dict(supplementary_not_new_gate=True,
        caution='An endpoint inside the 2 A neighborhood is not necessarily a return from outside; many probes begin inside.',
        initially_outside_2A=sum(r['initially_outside_2A'] for r in onset),
        outside_then_local_return=sum(r['initially_outside_2A'] and r['endpoint_local_return'] for r in onset),
        valid_paired_delta=d.stats([p['score_delta'] for p in valid]) if valid else None,rows=onset)
    d.dump(root/'neighborhood_supplement.json',extra)
    for name in ('summary','archive_diagnosis','final_verification'):
        shutil_copy=root/(name+'.json')
        dest=d.ex.REPO/'docs'/f'a5b1_backbone_diagnostic_{name}_20261118.json'
        dest.write_bytes(shutil_copy.read_bytes())
    fields=['index','candidate_id','sequence','allocated','completed','controls_valid','perturbations','geometry_valid','contact_qualified','local_return','distinct_lower_score','max_cluster_shape_support']
    with (root/'candidate_diagnostics.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows({k:r[k] for k in fields} for r in s['candidates'])
    with (root/'paired_diagnostics.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(paired[0]));w.writeheader();w.writerows(paired)
    div=d.read(root/'input_backbone_diversity.json')['stats']
    lines=['# α5β1候选肽：骨架扰动与继续最小化配对诊断','',
        '日期：2026-11-18。只做电脑计算；原9条序列、完整ID和旧结果全部保留。','',
        '**本轮180份计算已完成：144份骨架扰动＋36份继续最小化对照，每条候选20份。仍没有已确认可用的Gal-3模拟肽，方法仍未完成独立验证。** 本轮评价的是已选局部姿态的敏感性，不产生新的全9条比较顺序。','',
        '## 从旧归档直接查到的缺口','',
        f"旧432份输出的肽骨架内部变化中位数为 **{diag['internal_change_A']['median']:.3f} Å**，范围{diag['internal_change_A']['min']:.3f}–{diag['internal_change_A']['max']:.3f} Å。同一候选四种输入形状的两两骨架差异中位数为 **{div['median']:.3f} Å**。两者均用N、CA、C、O原子，先单独拟合肽再算偏差，以免把肽整体移动误作折叠变化。输入差异是54对，输出变化是432份；它们是描述性比较，不是独立样本的显著性检验。",'',
        '按上一轮原有候选池和门槛，458对跨形状姿态中，只有6对满足≤4 Å骨架偏差、73对满足接触Jaccard≥0.30、5对同时满足。姿态差异是直接卡住分组的一项因素；这些配对有重复成员，不能视为458次独立验证。','',
        '| 区域 | 起点无蛋白接触 | 终点无蛋白接触 | 终点有糖接触 | 外向平移中位数 |',
        '|---|---:|---:|---:|---:|']
    labels={'alpha5_glycan':'α5糖链邻域','beta1_glycan':'β1糖链邻域','head_interface':'头部交界地标'}
    for r in diag['regions']:
        lines.append(f"| {labels[r['region']]} | {r['initial_protein_zero']}/144 | {r['final_protein_zero']}/144 | {r['final_glycan_any']}/144 | {r['radial_translation_A']['median']:.2f} Å |")
    lines+=['','这里的接触是5 Å内的重原子残基对。外向平移是旧放置算法的几何量，不是肽到蛋白的实际距离。尤其β1区域143/144份没有蛋白接触，说明“搜索了β1邻域”不能理解成“充分探索了β1蛋白表面”。有糖接触也不代表Gal-3糖识别功能。','',
        '**推断：** 局部最小化对骨架的改动远小于输入差异，支持“骨架探索幅度有限”；放置方式也明显偏向糖片段。两者都值得警惕，但本批归档不能分离各自的因果贡献，受体范围、评分误差和稀疏表面覆盖仍可能影响结果。','',
        '## 在新增计算前固定的方案','',
        '对每条候选的每种原有输入形状，选上一轮接触合格的最低分终点，分数并列按完整作业ID排序，共36个父姿态。每个父姿态分成5份：一份保持肽坐标继续最小化；四份分别让第5或第10位的ψ角旋转＋60°或−60°，再把肽骨架拟合回原位置。保留原来的形状编号，四份扰动不冒充四种新独立形状。','',
        '旋转同时移动羰基氧和后续整段，保留共价键、肽平面、Pro环和手性。没有按分数或碰撞情况挪位、补名额。起点可能产生碰撞；统一给相同最小化机会，终点不合格就如实计入。受体重置为同一归档坐标并全程固定；原候选PSF和CNS输入直接复用。','',
        '化学假设仍为标准L、线性、还原态Cys、带电游离两端、His中性NE2带氢。受体仍为4WK2头部和现有NAG/BMA/MAN糖片段及6Ca＋1Mg。两段各最多500步局部最小化，停止参数drop=10，0步动力学；无RGD、Asp—Mg或肽—受体AIR约束。评分仍为vdw＋0.2×elec＋desolv。','',
        '固定预算180份，4个CPU作业并行，单作业180秒、批次累计活动预算1800秒；执行错误即停止新派发，不按结果追加。资源检查时WSL有32逻辑核、15.27 GB内存、约75.95 GB空闲磁盘；未重装环境。','',
        '主要比较是每份扰动终点减去匹配的继续最小化对照，而不是直接减去旧分数。预设“在对照邻域”：几何及接触合格，受体坐标系骨架偏差≤2 Å且接触Jaccard≥0.50。预设“不同骨架且分数更低”：几何及接触合格，单独拟合后的内部骨架偏差≥2 Å且分数至少降低2。两项都是分析者规定的诊断标签，不是亲和力、功能或方法验证门槛。','',
        '## 实际结果','',
        '| 原编号 | 几何合格扰动 | 接触合格扰动 | 在对照邻域 | 不同骨架且分数更低 | 最多同群原形状数 |',
        '|---|---:|---:|---:|---:|---:|']
    for c in s['candidates']:
        lines.append(f"| {c['index']} | {c['geometry_valid']}/16 | {c['contact_qualified']}/16 | {c['local_return']}/16 | {c['distinct_lower_score']}/16 | {c['max_cluster_shape_support']}/4 |")
    controls=d.read(root/'continuation_controls.json');cc=sum(c['contact_qualified'] for c in controls)
    invalid=[dict(job=r['job'],failed_checks=[k for k,v in r['geometry']['checks'].items() if not v]+(['receptor_peptide_heavy_overlap'] if r['minimum_interheavy_A']<1.6 else [])+(['fixed_receptor_changed'] if r['context_max_atom_shift_A']>.003 else []),
                  minimum_internal_A=r['geometry']['minimum_heavy_distance_A'],minimum_interface_A=r['minimum_interheavy_A']) for r in rows if not r['geometry_passed']]
    d.dump(root/'invalid_geometry.json',invalid)
    lines+=['',f"36份继续最小化对照中，{cc}份接触合格。全部180份终点中，{s['total_geometry_passed']}份通过几何和受体背景检查；144份扰动中，{s['perturbation_contact_qualified']}份接触合格，{s['local_return']}份在对照邻域，{s['distinct_lower_score']}份达到“不同骨架且分数更低”的描述标签。分母保留全部扰动，未剔除失败后重算比例。",'',
        f"不合格终点：{', '.join(r['job'] for r in invalid) or '无'}。失败原因和最小原子间距单独保存在`invalid_geometry.json`；原始坐标、日志和分数均保留，没有重算替代。",'',
        '其中6号有一份肽内部碰撞未解开，7、9号各有一份肽与受体的严重重叠未解开。后两份出现极大的不利分数，只保留为失败记录，未混入合格配对的分数统计。这些是强制扰动后局部修整的失败，不能当作相应序列无效的证据。7号另有一份几何正常但接触不足。','',
        f"仅继续最小化，相比旧终点的分数变化中位数已为{s['continuation_score_change']['median']:.2f}，范围{s['continuation_score_change']['min']:.2f}至{s['continuation_score_change']['max']:.2f}。因此不能把旧分数到新分数的全部改善归功于骨架扰动。对几何及接触都合格的{len(valid)}对配对结果，扰动减对照的分数差中位数为{extra['valid_paired_delta']['median']:.2f}（负值表示扰动较低分）。",'',
        f"补充解释（计算后描述，不新增通过门槛）：144份扰动中，{extra['initially_outside_2A']}份起点在匹配对照终点2 Å之外，其中{extra['outside_then_local_return']}份终点落入预设邻域。部分起点本来就在2 Å内，所以“在邻域”不能一概称为“离开后又返回”，更不能称为动力学稳定。",'',
        f"沿用上一轮的≤4 Å、接触Jaccard≥0.30、区域最好分数＋10、每形状前3份和完整连接规则，对新终点检查跨形状一致性。达到至少三种原形状提示的候选：**{s['heuristic_cross_shape_candidates'] or '无'}**。父姿态在不同区域时仍分开比较；相同父姿态的扰动不能增加形状支持数。",'',
        '尤其注意：本轮选的是每种形状跨区域的最低分父姿态，没有专门复核7号旧有的β1糖链邻域／头部交界双形状群。7号的α5低分父姿态与那个局部群不是同一证据，不能互相替代，也不能把本轮结果说成已证实或推翻那个旧局部群。','',
        '## 结论与边界','',
        '这轮实际检验了原有局部姿态附近的骨架敏感性，并用继续最小化对照排除了“多算一段就降分”的部分混淆。它没有覆盖全表面、全构象、真实溶液或天然完整糖链，也没有补成独立方法验证。新扰动内部幅度中位数1.81 Å，仍远小于原输入形状间7.46 Å的中位差异；局部结果相近不能替代跨大幅骨架变化的一致性。','',
        '原9条全部保留。本轮不更新全9条排名；旧四形状中位分数顺序8、7、2、4、1、6、5、9、3仍仅属于上一轮的探索指标。结合、激活α5β1和模拟Gal-3功能是三件不同的事。没有证据把任何一条升级为已可用模拟肽，也没有据此判定某条无效。','',
        '后续若开展新的计算，应先解决仍未覆盖的表面位置或更大幅骨架变化，并保留配对对照。不能仅把本轮最低分继续追加计算，也不能为得到阳性放宽旧一致性门槛。','',
        '## 核验与归档','',
        f"5项针对性测试通过，{len(verify['checks'])}项批次核验通过。新180份原始输出与对齐输出完整，全部检查评分、0步动力学、固定受体和输入来源。再次核对{verify['prior_files_checked']}份旧输入/输出/拓扑/摘要文件及{verify['archived_source_files_checked']}份交接来源文件的SHA256，原保存清单26份也未变。这是工程核验，不是生物学验证。",'',
        '核验器修正记录：首次核验额外硬编码了0.02的绝对评分复算误差，对两份碰撞造成的百万级分数产生误报；CNS以科学计数法打印时，其末位精度已达1或10。已改为调用本批运行时本来就在使用的既有`score_reproduction`函数，按原始文本的末位精度计算舍入误差界。首次核验保存在`verification_attempt_1.json`，最终记录逐份误差和舍入界。未重算、未改分、未改任何科学筛选门槛；这两份仍为几何不合格。','',
        '旧432个起点没有重跑。新180份是从其中36个已选终点派生的局部诊断，共计612个计算终点；不能称为612个独立起点或科学重复。新增参考计算0份。原有参考开发结果未改写。','',
        f"- 归档根目录：`{display_root}`；固定方案：`protocol.json`；36个父姿态：`parents.json`。",
        '- 全部完整ID和序列：`summary.json`、`candidate_diagnostics.csv`、`parents.json`。',
        '- 旧归档诊断：`archive_diagnosis.json`、`archive_diagnosis_rows.json`、`input_backbone_diversity.json`。',
        '- 新结果：`paired_diagnostics.csv`、`paired_metrics.json`、`continuation_controls.json`、`clusters.json`。',
        '- 全部原始坐标、对齐坐标、日志：`jobs/`；输入：`starts/`；冻结代码：`source_snapshots/`。',
        '- 核验：`final_verification.json`；补充邻域解释：`neighborhood_supplement.json`。','',
        '本任务分支为`codex/a5b1-backbone-diagnostic-20261118`，未合并、未推送。']
    report=d.ex.REPO/'docs/a5b1_backbone_diagnostic_report_20261118.md'
    report.write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps(dict(report=str(report),extra={k:v for k,v in extra.items() if k!='rows'}),ensure_ascii=False),flush=True)


if __name__=='__main__':main()
