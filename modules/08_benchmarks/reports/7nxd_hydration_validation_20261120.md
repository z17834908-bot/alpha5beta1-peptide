# 固定 α5β1 受体上的短肽对接验证

2026 年 11 月 20 日。固定 7NXD 受体，用 7NWL 中纤连蛋白的 RGD 作模板，可以复现两条已知短肽在该口袋中的 RGD 主链和 Arg、Asp 侧链。独立实验结构支持这一用途。阳性与阴性的打分顺序在锁定参数后仍会翻转，现有证据不足以支持用此流程给项目的 9 条非 RGD 候选排序。[受体 7NXD](https://www.rcsb.org/structure/7NXD) · [模板 7NWL](https://www.rcsb.org/structure/7NWL) · [项目候选清单](../../00_shared/reports/a5b1_candidate_handoff_manifest_20261117.json)

## 主链和侧链是否同时到位

对每条肽和每个种子，从序列和模板出发生成 240 个构象，选择 6 个不同起点精修。受体和两颗配位水固定。精修期间约束 RGD 主链位移，并限制其他氧原子过于靠近 Mg，计算最终能量前撤掉约束。先按化学几何条件筛选，再取合格构象中得分最低者。4WK2 参与过开发并提供了配位水的位置。3VI4 来自另一项研究，其配体坐标只用于核对已经选中的姿态。[开发参考 4WK2](https://www.rcsb.org/structure/4WK2) · [独立参考 3VI4](https://www.rcsb.org/structure/3VI4)

在受体坐标系中分别计算 RGD 的 12 个主链重原子、Arg 的 7 个侧链重原子和 Asp 的 4 个侧链重原子的 RMSD，允许化学等价原子互换。每组都须 ≤2.5 Å，同时满足手性、肽键、空间接触、Mg 配位及盐桥检查。严格配位要求 2.6 Å 内恰有一个肽氧，且由 Asp 侧链在 1.9–2.3 Å 配位，Arg 与受体 Asp268 的最短盐桥距离须在 2.6–4.0 Å。最终复测锁定每组 6 个起点，使用此前未用的 3 个随机种子。[预设判据](../config/7nxd_hydration_validation.json) · [最终复测设计](../config/7nxd_final_repeat.json)

| 肽与参考结构 | 同时满足全部判据 | RGD 主链 RMSD | Arg 侧链 RMSD | Asp 侧链 RMSD |
| --- | ---: | ---: | ---: | ---: |
| GRGDSP，4WK2 | 3/3 个种子 | 1.30–1.67 Å | 0.69–0.74 Å | 1.31–1.37 Å |
| RGDNP，3VI4 | 3/3 个种子 | 1.15–1.59 Å | 0.93–1.43 Å | 1.61–1.80 Å |

3VI4 的两份配体都要通过才算该种子成功。它们来自同一晶体，每行的 3 次是采样重复。各 RMSD 仅覆盖 RGD 三肽核心及表中的两条侧链，尚无证据支持肽两端的姿态精度。[逐种子与逐晶体副本结果](../results/a5b1-7nxd-hydration-validation-20261119/final_repeat.json)

两项对照说明了模型对输入的依赖。对前一轮保留的 8 个不同起点逐一比较，加上从 4WK2 转移的两颗配位水后，3 个已知命中中有 2 个保住严格姿态，无水时为 1 个。两颗水在 7NXD 中的位置是建模假设。在首轮选中的 6 个阳性构象上，撤去全部肽约束后额外精修，5 个仍通过主链、侧链及基本几何检查，只有 2 个同时保住严格配位和盐桥。由此得到的是模板引导的局部结合姿态，没有验证自由采样下的稳定性。[配位水配对结果](../results/a5b1-7nxd-hydration-validation-20261119/development.json) · [解除约束的逐姿态结果](../results/a5b1-7nxd-hydration-validation-20261119/unrestrained_release.json)

## 得分是否能支持候选排序

| 检验 | 结果 | 解释 |
| --- | --- | --- |
| GRGDSP 对 GRGESP，同一固定受体 | 首轮每组精修 2 个时 1/3 排对。扩大到 6 个后，新一批为 3/3，锁定配方再换种子为 2/3 | 最终批未通过预设的 3/3。最后一组阳性 −35.58，阴性 −40.20，阴性得分更优 |
| 同一人 α5β1 实验中 7 条具有 IC50 的线性肽 | 首次独立比较的 Spearman ρ = 0.607，双侧精确置换 P = 0.167 | 排除了开发用的 GRGDSP。7 条都是有活性的短肽，检验的是活性次序 |
| 扩大精修数后再测同一组 7 条肽 | ρ = 0.857，P = 0.024。仅按肽长从长到短排序，ρ = 0.873 | 标签已用过，且长度基线略高，改善不足以证明打分识别了结合强弱 |
| 非 RGD 环肽 GACRRETAWACGA 对 GACRRETADACGA | 同一口袋、相同预算，3 个种子中 2 个排对 | 未达到预设的 3/3。文献阴性来自人 α5／斑马鱼 β1-1 嵌合受体，且两条都是带二硫键的环肽 |

非 RGD 对照保留原文全长序列及第 3、11 位 Cys 间的二硫键，假定两端游离并带电。从每条肽的 4 个构象出发，每个种子测试 32,768 个放置位置，选 4 个精修，不使用 RGD 模板或肽原子约束。24 个精修结果中有 1 个通过预设几何筛查却出现极大的范德华排斥，未被选中。这也限定了该几何筛查单独使用时的意义。[实验活性表](https://pmc.ncbi.nlm.nih.gov/articles/PMC5225454/#t1) · [环肽实验与受体组成](https://pmc.ncbi.nlm.nih.gov/articles/PMC3329623/) · [首次活性检验](../results/a5b1-7nxd-hydration-validation-20261119/panel_validation.json) · [扩展后复用同组数据](../results/a5b1-7nxd-hydration-validation-20261119/budget_panel_reuse.json) · [非 RGD 配对输出（见归档清单）](../manifest/rgd.csv)

项目的 9 条候选都是不含 RGD 的 15 肽。若要验证它们的筛选用途，需要一组未参与调参、与这些候选长度和化学形式相近、在同一人 α5β1 实验中同时包含活性与低活性或无活性序列的对照，并在读取结果前固定评分规则。

## 在本工作区运行

在 PowerShell 中运行下例即可生成或复用该序列的模型。入口默认使用最终复测的 3 个种子，每个种子精修 6 个起点。适用输入是含单个 RGD 的未修饰线性短肽，程序也接受 RGE 作为计算对照。本次结构验证覆盖 GRGDSP 和 RGDNP。[运行入口](../code/dock_7nxd_linear_motif.py)

```powershell
wsl --cd /mnt/e/生物信息学/Script -e /mnt/e/生物信息学/peptide_envs/haddock3-py311/bin/python scripts/dock_7nxd_linear_motif.py GRGDSP
```

每个种子均输出 `prediction.json`，其中 `selected.pose` 指向选中复合物的 PDB，`selected.strict_contacts` 记录严格接触是否通过。如果没有构象通过基本化学判据，`selected` 为 `null`。新序列即使通过接触检查，其相对真实结构的 RMSD 仍未知。本工作区已有固定受体、历史起点及 CNS/HADDOCK 运行环境，完整复核共核对了 314 个精修记录及 955 个输入输出文件的哈希。[预测示例（见归档清单）](../manifest/rgd.csv) · [对应结构文件（见归档清单）](../manifest/rgd.csv) · [完整性核查](../results/a5b1-7nxd-hydration-validation-20261119/delivery_audit.json)
