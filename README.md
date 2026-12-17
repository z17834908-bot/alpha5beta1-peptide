# 人 α5β1 候选肽筛选

**主候选 1**　`RCRRDLKRGLQAACT`　 · 　**同组成打乱对照**　`RCAQKARLRLGDRCT`

本项目从人 α5 或 β1 的不同序列区段出发生成候选肽，并用结构预测、局部对接和固定序列复核筛查。候选 1 已确定为后续研究对象。当前证据支持优先检验残基排列是否影响直接结合。尚无可复现的结合位点、实测亲和力或 HUVEC 功能结论。

[设计与筛选流程](docs/01_α5β1候选1_干实验设计与筛选流程.md) · [核心代码与结合图表](docs/02_α5β1候选1_核心代码与结合模拟图表.md) · [完整数据包](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/tag/archive-20261215) · [恢复与维护](MAINTENANCE.md)

## 怎样使用这个工作流

| 需要做什么 | 从这里开始 |
| --- | --- |
| 查看本次如何生成、如何筛选 | [案例参数速查与逐步判据](docs/01_α5β1候选1_干实验设计与筛选流程.md) |
| 给另一个靶蛋白设计候选肽 | [通用候选肽生成与筛选工作流](docs/03_通用候选肽生成与筛选工作流.md) · [可复制的配置和决策表](workflows/template/) |
| 对照不同参数复算已有样本 | [分流程序](tools/review_batch.py) · [案例配置](workflows/alpha5beta1.json) · [回归测试](tools/test_review_batch.py) |
| 只看整体思路和汇总图 | [公开展示仓库](https://github.com/z17834908-bot/alpha5beta1-peptide-showcase) |

在已安装 Python 3.11 的独立环境中，从仓库根目录运行以下两条命令，即可复算已保存的生成结果，无需 GPU。输出目录必须是新目录。

```shell
python -m pip install -r workflows/requirements-review.txt
python tools/review_batch.py --config workflows/alpha5beta1.json --out work/replay
```

打开 `work/replay/representatives.csv` 查看首批代表，打开 `sensitivity.csv` 比较不同规则。此步骤不重新生成序列、预测结构或执行对接。

## 从研究问题进入

| 想看什么 | 文件 |
|---|---|
| 候选 1 的来源、分流和原编号 | [生成样本](modules/01_pepmlm/results/a5b1-20261112/arms/a5_ecto/pilot/sample_00000.json) · [65 条性质表](modules/02_triage/results/a5b1-stage2-20261112-final/candidate_review.csv) · [原 9 条 FASTA](modules/02_triage/config/a5b1_retained_candidates_20261114.fasta) |
| 结合模型和分数 | [置信度图](modules/03_structures/results/a5b1-stage3-20261112/local_subunit_calibrated/predictions/a5_ecto_s0_plddt.png) · [代表复合物 PDB](modules/04_docking/results/a5b1-candidate-robustness-20261117/representatives/candidate_01_best_contact_complex.pdb) · [9 条对接比较](modules/04_docking/results/a5b1-candidate-robustness-20261117/candidate_comparison.csv) |
| 为什么定选候选 1 | [24/27 次可比骨架占优](modules/05_controls/reports/a5b1_c01_shuffle_panel_20261121.md) · [0/374 对跨受体复现](modules/06_recurrence/reports/a5b1_c01_7nxd_recurrence_20261121.md)。比较共享原肽和受体，不能把 24/27 当作命中概率 |
| BindCraft 到底做了什么 | [序列与界面复核](modules/07_bindcraft/results/复核结论.md) · [对照实测方向与两法结果](modules/08_benchmarks/results/round2/判定结果.tsv) |

## 按流程找模块

01–02 负责生成和分流。03–06 对应原始结构筛选路线。07 是 BindCraft 复核，08 用外部对照比较两种方法。00 提供共用依赖，09 单列补充试跑。各模块首页都有代码、结果和完整归档入口。

| 模块 | 内容与关键结论 | 归档文件数 |
|---|---|---:|
| [00　共用代码与运行环境](modules/00_shared/) | 共用库、环境清单与历史记录。其他模块的脚本可能相互导入，这里提供恢复旧目录所需的源码底稿。 | 334 |
| [01　靶序列与 PepMLM 生成](modules/01_pepmlm/) | 按 10 个单链区段采样。80 次正式尝试中，15 次含非标准字符，得到 65 条不同的有效 15 肽。候选 1 来自 α5 胞外段。 | 259 |
| [02　性质筛选与候选分流](modules/02_triage/) | 65 条候选中有 27 条进入胞外池，首批取 9 条代表。候选 1 的编号来自 FASTA 顺序。 | 235 |
| [03　单亚基预测与三链试算](modules/03_structures/) | 9 条候选各预测两个种子。完整胞外三链双种子试算用的是原 3 号。候选 1 的单亚基模型静态图和指标保存在这里。 | 1,373 |
| [04　4WK2 对接与初始排名](modules/04_docking/) | 原 9 条在 4WK2 上共 432 个终点。候选 1 按四骨架中位分排第 5，无候选通过跨三骨架复现标准。 | 31,238 |
| [05　候选 1 与同组成打乱对照](modules/05_controls/) | 同组成打乱、端基及二硫键对照。新增 8 条打乱肽共 27 次可比骨架比较，候选 1 有 24 次分数较低。 | 14,867 |
| [06　7NXD 与跨受体姿态复核](modules/06_recurrence/) | 在 7NXD 上另取 72 个起点精修，66 个终点接触合格。在同一区域，7NXD 内 0/693 对、跨受体 0/374 对姿态同时达标。 | 700 |
| [07　BindCraft 固定序列复核](modules/07_bindcraft/) | 复核 65 条已有序列和可用坐标。只运行了序列与几何检查，肽链置信度来自已保存的 ColabFold 输出。 | 21 |
| [08　外部对照与两种方法比较](modules/08_benchmarks/) | 用 RGD、Vi、uPAR、CCN2 等对照检验姿态恢复和强弱判别能力。CCN2 文献端基条件下，原路线选 P2，几何复核在两套受体上方向相反。 | 25,581 |
| [09　PeptiVerse 补充探索](modules/09_supplement/) | 在公开对照上试跑序列回归，分别输入 α5 与 β1。该试跑未重排候选库，也没有生成候选 1 的实验亲和力。 | 7 |

## 克隆后快速核对

在仓库根目录运行以下命令，使用 Python 3.9 或更高版本的标准库即可，无需联网、模型权重或 GPU。

```shell
python tools/check_candidate.py
python tools/archive.py check
```

第一条从库内数据复算分流、置信度和排序，核对归档的复现统计。第二条逐文件检查 Git 中的原始资料副本及归档清单。若需要实际读取全部 PDB 或还原历史代码目录，请看[恢复说明](MAINTENANCE.md)。

**本批保存范围**　2026-12-15 建档，覆盖 47 个运行目录、4 个阶段快照及相关源码。Git 保留可直接浏览的代码、报告、表格、图和代表坐标。完整归档按 23 个包保存 74,615 份文件，未压缩约 31.46 GiB，下载约 1.46 GiB。[文件来源表](index/files.csv)与[归档校验表](index/archives.csv)可查原路径、大小和 SHA-256。模型权重、第三方安装环境等排除项见维护说明。

## 权限与引用

本仓库公开提供本批研究代码、候选序列、结果与归档。第三方模型、结构和软件的许可各有适用范围，详见[来源与许可](licenses/README.md)。新项目的未公开输入、内部记录及凭据请放在受控目录，避免随提交公开。
