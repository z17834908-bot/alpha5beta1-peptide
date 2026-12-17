# 03　单亚基预测与三链试算

[项目首页](../../README.md) · [复原说明](../../MAINTENANCE.md) · [上一模块](../02_triage/) · [下一模块](../04_docking/)

9 条候选各预测两个种子。完整胞外三链双种子试算用的是原 3 号。候选 1 的单亚基模型静态图和指标保存在这里。

[代码](code/) · [阶段快照](snapshot/) · [结果](results/) · [报告](reports/) · [测试](tests/) · [全量文件清单](manifest/)

## 从这里开始

| 文件 | 阅读重点 |
|---|---|
| [单亚基入口](code/run_a5b1_subunit_screen.py) | 受体胞外链与肽 |
| [界面计算](code/src/peptide_design/structures/interfaces.py) | 接触、重叠与置信度 |
| [18 个正式模型](results/a5b1-stage3-20261112/reports/model_metrics.csv) | 不含早期诊断模型 |
| [候选 1 原图和坐标](results/a5b1-stage3-20261112/local_subunit_calibrated/predictions) | pLDDT、PAE、两个种子的坐标与分数 |
| [三链复跑记录](reports/a5b1_full_local_rerun_report_20261113.md) | 原 3 号试算 |
| [三链分析](results/a5b1-memory-rerun-20261112/full_structure_review.json) | 归档判据及分数 |

![候选 1 的 α5 单亚基复合物预测误差图](results/a5b1-stage3-20261112/local_subunit_calibrated/predictions/a5_ecto_s0_pae.png)

*最右和最下方的窄带对应肽与受体的跨链误差，两个预测均不足以确定位点。*

## 原始记录与恢复

| 原始包 | 内容 | 文件数 | 下载大小 |
|---|---|---:|---:|
| [snapshot](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/03_structures-snapshot.tar.zst) · [清单](manifest/snapshot.csv) | 保留的原始阶段代码包与参考结果 | 606 | 120.57 MiB |
| [subunit](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/03_structures-subunit.tar.zst) · [清单](manifest/subunit.csv) | 单亚基模型、分数、MSA 与诊断 | 536 | 145.33 MiB |
| [trimer](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/03_structures-trimer.tar.zst) · [清单](manifest/trimer.csv) | 三链试算及资源记录 | 231 | 69.45 MiB |

上述压缩包可从公开的 GitHub Release 下载。普通 Git 克隆不含附件。下载后放入本模块的 `archive/`，或按[恢复说明](../../MAINTENANCE.md)指定下载目录。

在仓库根目录运行以下命令，目标须为新目录。单模块按原路径恢复该组文件，运行依赖其他阶段的历史脚本时参见[维护说明](../../MAINTENANCE.md)。

```shell
python tools/archive.py restore --module 03 --dest restored/03
```

跨模块共用的原始 `Script` 代码在 [00 共用模块](../00_shared/)，归档既有脚本中的路径和导入关系按当时布局保存。
