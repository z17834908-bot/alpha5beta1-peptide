# 04　4WK2 对接与初始排名

[项目首页](../../README.md) · [复原说明](../../MAINTENANCE.md) · [上一模块](../03_structures/) · [下一模块](../05_controls/)

原 9 条在 4WK2 上共 432 个终点。候选 1 按四骨架中位分排第 5，无候选通过跨三骨架复现标准。

[代码](code/) · [参数](config/) · [结果](results/) · [报告](reports/) · [测试](tests/) · [全量文件清单](manifest/)

## 从这里开始

| 文件 | 阅读重点 |
|---|---|
| [首次探索](code/a5b1_candidate_explore.py) | 108 个起点 |
| [扩大采样](code/a5b1_candidate_robustness.py) | 新增 324 个并复用 108 个 |
| [9 肽结果](results/a5b1-candidate-robustness-20261117/candidate_comparison.csv) | 每条 48 个终点 |
| [候选 1 代表复合物](results/a5b1-candidate-robustness-20261117/representatives/candidate_01_best_contact_complex.pdb) | 计算结构，在分子查看器中打开 |
| [接触与分项](results/a5b1-candidate-robustness-20261117/representatives/candidate_01_best_contacts.json) | 6 对蛋白、4 对糖接触，只描述这个姿态 |
| [聚类与结果解释](reports/a5b1_candidate_robustness_report_20261117.md) | 旧排名不代表实测亲和力 |

## 原始记录与恢复

| 原始包 | 内容 | 文件数 | 下载大小 |
|---|---|---:|---:|
| [candidates](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/04_docking-candidates.tar.zst) · [清单](manifest/candidates.csv) | 原 9 肽探索和扩大采样 | 8,140 | 71.01 MiB |
| [references](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/04_docking-references.tar.zst) · [清单](manifest/references.csv) | 参考校准与金属几何 | 5,413 | 162.59 MiB |
| [sampling](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/04_docking-sampling.tar.zst) · [清单](manifest/sampling.csv) | 覆盖修正、起点及排序诊断 | 17,685 | 142.69 MiB |

上述压缩包可从公开的 GitHub Release 下载。普通 Git 克隆不含附件。下载后放入本模块的 `archive/`，或按[恢复说明](../../MAINTENANCE.md)指定下载目录。

在仓库根目录运行以下命令，目标须为新目录。单模块按原路径恢复该组文件，运行依赖其他阶段的历史脚本时参见[维护说明](../../MAINTENANCE.md)。

```shell
python tools/archive.py restore --module 04 --dest restored/04
```

跨模块共用的原始 `Script` 代码在 [00 共用模块](../00_shared/)，归档既有脚本中的路径和导入关系按当时布局保存。
