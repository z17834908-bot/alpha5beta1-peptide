# 06　7NXD 与跨受体姿态复核

[项目首页](../../README.md) · [复原说明](../../MAINTENANCE.md) · [上一模块](../05_controls/) · [下一模块](../07_bindcraft/)

在 7NXD 上另取 72 个起点精修，66 个终点接触合格。在同一区域，7NXD 内 0/693 对、跨受体 0/374 对姿态同时达标。

[代码](code/) · [参数](config/) · [结果](results/) · [报告](reports/) · [测试](tests/) · [全量文件清单](manifest/)

## 从这里开始

| 文件 | 阅读重点 |
|---|---|
| [受体编号映射](results/a5b1-7nxd-chemistry-recheck-20261119/bundle/residue_mapping.json) | 跨结构使用同源受体编号 |
| [搜索](code/run_c01_7nxd_recurrence.py) | 3 个区域、4 种骨架、3 个随机种子 |
| [比较](code/evaluate_c01_7nxd_recurrence.py) | 主链 RMSD ≤ 4 Å 且蛋白接触 Jaccard ≥ 0.30 |
| [坐标与分数](results/a5b1-c01-7nxd-recurrence-20261121/results.json) | 原历史路径，配合 c01 压缩包读取 |
| [最近的两个姿态](results/a5b1-c01-7nxd-recurrence-20261121/jobs) | Git 仅展示两例，归档含全部 72 份 |
| [复现报告](reports/a5b1_c01_7nxd_recurrence_20261121.md) | 4.59 Å 的最近一对仍超出 4 Å |
| [逐姿态接触](reports/a5b1_c01_7nxd_recurrence_20261121.json) | 含 198 和 176 两组跨受体比较汇总 |

## 原始记录与恢复

| 原始包 | 内容 | 文件数 | 下载大小 |
|---|---|---:|---:|
| [c01](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/06_recurrence-c01.tar.zst) · [清单](manifest/c01.csv) | 候选 1 的全部 7NXD 任务和坐标 | 509 | 23.43 MiB |
| [receptor](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/06_recurrence-receptor.tar.zst) · [清单](manifest/receptor.csv) | 受体准备、拓扑和化学核对 | 191 | 5.13 MiB |

上述压缩包可从公开的 GitHub Release 下载。普通 Git 克隆不含附件。下载后放入本模块的 `archive/`，或按[恢复说明](../../MAINTENANCE.md)指定下载目录。

在仓库根目录运行以下命令，目标须为新目录。单模块按原路径恢复该组文件，运行依赖其他阶段的历史脚本时参见[维护说明](../../MAINTENANCE.md)。

```shell
python tools/archive.py restore --module 06 --dest restored/06
```

跨模块共用的原始 `Script` 代码在 [00 共用模块](../00_shared/)，归档既有脚本中的路径和导入关系按当时布局保存。
