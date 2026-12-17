# 02　性质筛选与候选分流

[项目首页](../../README.md) · [复原说明](../../MAINTENANCE.md) · [上一模块](../01_pepmlm/) · [下一模块](../03_structures/)

65 条候选中有 27 条进入胞外池，首批取 9 条代表。候选 1 的编号来自 FASTA 顺序。

[代码](code/) · [阶段快照](snapshot/) · [参数](config/) · [结果](results/) · [报告](reports/) · [测试](tests/) · [全量文件清单](manifest/)

## 从这里开始

| 文件 | 阅读重点 |
|---|---|
| [分流阈值](config/a5b1_stage2_review_20261112.json) | 保留原始探索阈值和敏感性设置 |
| [分流脚本](code/screen_a5b1_stage2.py) | 性质与可达性审阅 |
| [性质计算](code/src/peptide_design/properties.py) | 电荷、疏水性、组成和逐位一致率 |
| [65 条明细](results/a5b1-stage2-20261112-final/candidate_review.csv) | 以 final 为正式结果，初稿只归档 |
| [原 9 条](config/a5b1_retained_candidates_20261114.fasta) | 原编号锚点 |
| [储备序列](reports/a5b1_reserve_queue_20261121.csv) | 另有 4 条胞外储备接受深入复核 |

## 原始记录与恢复

| 原始包 | 内容 | 文件数 | 下载大小 |
|---|---|---:|---:|
| [review](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/02_triage-review.tar.zst) · [清单](manifest/review.csv) | 初版与最终版分流结果 | 34 | 0.04 MiB |
| [snapshot](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/02_triage-snapshot.tar.zst) · [清单](manifest/snapshot.csv) | 保留的原始阶段代码包与参考结果 | 201 | 0.12 MiB |

上述压缩包可从公开的 GitHub Release 下载。普通 Git 克隆不含附件。下载后放入本模块的 `archive/`，或按[恢复说明](../../MAINTENANCE.md)指定下载目录。

在仓库根目录运行以下命令，目标须为新目录。单模块按原路径恢复该组文件，运行依赖其他阶段的历史脚本时参见[维护说明](../../MAINTENANCE.md)。

```shell
python tools/archive.py restore --module 02 --dest restored/02
```

跨模块共用的原始 `Script` 代码在 [00 共用模块](../00_shared/)，归档既有脚本中的路径和导入关系按当时布局保存。
