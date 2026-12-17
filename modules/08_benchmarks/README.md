# 08　外部对照与两种方法比较

[项目首页](../../README.md) · [复原说明](../../MAINTENANCE.md) · [上一模块](../07_bindcraft/) · [下一模块](../09_supplement/)

用 RGD、Vi、uPAR、CCN2 等对照检验姿态恢复和强弱判别能力。CCN2 文献端基条件下，原路线选 P2，几何复核在两套受体上方向相反。

[代码](code/) · [参数](config/) · [结果](results/) · [报告](reports/) · [全量文件清单](manifest/)

## 从这里开始

| 文件 | 阅读重点 |
|---|---|
| [阳性恢复](reports/a5b1_recovery_repair_20261122.md) | 区分已知起点保持与独立找回 |
| [外部配对入口](code/run_a5b1_external_pair.py) | 保留旧目录中尚未纳入版本控制的脚本 |
| [预选姿态复核](results/geometry_results.csv) | 首批 48 个 uPAR 姿态 |
| [固定评分规则](results/round2/calibration/scoring_lock.md) | 统计全部预定终点并允许弃权 |
| [同集计分](code/round2/calibration/score_same_set.py) | 同批坐标上的两种评分方法 |
| [对照判定表](results/round2/判定结果.tsv) | 区分校准、游离端与文献端基 |
| [第二轮报告](results/第二轮实证结论.md) | 竞争强弱不直接给出解离常数 |

## 原始记录与恢复

| 原始包 | 内容 | 文件数 | 下载大小 |
|---|---|---:|---:|
| [fixed](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/08_benchmarks-fixed.tar.zst) · [清单](manifest/fixed.csv) | 外部配对、控制实验与两种方法同集比较 | 6,037 | 188.97 MiB |
| [recovery](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/08_benchmarks-recovery.tar.zst) · [清单](manifest/recovery.csv) | 姿态恢复、修正和非 RGD 复核 | 7,589 | 236.49 MiB |
| [rgd](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/08_benchmarks-rgd.tar.zst) · [清单](manifest/rgd.csv) | 已知基序采样和水合等校准 | 4,084 | 98.80 MiB |
| [vi](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/08_benchmarks-vi.tar.zst) · [清单](manifest/vi.csv) | Vi 原肽和突变对照 | 7,871 | 77.18 MiB |

上述压缩包可从公开的 GitHub Release 下载。普通 Git 克隆不含附件。下载后放入本模块的 `archive/`，或按[恢复说明](../../MAINTENANCE.md)指定下载目录。

在仓库根目录运行以下命令，目标须为新目录。单模块按原路径恢复该组文件，运行依赖其他阶段的历史脚本时参见[维护说明](../../MAINTENANCE.md)。

```shell
python tools/archive.py restore --module 08 --dest restored/08
```

跨模块共用的原始 `Script` 代码在 [00 共用模块](../00_shared/)，归档既有脚本中的路径和导入关系按当时布局保存。
