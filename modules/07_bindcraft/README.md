# 07　BindCraft 固定序列复核

[项目首页](../../README.md) · [复原说明](../../MAINTENANCE.md) · [上一模块](../06_recurrence/) · [下一模块](../08_benchmarks/)

复核 65 条已有序列和可用坐标。只运行了序列与几何检查，肽链置信度来自已保存的 ColabFold 输出。

[代码](code/) · [结果](results/) · [全量文件清单](manifest/)

## 从这里开始

| 文件 | 阅读重点 |
|---|---|
| [固定序列审阅](code/sequence/review_library.py) | 不替换原有序列 |
| [归档置信度复算](code/check_existing_predictions.py) | 取肽链平均值 |
| [几何检查](code/geometry/run_geometry.py) | 4 Å 接触与 2.4 Å 重原子重叠 |
| [序列复核表](results/现有65条候选复核.csv) | 65 条候选和历史身份 |
| [界面复核表](results/geometry/geometry.csv) | 已有模型与实验结构参照 |
| [范围说明](results/复核结论.md) | 没有对本库运行完整从头设计与 PyRosetta 终筛 |

本模块的原始函数及许可证随归档保存。后续的 2.5 Å Cα 碰撞判据用于[外部对照](../08_benchmarks/)，与此处归档预测复核中的 2.4 Å 重原子对不同。

## 原始记录与恢复

| 原始包 | 内容 | 文件数 | 下载大小 |
|---|---|---:|---:|
| [audit](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/07_bindcraft-audit.tar.zst) · [清单](manifest/audit.csv) | 序列、模型及界面复核原目录 | 21 | 0.04 MiB |

上述压缩包可从公开的 GitHub Release 下载。普通 Git 克隆不含附件。下载后放入本模块的 `archive/`，或按[恢复说明](../../MAINTENANCE.md)指定下载目录。

在仓库根目录运行以下命令，目标须为新目录。单模块按原路径恢复该组文件，运行依赖其他阶段的历史脚本时参见[维护说明](../../MAINTENANCE.md)。

```shell
python tools/archive.py restore --module 07 --dest restored/07
```

跨模块共用的原始 `Script` 代码在 [00 共用模块](../00_shared/)，归档既有脚本中的路径和导入关系按当时布局保存。
