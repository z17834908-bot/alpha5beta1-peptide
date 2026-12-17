# 05　候选 1 与同组成打乱对照

[项目首页](../../README.md) · [复原说明](../../MAINTENANCE.md) · [上一模块](../04_docking/) · [下一模块](../06_recurrence/)

同组成打乱、端基及二硫键对照。新增 8 条打乱肽共 27 次可比骨架比较，候选 1 有 24 次分数较低。

[代码](code/) · [参数](config/) · [结果](results/) · [报告](reports/) · [全量文件清单](manifest/)

## 从这里开始

| 文件 | 阅读重点 |
|---|---|
| [原肽化学形式](reports/a5b1_c01_chemical_form_20261121.md) | 游离端、还原单体，两个 Cys |
| [配对构建](code/probe_a5b1_candidate_forms.py) | 同组成、端基和氧化态比较 |
| [打乱设计](config/a5b1_c01_shuffle_panel_20261121.json) | 固定端点和 Cys 位置 |
| [面板统计](code/summarize_a5b1_c01_shuffle_panel.py) | 按骨架取合格最低分 |
| [结果表](reports/a5b1_c01_shuffle_panel_20261121.md) | 原有打乱肽单列，24/27 仅含新增 8 条 |
| [原始分数](reports/a5b1_c01_shuffle_panel_20261121.json) | 区分纯蛋白和允许糖接触的口径 |
| [配对结构](results/a5b1-candidate-diagnostics-20261121) | 示例坐标。全部形态及起点在 forms 包中 |

## 原始记录与恢复

| 原始包 | 内容 | 文件数 | 下载大小 |
|---|---|---:|---:|
| [forms](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/05_controls-forms.tar.zst) · [清单](manifest/forms.csv) | 原序列、封端、打乱、闭环等化学形式 | 11,846 | 121.59 MiB |
| [shuffles](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/05_controls-shuffles.tar.zst) · [清单](manifest/shuffles.csv) | 8 条新增打乱肽的批量结果 | 3,021 | 32.10 MiB |

上述压缩包可从公开的 GitHub Release 下载。普通 Git 克隆不含附件。下载后放入本模块的 `archive/`，或按[恢复说明](../../MAINTENANCE.md)指定下载目录。

在仓库根目录运行以下命令，目标须为新目录。单模块按原路径恢复该组文件，运行依赖其他阶段的历史脚本时参见[维护说明](../../MAINTENANCE.md)。

```shell
python tools/archive.py restore --module 05 --dest restored/05
```

跨模块共用的原始 `Script` 代码在 [00 共用模块](../00_shared/)，归档既有脚本中的路径和导入关系按当时布局保存。
