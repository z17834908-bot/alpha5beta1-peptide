# 01　靶序列与 PepMLM 生成

[项目首页](../../README.md) · [复原说明](../../MAINTENANCE.md) · [上一模块](../00_shared/) · [下一模块](../02_triage/)

按 10 个单链区段采样。80 次正式尝试中，15 次含非标准字符，得到 65 条不同的有效 15 肽。候选 1 来自 α5 胞外段。

[代码](code/) · [阶段快照](snapshot/) · [结果](results/) · [报告](reports/) · [参考资料](references/) · [测试](tests/) · [全量文件清单](manifest/)

## 从这里开始

| 文件 | 阅读重点 |
|---|---|
| [靶序列目录](snapshot/generation/shared/inputs_20261106/sequences) | 10 个正式区段，另含来源核对序列 |
| [批次与参数](results/a5b1-20261112/campaign_manifest.json) | 正式输入清单 |
| [生成入口](snapshot/generation/scripts/run_a5b1_pepmlm_campaign.py) | 按分支调度 |
| [掩码采样](snapshot/generation/shared/code/src/peptide_design/generators/pepmlm.py) | top-k 及伪困惑度 |
| [候选 1 原始样本](results/a5b1-20261112/arms/a5_ecto/pilot/sample_00000.json) | 种子 31000，PPL 7.9641 |
| [有效候选表](results/a5b1-20261112/reports/candidates.csv) | 65 条及来源分支 |
| [无效尝试](results/a5b1-20261112/reports/invalid_outputs.csv) | 15 次均含 X |

## 原始记录与恢复

| 原始包 | 内容 | 文件数 | 下载大小 |
|---|---|---:|---:|
| [generation](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/01_pepmlm-generation.tar.zst) · [清单](manifest/generation.csv) | 逐样本、分支配置、生成事件与报告 | 206 | 0.05 MiB |
| [snapshot](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/01_pepmlm-snapshot.tar.zst) · [清单](manifest/snapshot.csv) | 保留的原始阶段代码包与参考结果 | 53 | 0.10 MiB |

上述压缩包可从公开的 GitHub Release 下载。普通 Git 克隆不含附件。下载后放入本模块的 `archive/`，或按[恢复说明](../../MAINTENANCE.md)指定下载目录。

在仓库根目录运行以下命令，目标须为新目录。单模块按原路径恢复该组文件，运行依赖其他阶段的历史脚本时参见[维护说明](../../MAINTENANCE.md)。

```shell
python tools/archive.py restore --module 01 --dest restored/01
```

跨模块共用的原始 `Script` 代码在 [00 共用模块](../00_shared/)，归档既有脚本中的路径和导入关系按当时布局保存。
