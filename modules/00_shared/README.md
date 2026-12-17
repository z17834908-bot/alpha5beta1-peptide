# 00　共用代码与运行环境

[项目首页](../../README.md) · [复原说明](../../MAINTENANCE.md) · [下一模块](../01_pepmlm/)

共用库、环境清单与历史记录。其他模块的脚本可能相互导入，这里提供恢复旧目录所需的源码底稿。

[代码](code/) · [参数](config/) · [结果](results/) · [报告](reports/) · [测试](tests/) · [全量文件清单](manifest/)

## 从这里开始

| 文件 | 阅读重点 |
|---|---|
| [共用包](code/src/peptide_design) | 状态、候选身份、化学表示和数据结构 |
| [依赖与环境](environments) | 区分生成、结构和核心环境 |
| [环境检查](launchers) | 原平台脚本，运行前检查路径 |
| [记录模板](templates) | TEST_ONLY 是样例，不是测定结果 |
| [历史总览](reports/a5b1_screening_core.md) | 11 月的审阅记录，最新定选以仓库首页为准 |

## 原始记录与恢复

| 原始包 | 内容 | 文件数 | 下载大小 |
|---|---|---:|---:|
| [notes](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/00_shared-notes.tar.zst) · [清单](manifest/notes.csv) | 诊断与重启记录 | 32 | 0.05 MiB |
| [source](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/00_shared-source.tar.zst) · [清单](manifest/source.csv) | 原 Script 源码、报告、测试与环境文件 | 290 | 0.66 MiB |
| [support](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/00_shared-support.tar.zst) · [清单](manifest/support.csv) | 两个机器清单及 10 个原整理脚本 | 12 | 0.03 MiB |

上述压缩包可从公开的 GitHub Release 下载。普通 Git 克隆不含附件。下载后放入本模块的 `archive/`，或按[恢复说明](../../MAINTENANCE.md)指定下载目录。

在仓库根目录运行以下命令，目标须为新目录。单模块按原路径恢复该组文件，运行依赖其他阶段的历史脚本时参见[维护说明](../../MAINTENANCE.md)。

```shell
python tools/archive.py restore --module 00 --dest restored/00
```
