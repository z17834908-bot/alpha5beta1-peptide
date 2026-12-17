# 09　PeptiVerse 补充探索

[项目首页](../../README.md) · [复原说明](../../MAINTENANCE.md) · [上一模块](../08_benchmarks/)

在公开对照上试跑序列回归，分别输入 α5 与 β1。该试跑未重排候选库，也没有生成候选 1 的实验亲和力。

[代码](code/) · [结果](results/) · [全量文件清单](manifest/)

## 从这里开始

| 文件 | 阅读重点 |
|---|---|
| [事前规则](results/PeptiVerse试跑规则.md) | 仅公开实验肽 |
| [输入](results/inputs.json) | 单条受体与化学形式 |
| [接口脚本](code/run_peptiverse.py) | 会发起远程请求，不要自动提交新候选 |
| [统计脚本](code/summarize.py) | 对照比较 |
| [逐肽分数](results/逐肽分数.tsv) | 回顾性试跑 |
| [结果解读](results/结果与采购判断.md) | 后续建议与已完成工作分开 |

## 原始记录与恢复

| 原始包 | 内容 | 文件数 | 下载大小 |
|---|---|---:|---:|
| [trial](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/download/archive-20261215/09_supplement-trial.tar.zst) · [清单](manifest/trial.csv) | 公开肽试跑的输入、代码和结果 | 7 | 0.01 MiB |

上述压缩包可从公开的 GitHub Release 下载。普通 Git 克隆不含附件。下载后放入本模块的 `archive/`，或按[恢复说明](../../MAINTENANCE.md)指定下载目录。

在仓库根目录运行以下命令，目标须为新目录。单模块按原路径恢复该组文件，运行依赖其他阶段的历史脚本时参见[维护说明](../../MAINTENANCE.md)。

```shell
python tools/archive.py restore --module 09 --dest restored/09
```
