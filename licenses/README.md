# 代码、结构与模型来源

[研究首页](../README.md) · [通用工作流](../docs/03_通用候选肽生成与筛选工作流.md)

本仓库保存项目代码、历史计算记录与整理材料。各项第三方资料保留各自的署名、引用和许可要求。公开访问不代表全部内容适用同一许可，仓库没有为第三方模型或软件授予新的使用权。

## 代码与计算输入

| 来源 | 在本项目中的用途 | 许可和出处 |
| --- | --- | --- |
| Script | 研究工具和脚本 | [随代码保存的 MIT 许可](Script-LICENSE.txt) |
| BindCraft | 已有序列与坐标的复核函数 | [MIT 许可](BindCraft-LICENSE.txt) · [上游函数](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/functions/biopython_utils.py) |
| HADDOCK3 2026.10.1 | 局部精修与打分。第 04、06、08 模块和相关原始包中的运行输入包含上游脚本片段，如 `flexref.cns` | [从本次安装源包复制的 Apache 2.0 许可](HADDOCK3-LICENSE.txt) · [上游仓库](https://github.com/haddocking/haddock3) |

部分精修输入由上游模板填入本项目参数或作局部调整，保留了上游版权声明。历史输入和日志仅记录当时的计算。运行所需的 CNS 软件、模型权重等须自行按原提供方条件取得。重新分发归档资料时请随附相关许可及来源。

## 模型和数据

- 生成模型为 [TianlaiChen/PepMLM-650M](https://huggingface.co/TianlaiChen/PepMLM-650M)。下载使用的模型卡见[本地快照](../modules/01_pepmlm/snapshot/generation/records/model_README.md)。卡片标注 MIT，也保留了 `extra_gated_fields`，涉及论文署名、发表前共享序列和关联数据、不申请相关序列专利及仅限非商业使用。2026-12-17 核对时，[模型元数据](https://huggingface.co/api/models/TianlaiChen/PepMLM-650M)返回 `gated: false`。这些信息无法说明使用者是否另行接受过具体协议。后续发表、再分发或商业使用前请查阅实际取得该版本时的约定。
- 人源序列与区段来自 UniProt Consortium 的 [ITGA5，P08648](https://www.uniprot.org/uniprotkb/P08648/entry) 和 [ITGB1，P05556](https://www.uniprot.org/uniprotkb/P05556/entry)。本项目提取了若干区段，保留登录号、起止位置和原始输入来源。参见 [UniProt 使用许可](https://www.uniprot.org/help/license)。
- 实验结构来自 wwPDB，通过 RCSB PDB 获取，包括 [4WK2](https://www.rcsb.org/structure/4WK2)、[7NXD](https://www.rcsb.org/structure/7NXD)、[7NWL](https://www.rcsb.org/structure/7NWL)、[3VI4](https://www.rcsb.org/structure/3VI4)。模型预测结果、经过处理的对接受体及计算生成的候选姿态均应区别于原始实验结构。
- 序列比对、ColabFold 输出、外部对照及文献依据见[案例方法和引用](../docs/01_α5β1候选1_干实验设计与筛选流程.md)和[外部复核模块](../modules/08_benchmarks/)。
