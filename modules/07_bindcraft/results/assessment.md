# 现有 15 肽与 BindCraft 肽预设的适配性

本次复核沿用已归档的序列和 ColabFold 模型。所有模型的肽序列、链长度和 pLDDT 均与各自的 A3M 输入及既有结构记录交叉核对。

## 半胱氨酸组成

| 队列 | 条数 | 0 个 Cys | 1 个 Cys | 2 个 Cys | 3 个 Cys | 至少 1 个 Cys |
|---|---:|---:|---:|---:|---:|---:|
| 全部候选 | 65 | 31 | 19 | 12 | 3 | 34 |
| 胞外结构审阅池 | 27 | 7 | 12 | 6 | 2 | 20 |

官方三阶段肽预设指定省略 C，并开启强制排除。设计和 ProteinMPNN 的输入都会接收省略残基设置，代码还在 ProteinMPNN 序列去重和筛选前检查新生成的肽段，含有 C 的设计不会进入后续验证。此规则反映新序列的设计选择，不能说明存量含 C 肽无活性。 [设计预设](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/settings_advanced/peptide_3stage_multimer.json#L2-L3) · [MPNN 序列筛选](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/bindcraft.py#L177-L193) · [设计输入](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/functions/colabdesign_utils.py#L33-L38) · [MPNN 输入](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/functions/colabdesign_utils.py#L355-L365)

## 复合物中的肽链 pLDDT

| 已归档的模型 | 模型数 | 肽链均值范围（0–1） | 达到 0.80 的模型数 |
|---|---:|---:|---:|
| 原 1–9 号，分别与一个亚基建模 | 18 | 0.17554–0.43543 | 0 |
| 原 3 号，完整胞外异二聚体 | 2 | 0.17258–0.25949 | 0 |
| RGDNP，异二聚体头部参考 | 1 | 0.20118 | 0 |

每一行模型值取 scores JSON 中最后一条链的逐残基 pLDDT 均值，再除以 100。18 个单亚基模型来自 9 条肽各两个种子，完整胞外模型为原 3 号的两个种子，RGDNP 为同批紧凑推理设置下的一份头部参考。不同种子共享序列，不能视作独立样本。

0.80 取自官方 peptide_filters 的 Average_pLDDT，仅用于并排列示。官方按自身复合物重预测协议汇总模型指标，并另设游离结合肽预测、界面与能量等门槛。这里没有运行 BindCraft，也未测量游离肽的 Average_Binder_pLDDT；现有模型与官方协议的受体模板、模型和验证设置有别。已知 RGDNP 参考同样低于 0.80，资料不足以用这一数值判定项目肽是否结合。 [官方过滤配置](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/settings_filters/peptide_filters.json#L10-L13) · [复合物预测](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/functions/colabdesign_utils.py#L241-L269) · [游离肽预测](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/functions/colabdesign_utils.py#L310-L340)

复算命令为 `python check_existing_predictions.py`。逐候选、逐模型结果分别见 [序列组成](candidate_cysteines.csv) 和 [模型明细](archived_peptide_plddt.csv)。
