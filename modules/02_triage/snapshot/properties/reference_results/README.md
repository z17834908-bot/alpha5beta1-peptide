# α5β1 第二轮：序列性质与实验可达性筛选

执行时间：2026-11-12T01:08:31.622413+08:00。协议：`a5b1-stage2-exploratory-20261112-v1`。

核对首轮 80 次正式尝试，审阅 65 条合法输出、65 个独立身份。原有 15 次无效输出未纳入性质计算，方法例未混入。

本轮完成理化描述符、低复杂度/重复、合成化学提示、实验可达性分流及阈值敏感性审阅。
所有输入保留；hold 是暂缓推进，不代表无活性或永久淘汰。来源区段不等于已预测结合位点。

## 结果分流

| 去向 | 条数 |
|---|---:|
| 可进入胞外结构审阅池 | 27 |
| 全亚基条件储备（位点待确认） | 12 |
| 性质风险暂缓 | 16 |
| 胞内递送/验证体系待解决 | 10 |

## 进入后续审阅的代表

每个分支最多 2 条；在无性质暂缓标记的分支内按 PPL 选择，并避免逐位一致率 ≥0.8 的直接近重复。
不强制凑满配额，不跨分支比较 PPL，不用风险标记数构造综合分。含 Cys 的代表仍须确认游离巯基、氧化和批间化学一致性。

| 队列 | 分支 | 序列 | 分支内PPL名次 | 净电荷 pH7.4 | GRAVY | Cys数 |
|---|---|---|---:|---:|---:|---:|
| 胞外优先审阅 | a5_ecto | `RCRRDLKRGLQAACT` | 1 | 3.51 | -0.92 | 2 |
| 胞外优先审阅 | a5_ecto | `RCRDDLSAGLQAGCD` | 2 | -1.49 | -0.56 | 2 |
| 胞外优先审阅 | a5_head | `GRRVSKLRERLAGDK` | 1 | 3.55 | -1.39 | 0 |
| 胞外优先审阅 | a5_head | `ARRPSKLLEGLACKK` | 2 | 3.58 | -0.63 | 1 |
| 胞外优先审阅 | a5_nonhead_ecto | `AQHGLYSALLLAGCD` | 1 | -1.38 | 0.67 | 1 |
| 胞外优先审阅 | a5_nonhead_ecto | `DDRKDYSAGLYAACK` | 2 | -0.48 | -0.99 | 1 |
| 胞外优先审阅 | b1_ecto | `GGRPGYRARGHHGPC` | 1 | 2.60 | -1.47 | 1 |
| 胞外优先审阅 | b1_nonhead_ecto | `AGVGVYKRARHACAT` | 1 | 2.61 | -0.05 | 1 |
| 胞外优先审阅 | b1_nonhead_ecto | `AVTPEYKRRRQAHAC` | 2 | 2.62 | -1.27 | 1 |
| 全亚基条件储备 | a5_mature | `KSTPLGLAAKLLAGL` | 2 | 1.55 | 0.85 | 0 |
| 全亚基条件储备 | a5_mature | `QTTGPLSSAKLAAGL` | 4 | 0.55 | 0.27 | 0 |
| 全亚基条件储备 | b1_mature | `KTTDEYKLKGGGAID` | 1 | -0.45 | -1.07 | 0 |
| 全亚基条件储备 | b1_mature | `CRTDDLKGLGKQGIC` | 2 | 0.50 | -0.51 | 2 |

胞外代表中 8/9 条含 Cys。需先定义并验证线性还原态或其他化学形式，否则同一氨基酸序列可能以不同化学物种进入测定；不能直接把本队列当成采购清单。

β1 head 分支是否进入队列以逐条记录为准，低 PPL 不会豁免低复杂度审阅。

## 规则及证据边界

这些数值是本轮分析者设定的探索性管理阈值，在本次计算前冻结；不是既有预注册阈值，也不是经实验验证的生物学合格线。
阈值不追溯改变首轮格式筛选结果。阈值敏感性见 `sensitivity_summary.csv` 和每条候选的 `sensitivity_candidates.csv`。

| 暂缓标记 | 明确比较规则 |
|---|---|
| 低组成熵 | Shannon bits < 2.5 |
| 单残基富集 | 最大单残基比例 > 0.4 |
| 连续重复 | 最长同残基串 ≥ 4 |
| 疏水残基富集 | AVILMFWY 比例 > 0.6 |
| 平均疏水性偏高 | Kyte–Doolittle GRAVY > 1.0 |
| 净电荷绝对值偏大 | abs(电荷 pH7.4) > 5.0 |

质量按游离 N/C 端、线性、还原、标准 L 肽计算；同时报告平均与单同位素质量。盐、反离子和氧化/成环不计入。
净电荷采用 Biopython/Bjellqvist 的可电离基团模型，包含端基；pI 在 0–14 范围二分查找。溶剂、盐度、端基修饰和局部环境可改变实测值。
Cys 只作化学风险提示，偶数 Cys 不等于已经形成分子内二硫键；任何成环/端基改变必须另建化学身份并重算。
GRAVY、局部窗口疏水性和组成熵仅是描述符。未用蛋白不稳定指数作为 15 aa 肽半衰期或合成排除依据。

## 敏感性与未完成项目

- base：胞外可推进池 27 条；全亚基条件储备 12 条；胞外代表 9 条。
- more_permissive：胞外可推进池 31 条；全亚基条件储备 19 条；胞外代表 11 条。
- more_conservative：胞外可推进池 15 条；全亚基条件储备 4 条；胞外代表 7 条。

严格与宽松阈值下的去向会变化；本轮代表是计算审阅队列，不是实验合成推荐或确定命中。
溶解度、聚集、毒性、溶血、亲和力、选择性、复合物结构、受体激活和 HUVEC 功能未计算或未测；JSON 为 null，CSV 为 NA。
低 PPL 不是 KD。全亚基输出可能涉及跨膜/胞内区；没有位点证据前不能认定胞外可达。胞内尾来源单列保留。
单链生成无法建立完整 α5β1 界面、糖基化、离子依赖、构象状态、配体竞争或激动/拮抗结论。
后续先验收保留 α5 与 β1 背景的结构流程，再评估肽界面、遮挡及跨种子一致性；不要为了显存静默截短受体。
合成前还需确认端基/纯度、含 Cys 的化学状态、对照肽、受体及实验体系和实际报价；本轮没有生成未经询价的费用数字。

## 文件

- `candidate_review.csv/jsonl`：全部候选、来源、性质、标记、去向及代表选择。
- `primary_structure_review.csv/fasta`：胞外优先审阅代表；`conditional_site_reserve.csv/fasta`：全亚基条件储备代表。
- `review_holds.csv`：全部暂缓候选及理由；`arm_summary.csv`：各分支计数。
- `position_identity_matrix.csv`、`near_duplicate_pairs.csv`：全池多样性记录。
- `protocol.json`、`INPUT_RECEIPTS.json`、`audit.json`、`summary.json`：规则、输入哈希、完整性与运行环境。

## 方法来源

项目方法顺序依据本地三人协作手册步骤 5；本轮阈值由分析者明确设定。
- [Biopython ProtParam 1.85](https://biopython.org/docs/1.85/api/Bio.SeqUtils.ProtParam.html)
- [Biopython IsoelectricPoint 1.85](https://biopython.org/docs/1.85/api/Bio.SeqUtils.IsoelectricPoint.html)
