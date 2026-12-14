# 肽实验记录模板使用指南

> 空白模板只包含列名和验证规则，不含实验结果。示例文件的每行都是 `METHOD DEMO — NOT EXPERIMENTAL DATA`，不得当作研究数据。

## 文件

- `templates/peptide_assay_template.xlsx`：含空白样品表、实验表、完整字段字典和状态说明。
- `templates/peptide_assay_template_samples.csv`：样品登记空模板，仅含表头。
- `templates/peptide_assay_template_measurements.csv`：实验测量空模板，仅含表头。
- 文件名含 `TEST_ONLY` 的CSV/XLSX：仅用于检查填写和导入流程。

## 行和ID

样品表一行对应一个样品/合成批次；同一候选的不同批次使用不同 `sample_id`。实验表一行对应一个终点、条件和重复；`bio_rep` 与 `tech_rep`可同时填写。`assay_id`标识实验批次/运行，`condition_id`标识具体实验条件。候选和轮次必须能在项目记录中找到。

## 结果状态与缺失值

| result_status | 填写规则 |
| --- | --- |
| `measured` | 有数值测量；填写 `raw_value` 与 `raw_unit`。 |
| `negative` | 按实验判定规则为阴性，但仍保留实测数值；不等于未检出。 |
| `not_detected` | 没有可报告信号；数值留空、`censoring=not_detected`，填写检测限。不得写0。 |
| `below_detection` | 低于检测/定量下限；用 `less_than` 或 `below_detection` 并保留界限。 |
| `above_range` | 超出仪器/拟合上限；用 `greater_than` 或 `above_range` 并保留界限。 |
| `failed` | 检测失败；数值留空、`qc_status=failed`并说明原因。 |
| `missing` | 预期数据缺失；数值留空并说明原因。 |
| `pending` | 结果尚未返回；数值留空、`qc_status=pending`。 |

原始值和原始单位必须保留。SPR KD在T22导入时才转换成模式规定的M单位；模板本身不做单位换算。原始文件填相对数据根目录的POSIX路径，使用 `/`。

## 样品登记字段

| 字段 | 中文列名 | 必填 | 类型 | 单位/可选值 | 含义 |
| --- | --- | --- | --- | --- | --- |
| `schema_version` | 模式版本 | 是 | integer |  | 固定为1。 |
| `project_id` | 项目ID | 是 | text |  | 对应项目档案中的project_id。 |
| `round_id` | 轮次ID | 是 | text |  | 样品所属设计轮次；测试样例使用round_test。 |
| `candidate_id` | 候选ID | 是 | text |  | 必须对应候选登记表中的稳定candidate_id。 |
| `sample_id` | 样品ID | 是 | text |  | 本次合成/收到的具体样品唯一ID；同一候选可有多个样品。 |
| `synthesis_batch` | 合成批次 | 是 | text |  | 肽样品的合成批次或供应商批号。 |
| `sample_lot` | 样品分装号 | 否 | text |  | 合成批次内的分装/冻融样品标识。 |
| `purity_percent` | 纯度百分比 | 否 | number | %; 0–100 | 填写实测纯度；未知时留空，不填估计值。 |
| `mass_confirmation_status` | 分子量确认状态 | 是 | enum | confirmed/not_confirmed/not_tested/failed | 质量确认结果；状态含义见字段指南。 |
| `mass_expected_da` | 理论分子量(Da) | 否 | number | Da | 按该样品的完整化学形式计算的理论平均分子量。 |
| `mass_observed_da` | 实测分子量(Da) | 否 | number | Da | 质谱等方法报告的观测值。 |
| `mass_confirmation_file` | 质量确认原始文件 | 否 | path |  | 相对原始数据根目录的POSIX路径，使用/分隔。 |
| `storage_condition` | 保存条件 | 否 | text |  | 如温度、缓冲液、冻融次数；按实验记录填写。 |
| `notes` | 备注 | 否 | text |  | 其他样品信息；不要在此覆盖结构化字段。 |

## 实验测量字段

| 字段 | 中文列名 | 必填 | 类型 | 单位/可选值 | 含义 |
| --- | --- | --- | --- | --- | --- |
| `schema_version` | 模式版本 | 是 | integer |  | 固定为1。 |
| `record_id` | 测量记录ID | 是 | text |  | 一条独立测量记录的稳定ID；不得用Excel行号。 |
| `project_id` | 项目ID | 是 | text |  | 对应项目档案中的project_id。 |
| `round_id` | 轮次ID | 是 | text |  | 实验对应的设计轮次。 |
| `candidate_id` | 候选ID | 是 | text |  | 对应候选登记表中的candidate_id。 |
| `sample_id` | 样品ID | 是 | text |  | 对应样品登记表；区分不同合成批次/分装。 |
| `synthesis_batch` | 合成批次 | 是 | text |  | 实际使用的合成批次。 |
| `assay_id` | 实验批次ID | 是 | text |  | 实验板、SPR运行或成像批次的稳定标识。 |
| `assay_type` | 实验类型 | 是 | enum | SPR/p_FAK/scratch/tube_formation/cell_viability/other | SPR、FAK磷酸化、划痕、管形成、细胞活性或其他。 |
| `endpoint` | 终点 | 是 | enum | kd/spr_response/p_fak_ratio/scratch_closure/tube_formation/cell_viability/other | 终点名称；KD、SPR响应、p-FAK比值、划痕闭合、管形成或细胞活性。 |
| `result_status` | 结果状态 | 是 | enum | measured/negative/not_detected/below_detection/above_range/failed/missing/pending | 区分数值测量、阴性、未检出、超量程、失败、缺失和待补充。 |
| `raw_value` | 原始数值 | 否/按状态 | number |  | 保留仪器/分析原始值；未检出、失败、缺失或待测时留空，不能填0。 |
| `raw_unit` | 原始单位 | 是 | text |  | 原始数值单位；例如KD用nM，响应可用RU，比例可用ratio。 |
| `censoring` | 量程/删失标记 | 是 | enum | none/less_than/greater_than/not_detected/below_detection/above_range | none、上下限或未检出标记；不要把未结合写成KD=0。 |
| `lower_limit` | 测量下限 | 否/按状态 | number |  | 检测/拟合范围下限，使用raw_unit。 |
| `upper_limit` | 测量上限 | 否/按状态 | number |  | 检测/拟合范围上限，使用raw_unit。 |
| `fit_quality_metric` | 拟合质量指标名 | 否/按状态 | text |  | 例如R2或卡方；记录实际软件所用名称。 |
| `fit_quality_value` | 拟合质量数值 | 否/按状态 | number |  | 与拟合质量指标名对应的原始数值。 |
| `fit_error_metric` | 拟合误差指标名 | 否/按状态 | text |  | 例如标准误、置信区间宽度；记录实际定义。 |
| `fit_error_value` | 拟合误差数值 | 否/按状态 | number |  | 与拟合误差指标名对应的原始数值。 |
| `receptor_material_id` | 受体材料ID | 否/按状态 | text |  | SPR所用受体构建体/批次/固定化表面的材料ID。 |
| `total_fak_value` | 总FAK数值 | 否/按状态 | number |  | p-FAK归一化所用的总FAK测量值。 |
| `total_fak_unit` | 总FAK单位 | 否/按状态 | text |  | 总FAK测量值单位。 |
| `normalization_method` | 归一化方式 | 否/按状态 | text |  | 例如p-FAK/总FAK；写明计算定义及分母。 |
| `control_type` | 对照类型 | 否/按状态 | enum | vehicle/positive/negative/untreated/isotype/other | vehicle、positive、negative、untreated、isotype或other。 |
| `control_id` | 对照记录ID | 否/按状态 | text |  | 对照作为单独测量行时，填写该行的record_id。 |
| `control_value` | 对照数值 | 否/按状态 | number |  | 与该行配对的对照数值；如果使用control_id关联独立对照行，可留空。 |
| `control_unit` | 对照单位 | 否/按状态 | text |  | 对照数值单位。 |
| `dose_value` | 剂量数值 | 否/按状态 | number |  | 实验使用浓度/剂量。 |
| `dose_unit` | 剂量单位 | 否/按状态 | text |  | 例如nM、uM或ug/mL。 |
| `time_value` | 处理时间数值 | 否/按状态 | number |  | 给药/刺激至读数的时间。 |
| `time_unit` | 处理时间单位 | 否/按状态 | text |  | 例如min或h。 |
| `cell_model` | 细胞模型 | 否/按状态 | text |  | 细胞系、原代细胞或其他模型及其来源/批次。 |
| `condition_id` | 条件ID | 是 | text |  | 实验条件的稳定ID；跨重复行保持一致。 |
| `condition_description` | 条件说明 | 是 | text |  | 记录培养、刺激、基质、温度等必要条件。 |
| `bio_rep` | 生物学重复编号 | 否/按状态 | integer |  | 独立生物样本编号；未使用时留空。 |
| `tech_rep` | 技术重复编号 | 否/按状态 | integer |  | 同一生物样本的技术重复编号；未使用时留空。 |
| `qc_status` | 质控状态 | 是 | enum | pending/passed/failed/excluded | pending、passed、failed或excluded。 |
| `qc_note` | 质控说明 | 否/按状态 | text |  | 失败或排除时写明原因；保留原始记录。 |
| `raw_file` | 原始数据文件 | 否/按状态 | path |  | 相对原始数据根目录的POSIX路径，使用/分隔。 |
| `raw_image_index` | 原始图像索引 | 否/按状态 | text |  | 划痕/管形成等图像的文件名、视野、孔位或页码索引。 |
| `notes` | 备注 | 否/按状态 | text |  | 其他实验信息；不要在此覆盖结构化字段。 |
