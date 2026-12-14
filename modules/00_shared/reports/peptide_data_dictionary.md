# 小肽数据字典 v1

机器校验定义位于`src/peptide_design/schema_defs/`；Python校验入口位于`src/peptide_design/schemas.py`。所有顶层记录及独立保存的嵌套来源、证据、构造、链角色和设计区域对象使用`schema_version: 1`。本项目目前没有旧版序列化数据格式；未知版本必须显式迁移，当前只实现v1到v1的校验，不猜测字段含义。

## 通用约定

- 稳定ID是非空、大小写敏感字符串；序列化身份使用64位小写SHA256。一次生成/评分/结构计算另有事件或产物ID，不能用表格行号作为ID。
- 时间使用带时区的ISO 8601 `date-time`。运行产物路径是运行目录内的POSIX相对路径，拒绝盘符、绝对路径、反斜杠和`..`。
- `evidence_type`只允许`predicted`、`computed`或`measured`。预测、计算和实测不能共用一个未标来源的分数。
- 结果状态为`ok`、`missing`、`not_evaluated`、`invalid`、`out_of_range`；阶段状态另用`pending`、`running`、`completed`、`failed`、`skipped`、`waiting_input`、`waiting_external`、`waiting_experiment`、`cancelled`、`stale`。
- JSON禁止NaN和Infinity。缺失值用`null`并给出结果状态或删失/质控标记，不填零代替缺失。

## 记录类型

| 类型 | 必填字段重点 | 说明 |
| --- | --- | --- |
| Project | `project_id`, `project_mode`, `title`, `created_at`, `target_version` | `project_mode`为`method_demo`或`research`。 |
| Target | `target_id`, `target_version`, `species`, `accessions`, `constructs`, `chain_roles`, `sequence_hashes`, `structure_sources`, `design_region`, `input_status`, `evidence` | α5、β1分别作为链角色记录；参考资料可处于`unconfirmed`，不等于正式输入就绪。 |
| Candidate | `candidate_id`, `sequence`或`canonical_smiles`, `chemical_form`, `length_aa`, `identity_hash`, `created_round`, `parent_ids`, `chemical_identity` | `candidate_id`由规范化序列、端基、位点修饰、逐位手性和环化信息的SHA256生成；展示名、文件顺序、生成轮次不参与身份。未知修饰保留原文并标记`unsupported`。 |
| CandidateSource | `source_id`, `candidate_id`, `source_type`, `source_uri`, `source_sha256`, `record_sha256`, `record_locator`, `display_name`, `original_sequence` | FASTA/CSV的文件级和记录级来源独立保存；同一候选可关联多条来源。 |
| GenerationEvent | `event_id`, `candidate_id`, `generator`, `source_revision`, `weights_sha256`, `target_version`, `seed`, `parameters`, `parent_ids`, `raw_output`, `native_score`, `native_score_name` | 来源事件与候选身份分离；未知权重哈希用`null`，不能伪造。生成器原生分数显式标记`generator_native`，不得称为实测亲和力。 |
| PropertyScore | `candidate_id`, `metric`, `value`, `unit`, `direction`, `method`, `method_version`, `evidence_type`, `status`, `reason` | `ok`要求数值；非`ok`要求空值与原因。 |
| StructureResult | `candidate_id`, `target_hash`, `chain_map`, `model_type`, `model_version`, `seed`, `config_hash`, `structure_path`, `score_path`, `status` | 结构等待外部结果时使用`waiting_external`，路径可为空。 |
| Measurement | `record_id`, `candidate_id`, `sample_id`, `synthesis_batch`, `assay_id`, `endpoint`, `raw_value`, `raw_unit`, `normalized_value`, `normalized_unit`, `censoring`, `condition_id`, `bio_rep`, `tech_rep`, `raw_file`, `qc_status` | 保留原始值、单位、条件、批次及生物/技术重复。未检测到、低于/高于量程用删失字段表达；实验模板额外字段保存在T22实验存储的`details`中。 |
| IterationDecision | `source_round`, `destination_round`, `eligible_records`, `strategy`, `reason`, `constraints_changed`, `parent_selection`, `validation_status` | 记录所用真实数据范围、策略及下一轮如何变化。 |
| Artifact | `artifact_id`, `relative_path`, `sha256`, `size_bytes`, `kind`, `producing_task`, `created_at` | 下载路径只允许当前运行目录内登记的相对文件。 |
| ErrorRecord | `error_code`, `message`, `field_or_candidate`, `retryable`, `next_action`, `log_path` | CLI和网页可共享同一错误形状。 |
| PipelineConfig | `project_mode`, `target_file`, `seed`, `generation`, `optimization`, `selection`, `compute_budget`, `structure`, `iteration`, `output_dir` | 计算时间/成本上限可留空表示未设限；路径相对配置文件解析。 |

## 单位和错误

SPR的`kd`端点以`M`（mol/L）作为规范化存储单位；原始单位可为`M`、`mM`、`uM`、`µM`、`μM`、`nM`、`pM`。其他记录按`Unit`枚举携带单位（含SPR响应`RU`），单位转换在实验导入模块执行，绝不只改单位标签。质量浓度（如`ng/mL`）没有分子量时不能换算成摩尔浓度；T22拒绝将其用作`kd`单位。

管线配置中的`generation.target_candidates`是采样目标，`max_attempts`是生成尝试上限；生成失败时如实保留实际数量。`selection.property_evaluation_limit`是性质评价上限，`structure_candidate_limit`是结构遴选上限，`experiment_candidate_limit`是计划送实验数，`reserve_candidate_limit`是备用数。计算预算分别限制GPU小时、CPU小时和货币成本；`null`表示暂未设置该类上限。正式研究初始化必须使用`input_status: ready`的靶标档案；方法演示项目会写明“METHOD DEMO — NOT RESEARCH RESULTS”。

统一错误码覆盖输入、schema版本、缺失依赖、模型权重/加载、资源、外部服务/执行、产物及实验质控：`input.invalid`、`schema.unsupported_version`、`schema.unknown_record_type`、`environment.missing_dependency`、`model.weights_missing`、`model.load_failed`、`resource.unavailable`、`service.unavailable`、`external.execution_failed`、`artifact.invalid`、`experiment.qc_failed`。错误包含下一步动作；可重试与否由产生错误的模块明确填写。


候选身份v1只接受20种标准单字母氨基酸，修饰和构象字段作为化学身份描述保存。识别的名称表示输入格式可解析，不保证合成、结构建模或性质预测后端支持该形式；未知端基、位点修饰、手性或环化描述保留原文并标记`unsupported`。精确相同的化学身份共用一个候选记录，来源和生成事件另行追加。相同线性序列但化学身份不同保留不同候选ID；近似序列按可配置的Levenshtein编辑相似度阈值提示，不合并。FASTA不能表达端基、修饰、手性或环化，遇到这些字段时导出会拒绝有损写出；CSV/JSONL保留完整身份。

## T12：序列与SMILES转换范围

`src/peptide_design/chemistry.py::sequence_to_chemistry`用RDKit构建20种标准L-氨基酸组成的线性肽，仅支持游离N端伯胺和游离C端羧酸；构象记录对应中性化学式。D残基、N/C端封端、位点修饰及任何环化均明确拒绝，不会退化为普通线性肽。结构构建后必须由RDKit FASTA序列化再读回并逐字一致。

输出同时保存规范异构SMILES、分子式、平均分子量（Da）、氨基酸数、SMILES字符数和单字母序列符号数。`model_token_count`保留为`null`，直到调用方提供具体模型tokenizer；序列符号数不等于PepMLM或PepTune token数。独立SMILES缺少可靠的残基名称映射，`inspect_smiles_support`必须提供关联候选的完整化学身份并逐结构规范SMILES比较；没有候选身份或存在差异时标记`unsupported`并禁止FASTA结构路径。

## T21：实验模板字段

`src/peptide_design/assay_schema.py`提供样品登记（一个样品/合成批次一行）和实验测量（一个终点、条件和重复一行）的字段定义、状态枚举及基础行校验。CSV字段指南位于`docs/peptide_assay_template_guide.md`；XLSX另含“字段指南”和“状态说明”页。`assay_id`是实验批次/运行ID，`condition_id`定位条件，`bio_rep`和`tech_rep`分别定位生物及技术重复。

`result_status=negative`仍须保留实际数值；`not_detected`不得填0，需保留检测限并设相应`censoring`。低于/高于量程使用边界与删失标记；失败、缺失和待补数据不应伪装成测量。SPR KD的原始数值和单位先原样录入；由T22导入时另存规范化M值，模板不修改原始单位。测试样例文件名含`TEST_ONLY`，每行notes也有“METHOD DEMO — NOT EXPERIMENTAL DATA”标记。

## T22：实验导入与审计

`src/peptide_design/experiments.py::preview_assay_import`只读预览CSV/XLSX表头、缺失/未知字段、实测原始单位、建议规范单位和换算因子；导入入口`import_assay_file`支持样品CSV、测量CSV或含“样品登记”和“实验记录”工作表的模板XLSX。非标准列名只能通过调用者显式提供的列映射转换。调用者还必须传入候选登记映射`candidate_rounds`，导入器不从测量表猜候选、项目或轮次。

每个项目/轮次使用单独的`peptide_experiment_store.json`。导入源文件按SHA256复制到`raw_imports/<sha256>/`，存储记录同时保留源行号、相对副本路径和完整源文件哈希。样品以`sample_id`识别，测量以模板中的稳定`record_id`识别；同一候选的不同合成批次可通过不同样品ID独立登记。测量记录仍保留`bio_rep`和`tech_rep`，此模块不将重复读数展开成额外候选实体。

KD的`M`、`mM`、`uM`/`µM`/`μM`、`nM`、`pM`按量纲转换为`M`；原始数值和原始单位仍保存在标准记录及详细行中。其他端点使用受限单位映射，例如`%`到`percent`、`ratio`到`dimensionless`、`AU`到`a.u.`；端点与单位不兼容时逐行拒绝。剂量单位单独保留，不会被误作结果单位。质量浓度转摩尔浓度需要完整化学形式对应的分子量，本版本没有该输入，故不做推算。

`not_detected`、`below_detection`、`above_range`必须保留删失类型及边界；其`normalized_value`保持`null`，绝不写成KD=0。失败、缺失和待补记录同样保留空值和状态。每条问题返回原始行号、字段、原因和修复建议；有效行可与拒绝行一起形成明确的`partial`导入。重复导入相同值保持记录幂等；同一稳定ID的测量值/条件等可变字段发生变化时，存储会先记录修改前后快照。候选、样品、批次、终点和重复身份字段不可在原ID下改写，必须创建新ID。

## T23：实验结果汇总

`src/peptide_design/experiment_analysis.py::analyze_experiment_store`仅读取T22存储；只有`qc_status=passed`且有精确数值的`measured`/`negative`行参与数值汇总，其他记录在`excluded_measurements`保留状态、原因与来源。按候选、端点、规范结果单位、剂量、时间、样品/合成批次、实验批次、条件、受体/细胞模型、对照和归一化方法分组，SPR/KD、p-FAK及各功能终点分开呈现。可识别的摩尔剂量单位换为M，`h`/`min`/`s`换为秒用于等价分组；原始剂量/时间写入每个点并在汇总中保留其来源单位。质量浓度等缺少换算因子的单位保持原单位单独分组。

技术重复先在同一`bio_rep`内取中位数，再对独立`bio_rep`中位数报告总体中位数与inclusive IQR。`n_independent_biological`只计不同的生物学重复编号；没有`bio_rep`时仅给出标为technical-only的描述中位数，独立n为0且不报告IQR。图表展示质控通过的单点与独立重复中位数/IQR；本模块不进行推断统计，不计算p值。

当同一端点、单位、剂量和时间下的批次、对照、条件、受体或细胞背景不一致时，记录分开且产出`condition_comparison_warnings`，不合并成一个统计量。`AGEs`、advanced glycation及中文糖基化终产物线索会进入`age_related_conditions`与图表标记。该关键词识别只用于显式标注，不代替对条件定义的实验复核。对“预测优、实测阴性”的分类只接受调用方明确传入的`predicted_good_candidates`；分析器不自行设预测阈值。实测KD支持“有结合记录”，缺少可用功能终点则分别标出无功能数据或功能数据不可用，不推断激动/拮抗机制。

`write_experiment_analysis`导出含store SHA256与原始来源定位的JSON、汇总CSV、排除CSV和PNG图；输入实验store保持不变。图表与汇总仅描述模板当前记录，不代表真实研究结论。
