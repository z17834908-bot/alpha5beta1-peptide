# 小肽设计实施状态

按 `docs/peptide_agent_execution_runbook.md` 执行。状态只在对应交付物存在且验收证据已核对后更新；资源就绪、代码已写和真实推理验证分别记录。

## T00：开发基线与任务记录

- 状态：`passed`。
- 工作区：`E:\生物信息学\Script`。
- 起始提交：`cd7d55674e37ec996a276748ae1e6657415a56c2`。
- 起始分支：`codex/peptide-agent-runbook`；实施分支：`codex/peptide-t00-baseline`。
- 基线日期：2026-09-27。

### 开始前已存在的工作区改动（保留）

- 已修改：`web/web_ui.py`，仅见到新增 `from __future__ import annotations` 的两行差异；未归入本任务成果。
- 已有未跟踪文件：`docs/peptide_agent_execution_runbook.md`、`docs/peptide_agent_task_ledger.csv`、`docs/peptide_agent_task_ledger.json`、`docs/peptide_design_implementation_plan.md`、`scripts/_test_h5ad_reader.R`、根目录零字节文件 `条件`。台账是本任务指定跟踪文件，已仅更新T00记录；其余文件均未改。
- Git登记另有 `D:/AAA Liver cancer/Script-bridge-codex` worktree，当前标记 `prunable` 且gitdir目标不存在；未在该路径工作。

### 代码入口核对

- `src/pipeline/integration.py::STAGES` 当前包含11个旧流程阶段。
- `src/liverbio_suite/cli.py` 是统一分派入口；当前无 `peptide` 子命令及小肽环境检查项。
- `web/web_ui.py` 已有表达、虚拟筛选、分子对接和全自动流水线任务汇总，以及 `/tasks` 页面与API；当前没有小肽任务类别。
- 查看了相关任务汇总代码和 `tests/test_web_ui.py`、`tests/test_full_pipeline.py` 中相应测试位置；T00未运行测试。

### 正式研究输入状态

- 公开人源FASTA和3VI3/3VI4/7NWL结构仍标记为未确认参考材料；正式物种、受体构建体、设计区域和实验条件尚待研究团队冻结。
- 这不阻碍软件框架、公开案例和环境工作；正式项目运行在输入就绪前保持等待。

## 36项任务状态

| 任务 | 依赖 | 状态 | 证据/交接 |
| --- | --- | --- | --- |
| T00 建立开发基线与任务记录 | — | `passed` | docs/peptide_execution_status.md; src/pipeline/integration.py; src/liverbio_suite/cli.py; web/web_ui.py; tests/test_full_pipeline.py; tests/test_web_ui.py; docs/peptide_execution_status.md#t01-resource-audit |
| T01 审计下载资源与缺失项 | T00 | `passed` | docs/peptide_resource_audit.md; docs/peptide_resource_audit.json; resource asset and wheelhouse manifests |
| T02 建立核心Python环境 | T01 | `passed` | docs/peptide_core_environment.md; docs/peptide_core_environment.json; environments/peptide_core_requirements.txt; environments/peptide_core_lock.txt |
| T03 验证生成与结构后端环境 | T01 | `blocked` | docs/peptide_environment_matrix.md; docs/peptide_environment_matrix.json; generation GPU validation |
| T04 固定数据模式和错误规范 | T02 | `passed` | src/peptide_design/schema_defs/peptide_records.schema.json; src/peptide_design/schema_defs/peptide_config.schema.json; src/peptide_design/schemas.py; docs/peptide_data_dictionary.md; tests/test_peptide_schemas.py |
| T05 实现项目初始化与配置 | T04 | `passed` | src/peptide_design/config.py; config/peptide_pipeline_config.json; docs/peptide_data_dictionary.md; tests/test_peptide_config.py |
| T06 实现靶标解析与编号映射 | T04; T05 | `passed` | `src/peptide_design/target.py`; `tests/test_peptide_target.py`; 真实结构用例 |
| T07 实现候选身份及来源记录 | T04 | `passed` | `src/peptide_design/candidates.py`; `tests/test_peptide_candidates.py` |
| T08 实现阶段状态、缓存和续跑 | T05; T07 | `passed` | `src/peptide_design/state.py`; `src/peptide_design/pipeline.py`; `tests/test_peptide_state.py` |
| T09 实现外部命令运行适配器 | T03; T08 | `not_started` | — |
| T10 接入PepMLM离线加载与生成 | T03; T06; T07; T08; T09 | `not_started` | — |
| T11 实现初筛、去重和采样停止 | T07; T10 | `not_started` | — |
| T12 实现肽序列和SMILES转换 | T07; T02 | `passed` | `src/peptide_design/chemistry.py`; `tests/test_peptide_chemistry.py` |
| T13 审计并适配PepTune上游入口 | T03; T12 | `not_started` | — |
| T14 接入基础性质和预训练性质模型 | T12; T13 | `not_started` | — |
| T15 接入PepTune多目标生成/优化 | T13; T14 | `not_started` | — |
| T16 实现Top100到结构候选遴选 | T11; T14; T15 | `not_started` | — |
| T17 构建多链复合物预测输入 | T06; T12; T16 | `not_started` | — |
| T18 接入ColabFold执行和结果导入 | T03; T09; T17 | `not_started` | — |
| T19 实现肽—受体界面评价 | T18 | `not_started` | — |
| T20 形成实验候选与选择理由 | T16; T19 | `not_started` | — |
| T21 设计并导出实验数据模板 | T04; T07 | `passed` | `src/peptide_design/assay_schema.py`; `templates/peptide_assay_template.xlsx`; `docs/peptide_assay_template_guide.md` |
| T22 实现实验导入、单位及重复质控 | T21 | `passed` | `src/peptide_design/experiments.py`; `tests/test_peptide_experiments.py`; `docs/peptide_data_dictionary.md` |
| T23 实现结合和功能结果分析 | T22 | `passed` | `src/peptide_design/experiment_analysis.py`; `tests/test_peptide_experiment_analysis.py`; `docs/peptide_data_dictionary.md` |
| T24 实现少样本第二轮反馈策略 | T20; T23 | `not_started` | — |
| T25 实现有条件启用的主动学习 | T24 | `not_started` | — |
| T26 实现统一报告和完整导出 | T08; T20; T23; T24; T25 | `not_started` | — |
| T27 接入统一CLI与四阶段调度 | T08; T09; T10; T11; T12; T13; T14; T15; T16; T17; T18; T19; T20; T21; T22; T23; T24; T25; T26 | `not_started` | — |
| T28 接入网页四阶段页面 | T27 | `not_started` | — |
| T29 接入任务页、恢复与安全下载 | T28 | `not_started` | — |
| T30 接入环境检查和部署入口 | T02; T03; T27 | `not_started` | — |
| T31 完成离线测试与原功能回归 | T04; T05; T06; T07; T08; T09; T10; T11; T12; T13; T14; T15; T16; T17; T18; T19; T20; T21; T22; T23; T24; T25; T26; T27; T28; T29; T30 | `not_started` | — |
| T32 完成真实模型小样本整链 | T31 | `not_started` | — |
| T33 运行正式项目首轮并等待实验 | T32 | `not_started` | — |
| T34 用实测数据执行第二轮 | T33 | `not_started` | — |
| T35 完成软件交付与发布准备 | T31; T32 | `not_started` | — |

## T01：资源审计交接入口

- 依赖T00已通过；T01状态：`passed`。逐项路径、大小、SHA256与后端状态见 `docs/peptide_resource_audit.json`。
- 250项清单文件全部通过，generation/structure wheelhouse静态检查无missing/conflicts；5个AF2-Multimer NPZ均可打开且各有330个数组。
- PepMLM、PepTune composite、ColabFold/AF2参数的 `files_ready=true`；PepPrCLIP因未获权重授权为`false`。所有模型`inference_verified=false`。
- 正式靶标未确认；静态依赖检查不等于运行环境，WSL/GPU与推理验证留给T02/T03。

## 命令与测试记录

- 已读取：`AGENTS.md`、总体计划、完整执行手册、资源就绪报告、资产JSON清单、CLI/调度/网页入口及相关测试代码。
- T00执行命令：Git状态/提交/分支/worktree核查；静态文件与接口检查。
- 测试：未运行（T00只核对测试入口；本次任务不要求执行测试）。
- 模型安装、模型加载和推理：未执行。

- T01资源审计命令全部退出码0；未安装软件、改动系统设置或启动模型推理。

## T02：核心环境交接

- T02状态：`passed`。独立CPython 3.11.16位于E盘；依赖导入、pip check、CSV/XLSX、mmCIF和短肽分子小例均有记录。
- T03可使用`E:\生物信息学\peptide_envs\core-py311\python\python.exe`作为核心环境；生成与结构后端继续使用独立环境。
- CUDA张量、Torch/JAX、模型权重加载与推理尚未执行。

## T03：环境门槛与阻塞

- Windows生成环境已安装并通过CUDA 12.8 / RTX 5060（sm_120）1024×1024张量运算；模型尚未加载或推理。
- 结构路线选择ColabFold 1.6.3 + AlphaFold-ColabFold 2.3.20 + JAX 0.10.2，避开LocalColabFold安装脚本的旧JAX固定版本。该组合未运行验证。
- T03当前`blocked`：WSL不可用，启用Linux功能的查询需要提升权限，且无外部Linux主机配置。T04及其他独立任务可继续。

## T04：数据模式、单位和错误规范

- 状态：`passed`；分支：`codex/peptide-t04-schema`。
- 固定了v1项目、靶标、候选、生成事件、性质分数、结构结果、实验测量、迭代决策、产物和错误记录，以及管线配置模式；配套Python入口提供校验、显式版本迁移、重复ID检测、安全相对路径和有限值JSON序列化。
- K_D规范单位为`M`，原始浓度单位支持`M/mM/uM/nM/pM`；错误记录含错误码、定位字段、重试标志和下一步动作。
- 核心环境运行`pytest -q tests/test_peptide_schemas.py`：20 passed；两个JSON Schema通过Draft 2020-12模式自校验。用例覆盖有效/缺字段/错单位/重复ID/未知版本、非有限数及路径规则。
- 数据字典与模式均要求顶层记录和独立保存的嵌套对象带`schema_version`。无历史序列化数据可迁移；只支持显式v1到v1校验，不推测升级字段。

## T05：项目初始化和配置

- 状态：`passed`；分支：`codex/peptide-t05-project-config`。
- `init_project`只在新目录创建项目与首轮目录，写入`project.json`、配置模板和目标档案；遇到已有项目/运行目录拒绝覆盖。演示项目及报告目录均写入`METHOD DEMO — NOT RESEARCH RESULTS`标识。
- 配置深度合并默认值和用户值，按配置文件位置解析路径并检查靶标/模型资源可读、运行目录可写；研究模式只接受`input_status: ready`靶标。实际生效配置以绝对路径冻结至`config.resolved.json`，后续不同配置不能覆盖快照。
- 采样目标300、生成尝试上限3000、性质评价上限100、结构遴选上限10、送实验默认3、备用5分别建模；GPU/CPU小时及成本预算可独立设上限，`null`表示未设置。
- 模板选PepMLM、PepTune能力检查和ColabFold外部执行；模型参数目录留空等待显式资源配置。配置可表达后端选择，不代表相关权重已加载或外部Linux环境已验证。
- 核心环境运行`pytest -q tests/test_peptide_schemas.py tests/test_peptide_config.py`：32 passed；所有Schema定义和默认配置通过Draft 2020-12校验；`git diff --check`无格式错误。


## T06：靶标档案、链与编号映射

- 状态：`passed`；分支：`codex/peptide-t06-target`。
- 新增 FASTA/mmCIF/PDB 导入、来源 URI 与文件/序列 SHA256 记录、链角色匹配、构建体—参考序列残基映射、未观测残基/突变/插入码/作者编号记录，以及蛋白、短肽、配体、离子、水和糖链清单。
- 正式研究输入默认保持 `unconfirmed`。标记 `ready` 需要审批说明、物种、匹配的 α5 与 β1 链及明确的单链设计区域；错链、缺链、物种冲突和无效编号体系均有拒绝用例。单链生成模板不会把 α5 与 β1 拼成一条序列。
- 界面约束默认空表；提供约束时必须具备链、存在的编号位置、编号体系、来源 URI/SHA256、证据等级和解释。作者编号上的插入码单独保留并参与歧义校验。报告同步列出约束和来源；不自动截断序列。
- 真实解析参考案例：3VI3（α5×2、β1×2，糖链15、离子14）、3VI4（α5×2、β1×2、肽2，糖链15、离子12）、7NWL（α5×1、β1×1，糖链10、离子7）。三个产物均通过目标 Schema 校验，来源 URI、结构 SHA、缺失/未观测与序列差异映射已核对；参考材料没有被升级成正式靶标。
- 核心环境运行 `pytest -q tests/test_peptide_target.py tests/test_peptide_schemas.py tests/test_peptide_config.py`：40 passed；`git diff --check`通过。真实结构输出使用临时目录，已清理。
- 正式物种、受体构建体、设计区域及实验计划仍待研究团队确认；T03结构后端仍受WSL/外部Linux环境阻塞，因此没有进行模型结构推理或任何结合结论。


## T07：候选身份、去重与来源

- 状态：`passed`；分支：`codex/peptide-t07-candidates`。
- 候选ID由规范化的标准序列、N/C端基、位点修饰、逐位手性和环化信息生成完整SHA256；展示名、文件顺序、轮次、来源和生成事件不进入身份。别名归一化；甘氨酸记录为achiral；二硫键位置必须是半胱氨酸，多对二硫键需给出明确配对。
- 精确化学身份合并为一个候选并累积父ID；同序列不同化学形式保留不同候选ID；近似序列按默认Levenshtein编辑相似度0.8提示，不合并。生成事件独立记录模型/修订、权重SHA256或未知值、随机种子、靶标版本、多亲本、参数、原始输出和模型原生分数；原生分数标记`generator_native`，不称为亲和力。
- FASTA与严格表头CSV可导入并保留文件SHA、记录SHA、行/序号定位和展示名。CSV/JSONL保存完整身份；FASTA遇到端基、修饰、非L手性或环化时拒绝有损导出。未知修饰文字按原文保留并标为`unsupported`。
- 对v1 Candidate模式增加可选结构化`chemical_identity`以保持旧记录兼容，新增`CandidateSource`记录类型，并为GenerationEvent加入可选原生分数字段及配对校验。名称识别只代表格式处理，不代表合成、SMILES转换、预测或模型支持。
- 核心环境运行 `pytest -q tests/test_peptide_candidates.py tests/test_peptide_schemas.py tests/test_peptide_target.py tests/test_peptide_config.py`：61 passed；`git diff --check`通过。未运行真实生成模型或性质/结合预测。
- 化学结构转换和修饰支持性验证留给T12及相关后端；handoff至T08状态与续跑实现。

## T08：阶段状态、缓存和续跑

- 状态：`passed`；分支：`codex/peptide-t08-state`；起始提交：`8dd6c5b19e50337d85bf2b41d110a2091d1f8abe`。
- `StageStatus`区分待运行、运行中、完成、失败、跳过、取消、输入等待、外部计算等待、实验等待和过期；合法转换集中校验。阶段契约声明输入、配置路径、文件、依赖、输出和输出校验器。
- 阶段签名纳入输入值与文件哈希、选定配置、依赖产物哈希、目标版本/哈希、模型与权重哈希、阶段定义和代码修订。结果在独立暂存目录生成，非空且通过校验后移入按签名分隔的产物目录；状态JSON通过同目录临时文件和原子替换保存。
- 重启时复核产物路径、大小和哈希；缺失或损坏产物会置为过期并重算。检查点支持外部任务等待及候选级重试；重复标记同一等待状态会保留签名、部分产物和检查点。
- 依赖测试确认筛选参数变化只使排序及下游报告失效；实验文件变化影响反馈和报告；目标变化影响生成、结构、选择及其下游，但不使独立性质评价失效。候选级状态按candidate ID隔离。
- 运行目录通过独占锁记录所有者和退出状态；死进程锁会归档后恢复。Windows进程存活检查使用只读OpenProcess，避免`os.kill(pid, 0)`触发控制台中断。异常退出恢复、并发锁、重启检查点和过期锁均有覆盖。
- 核心环境执行`PYTHONPATH=src ..\peptide_envs\core-py311\python\python.exe -m pytest -q tests\test_peptide_state.py`：10 passed。联合执行状态、候选、模式、靶标和配置相关测试：71 passed。未运行GPU或真实模型推理。
- 静态依赖T03仍标记`blocked`，但不阻止T08；尚未确认的正式靶标资料不影响状态机开发。handoff至T09外部命令运行适配器；T09还依赖T03环境路线通过。

## T12：肽序列与SMILES转换

- 状态：`passed`；分支：`codex/peptide-t12-chemistry`。
- 用当前E盘核心环境内的RDKit 2025.03.6构建20种标准氨基酸组成的线性L肽，支持中性游离N端胺和C端羧酸；记录规范异构SMILES、分子式、平均分子量和不同含义的序列/SMILES/token计数。
- 每次构建执行RDKit FASTA回转检查。N/C封端、D残基、修饰、环化和不能映射到已知序列的SMILES均明确标为不支持；裸SMILES必须关联完整候选化学身份且规范结构完全相同，才进入FASTA结构路径。
- 证据：`tests/test_peptide_chemistry.py`覆盖20种残基、回转、端基、D手性、修饰、环化、SMILES身份比较及无效输入；该模块9项测试通过。未运行模型、GPU或性质预测。
- `model_token_count`暂为`null`，因为T10尚未接入生成器tokenizer；`sequence_token_count`是标准单字母序列符号数，不冒充模型token数。handoff回到受T03阻塞的T13 PepTune审计。

## T21：实验模板与字段模式

- 状态：`passed`；分支：`codex/peptide-t21-assay-schema`。
- 新增样品登记与逐次测量两套字段定义：候选/样品/合成批次/实验批次、SPR受体材料/拟合质量/误差/量程、p-FAK归一化/总FAK/对照/剂量/时间、功能终点/细胞模型/条件/图像索引、双层重复编号及QC字段均可追溯。
- 结果状态区分`negative`（保留实测数值）、`not_detected`（数值空、保留检测限）、上下量程删失、失败、缺失和待补充；验证器拒绝把未检出写成0，也拒绝缺少样品、条件或重复定位的行。
- 已生成空白CSV/XLSX模板及文件名含`TEST_ONLY`的填写样例。正式模板无预填实验值；Excel中有字段指南、状态说明、枚举下拉和纯度范围检查。示例每行均标记`METHOD DEMO — NOT EXPERIMENTAL DATA`。
- 证据：`tests/test_peptide_assay_schema.py`：7 passed；模板文件可被openpyxl读取，CSV表头与模式一致、空模板数据区无值、工作簿无公式。
- 单位换算和导入保存由T22负责；本任务没有实验数据、候选效应或科研结论。handoff至T22。

## T22：实验导入与质量检查

- 状态：`passed`；分支：`codex/peptide-t22-experiments`。
- 新增CSV/XLSX只读预览和导入入口：显示字段差异、原始单位及目标单位/换算因子；支持样品CSV、测量CSV和模板式双工作表XLSX。非标准列名要求显式列映射，导入上下文必须提供已登记候选ID到轮次的映射。
- 源文件按SHA256保存到内容寻址目录；每个项目/轮次独立的`peptide_experiment_store.json`保留样品、规范Measurement、完整测量明细、源行和行级错误。按样品ID和测量record_id幂等导入；同ID的可变结果更改留前后审计，候选/批次/终点/条件/重复等身份字段禁止原ID改写。
- KD浓度单位（含`µM`与`μM`）按实际因子换算到M；结果单位必须与端点兼容。删失记录保留上下界及类型且规范值为空；未检测、失败、缺失不转成0。技术/生物重复信息保留在各测量行，同候选的不同样品/批次可分开记录。
- 部分错误显式返回状态、物理行号、字段、原因和修复动作；原文件副本及SHA256使来源可追溯。单个项目/轮次使用一个store路径；高分子质量单位没有分子量输入时不会猜算KD。
- 验收：`tests/test_peptide_experiments.py`覆盖nM/µM转换、预览和源文件哈希、重复导入、修正审计、相同候选的不同批次、错单位、负KD、阴性响应、删失、缺失、错误候选/轮次、XLSX与部分成功。全部`tests/test_peptide_*.py`：93 passed；`tests/test_peptide_schemas.py`包含在该集合中。
- 本任务使用隔离测试文件，没有导入真实研究实验数据；未做T23的结果汇总或图表分析。handoff至T23。

## T23：实验结果分析

- 状态：`passed`；分支：`codex/peptide-t23-analysis`。
- 新增对T22实验store的只读分析：仅汇总QC通过且有精确数值的测量，所有未通过、删失、缺失或失败的行在单独清单保留理由与来源。SPR/KD、p-FAK及功能端点独立分组；剂量、时间、合成/实验批次、条件、受体/细胞模型、对照和归一化方式都会参与分组。可换算的摩尔剂量和时间先规范化以避免等价单位导致错误拆组；结果单位保持T22明确映射的量纲。
- 技术重复先在bio_rep内取中位数，再以独立bio_rep的中位数算总体中位数及IQR；无bio_rep时只标记技术读数中位数，独立n为0、不给生物学IQR。报告/图表同时显示原始点、中心趋势和不确定性范围，不运行推断检验。
- 同终点、剂量和时间下如批次、条件、对照、受体或细胞背景不同，则分别保留并给出不可直接合并提示。AGEs/advanced glycation及中文相关条件显式出现在条件索引和图表标记。预测“好”名单由调用方显式提供，未凭空设阈值；可标注预测好但实测阴性、已测结合但无可用功能结果、缺功能数据等证据状态。
- 输出JSON、汇总CSV、排除记录CSV及PNG图；含输入store SHA256，写分析文件不会修改输入store。分析器不代替对AGEs条件定义、实验批次和生物学重复独立性的人工核验。
- 验收：`tests/test_peptide_experiment_analysis.py`覆盖技术/生物重复层级、单位等价分组、批次条件警示、AGEs、QC排除、三类候选证据状态及导出；连同导入/模式用例共35 passed。Matplotlib在核心环境可输出PNG；运行时有上游Matplotlib/pyparsing弃用告警，不影响测试通过。
- 使用的是隔离构造的TEST_ONLY记录，没有导入或分析真实实验数据；输出不能被解释为科研发现。handoff至T24（仍需T20候选选择与实测数据输入）。

## T03续验：WSL结构环境（2026-11-03）

- 状态：`passed`（环境门槛）；分支`codex/peptide-wsl-t03-resume`，起始提交`69f9904`。原有web/web_ui.py修改及未跟踪计划、R脚本等保留，不纳入提交。
- 已核实Ubuntu 26.04.1以WSL2运行；在E盘独立Python3.11.16内离线安装固定ColabFold/AlphaFold/JAX组合。首次pyc断言失败后使用--no-compile修复；pip check通过。
- 七项Linux导入、JAX GPU矩阵运算及五组Multimer官方参数加载通过；Windows生成环境八项导入、pip check与CUDA运算复验通过。
- 新增安装脚本、结构环境检查器、完整版本锁和带权重SHA256的原始JSON证据。具体命令与资源、问题记录见peptide_environment_matrix.md。
- 没有模型前向推理、完整α5β1结构预测或正式肽生成；inference_verified保持false。宿主性能计数器缺失只影响资源探测的swap项，使用null保留未知。
- 下一任务：T09（不再受WSL环境阻塞），之后T10生成器；正式研究输入与PepPrCLIP授权仍未提供。

## T09：计算运行适配器

- 状态`passed`；分支`codex/peptide-t09-runners`，起始提交`b8d314a`；T03环境门槛已解除。接口：`CommandRunner.submit/poll/cancel/collect`、`windows_to_wsl`、`export_package/import_package`。
- 本地/WSL使用参数数组启动独立监督进程；工作目录、stdout/stderr、退出码、起止时间、耗时和Linux CPU/RSS可追溯。监督进程跨UI退出保持运行，重新创建Runner可读持久化状态和收集结果。GPU峰值未测时明确null；不可把OS或框架上限当显存实测。
- 默认GPU任务通过共享锁串行；锁目录必须统一使用`E:/生物信息学/peptide_envs/gpu_scheduler`。锁等待计入总超时，默认自动重试次数0，单候选失败留记录，调用方按明确假设决定是否另建任务。取消文件只交给当前监督进程处理；Linux只终止当前新建进程组，Windows只按自有PID终止其进程树。
- 沙箱限制taskkill导致初轮取消测试失败；沙箱外6项本地用例通过，含子进程取消与无关任务存活。代码补充受限终止/超时的显式失败，不能静默当作成功；子进程清理未确认时保留GPU锁，需人工核查。监督进程异常被强杀后也不自动抢占旧GPU锁，避免误杀或GPU并发。异常监督退出的重启恢复需检查supervisor.log，不凭PID猜测并取消旧任务。
- 真实WSL验证：完成命令、中文共享目录输出、collect校验、取消(-9)及0.5秒超时均通过。演示目录`E:/生物信息学/peptide_runs/method_demos/t09-wsl-20261103`；结果索引`docs/peptide_runner_validation.json`。这些是工程进程测试，没有模型推理。
- 外部包包含run_id、target_sha256、candidate_ids与逐文件哈希/大小。导入先检查全部路径、大小、身份、哈希和由后端提供的格式验证器；不接受未知格式、已有输出目录、Windows路径别名或清单外文件。模型专属结构链/分数语义仍由T18处理。
- 最终验证：指定E盘核心Python执行`pytest -q tests/test_peptide_runners.py tests/test_peptide_state.py tests/test_peptide_schemas.py --basetemp <E盘独立测试目录>`：36 passed。最初默认pytest临时目录受限，改为E盘隔离目录后完成；未删除既有用户文件。
- 下一任务T10：用独立生成环境离线加载PepMLM并生成少量公开方法案例，保留模型与输入哈希；正式靶标仍待研究团队确认。

## T10：PepMLM真实生成

- 状态`passed`；分支`codex/peptide-t10-pepmlm`，起始提交`e191f5d`。新增统一生成器协议、离线PepMLM适配器与可复现公开方法验收脚本。
- 模型配置、词表及2.43 GiB权重全部从本地读取，记录逐文件SHA256；local_files_only与trust_remote_code=false、weights_only=true禁止远程代码与后台补下载。使用上游固定源码3169c4920f8c的末端mask、top-k分类采样及逐位置mask PPL定义，采用每样本seed+index便于精确续跑；PPL是原生伪困惑度，不是实验亲和力。
- 输入要求明确的单链选定序列、target_version、project_mode和input_status；research必须ready。校验总token长度并禁止静默截断。PPL采用上游逐位置循环实现，batch=1；OOM不伪造结果，也不自动改受体。
- 真实公开输入：上游data/pepnn_test.csv首行，PDB 6VME受体链B；来源CSV SHA256、原始受体序列与行号存于演示target_source.json。没有把它当正式α5β1输入。
- `scripts/validate_pepmlm_demo.py --resource-dir E:/生物信息学/小肽设计资源包 --output-dir E:/生物信息学/peptide_runs/method_demos/t10-pepmlm-20261103`由generation-py311解释器执行：5/5条15 aa候选、5个独立化学身份；完整重复约6.42秒，CUDA峰值2,693,628,416字节（约2.51 GiB），不含模型加载耗时。
- 初次真实推理在第一样本落盘后遇到候选API名称错误（register应为add_candidate）；修复后恢复已有第一样本并真实执行其余4条。随后同硬件同种子独立重复5条，包含token ID、top-k logits和PPL的原始记录完全一致；续跑executed_samples=0。证据docs/peptide_pepmlm_validation.json；真实逐样本、候选与来源事件保存在演示目录first/repeat。
- 每条原始样本带内容哈希，输入/模型/配置签名不匹配拒绝续用；候选JSONL为派生产物并与检查点核对，损坏时拒绝冒充成功。非法采样保留原始token与invalid_output，不自动补足。GPU串行执行由T09共享调度器承载，直接调用适配器的开发者需自行持有GPU锁。
- 验证：tests/test_peptide_pepmlm.py与tests/test_peptide_candidates.py共24 passed；覆盖输入预算/长度、特殊残基、缺权重、未确认research目标，不以占位模型测试声称推理成功。真实推理由上述GPU案例证明。
- 边界：未验证更长受体、PepTune或结构前向推理；这些候选的结合、激活及促血管生成功能均未验证。下一任务T11初筛与有限采样，以及T13独立PepTune能力核查。

## T11：初筛和有限采样

- 状态`passed`；分支`codex/peptide-t11-filters`，起始提交`45fd88e`。接口FilterRules、evaluate_candidate、filter_candidates、bounded_sample；仅处理可追溯的完整Candidate记录，生成来源由T10保留。
- 分开记录retained/excluded/error及所有规则：合法标准氨基酸、长度、完整模式、候选化学身份哈希一致性、首版支持的游离端线性L肽、精确化学重复。不同化学形式不会按序列直接合并；不支持的形式保留原始输入。聚集、溶血等科学指标等待T14，不凭序列直觉硬设阈值。
- 合成禁用motif、最长同残基连续次数由调用者显式配置，默认不设经验排除规则。采样按单次尝试计数，目标达到/预算耗尽/后端不可用有独立停止原因；OOM和缺环境/权重立即停，不重复消耗资源。逐条on_record回调支持调用方立即持久化；保留每次原始输入，报告实际缺口和重复率。
- 测试：filters、PepMLM输入与候选身份联合30 passed，含全通过、全排除、全非法、多重理由、高重复、仅少量合格、身份篡改及后端错误停止。满足attempts=retained+excluded+error，不生成补位序列。
- 将T10五条真实方法候选交给默认初筛：5 retained，0 excluded，0 error；结果E:/生物信息学/peptide_runs/method_demos/t11-filters-20261103/filters.json。通过这里只表示格式、化学支持和长度等条件合格，不表示具有结合或功能活性。
- 下一依赖任务T13（PepTune上游入口与能力审计），之后T14–T20；CLI/网页及完整结构计算仍未交付。本批保留既有网页修改，未合并main、未发布。

本批最终联合回归（2026-11-03）：使用E盘core-py311解释器执行当前全部tests/test_peptide_*.py，110 passed，27.64秒；192条告警均来自既有Matplotlib/pyparsing弃用提示。CSV/JSON台账状态逐项一致；Git自检未发现本次未提交实现，原有web/web_ui.py及未跟踪用户文件保持原状。未执行统一CLI/网页原功能回归（本批未修改其代码），未将此回归记为尚未实施的T31通过。
