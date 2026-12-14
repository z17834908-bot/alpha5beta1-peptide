# α5β1 PepMLM 重要代码包

整理日期：2026-11-12。本包对应本项目已经跑完的 PepMLM 首轮：80 次正式尝试、65 次合法输出、65 个独立化学身份、15 次含 X 的无效输出。公开方法例的 5 次尝试单独保存。

本包收录实际执行过的核心代码、必要依赖、12 个靶序列参考、配置快照及中文导读。模型权重和 Python 环境仍使用本机已有版本。运行核心代码逐文件保持原样；新增的 `prepare_campaign.py` 只处理本机路径与配置副本。

## 先看哪些文件

| 阅读顺序 | 文件 | 解决的问题 |
|---:|---|---|
| 1 | [01_核心代码导读.md](01_核心代码导读.md) | 怎样从靶序列生成肽，PPL 怎样计算，去重如何保留来源 |
| 2 | [02_参数与运行说明.md](02_参数与运行说明.md) | 参数在哪改、输入范围、如何检查/运行/汇总 |
| 3 | [scripts/run_a5b1_pepmlm_campaign.py](scripts/run_a5b1_pepmlm_campaign.py) | 按 arm 顺序执行整个批次 |
| 4 | [shared/code/run_generation.py](shared/code/run_generation.py) | 执行单个输入的生成和基础筛选 |
| 5 | [shared/code/src/peptide_design/generators/pepmlm.py](shared/code/src/peptide_design/generators/pepmlm.py) | 模型加载、top-k 采样、PPL 和续跑 |
| 6 | [scripts/summarize_a5b1_pepmlm_campaign.py](scripts/summarize_a5b1_pepmlm_campaign.py) | 汇总合法/无效输出、身份交集和近重复 |

## 代码调用关系

```text
campaign_manifest.json + FASTA
  └─ run_a5b1_pepmlm_campaign.py
       └─ shared/code/run_generation.py（每个 arm 独立进程）
            ├─ PepMLMGenerator.validate_inputs / prepare
            ├─ PepMLMGenerator.generate
            │    ├─ _sample：一次 top-k 采样 + 逐位 mask 计算 PPL
            │    └─ CandidateRegistry：化学身份、生成事件、样本检查点
            └─ filter_candidates：格式、长度、化学支持与完全重复

已有样本 + member_record.json + filters.json
  └─ summarize_a5b1_pepmlm_campaign.py
       └─ CSV、JSON、中文摘要（只做分支内 PPL 排名）
```

## 目录说明

```text
本代码包/
├─ README.md、01_核心代码导读.md、02_参数与运行说明.md
├─ prepare_campaign.py                 本机路径配置工具（新增）
├─ scripts/                            两个已执行过的批次脚本
├─ shared/
│  ├─ code/
│  │  ├─ run_generation.py              单输入入口
│  │  ├─ src/peptide_design/             生成、身份、筛选、schema、续跑依赖
│  │  └─ LICENSE                       原项目许可证
│  ├─ demo/                            公开方法例与权重哈希参照
│  └─ inputs_20261106/                  12 个输入 FASTA、目录和来源记录
├─ records/                            原批次配置、决策、运行摘要、资源记录
├─ reference_reports/                  已完成首轮的报告副本
├─ environment_reference/              历史已验收环境的依赖清单
├─ SOURCE_MANIFEST.json                来源路径、SHA-256 和文件大小
└─ VERIFICATION.json                   本次打包后的验证记录
```

## 使用范围

当前代码覆盖靶序列校验、PepMLM 生成、基础筛选、化学身份登记、续跑和结果汇总。PepTune 优化、完整 α5β1 复合物预测、结合亲和力、激活功能与湿实验尚不属于本包的已验收能力。

`reference_reports/` 用于查看本次真实结果。若只学习代码，按导读阅读即可。若需要运行，先按运行说明生成新的本机配置；`records/campaign_manifest_20261112.json` 含原电脑绝对路径，是历史记录。

`shared/code/LICENSE` 适用于随包收录的项目代码。模型权重未随包分发，模型来源和使用条款以已有权重目录中的 README 和其发布方说明为准。
