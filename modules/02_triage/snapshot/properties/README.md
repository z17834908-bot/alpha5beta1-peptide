# α5β1 第二轮筛选核心代码

整理日期：2026-11-12。本包对应首轮 65 条合法候选的**序列性质与实验可达性筛选**，没有新增生成或执行结构预测。

结果：27 条胞外可推进、12 条全亚基条件储备、16 条性质暂缓、10 条胞内体系暂缓。胞外代表 9 条，全亚基储备代表 4 条。
9 条胞外代表中 8 条含 Cys；后续需要明确游离巯基/氧化状态。本轮不是合成采购清单。

建议依次阅读：

1. [结果报告](reference_results/README.md)：每条代表、分流统计、风险和阈值敏感性。
2. [核心代码导读](01_核心代码导读.md)：各函数职责、调用关系、关键算法。
3. [运行与复现](02_运行与复现.md)：依赖、运行命令、复现和校验。
4. [性质计算模块](src/peptide_design/properties.py) 与 [批次筛选入口](scripts/screen_a5b1_stage2.py)。

```text
本包/
├─ scripts/screen_a5b1_stage2.py       批次入口、来源核对、输出报告
├─ src/peptide_design/properties.py   描述符、风险标记、分支内多样性选择
├─ src/peptide_design/                原有身份、schema、基础筛选依赖
├─ config/                           本轮冻结协议与敏感性规则
├─ data/first_round/                 首轮正式样本、身份与初筛记录（原样副本）
├─ reference_results/                本轮真实输出（不作为重新运行目录）
├─ tests/                            性质、来源、身份、schema 相关测试
├─ reproduce.ps1                     可迁移路径的 PowerShell 入口
├─ verify_package.py                 逐文件 SHA-256 检查
├─ requirements.txt / requirements-test.txt
├─ environment_reference/resources.json
├─ SOURCE_MANIFEST.json / VERIFICATION.json
└─ LICENSE
```

本包不需要 PepMLM 权重、torch、GPU 或联网即可重算性质筛选。首轮生成代码仍见此前的 `α5β1_PepMLM_重要代码_20261112` 包。
`data/first_round/campaign_manifest.json` 保留原机历史绝对路径；入口通过 `--input-root` 显式重定位，不改写历史文件。
历史冻结记录中的产品规格/价格只作来源快照，不代表当前报价或采购建议。
所有正式运行核心源码和记录均与来源文件按 SHA-256 核对。打包验收见 `VERIFICATION.json`。

阈值是探索性管理规则，不是实验验证的生物学淘汰线。溶解度、毒性、溶血、亲和力、复合物结构及激活未执行。
未使用 PepTune。本包输出只用于下一步审阅，不能声称已获得有效 α5β1 激动肽。
