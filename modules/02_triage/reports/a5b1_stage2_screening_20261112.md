# α5β1 第二轮筛选完成记录

日期：2026-11-12（Asia/Shanghai）。分支：`codex/a5b1-stage2-screen-20261112`。

## 完成范围

依据项目三人共同执行手册步骤 5，对首轮 65 条合法候选执行序列性质与实验可达性审阅。
本轮新增 `src/peptide_design/properties.py`、`scripts/screen_a5b1_stage2.py`、冻结配置和针对身份/化学、质量、pI、边界比较、来源及多样性选择的测试。
未修改首轮结果、其他工作区改动或项目版本号。

## 实际结果

- 胞外结构审阅池 27 条，取分支内代表 9 条；其中 8 条含 Cys。
- 全亚基条件储备 12 条，取代表 4 条；结合位点/胞外可达性待确认。
- 性质标记暂缓 16 条；胞内递送/验证体系暂缓 10 条。
- 宽松/基础/保守规则的胞外可推进池分别为 31/27/15 条，代表分别为 11/9/7 条。

所有 65 条均保留。阈值为分析者设定的探索性管理规则，没有预注册或实验验证声明。未使用全局 PPL 排名。
分子量、电荷、pI、疏水性由实际安装的 Biopython 1.85 计算。毒性、溶血、溶解度模型、聚集模型、亲和力、复合物结构和激活未执行。

## 运行

```powershell
$env:PYTHONUTF8 = '1'
& 'E:\生物信息学\peptide_envs\generation-py311\python\python.exe' `
    'E:\生物信息学\Script\scripts\screen_a5b1_stage2.py' `
    --manifest 'E:\生物信息学\peptide_runs\a5b1-20261112\campaign_manifest.json' `
    --protocol 'E:\生物信息学\Script\config\a5b1_stage2_review_20261112.json' `
    --output 'E:\生物信息学\peptide_runs\a5b1-stage2-20261112-final'
```

上述是已执行命令；输出目录已存在，重现必须改用新的输出目录。`--input-root` 支持将不变的输入树迁移到整理包内，避免依赖原机绝对路径。

正式交付结果：`E:\生物信息学\peptide_runs\a5b1-stage2-20261112-final`。
早先 `a5b1-stage2-20261112` 是首次执行快照，后续完善了描述符窗口字段、来源排名校验和含 Cys 统计；以 `-final` 目录为准，原快照保留。

## 校验与后续接口

`audit.json` 记录 159 个首轮输入文件运行前后 SHA-256 一致、65 条来源与原始样本/注册身份/初筛核对通过。
针对性单元测试 12 项通过；整理包还执行独立路径下的全量重算与产物对照，最终验证证据见包内 `VERIFICATION.json`。

`primary_structure_review.fasta/csv` 是后续结构审阅入口，`conditional_site_reserve.fasta/csv` 是条件储备。FASTA 未更改端基或自动形成二硫键。
在完整 α5β1 背景下获得结构与界面证据后，才可讨论是否进入实验候选；本轮不是合成清单或活性验证。
