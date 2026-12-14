from pathlib import Path
import hashlib
import json
import shutil

workspace = Path('E:/生物信息学')
source = workspace/'Script'
root = workspace/'α5β1_第二轮筛选_核心代码_20261112'
root.mkdir(exist_ok=False)
sources = {}


def copy_file(original, relative):
    destination = root/relative
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(original, destination)
    sources[Path(relative).as_posix()] = str(original)


files = ['scripts/screen_a5b1_stage2.py', 'config/a5b1_stage2_review_20261112.json',
         'src/peptide_design/__init__.py', 'src/peptide_design/properties.py',
         'src/peptide_design/filters.py', 'src/peptide_design/candidates.py',
         'src/peptide_design/schemas.py', 'src/peptide_design/schema_defs/peptide_records.schema.json',
         'src/peptide_design/schema_defs/peptide_config.schema.json',
         'tests/test_peptide_properties.py', 'tests/test_peptide_filters.py',
         'tests/test_peptide_candidates.py', 'tests/test_peptide_schemas.py', 'LICENSE',
         'docs/a5b1_stage2_screening_20261112.md']
for file in files:
    copy_file(source/file, file)
raw = workspace/'peptide_runs/a5b1-20261112'
raw_paths = sorted(p for p in (raw/'arms').rglob('*') if p.is_file())
raw_paths += sorted(p for p in (raw/'reports').iterdir() if p.is_file())
raw_paths += [raw/name for name in ('campaign_manifest.json', 'decision_freeze.md', 'run_summary.json')]
for path in raw_paths:
    copy_file(path, Path('data/first_round')/path.relative_to(raw))
reports = workspace/'peptide_runs/a5b1-stage2-20261112-final'
for path in sorted(reports.iterdir()):
    if path.is_file():
        copy_file(path, Path('reference_results')/path.name)
copy_file(workspace/'.codex_tmp/a5b1-stage2-resources.json', 'environment_reference/resources.json')

documents = {
'README.md': '''# α5β1 第二轮筛选核心代码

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
''',
'01_核心代码导读.md': '''# 核心代码导读

## 调用关系

```text
首轮 manifest + 65条候选表 + 原始样本/身份/初筛 + 冻结协议
  └─ scripts/screen_a5b1_stage2.py::run
       ├─ 写 protocol.json 和 INPUT_RECEIPTS.json（先冻结再计算）
       ├─ audit_inputs：核对80次尝试、合法样本、seed、身份、初筛、PPL与分支内名次
       │    └─ properties.sequence_properties
       │         ├─ filters.evaluate_candidate（复用原有化学身份验证）
       │         └─ Biopython：质量、电荷、pI、GRAVY
       ├─ apply_review → review_flags + chemistry_notes
       ├─ pick → choose_representatives（每个arm独立，PPL + 直接近重复审阅）
       ├─ 宽松/基础/保守阈值复算、全池相似度矩阵
       └─ CSV/JSONL/FASTA/报告 + 再核对原始输入SHA-256
```

## 性质计算：`src/peptide_design/properties.py`

`sequence_properties(candidate)` 只接受身份一致、自由 N/C 端、线性、标准 L 氨基酸的候选。修饰/端基改变/身份不一致会报错，不静默按普通序列处理。
输出平均和单同位素质量、pH 6.5/7.4/8.0 电荷、pI、Kyte–Doolittle GRAVY、最高窗口疏水性、疏水残基比例、组成 Shannon 熵、最大单残基比例、最长同残基串及 Cys 位置。

质量按未成二硫键的还原态计算，电荷包含端基；pI 在 [0,14] 范围二分查找。数值是序列模型估计，未建模离子强度/糖基化/构象等环境因素。
本轮均为15 aa；窗口疏水性为5 aa。函数也支持短于5 aa的输入，实际窗口大小会记录为 `hydropathy_window_aa`。
没有用蛋白不稳定指数或二级结构组成倾向预测15 aa肽的半衰期/三维结构。

`ReviewRules` 定义可修改且有校验的规则。`review_flags` 保存所有触发项。熵、重复、富集等指标有关联，不把标记数相加伪造一个综合质量分。
`chemistry_notes` 对含 Cys 的候选提示巯基、氧化和寡聚化审阅；两个 Cys 不会自动变成环肽。

## 分流与代表选择：`scripts/screen_a5b1_stage2.py`

先区分原输入是胞外、全亚基还是胞内尾，再记录性质标记：

- 胞内尾：全部保留为 `intracellular_hold`，性质标记仍保存。
- 胞外/全亚基触发性质规则：`properties_review_hold`。
- 全亚基且未触发性质规则：`conditional_site_review`，不能认定实际结合位点在胞外。
- 胞外且未触发性质规则：`eligible_for_structure_review`。

`choose_representatives` 对同一 arm 中可推进的序列按 PPL 升序取最多2条；每条新代表与已选代表逐位一致率须低于0.8。
无跨arm PPL排名、无强制最少名额。其他可推进候选继续作为备份，不会删除。全亚基储备单独选取，不与胞外队列混列。
0.8仅是本批等长肽的多样性管理规则，不表示结构或功能等价。全池矩阵和近重复对都保存。

## 追溯与缺失值

候选的系统 ID、identity_hash、arm、原始 sample_index、seed 和原始样本相对路径随输出保留。展示/筛选不改变化学身份。
`audit_inputs` 对候选表与原始记录不一致直接报错；输出目录已存在也会拒绝，以免覆盖旧结果。
运行前后核对159个输入文件的SHA-256；失败时不会生成 `audit.json` 通过声明。
未执行的模型预测在JSON中为 `null`，CSV中为 `NA`；没有填成0分。

## 方法依据

- [Biopython ProtParam 1.85](https://biopython.org/docs/1.85/api/Bio.SeqUtils.ProtParam.html)
- [Biopython IsoelectricPoint 1.85](https://biopython.org/docs/1.85/api/Bio.SeqUtils.IsoelectricPoint.html)
- 本轮筛选阈值和代表数预算由分析者设定，来源是 `config/a5b1_stage2_review_20261112.json`，没有外部文献认证声明。
''',
'02_运行与复现.md': '''# 运行与复现

## 已验收环境

本机 Python 3.11.16、Biopython 1.85、numpy 2.2.6、jsonschema 4.24.0；测试 pytest 8.4.1。
性质筛选仅需CPU，顺序处理65条序列，无模型权重和公共MSA请求。未改变现有Python环境。
另一台电脑如需重建环境，可在独立虚拟环境中安装 `requirements.txt`；测试另装 `requirements-test.txt`。
提供锁定版本以便复算，不代表在所有系统重新安装验收。

## 原机运行（在本包目录打开 PowerShell）

```powershell
$pythonExe = 'E:\\生物信息学\\peptide_envs\\generation-py311\\python\\python.exe'
& .\\reproduce.ps1 -PythonExe $pythonExe
```

默认结果为本包 `runs/reproduction`。该目录存在时会报错；第二次运行指定新路径：

```powershell
& .\\reproduce.ps1 -PythonExe $pythonExe -OutputDir '.\\runs\\reproduction_02'
```

等价Python命令：

```powershell
$env:PYTHONUTF8 = '1'
& $pythonExe .\\scripts\\screen_a5b1_stage2.py `
    --manifest .\\data\\first_round\\campaign_manifest.json `
    --input-root .\\data\\first_round `
    --protocol .\\config\\a5b1_stage2_review_20261112.json `
    --output .\\runs\\reproduction_manual
```

模型和原电脑路径不用于本轮复算。`reference_results` 是交付快照，保留不变。

## 检查代码包与测试

```powershell
& $pythonExe .\\verify_package.py
$env:PYTHONPATH = (Join-Path $PWD 'src')
& $pythonExe -m pytest .\\tests -q
```

`SOURCE_MANIFEST.json` 覆盖源代码、输入、配置、参考报告和说明。`VERIFICATION.json` 记录打包后的实际核对结果。
测试覆盖化学身份/端基拒绝、独立参考质量、酸性pI搜索范围、阈值边界、来源错配和分支内多样性选择，并包含原有身份/schema/基础筛选回归。

## 修改参数

复制配置到新文件，再明确修改 `rules`、`sensitivity_rules`、`max_representatives_per_arm` 等字段并记录原因；运行到新输出目录。
改变阈值不会修改历史数据，也不应回写旧 `reference_results`。新生物学门槛需要实验/方法证据，不能把管理阈值包装成验证结果。

## 阅读输出

先看 `README.md`，再看 `candidate_review.csv` 全表和 `primary_structure_review.csv` 的9条代表。
12条全亚基条件储备中另选4条代表，见 `conditional_site_reserve.csv`。`review_holds.csv` 保存26条暂缓候选。
`sensitivity_candidates.csv` 显示每条在三套阈值下的去向；基础胞外可推进27条，保守15条、宽松31条。
只有后续完整受体背景下的结构/界面与实验验证能进一步判断结合和激活。本包不把9条代表称为有效命中。
''',
'requirements.txt': 'biopython==1.85\nnumpy==2.2.6\njsonschema==4.24.0\n',
'requirements-test.txt': '-r requirements.txt\npytest==8.4.1\n',
'reproduce.ps1': '''param(
    [string]$PythonExe = 'python',
    [string]$OutputDir = (Join-Path $PSScriptRoot 'runs/reproduction')
)
$ErrorActionPreference = 'Stop'
$env:PYTHONUTF8 = '1'
& $PythonExe (Join-Path $PSScriptRoot 'scripts/screen_a5b1_stage2.py') `
    --manifest (Join-Path $PSScriptRoot 'data/first_round/campaign_manifest.json') `
    --input-root (Join-Path $PSScriptRoot 'data/first_round') `
    --protocol (Join-Path $PSScriptRoot 'config/a5b1_stage2_review_20261112.json') `
    --output $OutputDir
if ($LASTEXITCODE -ne 0) { throw "Screening failed (exit $LASTEXITCODE)" }
''',
'verify_package.py': '''from pathlib import Path
import hashlib
import json

root = Path(__file__).resolve().parent
manifest = json.loads((root/'SOURCE_MANIFEST.json').read_text(encoding='utf-8'))
for row in manifest['files']:
    path = (root/row['path']).resolve()
    if root not in path.parents:
        raise ValueError('Manifest path outside package')
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != row['sha256']:
        raise ValueError(f"Missing or changed file: {row['path']}")
print(f"Verified {len(manifest['files'])} files by SHA-256")
'''
}
for name, content in documents.items():
    (root/name).write_text(content, encoding='utf-8')
rows = []
for path in sorted(root.rglob('*')):
    if path.is_file():
        relative = path.relative_to(root).as_posix()
        rows.append({'path': relative, 'source': sources.get(relative, 'authored_for_this_package'),
                     'sha256': hashlib.sha256(path.read_bytes()).hexdigest(), 'bytes': path.stat().st_size})
(root/'SOURCE_MANIFEST.json').write_text(json.dumps({'date': '2026-11-12', 'files': rows}, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps({'package': str(root), 'files': len(rows), 'total_bytes': sum(r['bytes'] for r in rows)}, ensure_ascii=False))
