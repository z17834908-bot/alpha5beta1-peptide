from pathlib import Path
import hashlib,json,shutil

w=Path('E:/生物信息学');source=w/'Script';run=w/'peptide_runs/a5b1-stage3-20261112'
production=run/'local_subunit_calibrated';report=run/'reports'
summary=json.loads((report/'summary.json').read_text(encoding='utf-8'))
assert summary['successfully_imported_predictions']==18
root=w/'α5β1_第三步筛选_核心代码_20261112';root.mkdir(exist_ok=False)
origins={}
def copy(path,relative):
    destination=root/relative;destination.parent.mkdir(parents=True,exist_ok=True)
    shutil.copy2(path,destination);origins[Path(relative).as_posix()]=str(path)
def copy_tree(path,relative,exclude=()):
    for file in sorted(path.rglob('*')):
        if file.is_file() and not any(part in exclude for part in file.relative_to(path).parts):
            copy(file,Path(relative)/file.relative_to(path))
for file in ['scripts/run_colabfold_offline.py','scripts/prepare_a5b1_receptor_msa.py',
             'scripts/run_a5b1_subunit_screen.py','scripts/analyze_a5b1_subunit_screen.py',
             'scripts/screen_a5b1_stage2.py',
             'src/peptide_design/__init__.py','src/peptide_design/candidates.py',
             'src/peptide_design/schemas.py','src/peptide_design/filters.py',
             'src/peptide_design/properties.py','src/peptide_design/runners.py',
             'src/peptide_design/state.py','src/peptide_design/schema_defs/peptide_records.schema.json',
             'src/peptide_design/schema_defs/peptide_config.schema.json',
             'tests/test_peptide_interfaces.py','tests/test_peptide_properties.py',
             'tests/test_peptide_filters.py','tests/test_peptide_candidates.py','tests/test_peptide_schemas.py',
             'docs/a5b1_stage3_structural_screening_20261112.md','LICENSE']:
    copy(source/file,file)
copy_tree(source/'src/peptide_design/structures','src/peptide_design/structures',('__pycache__',))
for name in ['manifest.json','protocol.json','resources.json','calibration.json',
             'reference_geometry_controls.json','execution_summary.json']:
    copy(run/name,Path('records')/name)
copy_tree(run/'adapter_snapshots','adapter_snapshots')
copy_tree(run/'inputs','full_heterodimer_inputs')
copy_tree(report,'results')
for name in ['manifest.json','protocol.json','calibration.json','receipt.json','job.json','device_telemetry.csv']:
    copy(production/name,Path('production')/name)
copy_tree(production/'inputs','production/inputs')
copy_tree(production/'predictions','production/predictions')
copy_tree(production/'jobs','production/jobs')
copy_tree(run/'receptor_msa','receptor_msa',('matplotlib',))
copy_tree(run/'quality_control','quality_control')
copy_tree(run/'pilot','technical_pilot')
for name in ['full_size_pilot','full_size_minimal_msa','full_size_chunked','full_size_chunked_v2','full_size_calibrated']:
    copy_tree(run/name,Path('diagnostics')/name)
for job in (run/'jobs').iterdir():
    if job.is_dir():copy_tree(job,Path('diagnostic_jobs')/job.name)
for name in ['local_subunit','local_subunit_msa']:
    for filename in ['DIAGNOSTIC_ONLY.json','QUALITY_GATE.json','protocol.json','receipt.json','job.json']:
        if (run/name/filename).exists():copy(run/name/filename,Path('diagnostics')/name/filename)
    for filename in ['config.json','log.txt']:
        if (run/name/'predictions'/filename).exists():copy(run/name/'predictions'/filename,Path('diagnostics')/name/filename)
for name in ['7NWL.cif','3VI4.cif']:
    copy(w/'目标一_参考资料_未经导师确认'/name,Path('references')/name)
for name in ['candidate_review.csv','primary_structure_review.csv','conditional_site_reserve.csv','summary.json','audit.json','README.md']:
    copy(w/'peptide_runs/a5b1-stage2-20261112-final'/name,Path('stage2_reference')/name)
copy(w/'peptide_envs/structure-py311/installed_lock.txt','environment_reference/structure_installed_lock.txt')
status=summary['status_counts']
docs={
'README.md':f'''# α5β1 第三步：本机分步结构筛选核心代码

日期：2026-11-12。本包处理上一轮的 **9条胞外优先候选**，实际导入 **18个单亚基＋肽预测结果**。
本轮去向：{json.dumps(status,ensure_ascii=False)}。

**完整α5β1双亚基＋肽（1677 aa）在本轮显存配置下失败，未完成。**
本轮关闭显存超额分配，设置90%设备显存分配比例；这是当前配置的实测限制，不是所有8 GB配置的理论下限结论。
已执行的替代流程是：完整胞外单亚基（α5 954 aa 或β1 708 aa）＋15 aa肽预测，再映射到7NWL已解析坐标审阅另一亚基/糖链的局部遮挡。
这不是完整三链共同预测。没有把未解析区域当成可达，也没有把模型分数当成KD、激活或湿实验结果。

建议先读：

1. [正式结果与逐条判断](results/README.md)
2. [候选汇总CSV](results/candidate_summary.csv)
3. [核心代码导读](01_核心代码导读.md)
4. [运行与复核说明](02_运行与复核.md)
5. [校准比较](quality_control/comparison.csv)

冻结候选ID、来源arm和原始序列随每个输入及结果保留。原始候选没有删除，也没有改变其端基或自动形成二硫键。
同一模型两个随机种子不构成生物学 n=2。

本包包含可复核的原始PDB、置信度JSON、A3M、配置、模型权重哈希收据、失败日志、已解析实验结构与63项相关测试。
正式18个预测实际使用的90%显存适配器原样保存于 `adapter_snapshots/production_wrapper_90.py`，SHA-256与正式收据一致；当前脚本另支持显式分配比例，用于补充参考对照。
完整三链输入另存 `full_heterodimer_inputs/`，保留原始链顺序A=α5/B=β1/C=肽。
`records/manifest.json` 是冻结的完整三链输入快照，其初始状态字段不表示当前完成情况；实际状态见 `records/execution_summary.json`。

前期浅MSA/数值路径对照与显存失败是诊断数据，不能并入正式18个候选结构，也不能用于生物学淘汰。
RGDNP的双头部参考对照另行保存，构建体与肽长不同；也不计入9条正式候选。
该补充参考预测在90%/95%分配设置下出现显存分配警告，未获得可验收结果；不能作为阳性或阴性结果。
为控制打包体积，已取消的早期候选诊断批次只收录日志/配置/原因记录；完整原始诊断模型仍保存在原工作区 `peptide_runs/a5b1-stage3-20261112/local_subunit*`。
正式 `production/predictions/` 的全部模型和评分均已收录。

模型权重与Python环境不随包分发。分析复核只需轻量Python依赖；重新推理使用原机已验收结构环境。
源码、数据来源与SHA-256清单见 `SOURCE_MANIFEST.json`，实际验证见 `VERIFICATION.json`。
''',
'01_核心代码导读.md':'''# 核心代码导读

## 调用关系

```text
冻结的13份完整三链输入（9主候选＋4条件储备）
  ├─ 完整三链资源试算 → 原始OOM日志，未删减受体
  └─ 9份主候选 → prepare_a5b1_receptor_msa.py
        └─ 两条受体一次公开MSA查询与缓存（新肽序列未提交服务）
             └─ run_a5b1_subunit_screen.py
                  ├─ 验证化学身份、序列哈希、完整长度与校准记录
                  ├─ 复用受体MSA，加入单序列肽
                  └─ run_colabfold_offline.py → Multimer v3
                       ├─ 5个本地权重逐文件SHA-256门槛，禁止自动下载
                       ├─ 显式控制精度、参数融合、执行分块和MSA深度
                       └─ 检查完成标记、评分及PDB，防止OOM退出0假成功

analyze_a5b1_subunit_screen.py
  ├─ 核对实际运行配置与已通过的校准配置
  ├─ interfaces.py：链序列/置信度索引核验及肽界面度量
  └─ context.py：序列对齐、局部CA叠合、实验背景遮挡审阅
```

## 输入与复用MSA：`structures/inputs.py`

`validate_job_record` 明确要求完整α5/β1/肽为954/708/15 aa，链A/B/C身份和哈希一致；不允许静默截短或改变化学形式。
`subunit_peptide_msa` 和 `serialize_unpaired_chains` 保留所有对齐列和小写插入，以gap填充其他链。
单亚基路线保留对应受体完整胞外序列，另一亚基只在后处理参考坐标中检查，未共同折叠。

关键教训：`single_sequence` CLI模式会把实际MSA上限强制为1:1，即使输入了A3M。正式GPU任务使用已有A3M和适当的MSA模式，结果导入再次验证实际64:128。
公开MSA只查询一次两条人源受体，原始响应与缓存被保留；GPU推理复用A3M，无重复服务查询。

## 本地推理适配器：`scripts/run_colabfold_offline.py`

`verify_weights` 先验证全部5个Multimer v3权重，运行时只替换自动下载函数为严格本地门槛，不改写上游文件或权重。
内存设置限制本机GPU分配比例，关闭上游默认的4倍显存超额分配。`low_memory_config` 只降低执行分块，不改变残基或模型权重。
`require_output_artifacts` 防止上游记录OOM后仍返回退出码0而被当作成功；后续还会严格核对PDB链和完整置信度数组。

正式数值路径来自已通过对照的配置：64:128 MSA、BF16、非融合投影、常规内核、单模型两种子、最多3 recycles。
校准比较表保留7种配置/9个模型。16:32在本次已知案例中未复现高置信度，单改精度也未恢复；64:128对照平均pLDDT约93.9。
这是对本流程本次配置的校准，不是“所有浅MSA都无效”的普遍结论。

## 肽界面：`structures/interfaces.py`

输入验证要求链集合、链顺序、完整序列、序列SHA和PAE/pLDDT数组维度全部一致。错链、缺链、截断、非有限值都会报错。
接触定义为任意重原子距离≤5 Å；严重重叠定义为<2 Å。以残基对去重统计，另保留重原子对数。
肽与受体置信度分开报告；接触对双向PAE均值、肽接触残基数和重叠指标独立展示，不能用整体ipTM替代。
`evaluate_prediction` 支持完整三链的三类界面分开度量；本次正式结果采用 `evaluate_subunit_prediction`，不会冒充三链结构。
含Cys时保存肽内SG间距作为几何记录，不据此自动定义二硫键、修饰、环化或氧化状态。

## 实验背景：`structures/context.py`

先将已解析受体序列与冻结完整序列对齐，再选取预测接触区域附近的匹配CA进行局部叠合。
至少80%预测接触位点能映射且至少10个锚点才计算遮挡；局部RMSD>3 Å标记不可靠。
仅检查实际解析的另一亚基、糖残基和纤连蛋白。7NWL只解析α5 603/β1 441个残基，未解析区域无法评估。
碰到纤连蛋白只提示特定构象下的竞争可能；不能直接推断激动/拮抗。单构象、缺失糖枝、离子及未共同折叠均保留局限。

## 去向

肽pLDDT、接触对PAE、接触数量、重叠与两种子位点Jaccard采用明确的探索性管理阈值，不组成亲和力总分。
hold仅表示本流程没有可靠姿态证据；不证明无结合或无活性。通过局部姿态门槛也不等于可送合成或已验证有效。
未执行的亲和力/激活等字段保留null/NA。没有把诊断模型、条件储备或未计算候选计为成功。
''',
'02_运行与复核.md':'''# 运行与复核

## 只复核已生成结果

本机已验收分析环境：Python3.11、Biopython1.85、numpy2.2.6、scipy1.15.3、jsonschema4.24.0；测试pytest8.4.1。
可以在独立虚拟环境安装 `requirements-analysis.txt`。未在其他电脑重新安装验收，不保证跨设备重新推理逐字一致。

在本包根目录执行（修改解释器为实际路径）：

```powershell
$pythonExe = 'E:\\生物信息学\\peptide_envs\\generation-py311\\python\\python.exe'
$env:PYTHONUTF8 = '1'
& $pythonExe .\\scripts\\analyze_a5b1_subunit_screen.py `
  --run .\\production --reference .\\references\\7NWL.cif --output .\\reanalysis
$env:PYTHONPATH = (Join-Path $PWD 'src')
& $pythonExe -m pytest .\\tests -q
```

输出目录必须是新的目录。复核只读取已生成PDB/评分，不需GPU或联网，也不重复生成模型。
`SOURCE_MANIFEST.json` 记录每个包内文件的SHA-256和来源；`VERIFICATION.json` 记录本次测试及迁移目录复核结果。

## 重新推理

本机结构环境在WSL Ubuntu，已安装ColabFold1.6.3、AlphaFold-ColabFold2.3.20、JAX/JAXlib0.10.2。
先看 `production/calibration.json` 与 `quality_control/comparison.csv`，不要使用未通过校准的浅MSA配置。
以下Linux命令在包根目录运行，模型目录应包含已核验的 `params/params_model_*_multimer_v3.npz`：

```bash
/path/to/structure/python scripts/run_colabfold_offline.py \\
  --low-memory-chunks --unfused-weights \\
  --data-dir /path/to/AlphaFold --cache-dir /path/to/cache \\
  --receipt /path/to/new-run/receipt.json -- \\
  production/inputs /path/to/new-run/predictions \\
  --model-type alphafold2_multimer_v3 --msa-mode mmseqs2_uniref_env \\
  --num-models 1 --model-order 1 --num-recycle 3 \\
  --num-seeds 2 --random-seed 20261112 --max-msa 64:128 \\
  --no-use-fast-kernels --compile-mode fast --sort-queries-by length
```

输入是缓存A3M，因此此GPU命令无需重复查询MSA服务。不要把MSA模式改成single_sequence，否则实际深度会变成1:1。
如要用分析入口导入新推理结果，需同时将对应 `production/manifest.json`、`protocol.json` 和 `calibration.json` 保留在新运行根目录，且新运行配置必须一致。
包内 `run_a5b1_subunit_screen.py` 是原机Windows/WSL提交入口，依赖原工作区资源布局；上面的离线Linux命令适用于另行配置的相同结构环境。

## 本机限制与未完成范围

完整α5β1双亚基＋肽1677 aa在本轮通过校准的64:128、90%显存分配设置下失败，不能将9条单亚基结果写成完整异源二聚体结果。
4条全亚基条件储备，以及27条胞外池中其余18条备份，均未在本轮进行结构推理；原名单和后续接口保留。
对短肽的低置信度结果只能说明没有可靠姿态证据，不支持直接宣称无活性。当前没有结合、激活、细胞功能或安全性实验结果。
模型权重、实验材料与Python安装不随包分发。没有使用外部付费GPU，也没有改变本机全局环境或原始首轮/第二步记录。
''',
'requirements-analysis.txt':'biopython==1.85\nnumpy==2.2.6\nscipy==1.15.3\njsonschema==4.24.0\n',
'requirements-test.txt':'-r requirements-analysis.txt\npytest==8.4.1\n'
}
for name,text in docs.items():(root/name).write_text(text,encoding='utf-8')
rows=[]
for path in sorted(root.rglob('*')):
    if path.is_file():
        rel=path.relative_to(root).as_posix()
        rows.append({'path':rel,'source':origins.get(rel,'authored_for_this_package'),
                     'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
(root/'SOURCE_MANIFEST.json').write_text(json.dumps({'date':'2026-11-12','files':rows},ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'package':str(root),'files':len(rows),'bytes':sum(r['bytes'] for r in rows)},ensure_ascii=False))
