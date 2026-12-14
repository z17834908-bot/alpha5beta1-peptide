from pathlib import Path
from collections import Counter
from datetime import datetime,timezone,timedelta
import csv,hashlib,json

w=Path('E:/生物信息学');run=w/'peptide_runs/a5b1-stage3-20261112';production=run/'local_subunit_calibrated';report=run/'reports'
state=json.loads((production/'jobs/bda17ed5c5b647e69b59f24f988d1f07/status.json').read_text())
assert state['status']=='completed'
summary=json.loads((report/'summary.json').read_text(encoding='utf-8'))
rows=json.loads((report/'candidate_summary.json').read_text(encoding='utf-8'))
models=json.loads((report/'models.json').read_text(encoding='utf-8'))
assert summary['successfully_imported_predictions']==18 and len(rows)==9
assert all(r['valid_seed_count']==2 and not r['import_errors'] for r in rows)
for row in rows:
    group=[m for m in models if m['candidate_id']==row['candidate_id']]
    assert {m['seed'] for m in group}=={20261112,20261113}
    assert {m['model'] for m in group}=={1}
receipts=json.loads((w/'peptide_runs/a5b1-stage2-20261112-final/INPUT_RECEIPTS.json').read_text())
for file,sha in receipts.items():assert hashlib.sha256((w/'peptide_runs/a5b1-20261112'/file).read_bytes()).hexdigest()==sha,file
old_manifest=json.loads((w/'α5β1_第二轮筛选_核心代码_20261112/SOURCE_MANIFEST.json').read_text(encoding='utf-8'))
unchanged_stage2=0
for item in old_manifest['files']:
    if item['path'].startswith('reference_results/'):
        file=w/'peptide_runs/a5b1-stage2-20261112-final'/Path(item['path']).name
        assert hashlib.sha256(file.read_bytes()).hexdigest()==item['sha256']
        unchanged_stage2+=1
with (production/'device_telemetry.csv').open() as handle:
    telemetry=[x for x in csv.DictReader(handle) if x['job_status']=='running']
device_peak=max(float(x['device_total_used_MiB']) for x in telemetry)
host_min=min(float(x['host_available_memory_GiB']) for x in telemetry)
with (w/'peptide_runs/a5b1-stage2-20261112-final/candidate_review.csv').open(encoding='utf-8-sig',newline='') as handle:
    all_candidates=list(csv.DictReader(handle))
by_id={r['candidate_id']:r for r in rows}
all_rows=[]
for row in all_candidates:
    identifier=row['candidate_id']
    if identifier in by_id:
        stage3=by_id[identifier]['status'];reason='已执行完整胞外单亚基＋肽两个种子，见局部姿态审阅；未作生物学淘汰'
    elif row['disposition']=='eligible_for_structure_review':
        stage3='extracellular_backup_not_predicted';reason='胞外备份，未进入本轮9条结构预算'
    elif row['disposition']=='conditional_site_review':
        stage3='conditional_reserve_not_predicted';reason='全亚基来源的条件储备，本轮未预测'
    else:
        stage3=row['disposition'];reason='保留第二步暂缓原因，本轮没有新增结构判断'
    all_rows.append({'candidate_id':identifier,'sequence':row['sequence'],'source_arm':row['arm_id'],
                     'stage2_disposition':row['disposition'],'stage3_status':stage3,'reason':reason})
with (report/'all_65_candidate_disposition.csv').open('w',encoding='utf-8-sig',newline='') as handle:
    writer=csv.DictWriter(handle,fieldnames=list(all_rows[0]));writer.writeheader();writer.writerows(all_rows)
execution={'completed_at':datetime.now(timezone(timedelta(hours=8))).isoformat(),
    'formal_candidate_jobs':9,'formal_subunit_predictions_imported':18,
    'full_heterodimer_predictions_completed':0,'full_heterodimer_status':'resource_failed_at_this_run_memory_settings',
    'full_heterodimer_resource_gate':'90% device memory fraction, no unified-memory oversubscription; not a theoretical lower bound',
    'candidate_status_counts':summary['status_counts'],'all_65_status_counts':dict(Counter(r['stage3_status'] for r in all_rows)),
    'prediction_scope':'full single ectodomain+peptide followed by resolved-coordinate context mapping',
    'actual_model_ids':[1],'actual_random_seeds':[20261112,20261113],'actual_max_msa':'64:128',
    'actual_precision':'bfloat16','actual_fused_weights':False,'actual_fast_kernels':False,
    'original_formal_input_files_unchanged':len(receipts),'stage2_result_files_unchanged':unchanged_stage2,
    'supervised_wall_seconds_including_gpu_queue':state['wall_seconds'],
    'sampled_device_total_memory_peak_MiB':device_peak,'sampled_host_available_memory_min_GiB':host_min,
    'telemetry_scope':'5-second samples of whole-device usage, including desktop; not an exact per-process peak',
    'no_candidate_eliminated_for_OOM_or_diagnostic_score':True,'new_peptide_generation_performed':False,
    'binding_or_activation_validated_candidates':0,
    'untested_extracellular_backups':18,'untested_whole_subunit_conditional_reserve':12}
(run/'execution_summary.json').write_text(json.dumps(execution,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
content=(report/'README.md').read_text(encoding='utf-8')
content+='\n## 全池去向与资源记录\n\n'
content+='本轮只预测9条优先候选；胞外池其余18条和全亚基条件储备12条未进行结构推理。16条性质暂缓与10条胞内体系暂缓保留原有状态。全65条去向见 `all_65_candidate_disposition.csv`。\n\n'
content+=f'首轮{len(receipts)}个输入文件和第二步{unchanged_stage2}个结果文件SHA-256保持一致。正式推理受监督总时长（含GPU排队）为{state["wall_seconds"]:.1f}秒。设备总显存采样峰值{device_peak:.0f} MiB，包含桌面等占用，不是单进程精确峰值。\n'
(report/'README.md').write_text(content,encoding='utf-8')
completion=f'''# α5β1 第三步结构筛选完成记录

日期：2026-11-12。分支：`codex/a5b1-stage3-structure-20261112`。

本次完成9条优先候选的18个单亚基＋肽预测与逐种子界面/实验背景审阅。
正式去向：{json.dumps(summary['status_counts'],ensure_ascii=False)}。
完整1677 aa三链在本轮90%显存分配且不超额分配的配置下失败；不将该资源失败作为生物学淘汰依据。

模型1、种子20261112/20261113、最多3 recycles、实际MSA64:128、BF16、非融合投影、常规计算内核；对应完整单亚基954/708 aa均保留。
已知官方输入的对照经过校准：同输入的16:32未复现高置信度，64:128配置平均pLDDT约93.9。此前浅MSA候选运行全部标记诊断，不用于淘汰。
需要区分受体自身不稳定、肽定位不确定与生物学无活性；当前没有结合、激活或安全性验证。

新代码：4个批次/适配/分析脚本、structures输入/界面/背景模块及相关测试。独立批次入口未接入网页或完整项目阶段调度。
第一轮159个输入文件与第二步17个结果文件运行后哈希一致。未修改用户已有web改动或其他任务文件，未更改版本号。
测试、整理包及独立目录结果复核的最终证据见 `α5β1_第三步筛选_核心代码_20261112/VERIFICATION.json`。

正式报告：`E:\\生物信息学\\peptide_runs\\a5b1-stage3-20261112\\reports\\README.md`。
原始预测：`E:\\生物信息学\\peptide_runs\\a5b1-stage3-20261112\\local_subunit_calibrated\\predictions`。
'''
(w/'Script/docs/a5b1_stage3_structural_screening_20261112.md').write_text(completion,encoding='utf-8')
print(json.dumps(execution,ensure_ascii=False,indent=2))
