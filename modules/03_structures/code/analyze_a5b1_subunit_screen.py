"""Import exploratory subunit poses and inspect experimental heterodimer context."""
import argparse
from collections import Counter
import copy
import csv
import hashlib
import json
from pathlib import Path
import re
import statistics
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from peptide_design.structures.interfaces import (evaluate_subunit_prediction,
    provisional_flags, read_structure, site_jaccard)
from peptide_design.structures.context import map_to_reference


THRESHOLDS={'peptide_mean_plddt_min':70,'contact_peptide_residues_min':3,
            'bidirectional_contact_pair_pae_mean_max_A':10,'severe_overlap_pairs_max':0}


def dump(path,data):
    Path(path).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def table(path,rows,columns):
    with Path(path).open('w',encoding='utf-8-sig',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=columns,extrasaction='ignore');writer.writeheader()
        for row in rows:
            writer.writerow({k:'NA' if row.get(k) is None else json.dumps(row[k],ensure_ascii=False) if isinstance(row[k],(list,dict)) else row[k] for k in columns})


def check_run_configuration(actual_config,calibration):
    if calibration.get('status')!='passed':
        raise ValueError('Uncalibrated numerical path; diagnostic predictions cannot be used to screen candidates')
    settings=calibration['production_settings']
    if any(actual_config[key] != settings[key] for key in ['use_bfloat16','use_fuse','use_fast_kernels']):
        raise ValueError('Actual numerical path differs from its calibration')
    if (actual_config['max_seq'],actual_config['max_extra_seq']) != tuple(map(int,settings['max_msa'].split(':'))):
        raise ValueError('Actual MSA depth differs from the calibrated protocol; diagnostic outputs cannot be screened')
    if (actual_config['num_recycles'],actual_config['num_models'],actual_config['num_seeds']) != (3,1,2):
        raise ValueError('Actual models/seeds/recycles differ from the frozen protocol')
    return settings


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',required=True)
    parser.add_argument('--reference',required=True)
    parser.add_argument('--output',required=True)
    args=parser.parse_args();root=Path(args.run).resolve();out=Path(args.output).resolve()
    manifest=json.loads((root/'manifest.json').read_text(encoding='utf-8'))
    actual_config=json.loads((root/'predictions/config.json').read_text(encoding='utf-8'))
    calibration=json.loads((root/'calibration.json').read_text(encoding='utf-8'))
    settings=check_run_configuration(actual_config,calibration)
    out.mkdir(parents=True,exist_ok=False)
    dump(out/'review_protocol.json',{'thresholds':THRESHOLDS,'site_jaccard_review_min':0.5,
        'threshold_status':'exploratory management heuristics, no biological validation',
        'reference_coordinate_sha256':hashlib.sha256(Path(args.reference).read_bytes()).hexdigest()})
    models=[];candidates=[]
    for job in manifest['jobs']:
        imported=[];errors=[]
        for score in sorted((root/'predictions').glob(f"{job['job_label']}_scores_rank_*.json")):
            pdb=score.with_name(score.name.replace('_scores_','_unrelaxed_')).with_suffix('.pdb')
            try:
                metrics=evaluate_subunit_prediction(pdb,score,job['chains'])
                metrics['review_flags']=provisional_flags(metrics,THRESHOLDS)
                context,_=map_to_reference(read_structure(pdb),job['chains'],metrics,args.reference)
                model_seed=re.search(r'model_(\d+)_seed_(\d+)',score.name)
                if model_seed is None:raise ValueError('Missing explicit model/seed identity')
                if int(model_seed[1])!=1 or int(model_seed[2]) not in (20261112,20261113):
                    raise ValueError('Model/seed identity differs from the frozen protocol')
                record={'candidate_id':job['candidate_id'],'job_label':job['job_label'],'sequence':job['sequence'],
                        'source_arm':job['source_arm'],'receptor_role':job['chains'][0]['role'],
                        'model':int(model_seed[1]),'seed':int(model_seed[2]),
                        'pdb_file':pdb.relative_to(root).as_posix(),'scores_file':score.relative_to(root).as_posix(),
                        'pdb_sha256':hashlib.sha256(pdb.read_bytes()).hexdigest(),
                        'scores_sha256':hashlib.sha256(score.read_bytes()).hexdigest(),
                        **metrics,'experimental_context':context}
                models.append(record);imported.append(record)
            except (ValueError,KeyError,FileNotFoundError) as exc:
                errors.append({'file':str(score),'error':str(exc)})
        seeds={r['seed'] for r in imported}
        if len(seeds)!=len(imported):
            errors.append({'error':'Duplicate model/seed records; inspect before aggregation'})
        consistency=site_jaccard(imported[0]['contact_sites_canonical'],imported[1]['contact_sites_canonical']) if len(imported)==2 else None
        clear=sum(not r['review_flags'] for r in imported)
        # Passing this flag remains a pose-review outcome; no binding claim follows.
        if errors or len(seeds)<2:
            status='incomplete_prediction_or_import'
        elif clear==2 and consistency is not None and consistency>=0.5:
            status='provisional_local_pose_for_further_review'
        else:
            status='uncertain_local_pose_hold'
        candidate={'candidate_id':job['candidate_id'],'job_label':job['job_label'],'source_arm':job['source_arm'],
                   'sequence':job['sequence'],'full_subunit_length_aa':len(job['chains'][0]['sequence']),
                   'valid_seed_count':len(seeds),'clear_review_seed_count':clear,
                   'receptor_mean_plddt_median':statistics.median(r['receptor_mean_plddt'] for r in imported) if imported else None,
                   'receptor_mean_plddt_by_seed':{r['seed']:r['receptor_mean_plddt'] for r in imported},
                   'peptide_mean_plddt_median':statistics.median(r['peptide_mean_plddt'] for r in imported) if imported else None,
                   'contact_pair_pae_median_A':statistics.median(r['bidirectional_contact_pair_pae_mean_A'] for r in imported if r['bidirectional_contact_pair_pae_mean_A'] is not None) if any(r['bidirectional_contact_pair_pae_mean_A'] is not None for r in imported) else None,
                   'contact_site_jaccard':consistency,'review_flags_by_seed':{r['seed']:r['review_flags'] for r in imported},
                   'experimental_context_status_by_seed':{r['seed']:r['experimental_context']['mapping_status'] for r in imported},
                   'status':status,'full_heterodimer_prediction_status':'blocked_by_local_GPU_memory',
                   'binding_or_activity_validated':False,'import_errors':errors}
        candidates.append(candidate)
    dump(out/'models.json',models);dump(out/'candidate_summary.json',candidates)
    columns=['candidate_id','source_arm','sequence','full_subunit_length_aa','valid_seed_count',
             'clear_review_seed_count','receptor_mean_plddt_median','receptor_mean_plddt_by_seed','peptide_mean_plddt_median','contact_pair_pae_median_A',
             'contact_site_jaccard','review_flags_by_seed','experimental_context_status_by_seed',
             'status','full_heterodimer_prediction_status','binding_or_activity_validated']
    table(out/'candidate_summary.csv',candidates,columns)
    model_columns=['candidate_id','source_arm','sequence','model','seed','receptor_mean_plddt','receptor_contact_site_mean_plddt','peptide_mean_plddt',
                   'global_iptm','contact_peptide_residue_count','bidirectional_contact_pair_pae_mean_A',
                   'peptide_receptor_severe_overlap_pairs','review_flags','pdb_file','scores_file']
    table(out/'model_metrics.csv',models,model_columns)
    receptor_seed_rows=[]
    for role in sorted({m['receptor_role'] for m in models}):
        for seed in sorted({m['seed'] for m in models}):
            group=[m for m in models if m['receptor_role']==role and m['seed']==seed]
            if not group:continue
            values=[m['receptor_mean_plddt'] for m in group]
            receptor_seed_rows.append({'receptor_role':role,'seed':seed,'candidate_models':len(group),
                'receptor_mean_plddt_median':statistics.median(values),'receptor_mean_plddt_min':min(values),
                'receptor_mean_plddt_max':max(values)})
    table(out/'receptor_seed_summary.csv',receptor_seed_rows,
          ['receptor_role','seed','candidate_models','receptor_mean_plddt_median','receptor_mean_plddt_min','receptor_mean_plddt_max'])
    summary={'candidate_count':len(candidates),'successfully_imported_predictions':len(models),
             'status_counts':dict(Counter(c['status'] for c in candidates)),
             'full_heterodimer_predictions_successful':0,'binding_validated_candidates':0,
             'scope':'two-chain single-subunit fallback with resolved-coordinate post-mapping',
             'number_of_seeds_is_not_biological_n':True}
    dump(out/'summary.json',summary)
    lines=['# α5β1 本机分步结构探索', '',
           '完整 α5β1 胞外双亚基＋肽（1677 aa）在本机本轮显存配置下失败。以下采用明确的降级路线：',
           '**完整胞外单亚基＋肽预测 → 映射到 7NWL 已解析坐标检查局部遮挡**。两者不等同于完整三链共同预测。', '',
           f"共 {len(candidates)} 条主候选，实际导入 {len(models)} 个模型/种子结果；每条计划同一模型两个种子、3 recycles。", '',
           f"受体MSA经单个进程查询一次并缓存，肽采用单序列、没有独立同源MSA；MSA采样上限{settings['max_msa']}，无模板。",
           '阈值是探索性审阅规则，不是亲和力/活性判别器；结果按原分支展示，不建立全局亲和力排名。', '',
           '| 分支 | 肽序列 | 有效种子 | 受体pLDDT中位数 | 肽pLDDT中位数 | 接触对PAE中位数 Å | 位点Jaccard | 去向 |',
           '|---|---|---:|---:|---:|---:|---:|---|']
    status_labels={'uncertain_local_pose_hold':'局部姿态证据不足，暂缓',
                   'incomplete_prediction_or_import':'预测或导入未完成',
                   'provisional_local_pose_for_further_review':'仅局部姿态供进一步复核'}
    for row in candidates:
        values=[f'{row[k]:.2f}' if row[k] is not None else 'NA' for k in ['receptor_mean_plddt_median','peptide_mean_plddt_median','contact_pair_pae_median_A','contact_site_jaccard']]
        lines.append(f"| {row['source_arm']} | `{row['sequence']}` | {row['valid_seed_count']} | {' | '.join(values)} | {status_labels[row['status']]} |")
    lines += ['', '## 判读边界', '',
              '- 肽平均pLDDT<70、接触肽残基<3、接触对双向PAE均值>10 Å或无接触PAE、重原子间距<2 Å分别记录风险；接触阈值为≤5 Å。',
              '- 两种子位点Jaccard≥0.5仅作为位置一致性的管理参考；空接触集合不记为完全一致。',
              '- 未通过表示本方法未能给出可信局部姿态，不证明候选不能结合。通过也不证明结合或激活。',
              '- 受体自身在不同种子间若出现明显置信度波动，应视为建模方法的不确定性；逐种子受体分数保存在CSV/JSON，不能只挑高分种子作结论。',
              '- 7NWL实际坐标仅覆盖α5 603和β1 441个残基。未解析区不能用来确认可达；完整登记序列长度不等于坐标覆盖。',
              '- 局部映射只在预测接触区域至少80%能对应实验坐标、至少10个局部CA锚点时计算；局部拟合RMSD>3 Å标记不可靠。',
              '- 仅检查已解析糖残基与另一亚基；缺失糖链未补建。纤连蛋白碰撞仅提示特定构象下的竞争可能，不能直接判断激动/拮抗。',
              '- 两个种子共用一个模型，不是独立实验重复；受体构象、离子、完整糖基化、二硫键化学、膜环境均有缺口。',
              '- 本轮关闭显存超额分配并设置90%显存分配比例；完整三链失败不等于证明所有8 GB配置在理论上均不可行。',
              '- 所有候选和原始预测保留；当前没有经验证的合成推荐或有效激动肽。', '',
              '## 文件', '',
              '`candidate_summary.csv/json` 为候选汇总；`model_metrics.csv`、`models.json` 为逐种子界面与实验背景映射；`receptor_seed_summary.csv` 显示受体层面的系统性种子波动。',
              '原始PDB、评分JSON、A3M、日志与输入身份见上级运行目录；原始三链失败记录另行保留。', '',
              '## 来源', '',
              '- [ColabFold 官方方法与运行说明](https://github.com/sokrypton/ColabFold)',
              '- [7NWL：α5β1开放态与纤连蛋白/Fv复合物](https://www.rcsb.org/structure/7NWL)',
              '- [3VI4：α5β1头部与RGD，用于几何检查对照](https://www.rcsb.org/structure/3VI4)', '']
    (out/'README.md').write_text('\n'.join(lines),encoding='utf-8')
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__=='__main__':main()
