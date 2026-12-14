from pathlib import Path
import csv,hashlib,json,shutil,sys
sys.path.insert(0,'E:/生物信息学/Script/src')
from peptide_design.runners import CommandRunner,windows_to_wsl

w=Path('E:/生物信息学'); root=w/'peptide_runs/a5b1-stage3-20261112'
stage2=w/'peptide_runs/a5b1-stage2-20261112-final'
package=w/'小肽项目_三人协作资料包_2026-11-06'
catalog=json.loads((package/'shared/inputs_20261106/input_catalog.json').read_text(encoding='utf-8'))
receptors=[]
for arm,chain in [('a5_ecto','A'),('b1_ecto','B')]:
    row=next(r for r in catalog['rows'] if r['arm_id']==arm)
    seq=''.join(x.strip() for x in (package/row['fasta']).read_text().splitlines() if not x.startswith('>'))
    assert len(seq)==row['length_aa'] and hashlib.sha256(seq.encode()).hexdigest()==row['sequence_sha256']
    receptors.append({'chain_id':chain,'role':arm,'sequence':seq,'sequence_sha256':row['sequence_sha256'],
                       'uniprot':row['uniprot'],'canonical_start':row['start'],'canonical_end':row['end']})
(root/'inputs').mkdir(exist_ok=False)
jobs=[]
for name in ['primary_structure_review','conditional_site_reserve']:
    with (stage2/(name+'.csv')).open(encoding='utf-8-sig',newline='') as handle:
        for row in csv.DictReader(handle):
            label=f"{row['arm_id']}_s{row['sample_index']}"
            chains=[*receptors,{'chain_id':'C','role':'peptide','sequence':row['sequence'],
                               'sequence_sha256':hashlib.sha256(row['sequence'].encode()).hexdigest()}]
            job={'job_label':label,'candidate_id':row['candidate_id'],'identity_hash':row['identity_hash'],
                 'sequence':row['sequence'],'source_arm':row['arm_id'],'source_sample_index':int(row['sample_index']),
                 'queue':name,'chains':chains,'total_residues':sum(len(c['sequence']) for c in chains),
                 'chemical_form':'free_N_free_C_linear_all_L_reduced','structure_status':'not_started',
                 'not_explicitly_modeled':['glycans','divalent_ions','engineering_tags','disulfide_chemistry','membrane','receptor_activation']}
            (root/'inputs'/f'{label}.fasta').write_text('>'+label+'\n'+':'.join(c['sequence'] for c in chains)+'\n',encoding='utf-8')
            (root/'inputs'/f'{label}.json').write_text(json.dumps(job,ensure_ascii=False,indent=2),encoding='utf-8')
            jobs.append(job)
(root/'manifest.json').write_text(json.dumps({'run_id':'a5b1-stage3-20261112','stage2_source':str(stage2),'jobs':jobs},ensure_ascii=False,indent=2),encoding='utf-8')
protocol={'protocol_id':'a5b1-full-ecto-structure-pilot-v1','receptor_lengths':[954,708], 'peptide_length':15,
          'pilot':{'msa_mode':'single_sequence','models':[1],'seeds':[20261112],'num_recycle':1,'max_msa':'16:32','purpose':'resource feasibility only; no biological candidate elimination'},
          'subsequent_screen_if_feasible':{'msa_mode':'receptor MSA cached once; peptide single sequence','models':[1],'seeds':[20261112,20261113],'num_recycle':3},
          'interface_measurements':{'contact_heavy_atom_max_A':5.0,'severe_overlap_min_A':2.0,'peptide_metrics_separate_from_receptor_pair':True},
          'provisional_review_thresholds':{'peptide_mean_plddt_min':70,'contact_peptide_residues_min':3,'bidirectional_contact_pair_pae_mean_max_A':10,'severe_overlap_pairs_max':0,'independent_seed_contact_site_confirmation_required':True},
          'threshold_status':'Analyst-selected review heuristics; not validated affinity/activity classifiers',
          'no_truncation':True,'no_unified_memory_oversubscription':True,
          'sources':['https://github.com/sokrypton/ColabFold']}
(root/'protocol.json').write_text(json.dumps(protocol,ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copy2(w/'.codex_tmp/a5b1-stage3-resources.json',root/'resources.json')
pilot=next(j for j in jobs if j['queue']=='primary_structure_review' and 'C' not in j['sequence'])
(root/'full_size_pilot').mkdir(exist_ok=False)
runner=CommandRunner(root/'jobs',gpu_lock_dir=w/'peptide_envs/gpu_scheduler'); conv=windows_to_wsl
py=conv(w/'peptide_envs/structure-py311/python/bin/python3.11')
argv=[py,conv(w/'Script/scripts/run_colabfold_offline.py'),'--data-dir',conv(w/'小肽设计资源包/models/AlphaFold'),'--cache-dir',conv(w/'peptide_envs/cache'),'--receipt',conv(root/'full_size_pilot/receipt.json'),'--',conv(root/'inputs'/f"{pilot['job_label']}.fasta"),conv(root/'full_size_pilot/output'),'--model-type','alphafold2_multimer_v3','--msa-mode','single_sequence','--num-models','1','--model-order','1','--num-recycle','1','--num-seeds','1','--random-seed','20261112','--max-msa','16:32','--use-fast-kernels','--compile-mode','fast']
job=runner.submit(argv,cwd=root,timeout_seconds=1800,backend='wsl',wsl_python=py)
(root/'full_size_pilot/job.json').write_text(json.dumps({'job_id':job,'job_label':pilot['job_label'],'candidate_id':pilot['candidate_id'],'total_residues':pilot['total_residues']},indent=2),encoding='utf-8')
print(json.dumps({'job_id':job,'label':pilot['job_label'],'total_residues':pilot['total_residues'],'primary_jobs':sum(j['queue']=='primary_structure_review' for j in jobs),'conditional_jobs':sum(j['queue']=='conditional_site_reserve' for j in jobs)},ensure_ascii=False))
