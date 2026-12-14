from pathlib import Path
import csv,hashlib,json,numpy as np,sys
sys.path.insert(0,'E:/生物信息学/Script/src')
from peptide_design.structures.interfaces import validate_prediction

w=Path('E:/生物信息学');root=w/'peptide_runs/a5b1-stage3-20261112';q=root/'quality_control'
seqs=(root/'pilot/input.fasta').read_text().splitlines()[1].split(':')
chains=[{'chain_id':c,'role':'known_control','sequence':s,'sequence_sha256':hashlib.sha256(s.encode()).hexdigest()} for c,s in zip('AB',seqs)]
rows=[]
for profile in ['fast','reference','unfused','standard_deep','standard_defaults','fp32_shallow','bf16_msa64']:
    folder=q/profile/'output';config=json.loads((folder/'config.json').read_text())
    for score in sorted(folder.glob('*scores_rank*.json')):
        pdb=score.with_name(score.name.replace('_scores_','_unrelaxed_')).with_suffix('.pdb')
        _,s,plddt,pae=validate_prediction(pdb,score,chains)
        rows.append({'profile':profile,'model':score.stem.split('model_')[-1].split('_seed')[0],
                     'max_msa':f"{config['max_seq']}:{config['max_extra_seq']}",
                     'use_bfloat16':config['use_bfloat16'],'use_fuse':config['use_fuse'],
                     'use_fast_kernels':config['use_fast_kernels'],'mean_plddt':float(plddt.mean()),
                     'global_ptm':s['ptm'],'global_iptm':s['iptm'],
                     'known_input_review_gate_passed':bool(plddt.mean()>=70),
                     'score_file':score.relative_to(root).as_posix(),'score_sha256':hashlib.sha256(score.read_bytes()).hexdigest()})
with (q/'comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
result={'controls':rows,'interpretation':'For this known input under tested settings, 16:32 MSA did not reproduce a high-confidence pose; 64:128 with BF16/unfused/standard kernels did. Precision alone was not sufficient. This is not a general claim that every shallow-MSA prediction is invalid.','selected_production_profile':'bf16_msa64','candidate_exclusion_from_diagnostic_runs':False}
(q/'comparison.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps({'profiles':len(set(r['profile'] for r in rows)),'models':len(rows),'selected_control_plddt':next(r['mean_plddt'] for r in rows if r['profile']=='bf16_msa64')}))
