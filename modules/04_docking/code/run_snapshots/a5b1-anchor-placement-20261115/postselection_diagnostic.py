"""Read native answers only after both rounds' score selections are frozen."""
import json,sys
from pathlib import Path
import numpy as np

root=Path(__file__).resolve().parent
repo=root.parent.parent/'Script'
sys.path.insert(0,str(repo/'scripts'))
from audit_a5b1_restraint_metal import dump,sha,energy_header
from audit_a5b1_haddock_native import atoms,fit
from evaluate_a5b1_haddock_native import prepare_reference,evaluate_pose

recycled=root.parent/'a5b1-unknown-start-reference-20261115'
coverage=[]
for folder in (recycled,root):
    prep=json.loads((folder/'preparation.json').read_text())
    final_path=folder/'frozen_final_selection.json'
    final_hash=sha(final_path)
    final=json.loads(final_path.read_text())
    reference=prepare_reference(Path(prep['evaluation_inputs_external']))
    pre=json.loads((folder/'frozen_preselection.json').read_text())
    raw_rank=pre.get('all_starting_poses_rescored',pre.get('all_64_rescored'))
    ranks={r['file']:i+1 for i,r in enumerate(raw_rank)}
    selected={r['file'] for r in pre['selected']}
    rows=[]
    for p in prep['poses']:
        e=evaluate_pose(Path(p['path']),reference,require_score=False)
        rows.append({'file':p['file'],'core_RMSD_A':e['native_core_backbone_rmsd_A'],
            'native_contact_recall':e['native_protein_residue_pair_contact_recall'],'Asp_Mg_A':e['Mg_Asp_OD_min_A'],
            'original_structural_gate':e['passed'],'structural_and_Asp_gate':e['passed'] and 1.6<=e['Mg_Asp_OD_min_A']<=3,
            'raw_score_rank':ranks[p['file']],'selected_for_local_refinement':p['file'] in selected})
    if sha(final_path)!=final_hash:
        raise ValueError('Selection changed during answer-only diagnostic')
    coverage.append({'folder':str(folder),'diagnostic_only':True,'used_for_selection':False,
        'frozen_final_selection_sha256':final_hash,'starting_pose_count':len(rows),
        'starting_pose_structural_and_Asp_pass_count':sum(r['structural_and_Asp_gate'] for r in rows),
        'minimum_initial_core_RMSD_A_diagnostic_only':min(r['core_RMSD_A'] for r in rows),'rows':rows})
summary=json.loads((root/'unknown_start_summary.json').read_text())
final=json.loads((root/'frozen_final_selection.json').read_text())
components=[]
for rank,row in enumerate(final['selected'],1):
    e=energy_header(Path(row['output']))
    components.append({'rank':rank,'pose':row['file'],'branch':row['branch'],'score':e['score'],
        'weighted_terms':{'vdw':e['vdw'],'elec':e['elec'],'desolv':e['desolv'],'air':0.1*e['air'],'bsa':-0.01*e['bsa']}})
first_good=next((i for i,row in enumerate(summary['selected_top4']) if row['joint_passed']),None)
comparison=None
if first_good is not None:
    a,b=components[0],components[first_good]
    comparison={'score_first_rank':1,'passing_pose_rank':first_good+1,
        'rank_1_minus_passing_pose_score':a['score']-b['score'],
        'weighted_term_differences':{k:a['weighted_terms'][k]-b['weighted_terms'][k] for k in a['weighted_terms']}}
reference=prepare_reference(Path(json.loads((root/'preparation.json').read_text())['evaluation_inputs_external']))
manifest,receptor,ligand,local,backbone,_=reference
per_residue=[]
for rank,row in enumerate(final['selected'],1):
    a=atoms(Path(row['output']))
    rotation,translation,_=fit([a[k].coord for k in local],[receptor[k] for k in local])
    per_residue.append({'rank':rank,'pose':row['file'],'RGDN_backbone_errors_A':{
        str(i):float(np.sqrt(np.mean([np.sum((a[k].coord@rotation+translation-ligand[k])**2) for k in backbone if k[1]==i])))
        for i in range(1,5)}})
dump(root/'postselection_diagnostic.json',{'native_answer_diagnostic_only':True,'used_for_selection':False,
    'initial_coverage':coverage,'final_score_components':components,'score_first_vs_passing_pose':comparison,
    'final_per_residue_backbone_errors':per_residue,'no_new_CNS_or_pose_optimization':True})
print(json.dumps({'initial_coverage':[{k:v for k,v in c.items() if k!='rows'} for c in coverage],
                  'score_first_vs_passing_pose':comparison},indent=2))
