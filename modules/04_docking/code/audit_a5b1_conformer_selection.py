"""Audit existing shapes and freeze a diversity control without new docking.

Selection uses only HADDOCK scores and mutual distances between starting
conformers. Experimental peptide coordinates/pose RMSDs never enter selection.
Native comparisons are loaded only AFTER the selection file is saved.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from Bio.PDB import PDBParser
from audit_a5b1_haddock_native import fit


CORE=[(i,n) for i in range(1,5) for n in ('N','CA','C','O')]
FULL=[(i,n) for i in range(1,6) for n in ('N','CA','C','O')]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_text())


def dump(p,v):
    p.write_text(json.dumps(v,indent=2)+'\n')


def coordinates(path):
    values={}
    for line in path.read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')) and line[21]=='B':
            key=(int(line[22:26]),line[12:16].strip())
            values[key]=[float(line[i:i+8]) for i in (30,38,46)]
    return values


def backbone(values,keys=CORE):
    return np.asarray([values[k] for k in keys])


def shape_distance(a,b):
    return fit(a,b)[2]


def diversity_select(rows,starting_shapes,count=4,minimum_rmsd=0.5):
    selected=[]
    for row in sorted(rows,key=lambda r:(r['score'],r['file'])):
        shape=starting_shapes[row['conformer_id']]
        if all(shape_distance(shape,starting_shapes[old['conformer_id']])>=minimum_rmsd for old in selected):
            selected.append(row)
            if len(selected)==count:
                break
    if len(selected)!=count:
        raise ValueError(f'Only {len(selected)} distinct starting core shapes meet the frozen diversity rule')
    return selected


def pairwise(shapes):
    return [[shape_distance(a,b) for b in shapes] for a in shapes]


def main(parent,root):
    root.mkdir(parents=True,exist_ok=False)
    # The selection threshold/count are frozen before inspecting coordinates.
    protocol={'purpose':'diagnose starting-shape coverage and score-preselection concentration',
              'new_rigidbody_sampling':0,'new_topology_generation':0,'native_answer_used_for_selection':False,
              'frozen_selection_rule':'scan existing poses by ascending HADDOCK score; accept a pose only when its starting conformer differs >=0.5A from every selected starting conformer',
              'shape_metric':'optimal intrinsic rigid fit of RGDN N/CA/C/O, 16 atoms; no receptor or native peptide coordinates',
              'minimum_pairwise_starting_core_rmsd_A':0.5,'select':4,'threshold_is_exploratory_not_activity':True,
              'new_flexible_control_if_four_distinct_shapes_available':4,
              'ncores':4,'minutes_per_job':30,'annealing_steps':[2000,2000,4000,4000],
              'same_frozen_RGD_profile_inputs_and_weights':True,
              'stop_rule':'One contrast using four existing alternative starts only; no new rigidbody sampling or additional seed group in this round.',
              'structural_and_coordination_gates_unchanged':True,'candidate_count_retained':9,'candidate_rank_updated':False,
              'known_prior_observation':'Previous score-top4 all came from conformer 1 and failed; this new selection control is post hoc to that observation.'}
    dump(root/'protocol.json',protocol)
    job=read(parent/'job.json')
    if job.get('profile')!='rgd_mechanism_v1' or job['stage']!='rigidbody':
        raise ValueError('Expected the completed frozen RGD reference rigidbody job')
    supervision=read(parent/'supervision.json')
    if supervision['exit_code'] or supervision['timed_out'] or not supervision['input_context_gate_passed']:
        raise ValueError('Cannot audit an incomplete or invalid parent')
    topo=parent/'run/0_topoaa'
    ensemble=Path(job['inputs'])/'peptide_ensemble.pdb'
    original=PDBParser(QUIET=True).get_structure('ensemble',ensemble)
    original_shapes=[]
    topology_shapes=[]
    conformers=[]
    for i,model in enumerate(original,1):
        values={(r.id[1],a.name):a.coord for r in model['B'] for a in r}
        before=backbone(values)
        topology_file=topo/f'peptide_ensemble_{i}_haddock.pdb'
        after=backbone(coordinates(topology_file))
        original_shapes.append(before)
        topology_shapes.append(after)
        conformers.append({'id':i,'original_model':i,'topology_file':str(topology_file),
                           'topology_sha256':sha(topology_file),'intrinsic_core_change_during_topology_A':shape_distance(before,after)})
    if len(conformers)!=16:
        raise ValueError('Expected the frozen sixteen starting conformers')
    rows=[]
    for pdb in sorted((parent/'run/1_rigidbody').glob('rigidbody_*.pdb')):
        text=pdb.read_text()
        score=float(re.search(r'REMARK HADDOCK score:\s*(\S+)',text)[1])
        match=re.search(r'REMARK initial structure 2 - .*peptide_ensemble_(\d+)_haddock\.pdb',text)
        if match is None:
            raise ValueError('Missing actual input conformer identity')
        cid=int(match[1])
        intrinsic=shape_distance(backbone(coordinates(pdb)),topology_shapes[cid-1])
        rows.append({'file':pdb.name,'score':score,'conformer_id':cid,'source':str(pdb),'source_sha256':sha(pdb),
                     'intrinsic_core_change_during_rigidbody_A':intrinsic})
    rows.sort(key=lambda r:(r['score'],r['file']))
    for rank,row in enumerate(rows,1):
        row['score_rank']=rank
    if len(rows)!=64:
        raise ValueError('Expected exactly the completed sixty-four existing poses')
    shapes={i+1:s for i,s in enumerate(topology_shapes)}
    selected=diversity_select(rows,shapes)
    # Freeze score/diversity choice BEFORE loading experimental pose metrics.
    selection={'rule':protocol['frozen_selection_rule'],'parent':str(parent),'parent_job_sha256':sha(parent/'job.json'),
               'selected':selected,'native_answer_used':False,'candidate_selection':False,
               'all_64_PDB_sha256':{r['file']:r['source_sha256'] for r in rows}}
    dump(root/'frozen_diverse_selection.json',selection)
    dump(root/'starting_conformer_geometry.json',{'conformers':conformers,
         'before_topology_pairwise_intrinsic_core_RMSD_A':pairwise(original_shapes),
         'after_topology_pairwise_intrinsic_core_RMSD_A':pairwise(topology_shapes)})
    # Diagnostic-only native metrics cannot influence the selection above.
    evaluation=read(parent/'evaluation/evaluation.json')
    metrics={r['file']:r for r in evaluation['all_rows']}
    per_conformer=[]
    for cid in range(1,17):
        group=[r for r in rows if r['conformer_id']==cid]
        if len(group)!=4:
            raise ValueError('Actual pose counts are not four per initial conformer')
        first=group[0]
        per_conformer.append({'id':cid,'actual_pose_count':len(group),'best_HADDOCK_score':first['score'],
                              'best_score_pose':first['file'],'best_score_global_rank':first['score_rank'],
                              'native_core_error_of_best_score_pose_A':metrics[first['file']]['native_core_backbone_rmsd_A'],
                              'best_native_core_error_in_group_diagnostic_only_A':min(metrics[r['file']]['native_core_backbone_rmsd_A'] for r in group)})
    before=np.asarray(pairwise(original_shapes))
    after=np.asarray(pairwise(topology_shapes))
    upper=np.triu_indices(16,1)
    summary={'completed_existing_poses':64,'original_conformer_count':16,'topology_conformer_count':16,
             'before_pairwise_core_RMSD_range_A':[float(before[upper].min()),float(before[upper].max())],
             'after_pairwise_core_RMSD_range_A':[float(after[upper].min()),float(after[upper].max())],
             'max_intrinsic_core_change_during_topology_A':max(r['intrinsic_core_change_during_topology_A'] for r in conformers),
             'max_intrinsic_core_change_during_rigidbody_A':max(r['intrinsic_core_change_during_rigidbody_A'] for r in rows),
             'original_score_top4_conformer_ids':[r['conformer_id'] for r in rows[:4]],
             'diverse_top4_conformer_ids':[r['conformer_id'] for r in selected],
             'diverse_top4_files':[r['file'] for r in selected],
             'diverse_top4_original_score_ranks':[r['score_rank'] for r in selected],
             'diverse_top4_native_errors_diagnostic_only_A':[metrics[r['file']]['native_core_backbone_rmsd_A'] for r in selected],
             'selected_minimum_mutual_starting_core_RMSD_A':min(shape_distance(shapes[a['conformer_id']],shapes[b['conformer_id']])
                     for i,a in enumerate(selected) for b in selected[i+1:]),
             'per_conformer':per_conformer,'new_sampling':0,'new_candidate_runs':0,'candidate_rank_updated':False,
             'selection_saved_before_native_metrics_loaded':True}
    dump(root/'selection_diagnostic.json',summary)
    dump(root/'provenance.json',{'script_sha256':sha(Path(__file__)),'parent_job_sha256':sha(parent/'job.json'),
         'input_ensemble_sha256':sha(ensemble),'frozen_selection_sha256':sha(root/'frozen_diverse_selection.json')})
    print(json.dumps({k:v for k,v in summary.items() if k!='per_conformer'},indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parent',type=Path,required=True)
    p.add_argument('--root',type=Path,required=True)
    args=p.parse_args()
    main(args.parent,args.root)
