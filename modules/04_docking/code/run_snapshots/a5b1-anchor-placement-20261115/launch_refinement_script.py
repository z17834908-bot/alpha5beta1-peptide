"""Frozen v2 rescoring/recycling test; experimental peptide read only at evaluation."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import tempfile
import time

import numpy as np
import psutil
from haddock.core.defaults import cns_exec
from audit_a5b1_haddock_native import atoms,fit,ligand_geometry_audit
from audit_a5b1_restraint_metal import Engine,dump,energy_header,markers,sha,topology_signature
from audit_a5b1_conformer_selection import backbone,coordinates,diversity_select
from a5b1_metal_geometry_control import refinement_input,geometry_measurements,verify_sequence
from manage_a5b1_diverse_control import physical_assignments
from prepare_a5b1_rebuilt_rules import assert_no_empty_selections
from run_a5b1_native_start_diagnostic import dynamics_steps


def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))


def input_for_phase(text,phase):
    text=refinement_input(text)
    if phase not in ('score','refine'):
        raise ValueError('Unknown phase')
    if phase=='score':
        text,n=re.subn(r'(?m)^eval \(\$nemsteps=200\)$','eval ($nemsteps=0)',text)
        if n!=1:
            raise ValueError('Expected unchanged 200-step local minimizer')
    return text


def relative_ligand_change(before,after):
    a,b=atoms(before),atoms(after)
    keys=[k for k in a if k[0]=='A' and k[2]=='CA']
    rotation,translation,receptor_error=fit([b[k].coord for k in keys],[a[k].coord for k in keys])
    ligand=[k for k,v in a.items() if k[0]=='B' and v.element not in ('H','D')]
    errors=[float(np.linalg.norm(b[k].coord@rotation+translation-a[k].coord)) for k in ligand]
    return {'receptor_CA_fit_RMSD_A':receptor_error,'ligand_heavy_RMSD_A':float(np.sqrt(np.mean(np.square(errors)))),
            'ligand_heavy_max_change_A':max(errors)}


def prepare(workspace,root):
    root.mkdir(parents=True,exist_ok=False)
    parent=workspace/'peptide_runs/a5b1-rule-rebuild-20261114/checked_v1/CD_rebuilt_seed917'
    prototype=workspace/'peptide_runs/a5b1-metal-geometry-20261114'
    protocol={'id':'v2_existing_unknown_starts_917','created_after_previous_failures_and_native_controls_seen':True,
        'purpose':'Test recycling independent-peptide starting poses without supplying experimental peptide atom coordinates.',
        'known_RGD_site_and_mechanism_priors':True,'independent_blind_benchmark':False,
        'new_rigidbody_sampling':0,'existing_starting_poses':64,'equivalent_oxygen_branches':['OD1','OD2'],
        'maximum_new_scoring_jobs':128,'scoring_complex_nemsteps':0,'scoring_output_coordinate_max_change_A':0.003,
        'scoring_unbound_component_energy_subroutine_retained':True,
        'selection':'minimum branch HADDOCK score for each pose; ascending score then filename; accept only when starting RGDN core differs >=0.5A from all selected cores; choose four.',
        'selected_starting_pose_count':4,'minimum_starting_shape_RMSD_A':0.5,
        'maximum_new_complex_local_refinements':8,'local_nemsteps':200,'new_MD_steps':0,
        'ncores':4,'scoring_deadline_seconds':900,'refinement_deadline_seconds':480,
        'branch_selection':'minimum final HADDOCK score, branch name breaks ties; native error never used.',
        'evaluation':'original 2.5A core RMSD / >=50% native contacts / no <1.6A overlap / context and full chemistry; Asp nearest 1.6..3.0A is separate.',
        'first_group_success':'at least one of the four score-selected final poses passes the joint original gate; also report score-first separately.',
        'stop':'One frozen 64-pose recycling round only. No new rigidbody poses, seeds, parameter changes or candidates in this round.',
        'native_peptide_coordinates_supplied_to_CNS':False,'native_answer_used_in_selection':False,
        'candidate_count_retained':9,'new_candidate_runs':0,'candidate_ranking_approved':False}
    dump(root/'protocol.json',protocol)
    if not read(prototype/'final_provenance.json')['all_checks_passed']:
        raise ValueError('Prototype controls did not finish verification')
    complete=read(parent/'supervision.json')
    job=read(parent/'job.json')
    if complete['exit_code'] or complete['timed_out'] or not complete['input_context_gate_passed']:
        raise ValueError('Existing parent is incomplete')
    common=root/'common'
    (common/'0_topoaa').mkdir(parents=True)
    for name in ('receptor_haddock.psf','peptide_ensemble_1_haddock.psf'):
        shutil.copyfile(parent/'run/0_topoaa'/name,common/'0_topoaa'/name)
    canonical=topology_signature(common/'0_topoaa/peptide_ensemble_1_haddock.psf')
    shapes={}
    for i in range(1,17):
        if topology_signature(parent/f'run/0_topoaa/peptide_ensemble_{i}_haddock.psf')!=canonical:
            raise ValueError('Starting conformers have different chemical topology')
        shapes[i]=backbone(coordinates(parent/f'run/0_topoaa/peptide_ensemble_{i}_haddock.pdb')).tolist()
    dump(root/'starting_shapes.json',shapes)
    shutil.copytree(prototype/'prepared_run/data/3_flexref',common/'data/3_flexref')
    for branch in ('OD1','OD2'):
        shutil.copyfile(prototype/f'geometry_{branch}.tbl',common/f'geometry_{branch}.tbl')
    shutil.copyfile(prototype/'source_zero_MD.inp',common/'source_zero_MD.inp')
    starts=root/'starting_poses'
    starts.mkdir()
    poses=[]
    for source in sorted((parent/'run/1_rigidbody').glob('rigidbody_*.pdb')):
        text=source.read_text()
        match=re.search(r'REMARK initial structure 2 - .*peptide_ensemble_(\d+)_haddock\.pdb',text)
        if not match:
            raise ValueError('Missing starting conformer identity')
        verify_sequence(source)
        destination=starts/source.name
        shutil.copyfile(source,destination)
        poses.append({'file':source.name,'conformer_id':int(match[1]),'path':str(destination),'sha256':sha(destination),'source':str(source)})
    if len(poses)!=64 or any(sum(r['conformer_id']==i for r in poses)!=4 for i in range(1,17)):
        raise ValueError('Expected four poses for each of sixteen starting shapes')
    if any('native' in p.name.lower() for p in root.rglob('*.pdb')):
        raise ValueError('Experimental native coordinate files must not be in this calculation input')
    dump(root/'preparation.json',{'parent':str(parent),'parent_job_sha256':sha(parent/'job.json'),
        'evaluation_inputs_external':job['inputs'],'prototype':str(prototype),'prototype_protocol_sha256':sha(prototype/'protocol.json'),
        'common_sha256':{str(p.relative_to(common)):sha(p) for p in common.rglob('*') if p.is_file()},
        'starting_shapes_sha256':sha(root/'starting_shapes.json'),'poses':poses,
        'script_sha256_at_preparation':sha(Path(__file__))})
    print(json.dumps({'prepared':True,'existing_poses':64,'new_rigidbody_sampling':0,'max_score_jobs':128,'max_local_jobs':8}))


def run_case(root,pose,branch,phase,deadline):
    prep=read(root/'preparation.json')
    common=root/'common'
    case=root/(phase+'_jobs')/(Path(pose['file']).stem+'_'+branch)
    case.mkdir(parents=True,exist_ok=False)
    if sha(Path(pose['path']))!=pose['sha256'] or any(sha(common/name)!=h for name,h in prep['common_sha256'].items()):
        raise ValueError('Frozen input changed')
    scratch=Path(tempfile.mkdtemp(prefix='a5b1_unknown_'+phase+'_'))
    shutil.copytree(common/'0_topoaa',scratch/'run/0_topoaa')
    shutil.copytree(common/'data',scratch/'run/data')
    shutil.copyfile(common/f'geometry_{branch}.tbl',scratch/'run/data/3_flexref/metal_lower_bounds.tbl')
    stage=scratch/'run/3_flexref'
    stage.mkdir()
    shutil.copyfile(pose['path'],stage/'start.pdb')
    source=common/'source_zero_MD.inp'
    inp=stage/'flexref_1.inp'
    inp.write_text(input_for_phase(source.read_text(),phase))
    before,after=physical_assignments(source),physical_assignments(inp)
    changes={k:[before.get(k),after.get(k)] for k in set(before)|set(after) if before.get(k)!=after.get(k)}
    if changes!=({'nemsteps':['200','0']} if phase=='score' else {}):
        raise ValueError('Unexpected parameter changes')
    env=Engine(stage,case).env
    dump(case/'execution_started.json',{'phase':phase,'pose':pose,'branch':branch,'input_sha256':sha(inp),
        'script_sha256':sha(Path(__file__)),'experimental_peptide_coordinate_file_supplied':False,
        'command':[str(cns_exec)],'cwd':str(stage),'physical_assignment_changes':changes})
    started=time.monotonic()
    peak=0
    timeout=False
    with inp.open() as stdin,(stage/'flexref_1.out').open('w') as stdout,(stage/'flexref_1.err').open('w') as stderr:
        p=subprocess.Popen([str(cns_exec)],stdin=stdin,stdout=stdout,stderr=stderr,cwd=stage,env=env,start_new_session=True)
        while p.poll() is None:
            try:
                peak=max(peak,psutil.Process(p.pid).memory_info().rss)
            except psutil.Error:
                pass
            if time.monotonic()>deadline or time.monotonic()-started>(90 if phase=='score' else 180):
                timeout=True
                os.killpg(p.pid,signal.SIGKILL)
                break
            time.sleep(0.5)
        p.wait()
    shutil.copytree(scratch/'run',case/'run')
    stage=case/'run/3_flexref'
    log=(stage/'flexref_1.out').read_text()
    (stage/'flexref_1.out.gz').write_bytes(gzip.compress(log.encode()))
    dump(case/'supervision.json',{'exit_code':p.returncode,'timed_out':timeout,'elapsed_seconds':time.monotonic()-started,
                                'sampled_CNS_RSS_peak_bytes':peak})
    assert_no_empty_selections(log)
    if p.returncode or timeout or dynamics_steps(log)!=0 or 'Program stopped at:' not in log or 'OUTPUT: flexref_1.pdb' not in log:
        raise ValueError('CNS job incomplete or unexpectedly ran dynamics')
    if re.search(r'%\S+-(?:ERR|ERROR)|%CNSsolve-ERR|^ENERGY PROBLEM, THE SYSTEM IS BLOWING UP',log,re.M):
        raise ValueError('CNS reported an error')
    output=stage/'flexref_1.pdb'
    moved=relative_ligand_change(stage/'start.pdb',output)
    if phase=='score' and moved['ligand_heavy_max_change_A']>0.003:
        raise ValueError('Rescoring moved complex coordinates')
    result={'file':pose['file'],'conformer_id':pose['conformer_id'],'branch':branch,'phase':phase,
        'score':energy_header(output)['score'],'score_components':energy_header(output),
        'output':str(output),'output_sha256':sha(output),'starting_pose_sha256':pose['sha256'],
        'new_MD_steps':0,'coordinate_change_relative_to_its_own_start':moved,
        'geometry':ligand_geometry_audit(output),'new_geometry_energy':markers(log)['FINAL_GEOMETRY'][0],
        'literal_geometry':geometry_measurements({k:v.coord for k,v in atoms(output).items()},branch),
        'experimental_peptide_coordinates_supplied':False}
    dump(case/'result.json',result)
    return result


def batch(root,poses,phase):
    prep=read(root/'preparation.json')
    protocol=read(root/'protocol.json')
    target=root/(phase+'_jobs')
    target.mkdir(exist_ok=False)
    results=[]
    tasks=[(p,b) for p in poses for b in ('OD1','OD2')]
    deadline=time.monotonic()+protocol['scoring_deadline_seconds' if phase=='score' else 'refinement_deadline_seconds']
    # First scoring job is part of the fixed total and checks coordinate retention.
    if phase=='score':
        first=tasks.pop(0)
        results.append(run_case(root,*first,phase,deadline))
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures=[pool.submit(run_case,root,p,b,phase,deadline) for p,b in tasks]
        for future in as_completed(futures):
            results.append(future.result())
            if len(results)%16==0 or len(results)==len(poses)*2:
                print(json.dumps({'phase':phase,'completed':len(results),'total':len(poses)*2}),flush=True)
    results.sort(key=lambda r:(r['file'],r['branch']))
    dump(root/(phase+'_results.json'),results)
    return results


def score(root):
    prep=read(root/'preparation.json')
    shutil.copyfile(Path(__file__),root/'launch_scoring_script.py')
    results=batch(root,prep['poses'],'score')
    by_pose=[]
    for pose in prep['poses']:
        group=[r for r in results if r['file']==pose['file']]
        best=min(group,key=lambda r:(r['score'],r['branch']))
        by_pose.append({'file':pose['file'],'conformer_id':pose['conformer_id'],'score':best['score'],
                        'best_scoring_branch':best['branch'],'source_sha256':pose['sha256']})
    shapes={int(k):np.asarray(v) for k,v in read(root/'starting_shapes.json').items()}
    selected=diversity_select(by_pose,shapes,count=4,minimum_rmsd=0.5)
    dump(root/'frozen_preselection.json',{'native_answer_used':False,'selected':selected,
        'all_starting_poses_rescored':sorted(by_pose,key=lambda r:(r['score'],r['file'])),'starting_pose_count':len(by_pose),
        'scoring_results_sha256':sha(root/'score_results.json'),
        'protocol_sha256':sha(root/'protocol.json'),'starting_shapes_sha256':sha(root/'starting_shapes.json')})
    print(json.dumps({'frozen_selection':selected},indent=2))


def refine(root):
    prep=read(root/'preparation.json')
    frozen=read(root/'frozen_preselection.json')
    if frozen['native_answer_used'] or frozen['scoring_results_sha256']!=sha(root/'score_results.json'):
        raise ValueError('Frozen selection changed or used native answers')
    lookup={p['file']:p for p in prep['poses']}
    shutil.copyfile(Path(__file__),root/'launch_refinement_script.py')
    results=batch(root,[lookup[r['file']] for r in frozen['selected']],'refine')
    selected=[min([r for r in results if r['file']==p['file']],key=lambda r:(r['score'],r['branch'])) for p in frozen['selected']]
    selected.sort(key=lambda r:(r['score'],r['file']))
    dump(root/'frozen_final_selection.json',{'native_answer_used':False,'preselection_sha256':sha(root/'frozen_preselection.json'),
        'refinement_results_sha256':sha(root/'refine_results.json'),'selected':selected})
    print(json.dumps({'final_selection_frozen_before_native_evaluation':True,'selected_files':[r['file'] for r in selected]}))


def evaluate(root):
    # The first read of experimental peptide coordinates in this script occurs here.
    from evaluate_a5b1_haddock_native import prepare_reference,evaluate_pose
    from Bio.PDB.vectors import calc_dihedral
    prep=read(root/'preparation.json')
    protocol=read(root/'protocol.json')
    selected=read(root/'frozen_final_selection.json')
    if selected['native_answer_used'] or selected['refinement_results_sha256']!=sha(root/'refine_results.json'):
        raise ValueError('Final score selection changed')
    reference=prepare_reference(Path(prep['evaluation_inputs_external']))
    all_rows=[]
    for row in read(root/'refine_results.json'):
        p=Path(row['output'])
        a=atoms(p)
        omega=[float(np.degrees(calc_dihedral(*[a[k].get_vector() for k in
            [('B',i,'CA'),('B',i,'C'),('B',i+1,'N'),('B',i+1,'CA')]]))) for i in range(1,5)]
        result=evaluate_pose(p,reference)
        contact=1.6<=result['Mg_Asp_OD_min_A']<=3.0
        all_rows.append({'starting_pose':row['file'],'branch':row['branch'],'geometry':row['geometry'],
            'all_peptide_bonds_trans':all(abs(v)>150 for v in omega),'evaluation':result,'Asp_contact_passed':contact,
            'joint_passed':result['passed'] and contact and row['geometry']['passed'] and all(abs(v)>150 for v in omega)})
    chosen=[next(r for r in all_rows if r['starting_pose']==s['file'] and r['branch']==s['branch']) for s in selected['selected']]
    result={'new_rigidbody_sampling':0,'existing_starting_poses':protocol.get('existing_starting_poses',0),
        'new_geometric_starting_poses':protocol.get('new_geometric_starting_poses',0),
        'new_score_jobs':len(read(root/'score_results.json')),'new_complex_local_refinements':len(all_rows),
        'new_MD_steps':0,'experimental_peptide_coordinates_supplied_to_calculation':False,
        'known_RGD_mechanism_priors':True,'independent_blind_benchmark':False,'native_answer_used_for_selection':False,
        'selected_top4':chosen,'all_eight_results':all_rows,'score_first_joint_passed':chosen[0]['joint_passed'],
        'top4_joint_pass_count':sum(r['joint_passed'] for r in chosen),'all_eight_joint_pass_count':sum(r['joint_passed'] for r in all_rows),
        'this_first_group_joint_gate_passed':any(r['joint_passed'] for r in chosen),'full_reference_method_validated':False,
        'new_candidate_runs':0,'candidate_count_retained':9,'candidate_rank_updated':False,'candidate_ranking_approved':False,
        'preselection_sha256':sha(root/'frozen_preselection.json'),'final_selection_sha256':sha(root/'frozen_final_selection.json'),
        'protocol_stop_completed':True}
    dump(root/'unknown_start_summary.json',result)
    print(json.dumps({'score_first':chosen[0],'top4_joint_pass_count':result['top4_joint_pass_count'],
                      'all_eight_joint_pass_count':result['all_eight_joint_pass_count']},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workspace',type=Path,default=Path('/mnt/e/生物信息学'))
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--action',choices=['prepare','score','refine','evaluate'],required=True)
    args=parser.parse_args()
    if args.action=='prepare':
        prepare(args.workspace,args.root)
    else:
        {'score':score,'refine':refine,'evaluate':evaluate}[args.action](args.root)
