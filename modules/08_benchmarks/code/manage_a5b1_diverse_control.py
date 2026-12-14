"""Plan and audit three new refinements plus one unchanged reused control."""
import argparse
import gzip
import json
from pathlib import Path
import re
import shutil
import numpy as np
from Bio.PDB.vectors import calc_dihedral

from haddock.libs.libontology import ModuleIO
from audit_a5b1_conformer_selection import sha, read, dump
from evaluate_a5b1_haddock_native import evaluate
from summarize_a5b1_flexible_reference import audit_job
from summarize_a5b1_rebuilt_reference import audit_final_energy
from run_a5b1_haddock_native import empty_distance_selection_logs
from audit_a5b1_haddock_native import atoms


def raw_assignments(path):
    return dict(re.findall(r'(?m)^eval\s*\(\$(\w+)\s*=\s*([^\n)]+)\)',path.read_text()))


def inactive_component_defaults(path):
    values=raw_assignments(path)
    components=int(values['ncomponents']) if 'ncomponents' in values else None
    # Installed flexref CNS references these flags only inside loops bounded by
    # ncomponents. Keep active flags and any unexpected non-default value.
    return {key:value for key,value in values.items()
            if (match:=re.fullmatch(r'mol_(?:fix_origin|shape)_(\d+)',key))
            and components is not None and int(match[1])>components and value=='false'}


def physical_assignments(path):
    values=raw_assignments(path)
    for variable in ('seed','count','output_pdb_filename','input_pdb_filename_1'):
        values.pop(variable,None)
    for variable in inactive_component_defaults(path):
        values.pop(variable)
    return values


def plan(root):
    target=root/'execution_plan.json'
    if target.exists():
        raise ValueError('Refusing to change a frozen execution plan')
    manifest=root/'frozen_diverse_selection.json'
    selected=read(manifest)
    parent=Path(selected['parent'])
    old=parent.parent/'CD_rebuilt_seed917_flexref'
    parent_job,old_job=read(parent/'job.json'),read(old/'job.json')
    complete=read(old/'supervision.json')
    audit=read(old/'flexible_runtime_audit.json')
    if (old_job['parent_job']!=str(parent) or old_job['input_sha256']!=parent_job['input_sha256']
            or old_job['profile']!=parent_job['profile'] or complete['exit_code'] or complete['timed_out']
            or not audit['artifact_and_runtime_gate_passed']):
        raise ValueError('The previous refinement is not a reusable same-input control')
    previous=ModuleIO()
    previous.load(old/'run/2_seletop/io.json')
    selected_names=[r['file'] for r in selected['selected']]
    reusable=[(i+1,m) for i,m in enumerate(previous.output) if m.file_name in selected_names]
    if len(reusable)!=1:
        raise ValueError('Expected precisely one already-completed selected result')
    index,model=reusable[0]
    pdb=old/f'run/3_flexref/flexref_{index}.pdb'
    inp=pdb.with_suffix('.inp')
    log=pdb.with_suffix('.out.gz')
    actual_seed=int(re.search(r'(?m)^eval\s*\(\$seed=(\d+)\)',inp.read_text())[1])
    if actual_seed!=model.seed:
        raise ValueError('Reusable result seed does not match its parent')
    new=[r['file'] for r in selected['selected'] if r['file']!=model.file_name]
    parent_io=ModuleIO()
    parent_io.load(parent/'run/1_rigidbody/io.json')
    by_name={m.file_name:m for m in parent_io.output}
    value={'selection_manifest':str(manifest),'selection_manifest_sha256':sha(manifest),
           'parent':str(parent),'new_starting_models':new,'reused_starting_models':[model.file_name],
           'new_inherited_seeds':[by_name[name].seed for name in new],
           'reused_result':{'starting_pose':model.file_name,'seed':model.seed,'pose':str(pdb),
                            'pose_sha256':sha(pdb),'CNS_input':str(inp),'CNS_input_sha256':sha(inp),
                            'CNS_log':str(log),'CNS_log_sha256':sha(log),'completed_job':str(old)},
           'new_rigidbody_sampling':0,'actual_new_flexible_models':3,'reused_flexible_models':1,
           'total_selected_comparison_slots':4,'all_physical_parameters_unchanged':True,
           'native_answer_used_for_selection':False,'extra_sampling_authorized_by_new_contrast_protocol_only':True,
           'previous_protocol_stop_remains_unchanged':True,'new_candidate_runs':0}
    dump(target,value)
    print(json.dumps(value,indent=2))


def summarize(root):
    execution=read(root/'execution_plan.json')
    job_folder=root/'diverse_flexref'
    job=read(job_folder/'job.json')
    complete=read(job_folder/'supervision.json')
    if complete['exit_code'] or complete['timed_out']:
        raise ValueError('New refinement did not complete normally')
    if job['selection_plan_sha256']!=sha(root/'execution_plan.json'):
        raise ValueError('Execution plan changed')
    selected=read(root/'frozen_diverse_selection.json')['selected']
    by_name={r['file']:r for r in selected}
    expected=[by_name[n] for n in execution['new_starting_models']]
    if not (job_folder/'evaluation/evaluation.json').exists():
        evaluate(Path(job['inputs']),job_folder/'run/3_flexref',job_folder/'evaluation')
    runtime=audit_job(job_folder,{'frozen_preselection':{'917':expected}},expected_count=3,
                      selection_kind='diverse_starting_core_RMSD_0p5')
    energy=audit_final_energy(job_folder,expected_count=3)
    reused=execution['reused_result']
    for name,hash_name in [('pose','pose_sha256'),('CNS_input','CNS_input_sha256'),('CNS_log','CNS_log_sha256')]:
        if sha(Path(reused[name]))!=reused[hash_name]:
            raise ValueError('Reused completed result changed')
    baseline=physical_assignments(Path(reused['CNS_input']))
    profile_checks=[]
    for inp in sorted((job_folder/'run/3_flexref').glob('*.inp')):
        values=physical_assignments(inp)
        differences={k:[baseline.get(k),values.get(k)] for k in set(baseline)|set(values) if baseline.get(k)!=values.get(k)}
        a=atoms(inp.with_suffix('.pdb'))
        omega=[float(np.degrees(calc_dihedral(*[a[k].get_vector() for k in
                [('B',i,'CA'),('B',i,'C'),('B',i+1,'N'),('B',i+1,'CA')]]))) for i in range(1,5)]
        log=gzip.decompress(inp.with_suffix('.out.gz').read_bytes()).decode()
        counts=re.findall(r'RMS diff\. class HBON[^\n]*of\s+(\d+) NOEs',log)
        profile_checks.append({'file':inp.name,'physical_assignments_match_reused_control':not differences,
                               'differences':differences,
                               'inactive_false_defaults_excluded':inactive_component_defaults(inp),
                               'reused_inactive_false_defaults_excluded':inactive_component_defaults(Path(reused['CNS_input'])),
                               'all_peptide_bonds_trans':all(abs(v)>150 for v in omega),
                               'peptide_omega_degrees':omega,'nine_oxygen_guards_observed':bool(counts) and int(counts[-1])==9})
    if not runtime['artifact_and_runtime_gate_passed'] or not energy['passed'] or empty_distance_selection_logs(job_folder/'run'):
        raise ValueError('Runtime, chemistry, or final restraint energy check failed')
    if not all(r['physical_assignments_match_reused_control'] and r['all_peptide_bonds_trans'] and r['nine_oxygen_guards_observed'] for r in profile_checks):
        dump(root/'profile_comparison_failure.json',profile_checks)
        raise ValueError('The three new jobs are not a same-parameter, valid-chemistry contrast')
    combined=root/'combined_poses'
    combined.mkdir(exist_ok=True)
    provenance=[]
    for index,row in enumerate(selected,1):
        if row['file']==reused['starting_pose']:
            source=Path(reused['pose'])
            state='previously_completed_not_rerun'
        else:
            new_index=execution['new_starting_models'].index(row['file'])+1
            source=job_folder/f'run/3_flexref/flexref_{new_index}.pdb'
            state='new_refinement'
        destination=combined/f'comparison_slot_{index}_{row["file"]}'
        shutil.copyfile(source,destination)
        provenance.append({'comparison_file':destination.name,'starting_pose':row['file'],
                           'starting_conformer_id':row['conformer_id'],'source':str(source),
                           'source_sha256':sha(source),'status':state})
    if not (root/'combined_evaluation/evaluation.json').exists():
        evaluation=evaluate(Path(job['inputs']),combined,root/'combined_evaluation')
    else:
        evaluation=read(root/'combined_evaluation/evaluation.json')
    for row in evaluation['all_rows']:
        row['Asp_contact_recovered']=1.6<=row['Mg_Asp_OD_min_A']<=3.0
        row['joint_passed']=row['passed'] and row['Asp_contact_recovered']
    result={'new_rigidbody_models':0,'new_flexible_models':3,'reused_flexible_models':1,
            'comparison_models':4,'new_dynamics_steps':sum(r['observed_dynamics_steps_from_reset_block_maxima'] for r in runtime['runtime']),
            'selection_uses_native_answer':False,'same_RGD_mechanism_profile_and_weights':True,
            'mechanism_informed_not_blind':True,'experimental_peptide_atom_coordinates_supplied_to_docking':False,
            'artifact_and_runtime_passed':True,'new_results_audit':runtime,'final_energy_audit':energy,
            'physical_profile_checks':profile_checks,
            'comparison_provenance':provenance,'combined_evaluation':evaluation,
            'structural_pass_count':sum(r['passed'] for r in evaluation['all_rows']),
            'Asp_contact_count':sum(r['Asp_contact_recovered'] for r in evaluation['all_rows']),
            'joint_pass_count':sum(r['joint_passed'] for r in evaluation['all_rows']),
            'new_candidate_runs':0,'candidate_count_retained':9,'candidate_rank_updated':False,
            'independent_reference_redocking_validated':False,'candidate_ranking_approved':False,
            'contrast_protocol_completed':True,'additional_sampling_performed':False}
    dump(root/'diversity_control_summary.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in
                     ('new_results_audit','final_energy_audit','comparison_provenance','combined_evaluation')},indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--summarize',action='store_true')
    args=p.parse_args()
    (summarize if args.summarize else plan)(args.root)
