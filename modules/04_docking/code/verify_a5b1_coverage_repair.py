"""Read-only execution, selection and preservation checks for the development repair."""
import argparse
from collections import Counter
from pathlib import Path
import json
import numpy as np
import psutil
import a5b1_reference_ranking_check as reference
from a5b1_coverage_repair import protocol,placement_select
from audit_a5b1_restraint_metal import dump,sha
from audit_a5b1_haddock_native import atoms
from manage_a5b1_diverse_control import physical_assignments


def verify(root):
    protocol(root);read=reference.read
    frozen=read(root/'frozen_inputs.json');reuse=read(root/'reuse_manifest.json')
    records=read(root/'conformer_manifest.json');poses=read(root/'poses.json')
    scores=read(root/'score_results.json');local=read(root/'refine_results.json')
    pre=read(root/'frozen_preselection.json');final=read(root/'frozen_final_selection.json');summary=read(root/'summary.json')
    checks={'protocol_matches_original_frozen_hash':frozen['protocol_sha256']==sha(root/'protocol.json'),
        'running_source_matches_snapshots':all(sha(Path(n))==h==sha(root/('launch_'+Path(n).name)) for n,h in frozen['dependency_sha256'].items()),
        'conformers_manifest_unchanged':frozen['conformer_manifest_sha256']==sha(root/'conformer_manifest.json'),
        'all_128_new_conformers_unchanged':len(records)==128 and all(sha(Path(r['path']))==r['sha256'] for r in records),
        'balanced_generic_sampling_arms':Counter(r['arm'] for r in records)=={'sidechain_only':64,'backbone_and_sidechain':64},
        'all_shapes_pass_full_chemical_geometry_and_bond_preservation':all(r['chemistry']['passed'] and r['bond_change_A']<=.003 for r in records),
        'all_pose_inputs_unchanged':frozen['poses_sha256']==sha(root/'poses.json') and all(sha(Path(r['path']))==r['sha256'] for r in poses),
        'all_common_files_reused_unchanged':frozen['common']==reuse['common'] and all(sha(root/'common'/n)==h for n,h in frozen['common'].items()),
        'receptor_manifest_and_coordinates_unchanged':sha(root/'receptor.pdb')==reuse['receptor_sha256'] and sha(root/'inputs/input_manifest.json')==reuse['input_manifest_sha256'],
        'no_new_topology_jobs':reuse['topology_regeneration']==0 and not (root/'topology_job').exists(),
        'job_counts_within_fixed_bounds':len(poses)<=256 and len(scores)==2*len(poses)<=512 and len(local)==2*len(pre['selected'])<=24}
    canonical=None;backbone_unchanged=[];rotamer_signatures=[]
    parent=Path(reuse['parent'])
    for r in records:
        a=atoms(Path(r['path']));b=atoms(parent/f'topology_job/run/0_topoaa/peptide_ensemble_{r["parent_id"]}_haddock.pdb')
        if r['arm']=='sidechain_only':
            kk=[k for k in a if k[2] in ('N','CA','C','O')]
            backbone_unchanged.append(max(np.linalg.norm(a[k].coord-b[k].coord) for k in kk)<.003)
        rotamer_signatures.append(tuple(round(v,2) for k,v in r['torsion_targets'].items() if k.startswith('chi')))
    checks['sidechain_only_arm_keeps_original_backbones']=all(backbone_unchanged)
    checks['128_distinct_sidechain_torsion_sets']=len(set(rotamer_signatures))==128
    actual=[];steps=[];score_precision=[]
    for phase,rows in [('score',scores),('refine',local)]:
        for r in rows:
            case=root/(phase+'_jobs')/(Path(r['file']).stem+'_'+r['branch'])
            sup=read(case/'supervision.json');started=read(case/'execution_started.json')
            inp=case/'run/3_flexref/flexref_1.inp';parameters=physical_assignments(inp)
            actual.append(sup['returncode']==0 and not sup['timed_out'] and sha(inp)==started['input_sha256']
                          and started['script_sha256']==sha(Path(reference.__file__)) and sha(Path(r['output']))==r['sha256']
                          and not started['native_peptide_coordinates_supplied'])
            steps.append(all(float(parameters[k])==v for k,v in reference.WEIGHTS.items())
                         and int(parameters['nemsteps'])==(0 if phase=='score' else 200)
                         and all(int(parameters['mdsteps_'+stage])==0 for stage in ('rigid','cool1','cool2','cool3')))
            score_precision.append(reference.score_reproduction(Path(r['output']))['passed'])
    checks['all_actual_jobs_completed_with_frozen_sources']=all(actual)
    checks['all_actual_weights_steps_unchanged']=all(steps)
    checks['printed_EM_scores_reproduce_at_reported_precision']=all(score_precision)
    checks['scoring_keeps_complex_coordinates']=all(r['coordinate_change']['ligand_heavy_max_change_A']<=.003 for r in scores)
    best=[min([r for r in scores if r['file']==p['file']],key=lambda r:(r['score'],r['branch'])) for p in poses]
    coords={r['file']:np.asarray(r['generation']['core']) for r in poses}
    selected=placement_select(best,coords)
    checks['preselection_reproduces_without_native_answer']=[r['file'] for r in selected]==[r['file'] for r in pre['selected']]
    final_rebuilt=sorted([min([r for r in local if r['file']==p['file']],key=lambda r:(r['score'],r['branch'])) for p in selected],key=lambda r:(r['score'],r['file']))
    checks['final_order_and_oxygen_choices_reproduce_by_EM_only']=[(r['file'],r['branch']) for r in final_rebuilt]==[(r['file'],r['branch']) for r in final['selected']]
    checks['frozen_selection_hash_chain_intact']=pre['score_results_sha256']==sha(root/'score_results.json') and final['preselection_sha256']==sha(root/'frozen_preselection.json') and final['refine_results_sha256']==sha(root/'refine_results.json') and summary['final_ranking_sha256']==sha(root/'frozen_final_selection.json')
    checks['new_development_attempt_not_called_independent']=summary['development_repair_after_native_diagnosis'] and not summary['independent_condition_transfer'] and not summary['new_method_independently_validated']
    checks['reported_success_matches_top1']=summary['score_top1_joint_passed']==summary['score_top1']['joint_passed']
    checks['no_candidate_computation_or_ranking']=summary['candidate_runs']==0 and not summary['candidate_ranking_approved']
    old_hashes=read(root.parent/'a5b1-healthcheck-preserve-20261114/preservation_hashes.json')
    checks['26_preserved_candidate_files_match_original_hashes']=len(old_hashes)==26 and all(sha(Path(r['file']))==r['sha256'] for r in old_hashes)
    checks['18_historical_chains_retained']=len(list((root.parent/'a5b1-healthcheck-preserve-20261114/preserved_candidates/peptide_chains').glob('*.pdb')))==18
    fasta=Path(__file__).resolve().parents[1]/'config/a5b1_retained_candidates_20261114.fasta'
    checks['nine_original_sequences_unchanged']=fasta.read_text().count('>')==9 and sha(fasta)=='38d1083fa0d667d5555cd9cc77081401417f54c853f25355daf1323ac6eed412'
    checks['no_remaining_CNS_jobs']=not any('cns' in (p.info['name'] or '').lower() for p in psutil.process_iter(['name']))
    checks['fixed_round_completed']=summary['stop_completed'] and summary['new_MD_steps']==0
    initial=read(root/'postselection_start_coverage.json')
    pose_lookup={r['file']:r for r in poses}
    score_order=sorted(best,key=lambda r:(r['score'],r['file']))
    score_rank={r['file']:i+1 for i,r in enumerate(score_order)}
    arm_rows=[]
    for arm in ('sidechain_only','backbone_and_sidechain'):
        arm_initial=[r for r in initial if pose_lookup[r['file']]['arm']==arm]
        arm_chosen=[r for r in summary['selected_topN'] if pose_lookup[r['file']]['arm']==arm]
        arm_rows.append({'arm':arm,'exported_starts':len(arm_initial),'initial_joint_pass_count':sum(r['joint_passed'] for r in arm_initial),
            'best_initial_core_RMSD_A':min(r['core_RMSD_A'] for r in arm_initial),'selected_starts':len(arm_chosen),
            'selected_final_joint_pass_count':sum(r['joint_passed'] for r in arm_chosen)})
    diagnostic={'native_metrics_used_only_after_final_selection':True,'arm_summary':arm_rows,
        'passing_initials_preselection_score_ranks':[{'file':r['file'],'rank':score_rank[r['file']],'core_RMSD_A':r['core_RMSD_A'],
            'chosen_for_refinement':r['file'] in {s['file'] for s in selected}} for r in initial if r['joint_passed']],
        'passing_final_score_ranks':[{'file':r['file'],'branch':r['branch'],'rank':i+1,'core_RMSD_A':r['core_RMSD_A']}
             for i,r in enumerate(summary['selected_topN']) if r['joint_passed']],
        'first_before_and_after':{'before':next(r for r in initial if r['file']==summary['score_top1']['file']),'after':summary['score_top1']}}
    dump(root/'coverage_and_selection_diagnostic.json',diagnostic)
    result={'checks':checks,'all_checks_passed':all(checks.values()),'check_count':len(checks),
            'scientific_top1_joint_passed':summary['score_top1_joint_passed'],'independent_validation_passed':False,
            'new_conformers':128,'new_topology_jobs':0,'new_starts':len(poses),'new_scores':len(scores),'new_local_minima':len(local),'new_MD_steps':0,
            'protocol_sha256':sha(root/'protocol.json'),'script_sha256':frozen['dependency_sha256']}
    dump(root/'final_provenance.json',result);print(json.dumps(result,indent=2))
    if not result['all_checks_passed']:raise ValueError('Archive verification failed')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,required=True);verify(parser.parse_args().root)
