"""Read-only verification of the bounded prospective reference calculation."""
import argparse
from pathlib import Path
import json
import re
import numpy as np
import psutil
from haddock.core.defaults import cns_exec
from a5b1_reference_ranking_check import protocol, WEIGHTS, read, peptide_audit, score_reproduction
from audit_a5b1_restraint_metal import sha, dump, energy_header, topology_signature
from audit_a5b1_conformer_selection import diversity_select
from manage_a5b1_diverse_control import physical_assignments


def verify(root):
    protocol(root)
    checks={}
    prep=read(root/'preparation.json'); frozen=read(root/'frozen_inputs.json')
    generation=read(root/'generation_summary.json'); poses=read(root/'poses.json')
    scores=read(root/'score_results.json'); local=read(root/'refine_results.json')
    pre=read(root/'frozen_preselection.json'); final=read(root/'frozen_final_selection.json'); summary=read(root/'summary.json')
    runner=Path(__file__).with_name('a5b1_reference_ranking_check.py')
    checks['protocol_unchanged']=frozen['protocol_sha256']==sha(root/'protocol.json')
    checks['actual_runner_and_snapshot_match_frozen_code']=sha(runner)==sha(root/'launch_script.py')==frozen['script_sha256']
    checks['experimental_source_unchanged']=sha(root/'4WK2.cif')==prep['source_sha256']
    checks['common_inputs_unchanged']=all(sha(root/'common'/n)==h for n,h in frozen['common'].items())
    correction=read(root/'input_format_correction.json')
    old_site=(root/'input_format_failure_01/site_prior_before_line_wrap.tbl').read_text()
    new_site=(root/'common/data/3_flexref/site_prior.tbl').read_text()
    checks['pre_score_line_wrap_preserves_the_exact_scientific_selection']=''.join(old_site.split())==''.join(new_site.split()) and max(map(len,new_site.splitlines()))<255 and correction['completed_calculations_repeated']==0
    checks['poses_and_shapes_unchanged']=sha(root/'poses.json')==frozen['poses_sha256'] and sha(root/'starting_shapes.json')==frozen['starting_shapes_sha256']
    checks['all_pose_files_unchanged']=all(sha(Path(r['path']))==r['sha256'] for r in poses)
    checks['single_topology_workflow_completed']=read(root/'topology_job/supervision.json')['returncode']==0 and read(root/'topology_job/audit.json')['passed']
    topo=root/'topology_job/run/0_topoaa'
    canonical=topology_signature(topo/'peptide_ensemble_1_haddock.psf')
    checks['all_sixteen_ligand_topologies_identical']=all(topology_signature(topo/f'peptide_ensemble_{i}_haddock.psf')==canonical for i in range(1,17))
    checks['job_counts_within_fixed_bounds']=len(poses)==generation['exported']<=64 and len(scores)==2*len(poses)<=128 and len(local)==8
    checks['each_pose_both_oxygen_branches_scored']=all({r['branch'] for r in scores if r['file']==p['file']}=={'OD1','OD2'} for p in poses)
    checks['scoring_retains_coordinates']=all(r['coordinate_change']['ligand_heavy_max_change_A']<=.003 for r in scores)
    actual_inputs=[]; actual_jobs=[]; printed_score_errors=[]; reproduction_checks=[]
    for phase,rows in [('score',scores),('refine',local)]:
        for row in rows:
            case=root/(phase+'_jobs')/(Path(row['file']).stem+'_'+row['branch'])
            supervision=read(case/'supervision.json'); started=read(case/'execution_started.json')
            inp=case/'run/3_flexref/flexref_1.inp'; values=physical_assignments(inp)
            actual_inputs.append(sha(inp)==started['input_sha256'] and all(float(values[k])==v for k,v in WEIGHTS.items())
                                 and int(values['nemsteps'])==(0 if phase=='score' else 200)
                                 and all(int(values['mdsteps_'+s])==0 for s in ('rigid','cool1','cool2','cool3')))
            actual_jobs.append(supervision['returncode']==0 and not supervision['timed_out'] and not started['native_peptide_coordinates_supplied']
                               and started['script_sha256']==frozen.get('stage_script_sha256',{}).get(phase,frozen['script_sha256']) and sha(Path(row['output']))==row['sha256'])
            e=energy_header(Path(row['output']))
            printed_score_errors.append(abs(e['score']-(e['vdw']+.2*e['elec']+e['desolv']+.1*e['air'])))
            reproduction_checks.append(score_reproduction(Path(row['output'])))
    checks['all_actual_CNS_inputs_have_frozen_weights_and_steps']=all(actual_inputs)
    checks['all_actual_CNS_jobs_finished_and_match_frozen_sources']=all(actual_jobs)
    checks['printed_scores_reproduce_EM_preset_within_actual_printed_precision']=all(r['passed'] for r in reproduction_checks)
    shapes={int(k):np.asarray(v) for k,v in read(root/'starting_shapes.json').items()}
    best_scores=[min([r for r in scores if r['file']==p['file']],key=lambda r:(r['score'],r['branch'])) for p in poses]
    rebuilt=diversity_select(best_scores,shapes,count=4,minimum_rmsd=.5)
    checks['preselection_reproduces_from_scores_and_mutual_shapes_only']=[r['file'] for r in rebuilt]==[r['file'] for r in pre['selected']]
    best_local=sorted([min([r for r in local if r['file']==p['file']],key=lambda r:(r['score'],r['branch'])) for p in rebuilt],key=lambda r:(r['score'],r['file']))
    checks['final_order_and_branches_reproduce_from_EM_scores_only']=[(r['file'],r['branch']) for r in best_local]==[(r['file'],r['branch']) for r in final['selected']]
    checks['selection_and_summary_hash_chain']=pre['score_results_sha256']==sha(root/'score_results.json') and final['preselection_sha256']==sha(root/'frozen_preselection.json') and final['refine_results_sha256']==sha(root/'refine_results.json') and summary['final_ranking_sha256']==sha(root/'frozen_final_selection.json')
    checks['summary_reports_actual_top1']=summary['score_top1']['file']==best_local[0]['file'] and summary['score_top1']['branch']==best_local[0]['branch']
    checks['no_method_or_candidate_validation_overclaim']=not summary['full_method_validated'] and not summary['candidate_ranking_approved'] and summary['candidate_runs']==0
    old_manifest=root.parent/'a5b1-healthcheck-preserve-20261114/preservation_hashes.json'
    preservation=read(old_manifest)
    checks['all_historical_preserved_files_match_original_hashes']=all(sha(Path(r['file']))==r['sha256'] for r in preservation)
    chains=root.parent/'a5b1-healthcheck-preserve-20261114/preserved_candidates/peptide_chains'
    checks['eighteen_historical_peptide_chains_retained']=len(list(chains.glob('*.pdb')))==18
    fasta=runner.parents[1]/'config/a5b1_retained_candidates_20261114.fasta'
    checks['nine_sequences_retained']=fasta.read_text().count('>')==9 and sha(fasta)=='38d1083fa0d667d5555cd9cc77081401417f54c853f25355daf1323ac6eed412'
    gate=read(runner.parents[1]/'config/a5b1_screening_gate_20261114.json')
    checks['candidate_ranking_gate_remains_closed']=all(gate[k] is False for k in ('current_reference_calibration_passed','current_configuration_approved_for_candidate_ranking','new_method_validated'))
    checks['no_remaining_CNS_processes']=not any('cns' in p.info['name'].lower() for p in psutil.process_iter(['name']) if p.info['name'])
    checks['no_native_answers_copied_into_calculation_inputs']=not any('native' in x.name.lower() for path in ('common','starting_poses','score_jobs','refine_jobs') for x in (root/path).rglob('*.pdb'))
    checks['protocol_stop_completed']=summary['stop_completed'] and summary['new_MD_steps']==0
    result={'checks':checks,'all_checks_passed':all(checks.values()),'check_count':len(checks),
            'scientific_top1_joint_passed':summary['score_top1_joint_passed'],
            'actual_counts':{'topology_workflows':1,'topology_CNS_calls':17,'geometric_placements':generation['transforms'],
                             'new_starts':len(poses),'scores':len(scores),'aborted_CNS_inputs_before_scoring':1,
                             'local_minima':len(local),'MD_steps':0,'candidate_runs':0},
            'candidate_preservation_file_count':len(preservation),'max_printed_score_reproduction_error':max(printed_score_errors),
            'source_sha256':sha(root/'4WK2.cif'),'CNS_binary_sha256':sha(Path(cns_exec)),
            'protocol_sha256':sha(root/'protocol.json'),'launch_script_sha256':sha(runner)}
    dump(root/'final_provenance.json',result)
    print(json.dumps(result,indent=2))
    if not result['all_checks_passed']:
        raise ValueError('Archive verification failed')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--root',type=Path,required=True)
    verify(p.parse_args().root)
