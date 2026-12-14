"""Audit both frozen rounds and the post-hoc official-preset check; no CNS."""
from decimal import Decimal
import json,re,sys
from pathlib import Path
import psutil

root=Path(__file__).resolve().parent
repo=root.parent.parent/'Script'
recycled=root.parent/'a5b1-unknown-start-reference-20261115'
sys.path.insert(0,str(repo/'scripts'))
from audit_a5b1_restraint_metal import sha,dump
from a5b1_unknown_start_reference import input_for_phase
from manage_a5b1_diverse_control import physical_assignments

def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def token_bound(token):
    return float(Decimal(10)**Decimal(Decimal(token.strip()).as_tuple().exponent))/2

def formula_check(path,weights):
    text=path.read_text()
    tokens=[s.strip() for s in re.search(r'(?m)^REMARK energies:\s*(.+)$',text)[1].split(',')]
    values={'vdw':tokens[5],'elec':tokens[6],'air':tokens[7],
        'desolv':re.search(r'REMARK Desolvation energy:\s*(\S+)',text)[1],
        'bsa':re.search(r'REMARK buried surface area:\s*(\S+)',text)[1]}
    score_token=re.search(r'REMARK HADDOCK score:\s*(\S+)',text)[1]
    calculated=sum(weights[k]*float(v) for k,v in values.items())
    bound=token_bound(score_token)+sum(abs(weights[k])*token_bound(v) for k,v in values.items())+1e-8
    return {'printed_score':float(score_token),'reproduced_score':calculated,
        'absolute_error':abs(float(score_token)-calculated),'printed_precision_error_bound':bound,
        'passed':abs(float(score_token)-calculated)<=bound}

checks={}
rounds=[]
formula_rows=[]
for folder,expected in ((recycled,64),(root,52)):
    prep=read(folder/'preparation.json')
    protocol=read(folder/'protocol.json')
    summary=read(folder/'unknown_start_summary.json')
    prefix='recycled' if folder==recycled else 'anchor'
    common=folder/'common'
    checks[prefix+'_frozen_common_matches']=all(sha(common/p)==h for p,h in prep['common_sha256'].items())
    checks[prefix+'_all_starting_poses_unchanged']=len(prep['poses'])==expected and all(sha(Path(r['path']))==r['sha256'] for r in prep['poses'])
    checks[prefix+'_no_native_coordinate_file_in_calculation']=not any('native' in p.name.lower() for p in folder.rglob('*.pdb'))
    pre=read(folder/'frozen_preselection.json')
    final=read(folder/'frozen_final_selection.json')
    checks[prefix+'_selection_hash_chain_matches']=(pre['protocol_sha256']==sha(folder/'protocol.json') and
        pre['scoring_results_sha256']==sha(folder/'score_results.json') and final['preselection_sha256']==sha(folder/'frozen_preselection.json') and
        final['refinement_results_sha256']==sha(folder/'refine_results.json') and
        summary['final_selection_sha256']==sha(folder/'frozen_final_selection.json') and
        pre['native_answer_used'] is False and final['native_answer_used'] is False)
    record_checks=[]
    phase_stats={}
    assigned=physical_assignments(common/'source_zero_MD.inp')
    weights={k:float(assigned['w_'+k]) for k in ('vdw','elec','air','desolv','bsa')}
    for phase,n in (('score',2*expected),('refine',8)):
        results=read(folder/(phase+'_results.json'))
        snapshot=sha(folder/('launch_scoring_script.py' if phase=='score' else 'launch_refinement_script.py'))
        started_times=[]
        ended_times=[]
        elapsed=[]
        peaks=[]
        for r in results:
            stage=Path(r['output']).parent
            case=stage.parent.parent
            execution=read(case/'execution_started.json')
            supervision=read(case/'supervision.json')
            start=stage/'start.pdb'
            inp=stage/'flexref_1.inp'
            log=(stage/'flexref_1.out').read_text()
            data=stage.parent/'data/3_flexref'
            actual_coordinates=re.findall(r'(?m)^coor @@([^\n]+)',inp.read_text())
            ok=(sha(Path(r['output']))==r['output_sha256'] and sha(start)==r['starting_pose_sha256'] and
                inp.read_text()==input_for_phase((common/'source_zero_MD.inp').read_text(),phase) and
                sha(inp)==execution['input_sha256'] and execution['script_sha256']==snapshot and
                actual_coordinates==['start.pdb'] and execution['experimental_peptide_coordinate_file_supplied'] is False and
                supervision['exit_code']==0 and not supervision['timed_out'] and r['new_MD_steps']==0 and
                'One of the two selections has no atoms' not in log and
                all(sha(data/name)==sha(common/'data/3_flexref'/name) for name in ('site_prior.tbl','receptor_internal.tbl')) and
                sha(data/'metal_lower_bounds.tbl')==sha(common/f'geometry_{r["branch"]}.tbl') and
                all(sha(stage.parent/'0_topoaa'/name)==sha(common/'0_topoaa'/name) for name in ('receptor_haddock.psf','peptide_ensemble_1_haddock.psf')))
            if phase=='score':
                ok=ok and r['coordinate_change_relative_to_its_own_start']['ligand_heavy_max_change_A']<=0.003
            record_checks.append(ok)
            f=formula_check(Path(r['output']),weights)
            formula_rows.append({'round':prefix,'phase':phase,'file':r['file'],'branch':r['branch'],**f})
            started_times.append((case/'execution_started.json').stat().st_mtime)
            ended_times.append((case/'supervision.json').stat().st_mtime)
            elapsed.append(supervision['elapsed_seconds'])
            peaks.append(supervision['sampled_CNS_RSS_peak_bytes'])
        checks[prefix+'_'+phase+'_job_count_matches']=len(results)==n
        phase_stats[phase]={'jobs':len(results),'CNS_job_elapsed_seconds_sum':sum(elapsed),
            'job_file_timestamp_span_seconds':max(ended_times)-min(started_times),
            'single_CNS_sampled_RSS_peak_bytes':max(peaks)}
    checks[prefix+'_all_actual_inputs_outputs_and_snapshots_match']=all(record_checks)
    checks[prefix+'_summary_not_overstated']=(summary['new_candidate_runs']==0 and summary['candidate_ranking_approved'] is False and
        summary['full_reference_method_validated'] is False and summary['experimental_peptide_coordinates_supplied_to_calculation'] is False)
    rounds.append({'round':prefix,'phases':phase_stats,'top4_joint_pass_count':summary['top4_joint_pass_count'],
        'score_first_joint_passed':summary['score_first_joint_passed'],
        'scoring_max_coordinate_change_A':max(r['coordinate_change_relative_to_its_own_start']['ligand_heavy_max_change_A'] for r in read(folder/'score_results.json'))})
dump(root/'score_formula_reproduction.json',{'checks':formula_rows,'passed':all(r['passed'] for r in formula_rows),
    'bound_derived_from_printed_numeric_precision':True,'new_CNS_jobs':0})
checks['all_248_printed_score_formulas_reproduce']=all(r['passed'] for r in formula_rows) and len(formula_rows)==248
generation=read(root/'generation_summary.json')
checks['fixed_grid_count_and_export_matches']=generation['total_transforms_tested']==608256 and generation['exported_poses']==52
checks['generator_source_unchanged']=sha(repo/'scripts/a5b1_anchor_placement.py')==read(root/'preparation.json')['script_sha256_at_preparation']
checks['generation_protocol_hash_matches']=sha(root/'generation_protocol.json')==read(root/'protocol.json')['generation_protocol_sha256']
checks['new_kernel_snapshot_matches_current']=sha(root/'launch_refinement_script.py')==sha(repo/'scripts/a5b1_unknown_start_reference.py')
preset=read(root/'official_EM_preset_comparison_protocol.json')
comparison=read(root/'official_EM_preset_comparison.json')
checks['official_defaults_files_unchanged']=all(sha(Path(r['file']))==r['sha256'] for r in preset['defaults_sources'].values())
checks['posthoc_preset_not_called_prospective']=preset['created_after_native_metrics_seen'] and not preset['prospective_validation'] and not comparison['independent_validation']
checks['original_frozen_score_first_still_recorded_failed']=read(root/'unknown_start_summary.json')['score_first_joint_passed'] is False
checks['one_original_selected_pose_passed']=read(root/'unknown_start_summary.json')['top4_joint_pass_count']==1
prototype=root.parent/'a5b1-metal-geometry-20261114'
installed=read(prototype/'preparation.json')
checks['installed_forcefield_and_CNS_sources_unchanged']=all(sha(Path(p))==h for p,h in installed['original_installed_sources_sha256'].items())
checks['CNS_binary_unchanged']=sha(Path(installed['source_CNS_binary']))==installed['source_CNS_sha256']
preserved=root.parent/'a5b1-healthcheck-preserve-20261114'
checks['candidate_backup_hashes_match']=all(sha(Path(r['file']))==r['sha256'] for r in read(preserved/'preservation_hashes.json'))
checks['nine_FASTA_unchanged']=sha(repo/'config/a5b1_retained_candidates_20261114.fasta')==sha(preserved/'preserved_candidates/nine_candidates.fasta')
checks['eighteen_chains_present']=len(list((preserved/'preserved_candidates/peptide_chains').glob('*.pdb')))==18
checks['candidate_ranking_blocked']=read(repo/'config/a5b1_screening_gate_20261114.json')['current_configuration_approved_for_candidate_ranking'] is False
receipts=[]
for folder,n in ((recycled,8),(root,7)):
    text=(folder/'tests_final.log').read_text()
    ok=bool(re.search(r'Ran '+str(n)+r' tests',text)) and bool(re.search(r'(?m)^OK\s*$',text)) and 'skipped' not in text
    receipts.append({'path':str(folder/'tests_final.log'),'cases':n,'passed':ok,'sha256':sha(folder/'tests_final.log')})
checks['all_15_tests_pass_without_skips']=all(r['passed'] for r in receipts)
processes=[]
for p in psutil.process_iter(['pid','name','cmdline']):
    try:
        name=p.info['name'] or ''
        if 'cns' in name.lower() or name=='x86_64-linux.bin':
            if 'a5b1_unknown_' in ' '.join(p.info['cmdline'] or [])+' '+p.cwd():
                processes.append(p.pid)
    except (psutil.NoSuchProcess,psutil.AccessDenied):
        pass
checks['no_CNS_jobs_remaining']=not processes
status=read(prototype/'candidate_status.json')
status['unknown_start_reference_tests']={'new_candidate_runs':0,'new_geometric_reference_starts':52,
    'new_scoring_jobs':232,'new_local_refinements':16,'selected_joint_passes':1,'original_passing_rank':3,
    'official_EM_preset_posthoc_passing_rank':1,'full_method_validated':False,'candidate_rank_updated':False}
dump(root/'candidate_status.json',status)
files=[repo/p for p in ('scripts/a5b1_unknown_start_reference.py','scripts/a5b1_anchor_placement.py',
    'tests/test_a5b1_unknown_start_reference.py','tests/test_a5b1_anchor_placement.py',
    'docs/a5b1_unknown_start_reference_report_20261115.md','docs/a5b1_new_chat_handoff_20261114.md','config/a5b1_screening_gate_20261114.json')]
for folder in (recycled,root):
    files+=list(folder.glob('*.json'))+list(folder.glob('*.py'))+list(folder.glob('*.log'))
result={'date':'2026-11-15','checks':checks,'all_checks_passed':all(checks.values()),'rounds':rounds,
    'new_CNS_score_jobs':232,'new_complex_local_refinements':16,'new_MD_steps':0,'new_geometric_starting_poses':52,
    'actual_geometric_transforms_tested':608256,'new_candidate_runs':0,'candidate_count_retained':9,
    'preserved_candidate_chain_files':18,'test_cases':15,'test_receipts':receipts,
    'candidate_ranking_approved':False,'full_reference_method_validated':False,'remaining_CNS_processes':processes,
    'files':{str(p):sha(p) for p in sorted(set(files)) if p.name!='final_provenance.json'}}
dump(root/'final_provenance.json',result)
print(json.dumps({k:v for k,v in result.items() if k!='files'},indent=2))
if not result['all_checks_passed']:
    raise SystemExit('Final reference audit failed')
