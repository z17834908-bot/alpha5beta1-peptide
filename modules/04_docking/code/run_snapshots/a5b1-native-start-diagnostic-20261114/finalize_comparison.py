"""Archive comparison and verify original gates; no CNS execution."""
import json,re,sys
from pathlib import Path
import psutil

root=Path(__file__).resolve().parent
repo=root.parent.parent/'Script'
sys.path.insert(0,str(repo/'scripts'))
from audit_a5b1_restraint_metal import sha,dump

def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

full=read(root/'native_start_summary.json')
local=read(root/'local_minimum_control/summary.json')
rows=[]
for label,result,key in [('original_full_annealing',full,'final_evaluation'),('local_minimum_only',local,'evaluation')]:
    e=result[key]
    structural=(e['passed'] and result['ligand_geometry']['passed'] and all(abs(v)>150 for v in result['peptide_omega_degrees']))
    contact=1.6<=e['Mg_Asp_OD_min_A']<=3.0
    rows.append({'condition':label,'core_RMSD_A':e['native_core_backbone_rmsd_A'],
        'native_contacts':e['recovered_contact_pairs'],'native_contact_fraction':e['native_protein_residue_pair_contact_recall'],
        'Asp_Mg_A':e['Mg_Asp_OD_min_A'],'original_structure_gate_passed':structural,
        'original_Asp_contact_window_passed':contact,'joint_passed':structural and contact,
        'score':e['score']})
comparison={'native_coordinates_supplied':True,'diagnostic_only':True,'blind_redocking_success':False,
    'initial_core_RMSD_A':full['initial_evaluation']['native_core_backbone_rmsd_A'],
    'initial_native_contacts':full['initial_evaluation']['recovered_contact_pairs'],'results':rows,
    'new_full_annealing_diagnostics':1,'new_local_minimum_controls':1,'new_MD_steps':12000,
    'new_rigidbody_sampling':0,'new_candidate_runs':0,'candidate_count_retained':9,'candidate_rank_updated':False,
    'joint_pass_count':sum(r['joint_passed'] for r in rows),'production_method_changed':False,
    'repair_priority':['Gentler refinement for already-near poses; independently validate pose discovery.',
        'Repair metal geometry and score discrimination; keep the original gates.'],
    'no_more_sampling_this_round':True}
dump(root/'diagnostic_comparison.json',comparison)
prep=read(root/'preparation.json')
materialized=read(root/'materialization.json')
started=read(root/'execution_started.json')
checks={'full_CNS_completed':read(root/'supervision.json')['exit_code']==0,
    'local_CNS_completed':read(root/'local_minimum_control/supervision.json')['exit_code']==0,
    'full_12000_steps':full['observed_dynamics_steps']==12000,
    'local_zero_MD':local['new_MD_steps']==0,
    'native_start_input_unchanged':sha(root/'run/3_flexref/native_start.pdb')==prep['native_start_sha256']==sha(root/'local_minimum_control/run/3_flexref/native_start.pdb'),
    'launch_snapshot_matches':sha(root/'launch_run_a5b1_native_start_diagnostic.py')==started['launch_script_sha256'],
    'current_entry_is_launch_version':sha(repo/'scripts/run_a5b1_native_start_diagnostic.py')==started['launch_script_sha256'],
    'all_original_prepared_files_unchanged':all(sha(root/'prepared_run'/p)==h for p,h in materialized['files'].items()),
    'original_distance_tables_unchanged':all(sha(root/'run/data/3_flexref'/n)==h==sha(root/'local_minimum_control/run/data/3_flexref'/n) for n,h in prep['table_sha256'].items()),
    'CNS_binary_unchanged':sha(Path(prep['CNS_executable']))==prep['CNS_sha256'],
    'installed_potential_and_CNS_sources_unchanged':all(sha(Path(p))==h for p,h in prep['installed_sources_sha256'].items()),
    'candidate_ranking_stays_blocked':not read(repo/'config/a5b1_screening_gate_20261114.json')['current_configuration_approved_for_candidate_ranking']}
preserved=root.parent/'a5b1-healthcheck-preserve-20261114'
candidate_hashes=read(preserved/'preservation_hashes.json')
checks['all_candidate_preservation_hashes_match']=all(sha(Path(row['file']))==row['sha256'] for row in candidate_hashes)
checks['nine_sequence_FASTA_unchanged']=sha(repo/'config/a5b1_retained_candidates_20261114.fasta')==sha(preserved/'preserved_candidates/nine_candidates.fasta')
checks['eighteen_preserved_chains_exist']=len(list((preserved/'preserved_candidates/peptide_chains').glob('*.pdb')))==18
candidate_status=read(root.parent/'a5b1-conformer-selection-20261114/candidate_status.json')
candidate_status['native_start_retention_diagnostics']={k:comparison[k] for k in ('new_full_annealing_diagnostics','new_local_minimum_controls','new_MD_steps','new_candidate_runs','joint_pass_count','candidate_rank_updated')}
dump(root/'candidate_status.json',candidate_status)
processes=[]
for p in psutil.process_iter(['pid','name','cmdline']):
    try:
        name=p.info['name'] or ''
        if 'cns' in name.lower() or name=='x86_64-linux.bin':
            location=' '.join(p.info['cmdline'] or [])+' '+p.cwd()
            if 'a5b1_native_' in location:
                processes.append(p.pid)
    except (psutil.NoSuchProcess,psutil.AccessDenied):
        pass
checks['diagnostic_processes_finished']=not processes
test_file=root/'tests_final.log'
if test_file.exists():
    tests=test_file.read_text()
    match=re.search(r'Ran (\d+) tests',tests)
    checks['all_tests_pass_without_skips']=bool(match) and int(match[1])==10 and bool(re.search(r'(?m)^OK\s*$',tests)) and 'skipped' not in tests
files=[repo/p for p in ['scripts/run_a5b1_native_start_diagnostic.py','tests/test_a5b1_native_start_diagnostic.py',
    'docs/a5b1_native_retention_report_20261114.md','docs/a5b1_new_chat_handoff_20261114.md','config/a5b1_screening_gate_20261114.json']]
files+=list(root.glob('*.json'))+list(root.glob('*.py'))+list(root.glob('*.log'))
files+=list((root/'local_minimum_control').glob('*.json'))
result={'checks':checks,'all_checks_passed':all(checks.values()),'test_cases':10,
    'actual_new_CNS_executions':2,'new_MD_steps':12000,'new_rigidbody_models':0,'new_candidate_runs':0,
    'candidate_count_retained':9,'preserved_candidate_chain_count':18,'candidate_rank_updated':False,
    'remaining_diagnostic_CNS_processes':processes,'joint_reference_pass_count':comparison['joint_pass_count'],
    'files':{str(p):sha(p) for p in sorted(set(files)) if p.name!='final_provenance.json'}}
dump(root/'final_provenance.json',result)
print(json.dumps({k:v for k,v in result.items() if k!='files'},indent=2))
if not result['all_checks_passed']:
    raise SystemExit('Final diagnostic audit failed')
