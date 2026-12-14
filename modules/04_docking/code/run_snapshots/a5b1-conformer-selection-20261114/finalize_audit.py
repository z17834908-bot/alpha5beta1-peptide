"""Read-only final verification plus provenance/status records; no simulation."""
import hashlib
import json
from pathlib import Path
import re
import psutil

root=Path(__file__).resolve().parent
repo=root.parent.parent/'Script'
old=root.parent/'a5b1-rule-rebuild-20261114/checked_v1'

def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def dump(p,v):
    p.write_text(json.dumps(v,indent=2)+'\n')

summary=read(root/'diversity_control_summary.json')
job=read(root/'diverse_flexref/job.json')
plan=read(root/'execution_plan.json')
selection=read(root/'frozen_diverse_selection.json')
checks={}
checks['frozen_plan_matches_launch']=sha(root/'execution_plan.json')==job['selection_plan_sha256']
checks['frozen_selection_matches_plan']=sha(root/'frozen_diverse_selection.json')==plan['selection_manifest_sha256']
checks['all_64_source_poses_match']=all(sha(Path(selection['parent'])/'run/1_rigidbody'/n)==h
    for n,h in selection['all_64_PDB_sha256'].items())
checks['frozen_inputs_match_launch']=all(sha(Path(job['inputs'])/n)==h for n,h in job['input_sha256'].items())
checks['all_profile_input_files_match_previous_preparation']=all(sha(Path(job['inputs'])/n)==h
    for n,h in read(old/'preparation_provenance.json')['input_hashes'].items())
checks['launch_runner_snapshot_matches']=sha(root/'launch_run_a5b1_haddock_native.py')==job['code_sha256']['run_a5b1_haddock_native.py']
checks['current_runner_is_launch_version']=sha(repo/'scripts/run_a5b1_haddock_native.py')==job['code_sha256']['run_a5b1_haddock_native.py']
preserved=root.parent/'a5b1-healthcheck-preserve-20261114'
hashes=read(preserved/'preservation_hashes.json')
candidate_checks=[{'file':r['file'],'expected_sha256':r['sha256'],'actual_sha256':sha(Path(r['file'])),
                   'passed':sha(Path(r['file']))==r['sha256']} for r in hashes]
fasta=repo/'config/a5b1_retained_candidates_20261114.fasta'
checks['nine_sequences_and_preserved_files_unchanged']=all(r['passed'] for r in candidate_checks) and sha(fasta)==sha(preserved/'preserved_candidates/nine_candidates.fasta')
chain_count=len(list((preserved/'preserved_candidates/peptide_chains').glob('*.pdb')))
checks['all_eighteen_chains_present']=chain_count==18
dump(root/'candidate_preservation_check.json',{'all_checks_passed':checks['nine_sequences_and_preserved_files_unchanged'] and checks['all_eighteen_chains_present'],
    'retained_sequences':9,'retained_chain_files':chain_count,'candidate_FASTA_sha256':sha(fasta),'files':candidate_checks})
status=read(old/'candidate_status.json')
assert len(status['candidates'])==9
status['conformer_selection_control']={k:summary[k] for k in ('new_rigidbody_models','new_flexible_models','reused_flexible_models',
    'new_candidate_runs','candidate_count_retained','candidate_rank_updated','structural_pass_count','Asp_contact_count','joint_pass_count')}
status['conformer_selection_control']['calibration_passed']=False
dump(root/'candidate_status.json',status)
baseline=read(root.parent/'a5b1-restraint-metal-audit-20261114-v5/provenance.json')
package={p:{'expected_sha256':h,'current_sha256':sha(Path(p))} for p,h in baseline['package_sources'].items()}
package[baseline['CNS_executable']]={'expected_sha256':baseline['CNS_sha256'],'current_sha256':sha(Path(baseline['CNS_executable']))}
checks['installed_forcefield_and_previous_CNS_sources_unchanged']=all(r['expected_sha256']==r['current_sha256'] for r in package.values())
cns=Path(baseline['CNS_executable']).parents[2]/'modules/refinement/flexref/cns'
sources=[]
for p in sorted(cns.glob('*.cns')):
    lines=p.read_text().splitlines()
    indices=[i for i,line in enumerate(lines) if re.search(r'mol_(?:shape|fix_origin)_',line)]
    if indices:
        sources.append({'path':str(p),'sha256':sha(p),'relevant_source':[
            {'line':i+1,'context':'\n'.join(lines[max(0,i-7):i+3])} for i in indices]})
assert len(sources)==6
dump(root/'inactive_component_parameter_source_check.json',{'actual_ncomponents':2,
    'conclusion':'Manual source inspection: all indexed shape/fix_origin uses are bounded by ncomponents; false defaults for components 3/4 are unused.',
    'initial_raw_comparison_failure_preserved':True,'source_files':sources,'package_baseline_checks':package})
tests=[]
for filename,expected in [('tests_selection_final.log',9),('tests_native.log',14),('tests_rebuilt.log',11)]:
    text=(root/filename).read_text()
    match=re.search(r'Ran (\d+) tests',text)
    passed=bool(match) and int(match[1])==expected and bool(re.search(r'(?m)^OK\s*$',text)) and 'skipped' not in text
    tests.append({'log':filename,'expected_cases':expected,'passed':passed,'sha256':sha(root/filename)})
checks['all_34_tests_passed_without_skips']=all(r['passed'] for r in tests)
processes=[]
for process in psutil.process_iter(['pid','name','cmdline']):
    try:
        command=' '.join(process.info['cmdline'] or [])
        name=process.info['name'] or ''
        location=command+' '+process.cwd()
        is_engine=('cns' in name.lower() or 'x86_64-linux.bin' in name or 'haddock' in name.lower()
                   or any(Path(arg).name=='haddock3' for arg in process.info['cmdline'] or []))
        if is_engine and 'a5b1_diversity_917_20261114' in location:
            processes.append({'pid':process.pid,'name':name})
    except (psutil.NoSuchProcess,psutil.AccessDenied):
        pass
checks['project_simulations_finished']=not processes
checks['reference_and_candidate_status_not_overstated']=summary['joint_pass_count']==0 and summary['candidate_rank_updated'] is False and summary['candidate_ranking_approved'] is False
files=[repo/p for p in ('scripts/audit_a5b1_conformer_selection.py','scripts/manage_a5b1_diverse_control.py',
    'scripts/run_a5b1_haddock_native.py','scripts/summarize_a5b1_flexible_reference.py','scripts/summarize_a5b1_rebuilt_reference.py',
    'tests/test_a5b1_conformer_selection.py','docs/a5b1_conformer_selection_report_20261114.md','docs/a5b1_new_chat_handoff_20261114.md',
    'config/a5b1_screening_gate_20261114.json','config/a5b1_retained_candidates_20261114.fasta')]
files+=list(root.glob('*.json'))+list(root.glob('*.log'))+[Path(__file__),root/'launch_run_a5b1_haddock_native.py']
files=[p for p in files if p.name!='final_provenance.json']
result={'checks':checks,'all_checks_passed':all(checks.values()),'test_cases':34,'test_receipts':tests,
    'remaining_project_simulation_processes':processes,'candidate_count_retained':9,'candidate_ranking_approved':False,
    'launch_metadata_note':'sampling=64 describes copied parent capacity, not 64 new poses; legacy atom-pair flag must not obscure explicit RGD mechanism restraints.',
    'files':{str(p):sha(p) for p in sorted(set(files))}}
dump(root/'final_provenance.json',result)
print(json.dumps({k:v for k,v in result.items() if k!='files'},indent=2))
if not result['all_checks_passed']:
    raise SystemExit('Final verification failed')
