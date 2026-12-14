"""Verify the bounded prototype, candidate preservation and provenance; no CNS."""
import json,re,sys
from pathlib import Path
import numpy as np
import psutil

root=Path(__file__).resolve().parent
repo=root.parent.parent/'Script'
sys.path.insert(0,str(repo/'scripts'))
from a5b1_metal_geometry_control import coords,FRAME,refinement_input,select_by_score
from audit_a5b1_restraint_metal import sha,dump,psf_atoms,topology_signature

def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

prep=read(root/'preparation.json')
summary=read(root/'geometry_refinement_summary.json')
static=read(root/'static_summary.json')
energy=read(root/'final_energy_checks/summary.json')
checks={'static_checks_passed':static['passed'],'six_local_results_completed':len(summary['all_results'])==6,
    'zero_new_MD_steps':summary['new_MD_steps']==0,
    'original_native_and_lost_contact_controls_pass':summary['native_retention_joint_passed'] and summary['lost_Mg_control_joint_passed'],
    'known_wrong_start_not_called_correct':summary['wrong_pose_control_joint_passed'] is False,
    'six_final_energies_reproduced':energy['passed'] and len(energy['models'])==6,
    'all_chemistry_and_trans_checks_pass':all(r['ligand_geometry']['passed'] and r['all_peptide_bonds_trans'] for r in summary['all_results']),
    'all_source_assignment_checks_pass':all(r['physical_assignments_match_zero_MD_source'] for r in summary['all_results']),
    'installed_forcefield_and_CNS_sources_unchanged':all(sha(Path(p))==h for p,h in prep['original_installed_sources_sha256'].items()),
    'CNS_binary_unchanged':sha(Path(prep['source_CNS_binary']))==prep['source_CNS_sha256'],
    'frozen_preparation_unchanged':all(sha(root/'prepared_run'/p)==h for p,h in prep['frozen_copy_sha256'].items()),
    'frozen_geometry_tables_unchanged':all(sha(root/f'geometry_{b}.tbl')==h for b,h in prep['branch_table_sha256'].items()),
    'frozen_source_poses_unchanged':all(sha(Path(r['path']))==r['sha256'] for r in prep['poses'].values()),
    'static_snapshot_matches_preparation':sha(root/'static_launch_a5b1_metal_geometry_control.py')==prep['script_sha256_at_preparation'],
    'refinement_snapshot_matches_launch':sha(root/'launch_a5b1_metal_geometry_control.py')==read(root/'refinement_execution_started.json')['script_sha256'],
    'current_entry_matches_refinement_launch':sha(repo/'scripts/a5b1_metal_geometry_control.py')==sha(root/'launch_a5b1_metal_geometry_control.py')}
assembly=[]
for r in summary['all_results']:
    stage=Path(r['output']).parent
    branch=r['branch']
    data=stage.parent/'data/3_flexref'
    log=(stage/'flexref_1.out').read_text()
    item={'case':r['case'],'branch':branch,
        'start_matches_frozen_pose':sha(stage/'start.pdb')==prep['poses'][r['case']]['sha256'],
        'actual_geometry_table_matches':sha(data/'metal_lower_bounds.tbl')==prep['branch_table_sha256'][branch],
        'common_tables_unchanged':all(sha(data/n)==sha(root/'prepared_run/data/3_flexref'/n) for n in ('site_prior.tbl','receptor_internal.tbl')),
        'actual_input_matches_declared_transform':(stage/'flexref_1.inp').read_text()==refinement_input((root/'source_zero_MD.inp').read_text()),
        'output_unchanged':sha(Path(r['output']))==r['output_sha256'],
        'two_PSFs_unchanged':all(sha(stage.parent/'0_topoaa'/n)==sha(root/'prepared_run/0_topoaa'/n)
                               for n in ('receptor_haddock.psf','peptide_ensemble_1_haddock.psf')),
        'no_empty_distance_selections':'One of the two selections has no atoms' not in log,
        'observed_HBON_NOE_counts':sorted(set(int(n) for n in re.findall(r'RMS diff\. class HBON[^\n]*of\s+(\d+) NOEs',log)))}
    assembly.append(item)
checks['all_six_job_inputs_and_outputs_match']=all(all(v for k,v in row.items() if k not in ('case','branch','observed_HBON_NOE_counts')) for row in assembly)
checks['software_scores_select_each_branch']=all(r['branch']==select_by_score([x for x in summary['all_results'] if x['case']==r['case']])['branch'] for r in summary['selected_by_score'])
ligand_psf=root/'prepared_run/0_topoaa/peptide_ensemble_1_haddock.psf'
ox=[r for r in psf_atoms(ligand_psf) if r['segment_id']=='B' and r['residue_id']=='3' and r['atom_name'] in ('OD1','OD2')]
signature,bonds=topology_signature(ligand_psf)
neighbors=[]
for atom in ox:
    neighbors.append(sorted(b if a==atom['id'] else a for a,b in bonds if atom['id'] in (a,b)))
checks['Asp_oxygens_have_equivalent_type_charge_and_neighbors']=(len(ox)==2 and ox[0]['charge']==ox[1]['charge'] and ox[0]['chemical_type']==ox[1]['chemical_type'] and neighbors[0]==neighbors[1])
wrong_psf=root.parent/'a5b1-rule-rebuild-20261114/checked_v1/CD_rebuilt_seed917/run/0_topoaa/peptide_ensemble_10_haddock.psf'
checks['wrong_source_conformer_has_same_ligand_topology']=topology_signature(wrong_psf)==topology_signature(ligand_psf)
dump(root/'job_assembly_and_oxygen_symmetry.json',{'jobs':assembly,'Asp_oxygen_atoms':ox,'bonded_neighbor_ids':neighbors})
a=coords(root/'poses/native_reference.pdb')
mg=a['A',3010,'MG+2']
near=a['B',3,'OD1']
frame=[]
for resid,name in FRAME:
    other=a['A',resid,name]
    cosine=np.dot(near-mg,other-mg)/(np.linalg.norm(near-mg)*np.linalg.norm(other-mg))
    frame.append({'beta1_residue':resid-1000,'atom':name,'Mg_distance_A':float(np.linalg.norm(other-mg)),
                  'peptide_O_to_receptor_O_distance_A':float(np.linalg.norm(near-other)),
                  'peptide_O_Mg_receptor_O_angle_degrees':float(np.degrees(np.arccos(np.clip(cosine,-1,1))))})
dump(root/'receptor_oxygen_frame.json',{'reference_source_sha256':sha(root/'poses/native_reference.pdb'),'observed_receptor_neighbors':frame,
                                     'unresolved_coordination_waters_added':False})
preserved=root.parent/'a5b1-healthcheck-preserve-20261114'
preservation=read(preserved/'preservation_hashes.json')
checks['all_candidate_preserved_files_match']=all(sha(Path(r['file']))==r['sha256'] for r in preservation)
checks['retained_sequence_FASTA_unchanged']=sha(repo/'config/a5b1_retained_candidates_20261114.fasta')==sha(preserved/'preserved_candidates/nine_candidates.fasta')
checks['eighteen_chain_files_present']=len(list((preserved/'preserved_candidates/peptide_chains').glob('*.pdb')))==18
status=read(root.parent/'a5b1-native-start-diagnostic-20261114/candidate_status.json')
status['metal_geometry_controls']={k:summary[k] for k in ('new_local_minimum_results','new_MD_steps','new_candidate_runs','candidate_count_retained','candidate_rank_updated','candidate_ranking_approved')}
status['metal_geometry_controls']['diagnostic_only']=True
dump(root/'candidate_status.json',status)
checks['candidate_ranking_remains_blocked']=not read(repo/'config/a5b1_screening_gate_20261114.json')['current_configuration_approved_for_candidate_ranking']
test_text=(root/'tests_final.log').read_text()
checks['eleven_tests_pass_without_skips']=bool(re.search(r'Ran 11 tests',test_text)) and bool(re.search(r'(?m)^OK\s*$',test_text)) and 'skipped' not in test_text
processes=[]
for p in psutil.process_iter(['pid','name','cmdline']):
    try:
        name=p.info['name'] or ''
        if 'cns' in name.lower() or name=='x86_64-linux.bin':
            if 'a5b1_geometry_' in ' '.join(p.info['cmdline'] or [])+' '+p.cwd():
                processes.append(p.pid)
    except (psutil.NoSuchProcess,psutil.AccessDenied):
        pass
checks['no_geometry_CNS_jobs_remaining']=not processes
files=[repo/p for p in ('scripts/a5b1_metal_geometry_control.py','tests/test_a5b1_metal_geometry_control.py',
    'docs/a5b1_metal_geometry_report_20261115.md','docs/a5b1_new_chat_handoff_20261114.md','config/a5b1_screening_gate_20261114.json')]
files+=list(root.glob('*.json'))+list(root.glob('*.py'))+list(root.glob('*.tbl'))+list(root.glob('*.log'))+[root/'final_energy_checks/summary.json']
result={'completion_date':'2026-11-15','checks':checks,'all_checks_passed':all(checks.values()),'test_cases':11,
    'actual_new_local_minimum_jobs':6,'actual_new_static_energy_jobs':22,'actual_new_dynamics_steps':0,
    'local_job_recorded_seconds_total':sum(r['elapsed_seconds'] for r in summary['all_results']),
    'original_gate_positive_control_groups_passed':2,'wrong_pose_control_groups_passed':0,
    'new_candidate_runs':0,'candidate_count_retained':9,'preserved_chain_files':18,
    'candidate_ranking_approved':False,'independent_blind_reference_search_validated':False,
    'remaining_geometry_CNS_processes':processes,'files':{str(p):sha(p) for p in sorted(set(files)) if p.name!='final_provenance.json'}}
dump(root/'final_provenance.json',result)
print(json.dumps({k:v for k,v in result.items() if k!='files'},indent=2))
if not result['all_checks_passed']:
    raise SystemExit('Final geometry audit failed')
