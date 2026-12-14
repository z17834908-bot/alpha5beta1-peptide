"""Verify recorded artifacts and write a non-ranking candidate evidence overlay."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

root = Path(__file__).resolve().parent
workspace = root.parents[1]
repo = workspace/'Script'


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def host(path):
    value = str(path)
    if value.startswith('/mnt/e/'):
        return Path('E:/'+value[7:])
    return Path(value)


identities = read(root/'input_and_library_hashes.json')
input_checks = [{'path': row['path'], 'unchanged': digest(host(row['path'])) == row['sha256']} for row in identities]
assert all(row['unchanged'] for row in input_checks)
installed = workspace/'peptide_envs/structure-py311/python/lib/python3.11/site-packages'
library_checks = {
    'alphafold_model': digest(installed/'alphafold/model/model.py') == digest(root/'installed_source_snapshots/alphafold_model.py'),
    'colabfold_batch': digest(installed/'colabfold/batch.py') == digest(root/'installed_source_snapshots/colabfold_batch.py'),
    'original_adapter': digest(repo/'scripts/run_colabfold_offline.py') == '1d1a7f493914aab176120913a319c95e3a9ef71526a67d58ef491573d7486723',
    'compact_adapter': digest(repo/'scripts/run_colabfold_compact_outputs.py') == 'ef9fbf16b917218287b8e74cc32ec0bfed718960237f6fc939f50ff3a778120a',
}
assert all(library_checks.values())
analysis = read(root/'calibration_analysis.json')
pilots = []
for row in analysis['pilots']:
    pilot = root/row['pilot']
    job, supervision, receipt = read(pilot/'job.json'), read(pilot/'supervision.json'), read(pilot/'receipt.json')
    assert supervision['exit_code'] == 0 and supervision['validation']['passed']
    assert digest(host(job['source'])) == job['input_sha256']
    assert len(receipt['weights_verified']) == 5
    assert digest(pilot/'adapter_snapshot.py') == job['adapter_sha256']
    for model in supervision['validation']['models']:
        assert digest(host(model['pdb'])) == model['pdb_sha256']
        assert digest(host(model['scores'])) == model['scores_sha256']
    pilots.append({'pilot': row['pilot'], 'kind': row['kind'], 'seed': row['seed'],
                   'completed_models': len(supervision['validation']['models']),
                   'supervisor_seconds': supervision['elapsed_seconds'], 'adapter_seconds': receipt['elapsed_seconds'],
                   'frozen_input_unchanged': True, 'recorded_output_hashes_match': True,
                   'supervisor_snapshot_present': (pilot/'supervisor_snapshot.py').is_file()})
assert len(pilots) == 6
smoke = read(root/'haddock3_generic_smoke_v3/acceptance.json')
assert smoke['software_smoke_passed'] and len(smoke['models']) == 2
for model in smoke['models']:
    assert digest(host(model['file'])) == model['sha256']
assert not smoke['a5b1_reference_calibration_passed']
generic_identity = read(root/'trace-original-generic/trace_identity_check.json')
assert generic_identity['same_scores'] and generic_identity['same_pdb']

# Overlay adds current coverage; it never overwrites the frozen stage-3 result.
old = read(workspace/'peptide_runs/a5b1-memory-rerun-20261112/full_structure_review.json')
old_full = [row for row in old['models'] if row['kind'] == 'full']
new_full = [row for row in analysis['models'] if row['kind'] == 'full' and row['is_final']]
full_runs = old_full+new_full
with (workspace/'peptide_runs/a5b1-stage3-20261112/reports/candidate_summary.csv').open(encoding='utf-8-sig', newline='') as handle:
    candidates = list(csv.DictReader(handle))
assert len(candidates) == 9
fields = ['candidate_id', 'sequence', 'stage3_local_pose_status', 'full_completed_runs_total',
          'full_distinct_seeds', 'full_models_tested', 'current_decision', 'binding_or_activation_validated']
with (root/'candidate_evidence_update.csv').open('w', encoding='utf-8-sig', newline='') as handle:
    writer = csv.DictWriter(handle, fieldnames=fields)
    writer.writeheader()
    for row in candidates:
        covered = row['sequence'] == 'GRRVSKLRERLAGDK'
        writer.writerow({'candidate_id': row['candidate_id'], 'sequence': row['sequence'],
                         'stage3_local_pose_status': row['status'],
                         'full_completed_runs_total': len(full_runs) if covered else 0,
                         'full_distinct_seeds': len({run['seed'] for run in full_runs}) if covered else 0,
                         'full_models_tested': 'model_1' if covered else 'not_run',
                         'current_decision': 'retain_pose_uncertain_no_validated_recommendation',
                         'binding_or_activation_validated': False})

files = ['scripts/run_a5b1_memory_pilot.py', 'scripts/run_colabfold_trace.py',
         'scripts/run_colabfold_offline.py', 'scripts/run_colabfold_compact_outputs.py',
         'scripts/analyze_a5b1_full_pilots.py', 'scripts/analyze_a5b1_calibration.py',
         'scripts/prepare_a5b1_reference_context.py', 'scripts/bootstrap_haddock3_build_tools.py',
         'scripts/run_haddock3_smoke.py', 'src/peptide_design/structures/interfaces.py',
         'src/peptide_design/structures/context.py', 'tests/test_colabfold_trace.py',
         'tests/test_a5b1_calibration_analysis.py', 'docs/a5b1_calibration_protocol_20261114.md',
         'docs/a5b1_context_preserving_route_20261114.md', 'docs/a5b1_calibration_report_20261114.md']
snapshots = []
for name in files:
    source, target = repo/name, root/'code_snapshot'/name
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, target)
    assert digest(source) == digest(target)
    snapshots.append({'path': name, 'sha256': digest(source)})
(root/'code_snapshot_hashes.json').write_text(json.dumps(snapshots, indent=2)+'\n', encoding='utf-8')
report = {'date_Asia_Shanghai': '2026-11-14', 'frozen_inputs_and_snapshots': input_checks,
          'af2_library_and_adapter_unchanged': library_checks, 'af2_pilots': pilots,
          'af2_completed_final_predictions': sum(row['completed_models'] for row in pilots),
          'per_recycle_confidence_files': sum(len(list((root/row['pilot']/'trace').glob('*_scores.json'))) for row in pilots),
          'reviewed_non_generic_intermediate_or_final_snapshots': len(analysis['models']),
          'snapshots_are_not_independent_predictions': True,
          'generic_instrumentation_final_files_byte_identical': True,
          'reference_pose_calibration_passed': False, 'confirmed_candidate_hits': 0,
          'candidates_biologically_rejected': 0, 'retained_priority_candidates': len(candidates),
          'haddock3_generic_software_test_passed': True, 'haddock3_a5b1_pose_calibration_passed': False,
          'wet_lab_or_synthesis_performed': False, 'software_checks': read(root/'code_validation.json'),
          'branch': subprocess.check_output(['git', 'branch', '--show-current'], cwd=repo, text=True).strip(),
          'code_commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=repo, text=True).strip(),
          'timing_note': 'The generic supervisor includes a long startup/wait interval; use its adapter receipt for active wrapper duration.'}
(root/'final_acceptance.json').write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
print(json.dumps({key: report[key] for key in ['af2_completed_final_predictions', 'per_recycle_confidence_files',
                  'retained_priority_candidates', 'confirmed_candidate_hits', 'haddock3_generic_software_test_passed']}))
