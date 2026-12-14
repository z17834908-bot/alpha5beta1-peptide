"""Verify equal relaxation, cached evaluations and unchanged candidate records."""
import argparse
import json
from pathlib import Path
import psutil

import a5b1_reference_ranking_check as ref
import a5b1_relax_before_rank as experiment
from audit_a5b1_restraint_metal import dump, sha
from manage_a5b1_diverse_control import physical_assignments


def metric_regression(root):
    parent = root.parent / 'a5b1-coverage-repair-20261115'
    initial = ref.read(parent / 'postselection_start_coverage.json')
    poses = {r['file']: r for r in ref.read(parent / 'poses.json')}
    local = ref.read(parent / 'refine_results.json')
    summary = ref.read(parent / 'summary.json')
    good = next(r for r in initial if r['joint_passed'])
    bad = summary['score_top1']
    bad_path = next(r['output'] for r in local if experiment.key(r) == experiment.key(bad))
    context = experiment.original_metric_context(parent)
    checks = []
    for label, path, old in [('acceptable_initial', Path(poses[good['file']]['path']), good),
                             ('unacceptable_local', Path(bad_path), bad)]:
        fresh = experiment.original_metric(path, context)
        matches = all(fresh[k] == old[k] if isinstance(fresh[k], (bool, int))
                      else abs(fresh[k]-old[k]) < 1e-10 for k in fresh)
        checks.append(dict(control=label, source=str(path), source_sha256=sha(path),
                           all_metric_fields_match=matches))
    receipt = dict(checks=checks, passed=all(c['all_metric_fields_match'] for c in checks),
                   new_CNS_executions=0, purpose='Check copied metric formula against existing cached pass and fail controls')
    dump(root / 'evaluation_regression.json', receipt)
    if not receipt['passed']:
        raise ValueError('Copied metric definition does not reproduce prior controls')
    print(json.dumps(receipt, indent=2), flush=True)


def verify(root):
    frozen = experiment.check_frozen(root)
    poses = ref.read(root / 'poses.json')
    by_file = {r['file']: r for r in poses}
    rows = ref.read(root / 'refine_results.json')
    final = ref.read(root / 'frozen_final_selection.json')
    reuse = ref.read(root / 'reuse_manifest.json')
    parent = Path(reuse['parent'])
    old = {experiment.key(r): r for r in ref.read(root / 'reused_results.json')}
    expected_input = ref.input_for_phase((root / 'common/source_zero_MD.inp').read_text(), 'refine')
    checks = dict(
        frozen_sources_inputs_and_common_unchanged=True,
        source_snapshots_match=all(sha(root / 'source_snapshots' / Path(p).name) == h for p, h in frozen['source_sha256'].items()),
        cns_binary_unchanged=sha(ref.cns_exec) == frozen['cns_executable_sha256'],
        same_199_original_starts=len(poses) == 199 and sha(root / 'poses.json') == reuse['parent_poses_sha256'] and all(sha(Path(p['path'])) == p['sha256'] for p in poses),
        exactly_374_new_case_directories=len(list((root / 'refine_jobs').iterdir())) == 374,
        all_24_old_results_retained=len(old) == 24 and all(r in rows for r in old.values()),
        parent_local_results_unchanged=sha(parent / 'refine_results.json') == reuse['parent_refine_results_sha256'],
        original_metric_regression_passed=ref.read(root / 'evaluation_regression.json')['passed'],
    )
    jobs = []
    for n, row in enumerate(rows, 1):
        pose = by_file[row['file']]
        is_old = experiment.key(row) in old
        case = (parent if is_old else root) / 'refine_jobs' / (Path(row['file']).stem + '_' + row['branch'])
        # The same exact input and coordinate checks cover reused and new jobs.
        experiment.reuse_check(parent if is_old else root, pose, row, expected_input)
        started = ref.read(case / 'execution_started.json')
        inp = case / 'run/3_flexref/flexref_1.inp'
        parameters = physical_assignments(inp)
        expected_protocol = reuse['parent_protocol_sha256'] if is_old else frozen['protocol_sha256']
        jobs.append(dict(file=row['file'], branch=row['branch'], reused=is_old,
            source_and_protocol=started['script_sha256'] == sha(Path(ref.__file__)) and started['protocol_sha256'] == expected_protocol,
            exactly_200_local_steps_and_zero_MD=int(parameters['nemsteps']) == 200 and all(int(parameters['mdsteps_'+stage]) == 0 for stage in ('rigid', 'cool1', 'cool2', 'cool3')),
            original_EM_weights=all(float(parameters[k]) == v for k, v in ref.WEIGHTS.items()),
            branch_specific_metal_hints=sha(case / 'run/data/3_flexref/metal_lower_bounds.tbl') == sha(root / 'common' / ('geometry_'+row['branch']+'.tbl')),
            receptor_and_peptide_topology_unchanged=all(sha(case / 'run/0_topoaa' / name) == sha(root / 'common/0_topoaa' / name)
                for name in ('receptor_haddock.psf', 'peptide_ensemble_1_haddock.psf')),
            EM_score_reproduces=ref.score_reproduction(Path(row['output']))['passed'],
            output_sha256=row['sha256']))
        if n % 100 == 0:
            print(json.dumps(dict(verified_jobs=n, total=len(rows))), flush=True)
    job_checks = ['source_and_protocol', 'exactly_200_local_steps_and_zero_MD', 'original_EM_weights',
                  'branch_specific_metal_hints', 'receptor_and_peptide_topology_unchanged', 'EM_score_reproduces']
    checks.update({name: all(r[name] for r in jobs) for name in job_checks})
    rebuilt = experiment.complete_order(rows, poses)
    checks['all_398_outputs_before_ranking'] = len(rows) == 398
    checks['rank_and_branches_reproduced_without_native_metrics'] = rebuilt == final['selected'] and not final['native_metrics_used_for_selection']
    checks['frozen_ranking_hash_chain'] = final['refine_results_sha256'] == sha(root / 'refine_results.json') and final['frozen_inputs_sha256'] == sha(root / 'frozen_inputs.json')
    metrics = ref.read(root / 'all_output_metrics.json')
    selected = ref.read(root / 'all_selected_metrics.json')
    summary = ref.read(root / 'summary.json')
    checks['all_metrics_have_exact_output_identity'] = len(metrics) == 398 and {experiment.key(r) for r in metrics} == {experiment.key(r) for r in rows}
    previous_metrics = {experiment.key(r): r for r in ref.read(parent / 'summary.json')['all_local_outputs']}
    row_lookup = {experiment.key(r): r for r in rows}
    cached_metrics_match = []
    for metric in metrics:
        metric_key = experiment.key(metric)
        if metric_key in old:
            cached_metrics_match.append(metric == previous_metrics[metric_key])
        else:
            saved = ref.read(root / 'evaluation_records' / (Path(metric['file']).stem + '_' + metric['branch'] + '.json'))
            cached_metrics_match.append(saved['metrics'] == metric and saved['output_sha256'] == row_lookup[metric_key]['sha256'])
    checks['each_metric_matches_unchanged_output_or_original_cache'] = all(cached_metrics_match)
    checks['selected_metrics_follow_frozen_order'] = [experiment.key(r) for r in selected] == [experiment.key(r) for r in final['selected']]
    checks['summary_counts_match_metrics'] = summary['all_local_joint_pass_count'] == sum(r['joint_passed'] for r in metrics) and summary['selected_all_joint_pass_count'] == sum(r['joint_passed'] for r in selected) and summary['selected_top12_joint_pass_count'] == sum(r['joint_passed'] for r in selected[:12])
    checks['summary_top1_matches_frozen_first'] = summary['score_top1'] == selected[0] and summary['score_top1_joint_passed'] == selected[0]['joint_passed']
    checks['no_independent_validation_or_candidate_ranking_claim'] = summary['development_repair_after_native_diagnosis'] and not summary['independent_validation_passed'] and not summary['candidate_ranking_approved'] and not summary['full_method_validated']
    checks['no_new_sampling_scoring_topology_or_MD'] = not (root / 'score_jobs').exists() and not (root / 'topology_job').exists() and summary['new_scores'] == summary['new_MD_steps'] == 0
    preservation = ref.read(root.parent / 'a5b1-healthcheck-preserve-20261114/preservation_hashes.json')
    checks['26_preserved_files_unchanged'] = len(preservation) == 26 and all(sha(Path(r['file'])) == r['sha256'] for r in preservation)
    checks['18_historical_peptide_chains_retained'] = len(list((root.parent / 'a5b1-healthcheck-preserve-20261114/preserved_candidates/peptide_chains').glob('*.pdb'))) == 18
    fasta = Path(__file__).resolve().parents[1] / 'config/a5b1_retained_candidates_20261114.fasta'
    checks['nine_original_sequences_unchanged'] = fasta.read_text().count('>') == 9 and sha(fasta) == '38d1083fa0d667d5555cd9cc77081401417f54c853f25355daf1323ac6eed412'
    checks['no_remaining_CNS_jobs'] = not any('cns' in (p.info['name'] or '').lower() for p in psutil.process_iter(['name']))
    tests = ref.read(root / 'tests_receipt.json')
    checks['six_tests_passed_on_unchanged_runner'] = tests['passed'] == 6 and tests['skipped'] == 0 and tests['runner_sha256'].lower() == sha(Path(experiment.__file__))
    dump(root / 'execution_audit.json', jobs)
    result = dict(checks=checks, all_checks_passed=all(checks.values()), check_count=len(checks),
        new_local_jobs=374, reused_local_jobs=24, new_scoring_jobs=0, new_MD_steps=0,
        scientific_top1_joint_passed=summary['score_top1_joint_passed'],
        independent_validation_passed=False, protocol_sha256=frozen['protocol_sha256'],
        final_selection_sha256=sha(root / 'frozen_final_selection.json'))
    dump(root / 'final_provenance.json', result)
    print(json.dumps(result, indent=2), flush=True)
    if not result['all_checks_passed']:
        raise ValueError('Archive verification failed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--action', choices=['metric-regression', 'verify'], required=True)
    args = parser.parse_args()
    {'metric-regression': metric_regression, 'verify': verify}[args.action](args.root)
