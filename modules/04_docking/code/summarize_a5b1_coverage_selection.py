"""Summarize frozen results; never launch jobs, change choices or fit score weights."""
import argparse
import csv
import hashlib
import json
import statistics
from pathlib import Path


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


def summarize(root):
    inputs = ['score_results.json', 'postselection_start_coverage.json', 'poses.json',
              'frozen_preselection.json', 'frozen_final_selection.json', 'summary.json',
              'final_provenance.json']
    hashes = {name: digest(root / name) for name in inputs}
    scores = read(root / 'score_results.json')
    initial = read(root / 'postselection_start_coverage.json')
    poses = read(root / 'poses.json')
    pre = read(root / 'frozen_preselection.json')
    summary = read(root / 'summary.json')
    assert read(root / 'final_provenance.json')['all_checks_passed']
    assert pre['score_results_sha256'] == hashes['score_results.json']
    initial_by_file = {r['file']: r for r in initial}
    pose_by_file = {r['file']: r for r in poses}
    chosen = {r['file'] for r in pre['selected']}
    best = [min((r for r in scores if r['file'] == p['file']),
                key=lambda r: (r['score'], r['branch'])) for p in poses]
    rows = []
    for rank, row in enumerate(sorted(best, key=lambda r: (r['score'], r['file'])), 1):
        name = row['file']
        metric = initial_by_file[name]
        energy = row['score_components']
        rows.append(dict(file=name, arm=pose_by_file[name]['arm'],
                         prescreen_rank=rank, branch=row['branch'], score=row['score'],
                         vdw=energy['vdw'], weighted_elec=.2*energy['elec'],
                         desolv=energy['desolv'], weighted_air=.1*energy['air'],
                         core_RMSD_A=metric['core_RMSD_A'],
                         contacts_recovered=metric['contacts_recovered'],
                         contacts_total=metric['contacts_total'],
                         initial_joint_passed=metric['joint_passed'],
                         selected_for_refinement=name in chosen))
    passing = [r for r in rows if r['initial_joint_passed']]
    assert len(rows) == 199 and len(passing) == summary['generated_start_joint_pass_count'] == 14
    assert not any(r['selected_for_refinement'] for r in passing)
    paired = [dict(file=r['file'], branch=r['branch'],
                   before_RMSD_A=initial_by_file[r['file']]['core_RMSD_A'],
                   after_RMSD_A=r['core_RMSD_A'],
                   before_joint_passed=initial_by_file[r['file']]['joint_passed'],
                   after_joint_passed=r['joint_passed']) for r in summary['selected_topN']]
    result = dict(role='postselection diagnostic, not a new selection or validation',
                  source_sha256=hashes, passing_initial_count=len(passing),
                  passing_initials_selected=0, earliest_passing_prescreen_rank=passing[0]['prescreen_rank'],
                  passing_initials=passing,
                  passing_initial_EM_score_median=statistics.median(r['score'] for r in passing),
                  passing_initial_vdw_median=statistics.median(r['vdw'] for r in passing),
                  every_passing_initial_vdw_exceeds_abs_sum_other_weighted_terms=all(
                      r['vdw'] > abs(r['weighted_elec']) + abs(r['desolv']) + abs(r['weighted_air'])
                      for r in passing),
                  selected_before_after=paired,
                  interpretation='All acceptable starts were excluded before refinement. Their unrelaxed EM scores are dominated by positive van der Waals energy. Whether equal restrained relaxation would preserve and rank them correctly remains untested.',
                  new_simulations=0, weights_changed=False, frozen_selections_changed=False)
    with (root / 'initial_pose_score_audit.csv').open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    write(root / 'postselection_energy_diagnostic.json', result)
    previous_path = root.parent / 'a5b1-4WK2-ranking-20261115/candidate_status.json'
    previous = read(previous_path)
    status = dict(previous_candidate_status_retained_without_reordering=previous['previous_candidate_status_retained_without_reordering'],
                  source=str(previous_path), source_sha256=digest(previous_path),
                  new_reference_result='4WK2 development repair: 14/199 acceptable starts; all excluded before refinement; score first RMSD 3.131 A; 0/24 local outputs pass.',
                  new_candidate_runs=0, candidate_rank_updated=False, candidate_ranking_approved=False,
                  retained_original_sequence_count=9, retained_historical_chain_count=18)
    write(root / 'candidate_status.json', status)
    assert hashes == {name: digest(root / name) for name in inputs}
    print(json.dumps({k: v for k, v in result.items() if k not in ('passing_initials', 'selected_before_after', 'source_sha256')}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    summarize(parser.parse_args().root)
