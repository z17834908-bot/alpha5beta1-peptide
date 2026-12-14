"""Give every frozen 4WK2 start the same local relaxation before EM ranking."""
import argparse
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from datetime import datetime, timezone
import json
from pathlib import Path
import random
import shutil
import sys
import time

import numpy as np
import a5b1_reference_ranking_check as ref
from audit_a5b1_haddock_native import atoms, fit
from audit_a5b1_restraint_metal import dump, sha
from manage_a5b1_diverse_control import physical_assignments

CONFIG = Path(__file__).resolve().parents[1] / 'config/a5b1_relax_before_rank_protocol_20261117.json'


def key(row):
    return row['file'], row['branch']


def complete_order(rows, poses):
    expected = {(p['file'], b) for p in poses for b in ('OD1', 'OD2')}
    if len(rows) != len(expected) or {key(r) for r in rows} != expected:
        raise ValueError('Missing or duplicate branch outputs; no partial ranking')
    selected = [min((r for r in rows if r['file'] == p['file']),
                    key=lambda r: (r['score'], r['branch'])) for p in poses]
    return sorted(selected, key=lambda r: (r['score'], r['file']))


def check_frozen(root):
    frozen = ref.read(root / 'frozen_inputs.json')
    if sha(root / 'protocol.json') != frozen['protocol_sha256']:
        raise ValueError('Protocol changed')
    for path, value in frozen['source_sha256'].items():
        if sha(Path(path)) != value:
            raise ValueError('Frozen source changed: ' + path)
    for name, value in frozen['common'].items():
        if sha(root / 'common' / name) != value:
            raise ValueError('Common calculation input changed: ' + name)
    for name, value in frozen['record_sha256'].items():
        if sha(root / name) != value:
            raise ValueError('Frozen input record changed: ' + name)
    return frozen


def reuse_check(parent, pose, row, expected_input):
    case = parent / 'refine_jobs' / (Path(pose['file']).stem + '_' + row['branch'])
    started = ref.read(case / 'execution_started.json')
    supervision = ref.read(case / 'supervision.json')
    inp = case / 'run/3_flexref/flexref_1.inp'
    if (supervision['returncode'] != 0 or supervision['timed_out']
            or started['phase'] != 'refine' or started['pose'] != pose['file']
            or started['branch'] != row['branch'] or started['native_peptide_coordinates_supplied']
            or sha(inp) != started['input_sha256'] or inp.read_text() != expected_input
            or sha(case / 'run/3_flexref/start.pdb') != pose['sha256']
            or sha(Path(row['output'])) != row['sha256']):
        raise ValueError('Old result does not meet exact reuse requirements: ' + str(case))
    return dict(file=pose['file'], branch=row['branch'], case=str(case),
                input_sha256=sha(inp), output_sha256=row['sha256'],
                execution_started_sha256=sha(case / 'execution_started.json'),
                supervision_sha256=sha(case / 'supervision.json'))


def prepare(root):
    parent = root.parent / 'a5b1-coverage-repair-20261115'
    if (root / 'frozen_inputs.json').exists():
        raise ValueError('Preparation already frozen')
    if not ref.read(parent / 'final_provenance.json')['all_checks_passed']:
        raise ValueError('Parent verification did not pass')
    config = ref.read(CONFIG)
    if config['maximum_new_local_jobs'] != 374:
        raise ValueError('Unexpected job budget')
    shutil.copyfile(CONFIG, root / 'protocol.json')
    shutil.copytree(parent / 'common', root / 'common')
    (root / 'inputs').mkdir()
    for name in ('poses.json', 'preparation.json', 'inputs/input_manifest.json'):
        shutil.copyfile(parent / name, root / name)
    poses = ref.read(root / 'poses.json')
    if len(poses) != 199 or len({p['file'] for p in poses}) != 199:
        raise ValueError('Wrong start population')
    for pose in poses:
        if sha(Path(pose['path'])) != pose['sha256']:
            raise ValueError('Parent pose changed')
    common = {str(p.relative_to(root / 'common')): sha(p)
              for p in (root / 'common').rglob('*') if p.is_file()}
    if common != ref.read(parent / 'frozen_inputs.json')['common']:
        raise ValueError('Shared inputs no longer match parent')
    previous = ref.read(parent / 'refine_results.json')
    by_file = {p['file']: p for p in poses}
    expected_input = ref.input_for_phase((root / 'common/source_zero_MD.inp').read_text(), 'refine')
    reused = [reuse_check(parent, by_file[r['file']], r, expected_input) for r in previous]
    if len(reused) != 24 or len({key(r) for r in reused}) != 24:
        raise ValueError('Expected exactly 24 unique existing outputs')
    dump(root / 'reused_results.json', previous)
    used = {key(r) for r in reused}
    schedule = [dict(file=p['file'], branch=b) for p in poses for b in ('OD1', 'OD2') if (p['file'], b) not in used]
    random.Random(config['new_job_order_seed']).shuffle(schedule)
    if len(schedule) != 374:
        raise ValueError('Wrong number of new jobs')
    dump(root / 'schedule.json', schedule)
    dump(root / 'reuse_manifest.json', dict(parent=str(parent), jobs=reused,
        parent_poses_sha256=sha(parent / 'poses.json'),
        parent_refine_results_sha256=sha(parent / 'refine_results.json'),
        parent_protocol_sha256=sha(parent / 'protocol.json'),
        parent_summary_sha256=sha(parent / 'summary.json'),
        parent_initial_metrics_sha256=sha(parent / 'postselection_start_coverage.json')))
    # Freeze local imported code, including helpers; installed packages are reused.
    source_dir = Path(__file__).resolve().parent
    sources = {Path(__file__).resolve()}
    sources.update(Path(m.__file__).resolve() for m in list(sys.modules.values())
                   if getattr(m, '__file__', None) and Path(m.__file__).resolve().parent == source_dir)
    sources.add(CONFIG)
    snapshot = root / 'source_snapshots'
    snapshot.mkdir()
    for source in sorted(sources):
        shutil.copyfile(source, snapshot / source.name)
    names = ['poses.json', 'preparation.json', 'inputs/input_manifest.json',
             'reused_results.json', 'reuse_manifest.json', 'schedule.json']
    dump(root / 'frozen_inputs.json', dict(protocol_sha256=sha(root / 'protocol.json'),
        source_sha256={str(p): sha(p) for p in sorted(sources)}, common=common,
        record_sha256={n: sha(root / n) for n in names},
        cns_executable_sha256=sha(ref.cns_exec), frozen_at_UTC=datetime.now(timezone.utc).isoformat()))
    print(json.dumps(dict(starts=199, reused=24, new_jobs=374, source_files=len(sources))), flush=True)


def completed_case(root, pose, branch):
    case = root / 'refine_jobs' / (Path(pose['file']).stem + '_' + branch)
    if not case.exists():
        return None
    if not (case / 'supervision.json').exists():
        raise ValueError('Started case has no completed supervision; do not rerun: ' + str(case))
    supervision = ref.read(case / 'supervision.json')
    if supervision['returncode'] != 0 or supervision['timed_out']:
        raise ValueError('Failed case preserved; no automatic rerun: ' + str(case))
    if not (case / 'result.json').exists():
        return ref.collect_case(root, pose, branch, 'refine', case)
    row = ref.read(case / 'result.json')
    if key(row) != (pose['file'], branch) or sha(Path(row['output'])) != row['sha256']:
        raise ValueError('Completed result changed')
    return row


def run(root):
    check_frozen(root)
    if (root / 'frozen_final_selection.json').exists():
        raise ValueError('Ranking already frozen; no repeat execution')
    config = ref.read(root / 'protocol.json')
    poses = ref.read(root / 'poses.json')
    by_file = {p['file']: p for p in poses}
    rows = ref.read(root / 'reused_results.json')
    todo = []
    for job in ref.read(root / 'schedule.json'):
        row = completed_case(root, by_file[job['file']], job['branch'])
        if row is None:
            todo.append(job)
        else:
            rows.append(row)
    launch = root / 'batch_started.json'
    if launch.exists():
        started_epoch = ref.read(launch)['epoch']
    else:
        started_epoch = time.time()
        dump(launch, dict(epoch=started_epoch, UTC=datetime.now(timezone.utc).isoformat(),
                          protocol_sha256=sha(root / 'protocol.json'), new_job_count=len(todo)))
    remaining = config['batch_deadline_seconds'] - (time.time() - started_epoch)
    deadline = time.monotonic() + remaining
    failures = []
    queue = iter(todo)
    with ThreadPoolExecutor(max_workers=4) as pool:
        active = {}
        def submit_next():
            if time.monotonic() >= deadline:
                failures.append('Fixed batch deadline exhausted')
                return False
            job = next(queue, None)
            if job is None:
                return False
            future = pool.submit(ref.run_case, root, by_file[job['file']], job['branch'], 'refine', deadline)
            active[future] = job
            return True
        for _ in range(4):
            submit_next()
        while active:
            done, _ = wait(active, return_when=FIRST_COMPLETED)
            for future in done:
                job = active.pop(future)
                try:
                    rows.append(future.result())
                except Exception as exc:
                    failures.append(dict(job=job, error=str(exc)))
                if not failures:
                    submit_next()
            dump(root / 'progress.json', dict(completed_total=len(rows), reused=24,
                new_completed=len(rows)-24, expected_total=398, active=len(active), errors=failures))
            if len(rows) % 20 < 4 or not active:
                print(json.dumps(dict(completed_total=len(rows), new_completed=len(rows)-24, errors=failures)), flush=True)
    if failures:
        raise RuntimeError('Batch stopped with archived outputs; see progress.json')
    ordered = complete_order(rows, poses)
    rows.sort(key=key)
    dump(root / 'refine_results.json', rows)
    dump(root / 'frozen_final_selection.json', dict(selected=ordered,
        refine_results_sha256=sha(root / 'refine_results.json'),
        frozen_inputs_sha256=sha(root / 'frozen_inputs.json'),
        native_metrics_used_for_selection=False,
        frozen_at_UTC=datetime.now(timezone.utc).isoformat()))
    print(json.dumps(dict(completed_total=len(rows), top1={k: ordered[0][k] for k in ('file', 'branch', 'score')})), flush=True)


def original_metric_context(parent):
    native = {k: a.coord for k, a in atoms(parent / 'evaluation_only/native_core.pdb').items() if a.element not in ('H', 'D')}
    manifest = ref.read(parent / 'inputs/input_manifest.json')
    spec = ref.read(parent / 'preparation.json')
    rec = {('A', r['new_number'], n): np.asarray(x) for r in manifest['receptor_residues'] for n, x in r['atoms'].items()}
    proteins = {r['new_number'] for r in manifest['receptor_residues'] if r['polymer']}
    local = [k for k, x in rec.items() if k[1] in proteins and k[2] == 'CA' and np.min(np.linalg.norm(x-np.asarray(list(native.values())), axis=1)) <= 12]
    native_pairs = {(rk[1], lk[1]) for rk, rv in rec.items() if rk[1] in proteins for lk, lv in native.items() if np.linalg.norm(rv-lv) <= 5}
    if len(local) != 66 or len(native_pairs) != 22:
        raise ValueError('Reference evaluation definition changed')
    return native, spec, rec, proteins, local, native_pairs


def original_metric(path, context):
    native, spec, rec, proteins, local, native_pairs = context
    aa = atoms(path)
    rotation, translation, local_error = fit([aa[k].coord for k in local], [rec[k] for k in local])
    rmsd = float(np.sqrt(np.mean([np.sum((aa[k].coord@rotation+translation-native[k])**2) for k in ref.CORE])))
    ra = [(k, a) for k, a in aa.items() if k[0] == 'A' and a.element not in ('H', 'D')]
    la = [(k, a) for k, a in aa.items() if k[0] == 'B' and a.element not in ('H', 'D')]
    distances = np.linalg.norm(np.asarray([a.coord for k, a in ra])[:, None]-np.asarray([a.coord for k, a in la])[None], axis=2)
    pairs = {(ra[i][0][1], la[j][0][1]) for i, j in np.argwhere(distances <= 5) if ra[i][0][1] in proteins and la[j][0][1] in (2, 3, 4)}
    shifts = [float(np.linalg.norm(aa[k].coord@rotation+translation-v)) for k, v in rec.items() if k[2] in ('MG+2', 'CA+2')]
    missing = set(rec)-set(aa)
    asp = min(float(np.linalg.norm(aa[tuple(spec['Mg'])].coord-aa['B', 4, n].coord)) for n in ('OD1', 'OD2'))
    chemistry = ref.peptide_audit(path)
    recall = len(pairs & native_pairs)/len(native_pairs)
    severe = int(np.sum(distances < 1.6))
    context_passed = not missing and local_error <= 1 and max(shifts) <= .5 and len(shifts) == sum(spec['ion_counts'].values())
    structural = bool(context_passed and rmsd <= 2.5 and recall >= .5 and severe == 0 and chemistry['passed'])
    return dict(core_RMSD_A=rmsd, contacts_recovered=len(pairs & native_pairs), contacts_total=len(native_pairs),
        contact_recall=recall, severe_overlap_count=severe, Asp_Mg_A=asp, local_receptor_CA_RMSD_A=local_error,
        metal_max_shift_A=max(shifts), context_passed=bool(context_passed), chemistry_passed=chemistry['passed'],
        structural_passed=structural, joint_passed=bool(structural and 1.6 <= asp <= 3.))


def evaluate(root):
    check_frozen(root)
    if (root / 'summary.json').exists():
        raise ValueError('Evaluation already exists')
    final = ref.read(root / 'frozen_final_selection.json')
    if final['refine_results_sha256'] != sha(root / 'refine_results.json') or final['frozen_inputs_sha256'] != sha(root / 'frozen_inputs.json'):
        raise ValueError('Frozen selection inputs changed')
    reuse = ref.read(root / 'reuse_manifest.json')
    parent = Path(reuse['parent'])
    if sha(parent / 'summary.json') != reuse['parent_summary_sha256'] or sha(parent / 'postselection_start_coverage.json') != reuse['parent_initial_metrics_sha256']:
        raise ValueError('Parent evaluation cache changed')
    previous = {key(r): r for r in ref.read(parent / 'summary.json')['all_local_outputs']}
    context = original_metric_context(parent)
    output = []
    cache = root / 'evaluation_records'
    cache.mkdir(exist_ok=True)
    for row in ref.read(root / 'refine_results.json'):
        if sha(Path(row['output'])) != row['sha256']:
            raise ValueError('Output coordinates changed')
        record = cache / (Path(row['file']).stem + '_' + row['branch'] + '.json')
        if key(row) in previous:
            metric = previous[key(row)]
        elif record.exists():
            saved = ref.read(record)
            if saved['output_sha256'] != row['sha256']:
                raise ValueError('Metric cache coordinates changed')
            metric = saved['metrics']
        else:
            metric = dict(file=row['file'], branch=row['branch'], score=row['score'],
                soft_geometry_violations=[v for v in row['soft_geometry'] if v['violation_A'] > 1e-6],
                **original_metric(Path(row['output']), context))
            dump(record, dict(output_sha256=row['sha256'], metrics=metric))
        output.append(metric)
        if len(output) % 50 == 0:
            print(json.dumps(dict(evaluated=len(output), total=398)), flush=True)
    by_key = {key(r): r for r in output}
    selected = [by_key[key(r)] for r in final['selected']]
    initials = ref.read(parent / 'postselection_start_coverage.json')
    selected_lookup = {r['file']: (rank, r) for rank, r in enumerate(selected, 1)}
    fates = [dict(file=r['file'], before=r, selected_rank=selected_lookup[r['file']][0],
                  after=selected_lookup[r['file']][1],
                  either_branch_passes=any(s['joint_passed'] for s in output if s['file'] == r['file']))
             for r in initials if r['joint_passed']]
    branch_losses = [dict(file=r['file'], selected_branch=r['branch']) for r in selected if not r['joint_passed']
                     and any(s['joint_passed'] for s in output if s['file'] == r['file'])]
    summary = dict(reference='4WK2 / full GRGDSP / original RGD-core gates',
        development_repair_after_native_diagnosis=True, independent_validation_passed=False,
        reused_initial_starts=len(initials), initial_joint_pass_count=sum(r['joint_passed'] for r in initials),
        new_local_minima=374, reused_local_minima=24, total_local_outputs=len(output), new_scores=0, new_MD_steps=0,
        score_top1=selected[0], score_top1_joint_passed=selected[0]['joint_passed'],
        selected_top12=selected[:12], selected_top12_joint_pass_count=sum(r['joint_passed'] for r in selected[:12]),
        selected_all_joint_pass_count=sum(r['joint_passed'] for r in selected),
        all_local_joint_pass_count=sum(r['joint_passed'] for r in output),
        first_passing_selected_rank=next((i for i, r in enumerate(selected, 1) if r['joint_passed']), None),
        initially_acceptable_selected_branch_retained=sum(r['after']['joint_passed'] for r in fates),
        initially_acceptable_either_branch_retained=sum(r['either_branch_passes'] for r in fates),
        branch_choice_losses=branch_losses, candidate_runs=0, candidate_rank_updated=False,
        candidate_ranking_approved=False, full_method_validated=False, stop_completed=True,
        protocol_sha256=sha(root / 'protocol.json'), final_ranking_sha256=sha(root / 'frozen_final_selection.json'))
    dump(root / 'all_output_metrics.json', output)
    dump(root / 'all_selected_metrics.json', selected)
    dump(root / 'initial_pass_fates.json', fates)
    dump(root / 'summary.json', summary)
    print(json.dumps({k: v for k, v in summary.items() if k not in ('selected_top12', 'branch_choice_losses')}, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True, type=Path)
    parser.add_argument('--action', required=True, choices=['prepare', 'run', 'evaluate'])
    args = parser.parse_args()
    {'prepare': prepare, 'run': run, 'evaluate': evaluate}[args.action](args.root)
