"""Read-only archive diagnosis and finite paired backbone-perturbation experiment."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from datetime import datetime, timezone
import itertools
import json
from pathlib import Path
import shutil
import time

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
import a5b1_candidate_robustness as rb
import a5b1_candidate_explore as ex
from audit_a5b1_restraint_metal import dump, sha, moved_line
from audit_a5b1_haddock_native import fit, atoms

PARENT = rb.ROOT
ROOT = ex.BASE / 'peptide_runs/a5b1-backbone-diagnostic-20261118'
KEYS = [('B', i, n) for i in range(1, 16) for n in ('N', 'CA', 'C', 'O')]
read = ex.read


def pdb_arrays(path):
    lines = [l for l in Path(path).read_text().splitlines() if l.startswith(('ATOM', 'HETATM'))]
    keys = [(l[21], int(l[22:26]), l[12:16].strip()) for l in lines]
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])
    return lines, keys, xyz


def backbone(path):
    _, keys, xyz = pdb_arrays(path)
    lookup = dict(zip(keys, xyz))
    return np.array([lookup[k] for k in KEYS])


def stats(values):
    a = np.asarray(values)
    return dict(n=len(a), min=float(a.min()), median=float(np.median(a)), max=float(a.max()),
                q25=float(np.percentile(a, 25)), q75=float(np.percentile(a, 75)))


def contact_set(row):
    return {(c['receptor_residue'], c['peptide_residue']) for c in row['contacts']
            if c['protein'] or c['receptor_name'] in ('NAG', 'MAN', 'BMA')}


def jaccard(a, b):
    return len(a & b) / len(a | b) if a | b else 0.


def diagnosis():
    ROOT.mkdir(exist_ok=False)
    manifest = read(ex.REPO / 'docs/a5b1_chat_handoff_manifest_20261118.json')
    checked = []
    for rec in manifest['source_files']:
        p = ex.local(rec['path'])
        checked.append(dict(path=str(p), matches=sha(p) == rec['sha256']))
    assert all(r['matches'] for r in checked)
    rows = read(PARENT / 'all_metrics.json')
    mapping = {r['new_number']: r for r in read(ex.REF / 'inputs/input_manifest.json')['receptor_residues']}
    _, rk, rx = pdb_arrays(PARENT / 'common/receptor_haddock.pdb')
    heavy = [i for i, k in enumerate(rk) if not k[2].startswith(('H', 'D'))]
    tree = cKDTree(rx[heavy])
    records, coords = [], {}
    for r in rows:
        assert sha(Path(r['output'])) == r['output_sha256']
        assert sha(Path(r['raw_output'])) == r['raw_output_sha256']
        assert sha(Path(r['path'])) == r['sha256']
        a, b = backbone(r['path']), backbone(r['output'])
        coords[r['job']] = b
        _, kk, xx = pdb_arrays(r['path'])
        ii = [i for i, k in enumerate(kk) if k[0] == 'B' and not k[2].startswith(('H', 'D'))]
        pairs = {(rk[heavy[n]][1], kk[i][1]) for i, near in zip(ii, tree.query_ball_point(xx[ii], 5)) for n in near}
        protein = sum(mapping[n]['polymer'] for n, _ in pairs)
        glycan = sum(mapping[n]['new_name'] in ('NAG', 'MAN', 'BMA') for n, _ in pairs)
        records.append(dict(job=r['job'], index=r['index'], shape=r['shape'], region=r['region'],
            internal_backbone_fit_RMSD_A=fit(a, b)[2], receptor_frame_backbone_RMSD_A=float(np.sqrt(np.mean(np.sum((a-b)**2, axis=1)))),
            initial_protein_pairs=protein, initial_glycan_pairs=glycan,
            final_protein_pairs=r['protein_pairs'], final_glycan_pairs=r['glycan_pairs'],
            radial_translation_A=r['radial_translation_A']))
    gates = Counter()
    for idx, region in itertools.product(range(1, 10), rb.REGIONS):
        sub = [r for r in rows if r['index'] == idx and r['region'] == region and r['contact_qualified']]
        if not sub: continue
        best = min(r['score'] for r in sub)
        pool = sum([sorted([r for r in sub if r['shape'] == s and r['score'] <= best+10], key=lambda r:(r['score'],r['job']))[:3] for s in range(1,5)], [])
        for a,b in itertools.combinations(pool,2):
            if a['shape'] == b['shape']: continue
            rms,jac = rb.pair_metrics(a,b,coords)
            gates['cross_shape_pairs'] += 1
            gates['RMSD_pass'] += rms <= 4
            gates['Jaccard_pass'] += jac >= .3
            gates['both_pass'] += rms <= 4 and jac >= .3
    summaries=[]
    for idx in range(1,10):
        sub=[r for r in records if r['index']==idx]
        summaries.append(dict(index=idx, internal_change_A=stats([r['internal_backbone_fit_RMSD_A'] for r in sub]),
            frame_change_A=stats([r['receptor_frame_backbone_RMSD_A'] for r in sub])))
    regions=[]
    for reg in rb.REGIONS:
        sub=[r for r in records if r['region']==reg]
        regions.append(dict(region=reg,n=len(sub),initial_protein_zero=sum(r['initial_protein_pairs']==0 for r in sub),
            final_protein_zero=sum(r['final_protein_pairs']==0 for r in sub),
            initial_glycan_any=sum(r['initial_glycan_pairs']>0 for r in sub),
            final_glycan_any=sum(r['final_glycan_pairs']>0 for r in sub),
            radial_translation_A=stats([r['radial_translation_A'] for r in sub])))
    out=dict(archive_source_hashes=checked,outputs_checked=432,raw_outputs_checked=432,starts_checked=432,
        original_preservation=ex.preserved(),internal_change_A=stats([r['internal_backbone_fit_RMSD_A'] for r in records]),
        old_input_CA_diversity_A=stats([r['CA_fit_RMSD_A'] for r in read(PARENT/'shape_diversity.json')]),
        pair_gate_counts=dict(gates),candidates=summaries,regions=regions,
        fact='Zero MD and local minimization; measured internal change and existing pair gates only.',
        inference='Small internal change compared with input diversity supports restricted backbone exploration; it does not isolate the cause of nonconvergence.',
        limitations='Different starting placements and sparse surface coverage confound backbone comparisons. No independent method validation.')
    assert all(r['matches'] for r in out['original_preservation'])
    dump(ROOT/'archive_diagnosis.json',out);dump(ROOT/'archive_diagnosis_rows.json',records)
    print(json.dumps({k:v for k,v in out.items() if k not in ('archive_source_hashes','original_preservation','candidates')},ensure_ascii=False),flush=True)


def perturb(keys, xyz, pivot, degrees):
    """Rotate psi about CA->C, including carbonyl O and every downstream atom.

    This preserves peptide planes, proline rings and chirality. Fit the peptide
    backbone back to the parent to remove arbitrary whole-peptide drift.
    """
    out=xyz.copy()
    lookup={k:i for i,k in enumerate(keys)}
    ca=xyz[lookup['B',pivot,'CA']];c=xyz[lookup['B',pivot,'C']]
    axis=(c-ca)/np.linalg.norm(c-ca)
    moving=[i for i,k in enumerate(keys) if k[0]=='B' and (k[1]>pivot or (k[1]==pivot and k[2] in ('O','OXT')))]
    rot=Rotation.from_rotvec(axis*np.deg2rad(degrees)).as_matrix()
    out[moving]=(out[moving]-ca)@rot.T+ca
    bb=[lookup[k] for k in KEYS];lig=[i for i,k in enumerate(keys) if k[0]=='B']
    r,t,_=fit(out[bb],xyz[bb]);out[lig]=out[lig]@r+t
    return out


def freeze():
    assert not (ROOT/'protocol.json').exists()
    assert (ROOT/'archive_diagnosis.json').exists()
    protocol=dict(id='a5b1_paired_psi_perturbation_v1',frozen_UTC=datetime.now(timezone.utc).isoformat(),
        scope='Local basin diagnosis of selected prior winners; not new all-nine ranking, independent validation, MD or binding proof.',
        rationale='Archive: median internal backbone change 0.432 A; only 6/458 cross-shape pairs pass RMSD. Sugar-biased placement remains a separate unresolved limitation.',
        chemistry=read(PARENT/'protocol.json')['chemistry'],receptor=read(PARENT/'protocol.json')['receptor'],
        selection='Per candidate and each of four original shapes: prior contact-qualified lowest score across regions; tie by job ID. Freeze all 36 parents before generation.',
        variants=[dict(label='control',pivot=0,degrees=0),dict(label='psi5_p60',pivot=5,degrees=60),dict(label='psi5_m60',pivot=5,degrees=-60),dict(label='psi10_p60',pivot=10,degrees=60),dict(label='psi10_m60',pivot=10,degrees=-60)],
        coordinate_rule='Rotate about CA-C psi bond, carbonyl O and downstream atoms; fit peptide N/CA/C/O backbone to parent; receptor reset to identical archived coordinates. No clash-based repositioning, retries or selection.',
        total=180,per_candidate=20,parents=36,perturbations=144,continuation_controls=36,
        controls='Resume from prior final coordinates, not original start; quantify additional minimization, not independent repeats.',
        cns='Exact prior candidate.inp and original sequence-specific PSF; two stages <=500 steps each, drop=10; zero MD; no AIR or ion restraints.',
        score='vdw + 0.2*elec + desolv; delta = perturbed endpoint minus matched continuation control; lower is better only in this model.',
        outcome='Report all 144 perturbations incl invalids. Geometry/contact eligibility identical to prior round; no replacement of failed starts.',
        local_return='Valid contact-qualified output AND receptor-frame backbone RMSD<=2 A AND protein+glycan contact Jaccard>=0.50 versus matched control.',
        distinct_lower_score='Valid contact-qualified output AND internal fitted backbone RMSD>=2 A AND score delta<=-2 versus a valid matched control. Descriptive flag, not affinity or convergence.',
        thresholds='2 A, 0.50, and 2 score units are analyst-chosen diagnostic cutoffs, not externally calibrated; report continuous values.',
        cross_shape='Use unchanged old region-wise complete-link rules on new outputs only, retain original shape labels; perturbations never count as independent shapes. Parents may be in different regions.',
        interpretation='Local return cannot establish global convergence; displacement cannot prove improved sampling of all conformations; no new overall ranking.',
        workers=4,job_timeout_seconds=180,active_batch_seconds=1800,
        stopping='Exactly 180 allocations. No adaptive extra jobs. Stop new dispatch on execution error or time budget; retain outputs and failures. Invalid geometry remains an outcome.',
        method_validated=False,Gal3_function_proven=False,no_reference_runs=True)
    parents=[]
    rows=read(PARENT/'all_metrics.json')
    for idx,shape in itertools.product(range(1,10),range(1,5)):
        r=min((r for r in rows if r['index']==idx and r['shape']==shape and r['contact_qualified']),key=lambda r:(r['score'],r['job']))
        parents.append(r)
    dump(ROOT/'parents.json',parents);dump(ROOT/'protocol.json',protocol)
    shutil.copyfile(ROOT/'protocol.json',ex.REPO/'config/a5b1_backbone_diagnostic_protocol_20261118.json')
    shutil.copyfile(ex.BASE/'peptide_runs/a5b1-diagnostic-resources-20261118.json',ROOT/'resources.json')
    common=ROOT/'common';common.mkdir()
    for n in ('candidate.inp','receptor_haddock.pdb','receptor_haddock.psf'):
        shutil.copyfile(PARENT/'common'/n,common/n)
    # Same backbone definition for input diversity and start-to-end displacement.
    diversity=[]
    shapes=read(PARENT/'shape_manifest.json')
    for idx in range(1,10):
        sub=[s for s in shapes if s['index']==idx]
        for a,b in itertools.combinations(sub,2):
            x,y=[np.array([r[n].coord for r in ex.residues(s['pdb']) for n in ('N','CA','C','O')]) for s in (a,b)]
            diversity.append(dict(index=idx,shape_a=a['shape'],shape_b=b['shape'],backbone_fit_RMSD_A=fit(x,y)[2]))
    dump(ROOT/'input_backbone_diversity.json',dict(rows=diversity,stats=stats([d['backbone_fit_RMSD_A'] for d in diversity])))
    import sys
    files={Path(__file__).resolve(),ROOT/'protocol.json',ROOT/'parents.json',ROOT/'archive_diagnosis.json',ex.REPO/'config/a5b1_screening_gate_20261114.json'}
    files.update(Path(m.__file__).resolve() for m in sys.modules.values() if getattr(m,'__file__',None) and Path(m.__file__).resolve().parent==Path(__file__).resolve().parent)
    snapshots=ROOT/'source_snapshots';snapshots.mkdir()
    for f in files:
        if f.suffix=='.py':shutil.copyfile(f,snapshots/f.name)
    # Protect prior outputs, start inventory, IDs, reference gates and original preserved files.
    old={}
    for r in rows:
        for field in ('path','output','raw_output','psf'):old[r[field]]=sha(Path(r[field]))
    for name in ('all_metrics.json','summary.json','clusters.json','poses.json','frozen_run.json','protocol.json','shape_manifest.json'):
        old[str(PARENT/name)]=sha(PARENT/name)
    for f in (ex.REPO/'docs/a5b1_chat_handoff_manifest_20261118.json',ex.REPO/'config/a5b1_retained_candidates_20261114.fasta'):
        old[str(f)]=sha(f)
    dump(ROOT/'frozen_sources.json',dict(files={str(f):sha(f) for f in sorted(files)},prior=old,common={str(f):sha(f) for f in common.iterdir()}))
    print(json.dumps(dict(frozen=True,parents=len(parents),allocated=180)),flush=True)


def check_frozen(prior=False):
    f=read(ROOT/'frozen_sources.json')
    for group in ('files','common')+(('prior',) if prior else ()):
        for name,h in f[group].items():
            assert sha(Path(name))==h,name
    return f


def generate():
    check_frozen();startdir=ROOT/'starts';startdir.mkdir(exist_ok=False)
    rec_lines,_,_=pdb_arrays(ROOT/'common/receptor_haddock.pdb')
    poses=[]
    for parent in read(ROOT/'parents.json'):
        lines,keys,xyz=pdb_arrays(parent['output'])
        for v in read(ROOT/'protocol.json')['variants']:
            new=perturb(keys,xyz,v['pivot'],v['degrees']) if v['pivot'] else xyz.copy()
            ligand=[moved_line(l,new[i]) for i,(l,k) in enumerate(zip(lines,keys)) if k[0]=='B']
            job=f"c{parent['index']:02}_s{parent['shape']}_{v['label']}"
            path=startdir/(job+'.pdb');path.write_text('\n'.join(rec_lines+ligand)+'\nEND\n')
            a,b=backbone(parent['output']),backbone(path)
            poses.append(dict(job=job,index=parent['index'],candidate_id=parent['candidate_id'],sequence=parent['sequence'],
                shape=parent['shape'],region=parent['region'],variant=v['label'],parent_job=parent['job'],parent_output=parent['output'],
                path=str(path),sha256=sha(path),psf=parent['psf'],psf_sha256=sha(Path(parent['psf'])),
                initial_internal_perturbation_A=fit(a,b)[2],reused=False))
    assert len(poses)==180
    dump(ROOT/'poses.json',poses);dump(ROOT/'frozen_starts.json',dict(poses_sha256=sha(ROOT/'poses.json')))
    print(json.dumps(dict(generated=180,perturbation_A=stats([p['initial_internal_perturbation_A'] for p in poses if p['variant']!='control']))),flush=True)


def run():
    check_frozen();assert sha(ROOT/'poses.json')==read(ROOT/'frozen_starts.json')['poses_sha256']
    ex.ROOT=ROOT;poses=read(ROOT/'poses.json');results=[];todo=[];errors=[]
    for p in poses:
        assert sha(Path(p['path']))==p['sha256'] and sha(Path(p['psf']))==p['psf_sha256']
        case=ROOT/'jobs'/p['job']
        if (case/'result.json').exists():
            r=read(case/'result.json');assert sha(Path(r['output']))==r['output_sha256'];results.append(r)
        elif case.exists():raise ValueError(f'Unresolved job; no rerun: {case}')
        else:todo.append(p)
    prior=sum(read(p)['elapsed_seconds'] for p in (ROOT/'jobs').glob('*/supervision.json'))/4
    deadline=time.monotonic()+max(0,1800-prior)
    todo.sort(key=lambda p:(p['shape'],p['variant'],p['index']));queue=iter(todo)
    if not (ROOT/'batch_started.json').exists():dump(ROOT/'batch_started.json',dict(UTC=datetime.now(timezone.utc).isoformat(),total=180))
    with ThreadPoolExecutor(max_workers=4) as pool:
        active={}
        def submit():
            p=next(queue,None)
            if p is None:return
            if time.monotonic()>=deadline:errors.append(dict(job=p['job'],error='Active time budget exhausted'));return
            active[pool.submit(ex.run_case,p,deadline)]=p
        for _ in range(4):submit()
        while active:
            done,_=wait(active,return_when=FIRST_COMPLETED)
            for future in done:
                p=active.pop(future)
                try:results.append(future.result())
                except Exception as err:errors.append(dict(job=p['job'],error=str(err)))
                if not errors:submit()
            dump(ROOT/'progress.json',dict(completed=len(results),total=180,failed=len(errors),active=len(active),errors=errors))
            if len(results)%20<4 or not active:print(json.dumps(dict(completed=len(results),failed=len(errors))),flush=True)
    dump(ROOT/'results.json',sorted(results,key=lambda r:r['job']));dump(ROOT/'failures.json',errors)
    if errors or len(results)!=180:raise RuntimeError('Incomplete batch; artifacts preserved; no automatic rerun')


def diagnostic_flags(valid,control_valid,rms,jac,internal,delta):
    return dict(local_return=bool(valid and control_valid and rms<=2 and jac>=.5),
        distinct_lower_score=bool(valid and control_valid and internal>=2 and delta<=-2))


def evaluate():
    check_frozen();rows=read(ROOT/'results.json');assert len(rows)==180
    reference=atoms(ROOT/'common/receptor_haddock.pdb')
    mapping={r['new_number']:r for r in read(ex.REF/'inputs/input_manifest.json')['receptor_residues']}
    measured=[];coords={};cache=ROOT/'metrics';cache.mkdir(exist_ok=True)
    for r in rows:
        dest=cache/(r['job']+'.json')
        if dest.exists():
            m=read(dest);assert m['output_sha256']==r['output_sha256']
        else:m=rb.measure(r,reference,mapping);dump(dest,m)
        measured.append(m);coords[r['job']]=backbone(r['output'])
    controls={(r['index'],r['shape']):r for r in measured if r['variant']=='control'}
    parents={(r['index'],r['shape']):r for r in read(ROOT/'parents.json')}
    paired=[];continuations=[]
    for key,c in sorted(controls.items()):
        p=parents[key]
        continuations.append(dict(index=key[0],shape=key[1],parent_job=p['job'],control_job=c['job'],
            score_change=c['score']-p['score'],internal_change_A=fit(backbone(p['output']),coords[c['job']])[2],
            contact_qualified=c['contact_qualified']))
    for r in measured:
        if r['variant']=='control':continue
        c=controls[r['index'],r['shape']];rms,jac=rb.pair_metrics(r,c,coords)
        internal=fit(coords[r['job']],coords[c['job']])[2];delta=r['score']-c['score']
        paired.append(dict(job=r['job'],index=r['index'],shape=r['shape'],region=r['region'],variant=r['variant'],parent_job=r['parent_job'],
            control_job=c['job'],score=r['score'],control_score=c['score'],score_delta=delta,geometry_passed=r['geometry_passed'],
            contact_qualified=r['contact_qualified'],control_contact_qualified=c['contact_qualified'],
            frame_RMSD_to_control_A=rms,internal_RMSD_to_control_A=internal,contact_Jaccard_to_control=jac,
            **diagnostic_flags(r['contact_qualified'],c['contact_qualified'],rms,jac,internal,delta)))
    clusters=[]
    for idx,reg in itertools.product(range(1,10),rb.REGIONS):
        for g in rb.cluster_region([r for r in measured if r['index']==idx and r['region']==reg],coords):
            clusters.append(dict(index=idx,region=reg,**g))
    candidates=[]
    for idx in range(1,10):
        sub=[r for r in paired if r['index']==idx];parent=next(p for p in parents.values() if p['index']==idx)
        candidates.append(dict(index=idx,candidate_id=parent['candidate_id'],sequence=parent['sequence'],allocated=20,completed=20,
            controls_valid=sum(c['contact_qualified'] for k,c in controls.items() if k[0]==idx),
            perturbations=16,geometry_valid=sum(r['geometry_passed'] for r in sub),contact_qualified=sum(r['contact_qualified'] for r in sub),
            local_return=sum(r['local_return'] for r in sub),distinct_lower_score=sum(r['distinct_lower_score'] for r in sub),
            score_delta_all=stats([r['score_delta'] for r in sub]),internal_change_A=stats([r['internal_RMSD_to_control_A'] for r in sub]),
            max_cluster_shape_support=max((g['shape_count'] for g in clusters if g['index']==idx),default=0)))
    summary=dict(new_calculations=180,continuation_controls=36,perturbations=144,prior_unique_starts=432,
        total_compute_endpoints=612,not_independent_repeats=True,new_all_nine_ranking=None,candidates=candidates,
        total_geometry_passed=sum(r['geometry_passed'] for r in measured),
        perturbation_geometry_valid=sum(r['geometry_passed'] for r in paired),perturbation_contact_qualified=sum(r['contact_qualified'] for r in paired),
        local_return=sum(r['local_return'] for r in paired),distinct_lower_score=sum(r['distinct_lower_score'] for r in paired),
        continuation_score_change=stats([r['score_change'] for r in continuations]),
        paired_score_delta_all=stats([r['score_delta'] for r in paired]),
        heuristic_cross_shape_candidates=sorted({g['index'] for g in clusters if g['robustness_flag']}),
        method_validated=False,Gal3_function_proven=False)
    for name,obj in [('all_metrics',measured),('paired_metrics',paired),('continuation_controls',continuations),('clusters',clusters),('summary',summary)]:dump(ROOT/(name+'.json'),obj)
    print(json.dumps(summary,ensure_ascii=False),flush=True)


if __name__ == '__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['diagnosis','freeze','generate','run','evaluate']);args=p.parse_args();globals()[args.action]()
