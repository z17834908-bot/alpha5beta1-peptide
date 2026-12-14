"""Post-ranking, receptor-frame recovery of the core and the complete Arg/Asp sidechains."""
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from Bio.PDB import MMCIFParser
import numpy as np

import a5b1_7nxd_joint_sampling as job
from a5b1_7nxd_joint_sampling import ROOT, pilot, evaluation, ensemble, dump, sha, read

ARG = [(2,n) for n in ('CB','CG','CD','NE','CZ','NH1','NH2')]
ASP = [(4,n) for n in ('CB','CG','OD1','OD2')]
CORE = [(i,n) for i in (2,3,4) for n in pilot.BACKBONE]


def reference():
    ref,audit = evaluation.reference_geometry()
    atoms = list(MMCIFParser(QUIET=True).get_structure('reference',audit['file'])[0]['C'])
    rotation,translation = np.array(audit['rotation']),np.array(audit['translation'])
    xyz = {k:atoms[k[0]-1][k[1]].coord@rotation+translation for k in CORE+ARG+ASP}
    assert np.allclose(ref,[xyz[k] for k in CORE])
    return xyz


def side_rms(points,ref):
    swapped = ref.copy()
    swapped[[-2,-1]] = swapped[[-1,-2]]
    return np.sqrt(np.minimum(np.square(points-ref).sum(axis=2).mean(axis=1),
                              np.square(points-swapped).sum(axis=2).mean(axis=1)))


def metrics(xyz,keys,ref,rec):
    def block(group):
        return xyz[:,[keys.index(k) for k in group]]
    def target(group):
        return np.stack([ref[k] for k in group])
    core = np.sqrt(np.square(block(CORE)-target(CORE)).sum(axis=2).mean(axis=1))
    arg = side_rms(block(ARG),target(ARG))
    asp = side_rms(block(ASP),target(ASP))
    mg = np.linalg.norm(block(ASP[-2:])-rec[3007,'MG+2'],axis=2).min(axis=1)
    salt = np.linalg.norm(block(ARG[-2:])[:,:,None,:]-np.stack([rec[268,k] for k in ('OD1','OD2')]),axis=3).min(axis=(1,2))
    contact = (mg>=1.6)&(mg<=3)&(salt<=4)
    conventional = contact & (core<=2.5)
    strict = conventional & (arg<=2.5)&(asp<=2.5)
    return dict(core=core,arg=arg,asp=asp,mg=mg,salt=salt,contacts=contact,core_contacts=conventional,strict=strict)


def metric_row(m,i):
    return {k:v[i].item() for k,v in m.items()}


def endpoint(row,ref,rec,keys,tree):
    old = evaluation.measure(row,np.stack([ref[k] for k in CORE]),rec,keys,tree)
    lines = [l for l in pilot.atom_lines(Path(row['output'])) if l[21]=='B']
    atom_ids = [(int(l[22:26]),l[12:16].strip()) for l in lines]
    geom = metric_row(metrics(pilot.coordinates(lines)[None],atom_ids,ref,rec),0)
    return dict(**old,**geom,strict_qualified=bool(geom['strict'] and old['qualified']))


def main():
    evaluation.ROOT = ROOT
    evaluation.main()
    summary = read(ROOT/'summary.json')
    ranked = read(ROOT/'ranked.json')
    ref = reference()
    rec,keys,tree = evaluation.read_receptor()
    groups,diagnostic_jobs,selected_rows = [],[],[]
    template = ensemble.ensembles()['GRGDSP']
    for seed in read(ROOT/'protocol.json')['seeds']:
        folder = ROOT/'groups'/f'GRGDSP_{seed}'
        atom_ids = [tuple(k) for k in read(folder/'keys.json')]
        with np.load(folder/'eligible.npz') as pool:
            coords = pool['xyz']
            labels = pool['labels']
            coarse = pool['coarse']
        m = metrics(coords,atom_ids,ref,rec)
        assert m['contacts'].all()
        raw = [r for r in ranked if r['seq']=='GRGDSP' and r['seed']==seed]
        ends = []
        for r in raw:
            idx = r['pool_index']
            start = metric_row(m,idx)
            end = endpoint(r,ref,rec,keys,tree)
            ends.append(end)
            selected_rows.append(dict(job=r['job'],seed=seed,start=start,end=end))
        group = dict(seed=seed,pool_size=len(coords),n_core_contacts=int(m['core_contacts'].sum()),
                     n_strict=int(m['strict'].sum()),strict_selected=sum(bool(m['strict'][r['pool_index']]) for r in raw),
                     strict_end=sum(r['strict_qualified'] for r in ends),winner=ends[0],
                     qualifying_conformers=len({tuple(k[:2]) for k in labels[m['strict']]}))
        groups.append(group)
        hits = np.flatnonzero(m['strict'])
        if not len(hits):
            continue
        idx = int(hits[np.argmin(coarse[hits])])
        job_dir = ROOT/'known_hit_starts'
        job_dir.mkdir(exist_ok=True)
        pose = job.write_start('GRGDSP',seed,idx,labels[idx],coords[idx],template,job_dir,'known')
        pose['start_metrics'] = metric_row(m,idx)
        pose['coarse_rank'] = int(np.flatnonzero(np.argsort(coarse,kind='stable')==idx)[0])+1
        pose['already_selected'] = next((r['job'] for r in raw if r['pool_index']==idx),None)
        diagnostic_jobs.append(pose)
    dump(ROOT/'joint_pool_by_seed.json',groups)
    dump(ROOT/'selected_positive_geometry.json',selected_rows)
    dump(ROOT/'known_hit_choices.json',diagnostic_jobs)
    def release(p):
        if p['already_selected']:
            row = next(r for r in ranked if r['job']==p['already_selected'])
        else:
            row = pilot.refine(p)
        return {'job':row['job'],'seed':p['seed'],'start':p['start_metrics'],'coarse_rank':p['coarse_rank'],
                'end':endpoint(row,ref,rec,keys,tree)}
    pilot.ROOT = ROOT
    with ThreadPoolExecutor(max_workers=3) as workers:
        diagnostic = list(workers.map(release,diagnostic_jobs))
    dump(ROOT/'known_hit_release.json',diagnostic)
    for path,expected in read(ROOT/'inputs.json').items():
        assert sha(Path(path))==expected
    assert sha(ROOT/'ranked.json')==summary['ranking_sha256']
    print([(g['pool_size'],g['n_core_contacts'],g['n_strict'],g['strict_selected'],g['strict_end']) for g in groups],flush=True)
    print('Known-hit release:',[(r['seed'],r['end']['strict_qualified']) for r in diagnostic],flush=True)


if __name__=='__main__':
    main()
