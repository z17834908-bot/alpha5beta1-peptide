"""Test sensitivity to the shortlist budget and to release of peptide restraints."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np

from dock_7nxd_linear_motif import RUN, ROOT, PANEL, DRY_TEMPLATE, run, pilot, freeze, dump, read
from select_7nxd_motif_poses import measure,evaluation
from evaluate_7nxd_hydration_panel import external_references,receptor_frame,metric,IC50,correlation

SPEC=pilot.ex.REPO/'config/7nxd_pose_budget_repeat.json'


def budget(seqs):
    cfg=read(SPEC)
    seeds=cfg['seeds']
    run(seqs,seeds,4,count=cfg['quota'])
    rec,keys,tree=evaluation.read_receptor()
    prepared=[]
    for seq in seqs:
        for seed in seeds:
            folder=RUN/'starts'/seq/str(seed)
            rows=read(folder/'finished.json')
            assert len(rows)==6
            vals=[measure(r,rec,keys,tree) for r in rows]
            for n in [2,6]:
                eligible=sorted([v for v in vals[:n] if v['qualified']],key=lambda v:(v['score'],v['job']))
                prepared.append(dict(seq=seq,seed=seed,n=n,count=len(eligible),
                    winner=eligible[0] if eligible else None,
                    median=float(np.median([v['score'] for v in eligible])) if len(eligible)>=2 else None))
            dump(folder/'expanded_metrics.json',vals)
    return prepared


def paired():
    freeze(ROOT/'budget_repeat_protocol.json',SPEC.read_text())
    data=budget(['GRGDSP','GRGESP'])
    cases=[]
    for n in [2,6]:
        for seed in read(SPEC)['seeds']:
            p,q=[next(r for r in data if r['seq']==s and r['seed']==seed and r['n']==n) for s in ['GRGDSP','GRGESP']]
            cases.append(dict(n=n,seed=seed,passed=bool(p['winner'] and q['winner'] and p['winner']['score']<q['winner']['score']),
                        median_pass=bool(p['median'] is not None and q['median'] is not None and p['median']<q['median']),
                        positive=p,negative=q))
    dump(ROOT/'budget_repeat.json',cases)
    if all(v['passed'] for v in cases if v['n']==6):
        extra=budget([s for s in IC50 if s!='GRGDSP'])
        table=[]
        for s,ic in IC50.items():
            if s=='GRGDSP':
                continue
            selected=[r['winner']['score'] for r in extra if r['seq']==s and r['n']==6 and r['winner']]
            if len(selected)>=2:
                table.append(dict(seq=s,ic50=ic,score=float(np.median(selected))))
        r,p=correlation([v['score'] for v in table],[v['ic50'] for v in table])
        dump(ROOT/'budget_panel_reuse.json',dict(records=table,rho=r,exact_p=p))
    print([(c['n'],c['seed'],c['passed'],c['median_pass']) for c in cases],flush=True)


def release():
    groups=[g['selected'] for g in read(RUN/'panel_predictions.json') if g['seq'] in ['GRGDSP','RGDNP'] and g['selected']]
    rec,keys,tree=evaluation.read_receptor()
    refs,_=external_references()
    ref4={(i-2,n):p for (i,n),p in metric.reference().items()}
    data=[]
    for seq in ['GRGDSP','RGDNP']:
        directory=ROOT/'released'/seq
        directory.mkdir(parents=True,exist_ok=True)
        inp=DRY_TEMPLATE.read_text().replace('$fle_end_1=6)',f'$fle_end_1={len(seq)})').replace('$seg_end_2_1=6)',f'$seg_end_2_1={len(seq)})')
        freeze(directory/'refine.inp',inp)
        pilot.PSF=ROOT/'wet_receptor.psf'
        pilot.ROOT=directory
        jobs=[]
        for g in groups:
            if g['seq']==seq:
                row=read(Path(g['pose']).parent/'result.json')
                jobs.append(dict(job=row['job']+'_released',seq=seq,seed=row['seed'],shape=row['shape'],
                    psf=row['psf'],psf_sha256=row['psf_sha256'],path=row['output'],sha256=row['output_sha256']))
        with ThreadPoolExecutor(max_workers=3) as pool:
            for result in pool.map(pilot.refine,jobs):
                v=measure(result,rec,keys,tree)
                targets={'4WK2':ref4} if seq=='GRGDSP' else refs
                data.append(dict(pose=v,references={c:receptor_frame(v,ref) for c,ref in targets.items()}))
    dump(ROOT/'unrestrained_release.json',data)
    print([(x['pose']['seq'],x['pose']['strict_contacts'],all(v['joint'] for v in x['references'].values())) for x in data])


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['paired','release'])
    if parser.parse_args().action=='paired':
        paired()
    else:
        release()
