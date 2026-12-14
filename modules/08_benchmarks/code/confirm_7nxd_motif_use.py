"""Prospective seed repeat with the frozen six-model shortlist."""
from dock_7nxd_linear_motif import RUN,ROOT,run,evaluation,pilot,freeze,read,dump
from select_7nxd_motif_poses import measure
from evaluate_7nxd_hydration_panel import external_references,receptor_frame,metric


def main():
    spec=pilot.ex.REPO/'config/7nxd_final_repeat.json'
    freeze(ROOT/'final_repeat_protocol.json',spec.read_text())
    seeds=read(spec)['seeds']
    seqs=['GRGDSP','GRGESP','RGDNP']
    run(seqs,seeds,4,count=6)
    rec,keys,tree=evaluation.read_receptor()
    preds={}
    for s in seqs:
        for i in seeds:
            folder=RUN/'starts'/s/str(i)
            rows=[measure(r,rec,keys,tree) for r in read(folder/'finished.json')]
            best=min((r for r in rows if r['qualified']),key=lambda r:(r['score'],r['job']),default=None)
            dump(folder/'prediction.json',dict(seq=s,seed=i,selected=best,all=rows))
            preds[s,i]=best
    refs,_=external_references()
    ref4={'4WK2':{(i-2,n):p for (i,n),p in metric.reference().items()}}
    pairs=[]
    for i in seeds:
        p=preds['GRGDSP',i]
        n=preds['GRGESP',i]
        structures={}
        for s,t in [('GRGDSP',ref4),('RGDNP',refs)]:
            winner=preds[s,i]
            structures[s]={k:receptor_frame(winner,v) if winner else None for k,v in t.items()}
        pairs.append(dict(seed=i,positive=p,negative=n,passed=bool(p and n and p['score']<n['score']),structures=structures))
    dump(ROOT/'final_repeat.json',pairs)
    print([r['passed'] for r in pairs])


if __name__=='__main__':
    main()
