"""External structural and competitive-assay checks after docking predictions are written."""
import csv
import itertools
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser
from scipy.spatial import cKDTree
from scipy.stats import rankdata

from dock_7nxd_linear_motif import RUN, ROOT, ARG, BACK, motif_start, fit, evaluation, read, sha, dump, pilot
from check_7nxd_metal_pair import metric

# Kapp et al., Sci Rep 7:39805, Table 1, alpha5beta1 column, nM.
IC50 = dict(RGD=335,RGDS=181,GRGD=137,GRGDS=77,GRGDSP=51,GRGDSPK=66,GRGDNP=34,GRGDTP=84)


def external_references():
    path=next(pilot.ex.BASE.glob('目标一*/3VI4.cif'))
    model=MMCIFParser(QUIET=True).get_structure('3VI4',path)[0]
    mapping={(r['source_chain'],r['source_author_number']):r for r in read(pilot.BUNDLE/'residue_mapping.json') if r['polymer']}
    rec,_,_=evaluation.read_receptor()
    refs={}
    audit={}
    for ch in ('G','I'):
        ligand=[r for r in model[ch] if r.id[0]==' ']
        assert [r.resname for r in ligand[:3]]==['ARG','GLY','ASP']
        pocket=cKDTree([a.coord for r in ligand[:3] for a in r if a.element not in ('H','D')])
        ids=[]
        moving=[]
        target=[]
        for home,copies in [('A',('A','C')),('B',('B','D'))]:
            choices=[]
            for sym in copies:
                rows=[r for r in model[sym] if r.id[0]==' ' and 'CA' in r and pocket.query(r['CA'].coord)[0]<=12]
                choices.append((len(rows),sym,rows))
            _,sym,rows=max(choices,key=lambda x:x[0])
            for r in rows:
                v=mapping.get((home,r.id[1]))
                if v and v['name']==r.resname:
                    moving.append(r['CA'].coord)
                    target.append(rec[v['cns_number'],'CA'])
                    ids.append((sym,r.id[1],v['cns_number']))
        assert len(ids)>=25 and len({s[0] for s in ids})==2
        rot,shift,rms=fit(moving,target)
        refs[ch]={(i,n.name):n.coord@rot+shift for i,r in enumerate(ligand[:3]) for n in r}
        audit[ch]=dict(fit_count=len(ids),fit_rmsd=rms,fit_atoms=ids,source_sha256=sha(path),file=str(path))
    return refs,audit


def receptor_frame(row,ref):
    p=Path(row['pose'])
    assert sha(p)==row['sha256']
    lines=[l for l in pilot.atom_lines(p) if l[21]=='B']
    first=motif_start(row['seq'])
    pred={(int(l[22:26])-first,l[12:16].strip()):xyz for l,xyz in zip(lines,pilot.coordinates(lines))}
    data={}
    for key,ids in [('core',[(i,n) for i in range(3) for n in BACK]),
                    ('arg',[(0,n) for n in ARG]),('asp',[(2,n) for n in ('CB','CG','OD1','OD2')])]:
        used=[i for i in ids if i in ref]
        data[key+'_n']=len(used)
        if len(used)!=len(ids):
            data[key]=None
            continue
        observed=np.array([pred[i] for i in ids])
        target=np.array([ref[i] for i in ids])
        if key=='core':
            data[key]=float(np.sqrt(np.square(observed-target).sum(axis=1).mean()))
        else:
            data[key]=float(metric.side_rms(observed[None],target)[0])
    data['joint']=bool(row['qualified'] and all(data[k] is not None and data[k]<=2.5 for k in ('core','arg','asp')))
    data['joint_and_contacts']=data['joint'] and row['strict_contacts']
    return data


def correlation(a,b):
    x,y=rankdata(a),rankdata(b)
    x=x-x.mean()
    y=y-y.mean()
    scale=np.linalg.norm(x)*np.linalg.norm(y)
    if not scale:
        return None,None
    r=float(x@y/scale)
    permutations=np.asarray(list(itertools.permutations(y)))
    p=float(np.mean(np.abs(permutations@x/scale)>=abs(r)-1e-10))
    return r,p


def main():
    predictions=read(RUN/'panel_predictions.json')
    snapshot=sha(RUN/'panel_predictions.json')
    by={(r['seq'],r['seed']):r['selected'] for r in predictions}
    seeds=read(ROOT/'protocol.json')['fresh_seeds']
    refs,audit=external_references()
    ref4={(i-2,n):p for (i,n),p in metric.reference().items()}
    structure=[]
    for seq,targets in [('GRGDSP',{'4WK2':ref4}),('RGDNP',refs)]:
        for seed in seeds:
            p=by[seq,seed]
            structure.append(dict(seq=seq,seed=seed,job=p['job'] if p else None,
                             references={ch:receptor_frame(p,ref) if p else None for ch,ref in targets.items()}))
    pairs=[]
    for seed in seeds:
        p,n=by['GRGDSP',seed],by['GRGESP',seed]
        pairs.append(dict(seed=seed,positive=p['score'] if p else None,negative=n['score'] if n else None,
                          passed=bool(p and n and p['score']<n['score'])))
    panel=[]
    for seq,ic in IC50.items():
        vals=[by[seq,seed]['score'] for seed in seeds if by[seq,seed]]
        panel.append(dict(seq=seq,ic50_nM=ic,n_seeds=len(vals),median_score=float(np.median(vals)) if len(vals)>=2 else None,
                          development_sequence=seq=='GRGDSP'))
    test=[r for r in panel if r['median_score'] is not None and not r['development_sequence']]
    rho,p=correlation([r['median_score'] for r in test],[r['ic50_nM'] for r in test]) if len(test)>1 else (None,None)
    size_rho,_=correlation([len(r['seq']) for r in test],[r['ic50_nM'] for r in test]) if len(test)>1 else (None,None)
    gates={}
    for seq in ['GRGDSP','RGDNP']:
        rs=[r for r in structure if r['seq']==seq]
        for key in ['joint','joint_and_contacts']:
            gates[seq+'_'+key]=sum(all(v and v[key] for v in r['references'].values()) is True for r in rs)
    gates['pose_pass']=all(gates[s+'_joint_and_contacts']>=2 for s in ['GRGDSP','RGDNP'])
    gates['paired_pass']=all(r['passed'] for r in pairs)
    gates['potency_pass']=bool(len(test)>=6 and rho is not None and rho>=.6 and p<.05)
    audit.update(table_url='https://cdn.ncbi.nlm.nih.gov/pmc/blobs/a7cc/5225454/c0c031ebd786/srep39805-t1.jpg',
                 table_sha256=sha(ROOT/'kapp2017_table1.jpg'),predictions_sha256=snapshot)
    result=dict(structure=structure,pairs=pairs,assay=panel,rho=rho,exact_p=p,length_vs_ic50_rho=size_rho,gates=gates,provenance=audit)
    dump(ROOT/'panel_validation.json',result)
    with (ROOT/'independent_assay.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(panel[0]))
        writer.writeheader()
        writer.writerows(panel)
    print(gates,pairs,rho,p,flush=True)


if __name__=='__main__':
    main()
