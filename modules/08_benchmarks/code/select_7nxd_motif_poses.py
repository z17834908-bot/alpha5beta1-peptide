"""Select chemistry-qualified docking outputs without reading potency labels or reference peptides."""
import argparse
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

from dock_7nxd_linear_motif import PANEL, RUN, ROOT, motif_start, evaluation, pilot, read, sha, dump


def measure(row,rec,keys,tree):
    path=Path(row['output'])
    assert sha(path)==row['output_sha256'] and sha(Path(row['path']))==row['sha256']
    seq=row['seq']
    first=motif_start(seq)
    lines=pilot.atom_lines(path)
    lig={(int(l[22:26]),l[12:16].strip()):p for l,p in zip(lines,pilot.coordinates(lines)) if l[21]=='B'}
    water=pilot.coordinates([l for l in lines if l[21]=='A' and l[17:20]=='HOH' and l[12:16].strip()=='O'])
    assert len(water)==2
    heavy={k:p for k,p in lig.items() if not k[1].startswith('H')}
    points=np.array(list(heavy.values()))
    clearance=float(min(tree.query(points)[0].min(),cKDTree(water).query(points)[0].min()))
    oxy=sorted((float(np.linalg.norm(p-rec[3007,'MG+2'])),i,n) for (i,n),p in heavy.items() if n.startswith('O'))
    names=('OD1','OD2') if seq[first+1]=='D' else ('OE1','OE2')
    acid=min(d for d,i,n in oxy if i==first+2 and n in names)
    sole=oxy[0][1]==first+2 and oxy[0][2] in names and oxy[1][0]>=2.6
    salt=min(float(np.linalg.norm(lig[first,n]-rec[268,o])) for n in ('NH1','NH2') for o in ('OD1','OD2'))
    neighbors=tree.query_ball_point(points,5)
    contacts={(k[0],keys[j][0]) for k,near in zip(heavy,neighbors) for j in near if keys[j][0]<3000}
    geometry=pilot.ex.geometry([r for r in pilot.ex.residues(path) if r.parent.id=='B'],seq,True)
    basic=bool(geometry['passed'] and clearance>=1.6 and len(contacts)>=3 and 1.6<=acid<=3 and salt<=4)
    return dict(job=row['job'],seq=seq,seed=row['seed'],score=row['score'],pose=str(path),sha256=sha(path),
                qualified=basic,strict_contacts=bool(basic and sole and 1.9<=acid<=2.3 and 2.6<=salt<=4),
                acid_Mg=acid,salt=salt,first_two_oxygens=oxy[:2],min_gap=clearance,
                protein_residue_pairs=len(contacts),peptide_checks=geometry['checks'])


def select(seqs,seeds,quota=2):
    rec,keys,tree=evaluation.read_receptor()
    groups=[]
    for seq in seqs:
        for seed in seeds:
            folder=RUN/'starts'/seq/str(seed)
            rows=read(folder/'finished.json')
            if len(rows)!=quota:
                raise ValueError(f'{seq}/{seed} contains {len(rows)} completed poses, expected {quota}')
            measured=sorted([measure(r,rec,keys,tree) for r in rows],key=lambda r:(r['score'],r['job']))
            winner=next((r for r in measured if r['qualified']),None)
            group=dict(seq=seq,seed=seed,selected=winner,all=measured)
            dump(folder/'prediction.json',group)
            groups.append(group)
    return groups


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sequences',nargs='+')
    parser.add_argument('--seeds',type=int,nargs='+',default=[41201,41213,41227])
    a=parser.parse_args()
    result=select(a.sequences,a.seeds)
    if set(a.sequences)==set(PANEL) and a.seeds==read(ROOT/'protocol.json')['fresh_seeds']:
        dump(RUN/'panel_predictions.json',result)
    print([(g['seq'],g['seed'],g['selected']['job'] if g['selected'] else None) for g in result])
