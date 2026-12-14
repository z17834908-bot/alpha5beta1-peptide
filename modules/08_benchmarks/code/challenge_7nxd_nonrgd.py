"""Motif-free cleft docking on an experimentally matched oxidized-peptide contrast."""
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor
from pathlib import Path
import os
import shutil
import tempfile
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from a5b1_coverage_repair import topology_graph
from audit_a5b1_restraint_metal import moved_line
from validate_7nxd_hydration import ROOT,DRY_TEMPLATE,pilot,evaluation,read,sha,dump,freeze

DIR=ROOT/'cyclic'
SPEC=pilot.ex.REPO/'config/7nxd_cyclic_challenge.json'


def topologies(seq):
    folder=DIR/'topology'/seq
    folder.mkdir(exist_ok=True,parents=True)
    input_dir=DIR/'inputs'/seq
    shapes=read(input_dir/'conformers.json')['shapes']
    if (folder/'receipt.json').exists():
        assert all(sha(Path(f))==h for f,h in read(folder/'receipt.json').items())
        return
    with tempfile.TemporaryDirectory(dir=pilot.SCRATCH) as tmp:
        work=Path(tmp)
        blocks=[]
        for i,s in enumerate(shapes,1):
            blocks+= [f'MODEL     {i:4d}',*pilot.atom_lines(input_dir/s['file']),'ENDMDL']
        (work/'peptide.pdb').write_text('\n'.join(blocks)+'\nEND\n')
        (work/'workflow.cfg').write_text('run_dir="run"\nmode="local"\nncores=1\npostprocess=false\nclean=false\nmolecules=["peptide.pdb"]\n[topoaa]\n[topoaa.mol1]\ncharged_nter=true\ncharged_cter=true\n')
        exe=pilot.ex.BASE/'peptide_envs/haddock3-py311/bin/haddock3'
        pilot.ex.supervise([str(exe),'workflow.cfg'],work,folder,300,env=dict(os.environ,PATH=str(exe.parent)+os.pathsep+os.environ['PATH']))
        checked=[input_dir/s['file'] for s in shapes]
        for i in range(1,len(shapes)+1):
            out=folder/str(i)
            out.mkdir(exist_ok=True)
            src=work/'run/0_topoaa'/f'peptide_{i}_haddock.pdb'
            for ext in ['pdb','psf']:
                dest=out/f'peptide.{ext}'
                shutil.copyfile(src.with_suffix('.'+ext),dest)
                checked.append(dest)
            lines=pilot.atom_lines(out/'peptide.pdb')
            keys=[('B',int(l[22:26]),l[12:16].strip()) for l in lines]
            graph,_=topology_graph(out/'peptide.psf',keys)
            assert keys.index(('B',11,'SG')) in graph[keys.index(('B',3,'SG'))]
    dump(folder/'receipt.json',{str(p):sha(p) for p in checked})


def placements(args):
    seq,seed=args
    rec,_,_=evaluation.read_receptor()
    wet=pilot.atom_lines(ROOT/'waters.pdb')
    heavy_rec=[p for (i,n),p in rec.items() if not n.startswith('H')]
    tree=cKDTree(np.vstack([heavy_rec,pilot.coordinates([l for l in wet if l[12:16].strip()=='O'])]))
    center=(rec[3007,'MG+2']+(rec[268,'OD1']+rec[268,'OD2'])/2)/2
    local=tree.data[tree.query_ball_point(center,14)]
    normal=center-local.mean(axis=0)
    center=center+4*normal/np.linalg.norm(normal)
    all_poses=[]
    for shape in range(1,5):
        base=DIR/'topology'/seq/str(shape)
        lines=pilot.atom_lines(base/'peptide.pdb')
        xyz=pilot.coordinates(lines)
        keys=[(int(l[22:26]),l[12:16].strip()) for l in lines]
        ca=[i for i,(n,a) in enumerate(keys) if a=='CA' and 3<=n<=11]
        heavy=[i for i,(n,a) in enumerate(keys) if not a.startswith('H')]
        xyz=xyz-xyz[ca].mean(axis=0)
        rng=np.random.default_rng([seed,shape])
        for batch in range(32):
            u=rng.normal(size=(256,3))
            shifts=center+u/np.linalg.norm(u,axis=1,keepdims=True)*rng.random((256,1))**(1/3)*8
            mats=Rotation.random(256,random_state=rng).as_matrix()
            pts=xyz[heavy]@mats+shifts[:,None,:]
            gaps=tree.query(pts,distance_upper_bound=5.01)[0]
            score=20*(np.maximum(2.65-gaps,0)**2).sum(axis=1)-(gaps<4.5).sum(axis=1)
            for i in np.flatnonzero((gaps.min(axis=1)>=1.8)&((gaps<4.5).sum(axis=1)>=4)):
                all_poses.append((float(score[i]),shape,batch*256+int(i),base,lines,xyz@mats[i]+shifts[i],ca))
    selected=[]
    for entry in sorted(all_poses,key=lambda r:r[:3]):
        if all(np.sqrt(((entry[5][entry[6]]-v[5][v[6]])**2).sum(axis=1).mean())>=2 for v in selected):
            selected.append(entry)
        if len(selected)==4:
            break
    assert len(selected)==4,(seq,seed,len(all_poses))
    out=DIR/'starts'/f'{seq}_{seed}'
    out.mkdir(parents=True,exist_ok=True)
    receptor=[pilot.with_segment(l,'A') for l in pilot.atom_lines(pilot.RECEPTOR)]
    rows=[]
    for i,(score,shape,draw,base,lines,xyz,_) in enumerate(selected,1):
        job=f'{seq}_{seed}_p{i}'
        path=out/(job+'.pdb')
        psf=base/'peptide.psf'
        freeze(path,'\n'.join(receptor+wet+[moved_line(pilot.with_segment(l,'B'),x) for l,x in zip(lines,xyz)])+'\nEND\n')
        rows.append(dict(job=job,seq=seq,seed=seed,shape=shape,draw=draw,coarse=score,path=str(path),sha256=sha(path),psf=str(psf),psf_sha256=sha(psf)))
    dump(out/'counts.json',dict(tried=4*8192,eligible=len(all_poses),selected=len(rows)))
    return rows


def check(row,rec,keys,tree,wat,center):
    path=Path(row['output'])
    assert sha(path)==row['output_sha256']
    lig=[r for r in pilot.ex.residues(path) if r.parent.id=='B']
    geo=pilot.ex.geometry(lig,row['seq'],True)
    ss=float(lig[2]['SG']-lig[10]['SG'])
    atoms=[(i,a.coord) for i,r in enumerate(lig) for a in r if a.element not in ('H','D')]
    xyz=np.stack([p for i,p in atoms])
    contacts={(i,keys[j][0]) for (i,_),js in zip(atoms,tree.query_ball_point(xyz,5))
              for j in js if keys[j][0]<3000}
    contacted_residues=len({j for _,j in contacts})
    gap=float(min(tree.query(xyz)[0].min(),wat.query(xyz)[0].min()))
    site=float(np.linalg.norm(xyz-center,axis=1).min())
    return dict(job=row['job'],seq=row['seq'],seed=row['seed'],pose=str(path),sha256=sha(path),
                score=row['score'],ss=ss,gap=gap,site=site,contacts=len(contacts),
                protein_residues=contacted_residues,chemistry=geo['checks'],
                qualified=bool(geo['passed'] and 1.85<=ss<=2.25 and gap>=1.6 and site<=8 and contacted_residues>=3))


def refine_and_score(starts,cfg):
    seqs=[cfg['positive'],cfg['negative']]
    pilot.ROOT=DIR/'free'
    pilot.ROOT.mkdir(exist_ok=True)
    pilot.PSF=ROOT/'wet_receptor.psf'
    assert len(seqs[0])==len(seqs[1])==13
    freeze(pilot.ROOT/'refine.inp',DRY_TEMPLATE.read_text().replace('$fle_end_1=6)','$fle_end_1=13)').replace('$seg_end_2_1=6)','$seg_end_2_1=13)'))
    rec,keys,tree=evaluation.read_receptor()
    wat=cKDTree(pilot.coordinates([l for l in pilot.atom_lines(ROOT/'waters.pdb') if l[12:16].strip()=='O']))
    center=(rec[3007,'MG+2']+(rec[268,'OD1']+rec[268,'OD2'])/2)/2
    with ThreadPoolExecutor(max_workers=3) as pool:
        scores=[check(r,rec,keys,tree,wat,center) for r in pool.map(pilot.refine,starts)]
    dump(DIR/'outcomes.json',scores)
    pairs=[]
    for seed in cfg['seeds']:
        winners=[]
        for seq in seqs:
            valid=[r for r in scores if r['seq']==seq and r['seed']==seed and r['qualified']]
            winners.append(min(valid,key=lambda r:(r['score'],r['job'])) if valid else None)
        p,n=winners
        pairs.append(dict(seed=seed,positive=p,negative=n,passed=bool(p and n and p['score']<n['score'])))
    dump(DIR/'paired.json',pairs)
    print([(r['seed'],r['passed']) for r in pairs],flush=True)


def main():
    freeze(DIR/'protocol.json',SPEC.read_text())
    cfg=read(SPEC)
    seqs=[cfg['positive'],cfg['negative']]
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(topologies,seqs))
    with ProcessPoolExecutor(max_workers=3) as pool:
        starts=[p for group in pool.map(placements,[(s,seed) for s in seqs for seed in cfg['seeds']]) for p in group]
    dump(DIR/'frozen_starts.json',starts)
    refine_and_score(starts,cfg)


if __name__=='__main__':
    main()
