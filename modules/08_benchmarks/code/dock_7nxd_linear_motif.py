"""Template-guided fixed-site docking of an unmodified linear peptide with one RGD/E motif."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import os
from pathlib import Path
import re
import shutil
import tempfile

import numpy as np
from scipy.spatial import cKDTree
from Bio.PDB import MMCIFParser, PDBIO
from Bio.PDB.PICIO import read_PIC_seq
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from a5b1_coverage_repair import angle, downstream, set_torsion, topology_graph
from audit_a5b1_haddock_native import fit
from audit_a5b1_restraint_metal import moved_line
from rerank_7nxd_frozen_pools import SOURCE, fibronectin
from validate_7nxd_hydration import ROOT, DRY_TEMPLATE, pilot, evaluation, freeze, dump, read, sha, wet_start

PANEL = ('GRGDSP','GRGESP','RGDNP','RGD','RGDS','GRGD','GRGDS','GRGDSPK','GRGDNP','GRGDTP')
RUN = ROOT/'sequence_docking'
BACK = ('N','CA','C','O')
ARG = ('CB','CG','CD','NE','CZ','NH1','NH2')


def motif_start(seq):
    matches = list(re.finditer('RG[DE]',seq))
    if len(matches)!=1 or not seq or set(seq)-set('ACDEFGHIKLMNPQRSTVWY'):
        raise ValueError('Expected an unmodified linear L-peptide with exactly one RGD or RGE')
    return matches[0].start()+1


@lru_cache(maxsize=1)
def context():
    rec,_,tree = evaluation.read_receptor()
    tmpl,audit = fibronectin(rec)
    model = MMCIFParser(QUIET=True).get_structure('FN',SOURCE)[0]['C']
    center = audit['motif_author_resids'][0]
    xyz = {(r.id[1]-center,n.name):n.coord.astype(float) for r in model if r.id[0]==' ' for n in r}
    wat = pilot.coordinates([l for l in pilot.atom_lines(ROOT/'waters.pdb') if l[12:16].strip()=='O'])
    return rec,tree,tmpl,xyz,wat


def topology(seq):
    path = RUN/'topologies'/seq
    path.mkdir(parents=True,exist_ok=True)
    if (path/'receipt.json').exists():
        for name,h in read(path/'receipt.json').items():
            assert sha(path/name)==h
        return path
    mol = read_PIC_seq(SeqRecord(Seq(seq),id='model'),chain='B')
    for i,r in enumerate(mol[0]['B']):
        if i:
            r.internal_coord.set_angle('phi',-65 if r.resname=='PRO' else -90)
            r.internal_coord.set_angle('omg',180)
        if i<len(seq)-1:
            r.internal_coord.set_angle('psi',130)
    mol[0]['B'].internal_to_atom_coordinates()
    with tempfile.TemporaryDirectory(dir=pilot.SCRATCH) as temp:
        work = Path(temp)
        io=PDBIO()
        io.set_structure(mol)
        io.save(str(work/'peptide.pdb'))
        cfg='run_dir="run"\nmode="local"\nncores=1\npostprocess=false\nclean=false\nmolecules=["peptide.pdb"]\n[topoaa]\n[topoaa.mol1]\ncharged_nter=true\ncharged_cter=true\n'
        (work/'workflow.cfg').write_text(cfg)
        exe=pilot.ex.BASE/'peptide_envs/haddock3-py311/bin/haddock3'
        pilot.ex.supervise([str(exe),'workflow.cfg'],work,path,300,env=dict(os.environ,PATH=str(exe.parent)+os.pathsep+os.environ['PATH']))
        src, = (work/'run/0_topoaa').glob('*_haddock.pdb')
        shutil.copyfile(src,path/'peptide.pdb')
        shutil.copyfile(src.with_suffix('.psf'),path/'peptide.psf')
    dump(path/'receipt.json',{n:sha(path/n) for n in ('peptide.psf','peptide.pdb')})
    return path


def proposal_pool(seq, seed, lines, psf, receptor_context, draws=240):
    rec,tree,tmpl,source,wat=receptor_context
    first=motif_start(seq)
    keys=[(int(l[22:26]),l[12:16].strip()) for l in lines]
    graph,_=topology_graph(psf,[('B',*k) for k in keys])
    original=pilot.coordinates(lines)
    torsions=[]
    def add(atom_keys,kind):
        ids=[keys.index(k) for k in atom_keys]
        rel=[(i-first,n) for i,n in atom_keys]
        use_ref = kind in ('core','side')
        target = angle(np.array([source[k] for k in rel])) if use_ref else angle(original[ids])
        torsions.append((ids,downstream(graph,ids[1],ids[2]),kind,target))
    for i in range(1,len(seq)+1):
        mode='core' if first<=i<=first+2 else 'flank'
        if i>1 and seq[i-1]!='P':
            add([(i-1,'C'),(i,'N'),(i,'CA'),(i,'C')],mode if mode=='core' else 'phi')
        if i<len(seq):
            add([(i,'N'),(i,'CA'),(i,'C'),(i+1,'N')],mode if mode=='core' else 'psi')
    for i,names in [(first,['N','CA','CB','CG','CD','NE','CZ']),
                    (first+2,['N','CA','CB','CG','OD1'] if seq[first+1]=='D' else ['N','CA','CB','CG','CD','OE1'])]:
        for j in range(len(names)-3):
            quadruple=[(i,n) for n in names[j:j+4]]
            add(quadruple,'side' if all((k-first,n) in source for k,n in quadruple) else 'rotamer')
    for i,s in enumerate(seq,1):
        side={'S':'OG','N':'CG','T':'OG1','K':'CG'}.get(s)
        if side:
            add([(i,n) for n in ['N','CA','CB',side]],'rotamer')
            if s=='K':
                for names in [('CA','CB','CG','CD'),('CB','CG','CD','CE'),('CG','CD','CE','NZ')]:
                    add([(i,n) for n in names],'rotamer')
    core=[(i,n) for i in range(first,first+3) for n in BACK]
    core_ids=[keys.index(k) for k in core]
    core_target=np.array([tmpl[k-first+2,n] for k,n in core])
    acid_names=('OD1','OD2') if seq[first+1]=='D' else ('OE1','OE2')
    acid_ids=[keys.index((first+2,n)) for n in acid_names]
    arg_ids=[keys.index((first,n)) for n in ['NH1','NH2']]
    salt_ref=np.array([rec[268,n] for n in ['OD1','OD2']])
    mg=rec[3007,'MG+2']
    heavy=[k for k,(_,n) in enumerate(keys) if not n.startswith('H')]
    nonadj=np.array([(i,j) for i in heavy for j in heavy if i<j and abs(keys[i][0]-keys[j][0])>1])
    other_ox=[i for i,(_,n) in enumerate(keys) if n.startswith('O') and i not in acid_ids]
    rng=np.random.default_rng(seed)
    proposals=[]
    water_tree=cKDTree(wat) if len(wat) else None
    for draw in range(draws):
        xyz=original.copy()
        for ids,mobile,kind,target in torsions:
            if kind in ('core','side'):
                t=target+rng.normal(0,8 if kind=='core' else 12)
            elif kind=='phi':
                t=rng.choice([-72,-120,-85])+rng.normal(0,12)
            elif kind=='psi':
                t=rng.choice([135,-35,85])+rng.normal(0,15)
            else:
                t=rng.choice([-60,60,180])+rng.normal(0,10)
            xyz=set_torsion(xyz,ids,mobile,t)
        rot,shift,_=fit(xyz[core_ids],core_target)
        xyz=xyz@rot+shift+rng.normal(0,.45,size=3)
        dd=np.linalg.norm(xyz[acid_ids]-mg,axis=1)
        ds=np.linalg.norm(xyz[arg_ids,None]-salt_ref,axis=2)
        gaps=tree.query(xyz[heavy])[0]
        water_gaps=water_tree.query(xyz[heavy])[0] if water_tree is not None else np.empty(0)
        internal=np.linalg.norm(xyz[nonadj[:,0]]-xyz[nonadj[:,1]],axis=1)
        repulsion=sum(np.square(np.maximum(bound-dist,0)).sum() for bound,dist in
                      [(2.4,gaps),(2.55,water_gaps),(2.3,internal)])
        second=min(max(dd),min(np.linalg.norm(xyz[other_ox]-mg,axis=1)))
        rank=4*repulsion+3*(min(dd)-2.15)**2+(ds.min()-2.95)**2+3*max(2.8-second,0)**2
        rank+=np.square(xyz[core_ids]-core_target).sum(axis=1).mean()
        proposals.append((rank,draw,xyz))
    return proposals, heavy


def distinct_proposals(proposals, heavy, count):
    chosen=[]
    for rank,draw,xyz in sorted(proposals,key=lambda v:v[:2]):
        if any(np.sqrt(np.square(xyz[heavy]-v[2][heavy]).sum(axis=1).mean())<.75 for v in chosen):
            continue
        chosen.append((rank,draw,xyz))
        if len(chosen)==count:
            break
    return chosen


def sample(seq,seed,count=2):
    receptor_context=context()
    rec=receptor_context[0]
    first=motif_start(seq)
    top=topology(seq)
    lines=pilot.atom_lines(top/'peptide.pdb')
    keys=[(int(l[22:26]),l[12:16].strip()) for l in lines]
    acid_names=('OD1','OD2') if seq[first+1]=='D' else ('OE1','OE2')
    acid_ids=[keys.index((first+2,n)) for n in acid_names]
    mg=rec[3007,'MG+2']
    proposals,heavy=proposal_pool(seq,seed,lines,top/'peptide.psf',receptor_context)
    chosen=distinct_proposals(proposals,heavy,count)
    if len(chosen)!=count:
        raise ValueError(f'Only {len(chosen)} distinct starts for {seq}, requested {count}')
    folder=RUN/'starts'/seq/str(seed)
    folder.mkdir(exist_ok=True,parents=True)
    if (folder/'finished.json').exists() and len(read(folder/'finished.json'))!=count:
        raise ValueError(f'{folder} already has a different shortlist size; use a new seed.')
    freeze(folder/'quota.txt',str(count)+'\n')
    receptor=[pilot.with_segment(l,'A') for l in pilot.atom_lines(pilot.RECEPTOR)]
    rows=[]
    for num,(rank,draw,xyz) in enumerate(chosen,1):
        name=f'{seq}_{seed}_p{num}'
        out=folder/(name+'.pdb')
        ligand=[moved_line(pilot.with_segment(l,'B'),p) for l,p in zip(lines,xyz)]
        freeze(out,'\n'.join(receptor+ligand)+'\nEND\n')
        row=dict(job=name,seq=seq,seed=seed,shape=num,draw=draw,prescore=rank,path=str(out),sha256=sha(out),
                 psf=str(top/'peptide.psf'),psf_sha256=sha(top/'peptide.psf'))
        wet=wet_start(row,folder/'hydrated')
        wet['donor']=acid_names[int(np.argmin(np.linalg.norm(xyz[acid_ids]-mg,axis=1)))]
        rows.append(wet)
    return rows


def template(p):
    """Backbone tether during minimization only; lower bounds protect non-donor atoms."""
    seq=p['seq']
    first=motif_start(seq)
    text=DRY_TEMPLATE.read_text()
    text=text.replace('$fle_end_1=6)',f'$fle_end_1={len(seq)})').replace('$seg_end_2_1=6)',f'$seg_end_2_1={len(seq)})')
    anchor='fix sele=(segid A) end'
    assert text.count(anchor)==2
    lines=pilot.atom_lines(Path(p['path']))
    oxy=[(int(l[22:26]),l[12:16].strip()) for l in lines if l[21]=='B' and l[12:16].strip().startswith('O')]
    restraints=[]
    for n in ('NH1','NH2'):
        for o in ('OD1','OD2'):
            restraints.append(f'assign (segid B and resid {first} and name {n}) (segid A and resid 268 and name {o}) 2.75 0.00 99.0')
    for i,n in oxy:
        if (i,n)!=(first+2,p['donor']):
            restraints.append(f'assign (segid B and resid {i} and name {n}) (segid A and resid 3007) 2.85 0.0 99.0')
    select=f'(segid B and resid {first}:{first+2} and (name N or name CA or name C or name O))'
    setup=('\ndo (refx=x) (all)\ndo (refy=y) (all)\ndo (refz=z) (all)\n'
           'restraints harmonic exponent=2 end\ndo (harm=0) (all)\n'
           f'do (harm=5.0) {select}\nnoe reset nrestraints=200 class wall\n'
           +'\n'.join(restraints)+'\npotential wall square sqconstant wall 1.0 scale wall 200.0 end\n')
    text=text.replace(anchor,anchor+setup,1)
    text=text.replace('minimize powell nstep=$nemsteps drop=10.0 nprint=25 end',
                      'flags include harm noe end\n    minimize powell nstep=$nemsteps drop=10.0 nprint=25 end')
    tail='! final energy\nfix sele=(not all) end'
    assert text.count(tail)==1
    return text.replace(tail,tail+'\nnoe reset end\ndo (harm=0) (all)\nflags exclude harm noe end')


def refine(p):
    folder=RUN/'refine'/p['job']
    folder.mkdir(parents=True,exist_ok=True)
    freeze(folder/'refine.inp',template(p))
    # Use independent processes because the legacy refinement driver has a module-level output path.
    pilot.ROOT=folder
    pilot.PSF=ROOT/'wet_receptor.psf'
    return pilot.refine(p)


def run(seqs,seeds,workers,count=2):
    from concurrent.futures import ProcessPoolExecutor
    for s in seqs:
        motif_start(s)
    # Separate sequence folders make topology launches independent.
    with ThreadPoolExecutor(max_workers=min(3,workers)) as pool:
        list(pool.map(topology,seqs))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs=[pool.submit(sample,s,seed,count) for s in seqs for seed in seeds]
        starts=[p for job in jobs for p in job.result()]
        rows=list(pool.map(refine,starts))
    for s in seqs:
        for seed in seeds:
            out=RUN/'starts'/s/str(seed)
            dump(out/'finished.json',[r for r in rows if r['seq']==s and r['seed']==seed])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sequences',nargs='+')
    parser.add_argument('--seeds',nargs='+',type=int,default=[75161,75169,75181])
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--poses',type=int,choices=[2,6],default=6)
    args=parser.parse_args()
    if args.workers<1:
        parser.error('--workers must be positive')
    from validate_7nxd_hydration import prepare
    from select_7nxd_motif_poses import select
    seqs=list(dict.fromkeys(s.upper() for s in args.sequences))
    seeds=list(dict.fromkeys(args.seeds))
    prepare()
    run(seqs,seeds,args.workers,args.poses)
    for group in select(seqs,seeds,args.poses):
        result=group['selected']
        print(group['seq'],group['seed'],result['pose'] if result else 'No chemically qualified pose',
              RUN/'starts'/group['seq']/str(group['seed'])/'prediction.json',flush=True)
