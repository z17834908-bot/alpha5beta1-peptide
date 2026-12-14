"""Equal-budget backbone ensemble comparison for the reviewed 7NXD control pilot."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import shutil
import tempfile

from Bio.PDB import PDBIO
from Bio.PDB.PICIO import read_PIC_seq
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import numpy as np
from scipy.spatial.transform import Rotation

import a5b1_7nxd_control_pilot as pilot
import evaluate_7nxd_control_pilot as evaluation
from audit_a5b1_restraint_metal import Engine, dump, sha, moved_line, psf_atoms

PARENT = pilot.ROOT
ROOT = PARENT.parent/'a5b1-7nxd-backbone-coverage-20261119'
CONFIG = pilot.ex.REPO/'config/7nxd_backbone_coverage.json'
read = pilot.ex.read
SEQUENCES = ('GRGDSP','GRGESP')


def make_templates(sequence, spec):
    case = ROOT/'templates'/sequence
    case.mkdir(parents=True)
    work = Path(tempfile.mkdtemp(dir=pilot.SCRATCH))
    models = []
    for idx, pattern in enumerate(spec['mixed_templates_in_order'],1):
        structure = read_PIC_seq(SeqRecord(Seq(sequence),id='control'),chain='B')
        chain = structure[0]['B']
        for pos,(residue,letter) in enumerate(zip(chain,pattern,strict=True)):
            assert letter!='G' or sequence[pos]=='G'
            phi,psi = spec['torsions_phi_psi_deg'][letter]
            if pos:
                residue.internal_coord.set_angle('phi', -60 if sequence[pos]=='P' else phi)
                residue.internal_coord.set_angle('omg',180)
            if pos+1<len(sequence):
                residue.internal_coord.set_angle('psi',psi)
        chain.internal_to_atom_coordinates()
        path = case/f'template{idx}.pdb'
        writer = PDBIO()
        writer.set_structure(structure)
        writer.save(str(path))
        models.extend([f'MODEL     {idx:4d}',*pilot.atom_lines(path),'ENDMDL'])
    (work/'peptide.pdb').write_text('\n'.join(models)+'\nEND\n')
    shutil.copyfile(PARENT/'topology'/sequence/'workflow.cfg',work/'workflow.cfg')
    exe = pilot.ex.BASE/'peptide_envs/haddock3-py311/bin/haddock3'
    env = dict(os.environ, PATH=str(exe.parent)+os.pathsep+os.environ['PATH'])
    pilot.ex.supervise([str(exe),'workflow.cfg'],work,case,300,env=env)
    passed = []
    for idx in range(1,len(spec['mixed_templates_in_order'])+1):
        folder = case/str(idx)
        folder.mkdir()
        path = work/'run/0_topoaa'/f'peptide_{idx}_haddock.pdb'
        shutil.copyfile(path,folder/'peptide.pdb')
        shutil.copyfile(path.with_suffix('.psf'),folder/'peptide.psf')
        code = (PARENT/'topology'/sequence/'shape1/relax.inp').read_text().rsplit('stop',1)[0]
        Engine(folder,folder).run('relax',code)
        geom = pilot.ex.geometry(pilot.ex.residues(folder/'relaxed.pdb'),sequence,True)
        old = psf_atoms(PARENT/'topology'/sequence/'shape1/peptide.psf')
        assert psf_atoms(folder/'peptide.psf')==old
        dump(folder/'geometry.json',geom)
        if geom['passed']:
            passed.append(idx)
    return passed


def prepare():
    pilot.verify_bundle()
    ROOT.mkdir(exist_ok=False)
    shutil.copyfile(CONFIG,ROOT/'ensemble.json')
    for file in ('protocol.json','pocket.json','refine.inp'):
        shutil.copyfile(PARENT/file,ROOT/file)
    baseline = [PARENT/name for name in ('starts.json','ranked.json','summary.json',
                'all_poses.csv','near_reference_clashes.json','positive_sampling_diagnostic.json','refine.inp','protocol.json')]
    dependencies = [Path(pilot.__file__),Path(evaluation.__file__),Path(__file__),CONFIG,pilot.RECEPTOR,pilot.PSF]
    dump(ROOT/'inputs.json',{str(p):sha(p) for p in baseline+dependencies})
    spec = read(CONFIG)
    with ThreadPoolExecutor(max_workers=2) as pool:
        valid = list(pool.map(lambda seq:make_templates(seq,spec),SEQUENCES))
    selected = sorted(set.intersection(*map(set,valid)))[:6]
    if len(selected)!=6:
        raise ValueError(f'Only {len(selected)} paired valid shapes')
    manifest = {}
    for seq in SEQUENCES:
        folders = [PARENT/'topology'/seq/f'shape{i}' for i in (1,2)]
        folders.extend(ROOT/'templates'/seq/str(i) for i in selected)
        manifest[seq] = [{'pdb':str(f/'relaxed.pdb'),'psf':str(f/'peptide.psf'),
                          'pdb_sha256':sha(f/'relaxed.pdb'),'psf_sha256':sha(f/'peptide.psf')} for f in folders]
    dump(ROOT/'ensemble_selection.json',dict(passed=valid,chosen=selected,shapes=manifest))


def shape_data(row):
    path = Path(row['pdb'])
    assert sha(path)==row['pdb_sha256'] and sha(Path(row['psf']))==row['psf_sha256']
    lines = pilot.atom_lines(path)
    keys = [(int(line[22:26]),line[12:16].strip()) for line in lines]
    xyz = pilot.coordinates(lines)
    backbone = np.array([name in pilot.BACKBONE for _,name in keys])
    xyz -= xyz[backbone].mean(axis=0)
    ca = xyz[[name=='CA' for _,name in keys]]
    u = ca[-1]-ca[0]
    u /= np.linalg.norm(u)
    v = ca[2]-ca[0]
    v -= u*np.dot(u,v)
    v /= np.linalg.norm(v)
    xyz = xyz@np.stack([u,v,np.cross(u,v)]).T
    return dict(lines=lines,xyz=xyz,backbone=backbone,heavy=[i for i,(_,n) in enumerate(keys) if not n.startswith('H')],
                core=[keys.index((i,n)) for i in (2,3,4) for n in pilot.BACKBONE],**row)


def stream(seed, which, shapes, tree, center, ref=None):
    rng = np.random.default_rng([seed,which])
    rotations = Rotation.random(8192,random_state=rng).as_matrix()
    dirs = rng.normal(size=(8192,3))
    dirs /= np.linalg.norm(dirs,axis=1)[:,None]
    shifts = center+7*dirs*np.cbrt(rng.uniform(size=8192))[:,None]
    candidates,diag = [], []
    for block in range(4):
        sid = which+2*block
        shape = shapes[sid-1]
        xyz = shape['xyz']
        counts = Counter()
        for start in range(2048*block,2048*(block+1),256):
            batch = slice(start,start+256)
            points = xyz@rotations[batch]+shifts[batch,None,:]
            distances = tree.query(points[:,shape['heavy']])[0]
            eligible = distances.min(axis=1)>=1.8
            coarse = 20*np.square(np.maximum(2.6-distances,0)).sum(axis=1)-(distances<4.5).sum(axis=1)
            counts['eligible'] += int(eligible.sum())
            if ref is not None:
                rms = np.sqrt(np.square(points[:,shape['core']]-ref).sum(axis=2).mean(axis=1))
                counts['near'] += int((rms<=2.5).sum())
                counts['near_eligible'] += int(((rms<=2.5)&eligible).sum())
            candidates.extend((float(coarse[i]),int(start+i),sid) for i in np.flatnonzero(eligible))
        diag.append(dict(seed=seed,stream=which,shape=sid,draws=2048,**counts))
    kept = []
    for coarse,draw,sid in sorted(candidates):
        shape = shapes[sid-1]
        coords = shape['xyz']@rotations[draw]+shifts[draw]
        bb = coords[shape['backbone']]
        if any(np.sqrt(np.square(bb-other['bb']).sum(axis=1).mean())<2 for other in kept):
            continue
        kept.append(dict(coarse=coarse,draw=draw,shape=sid,coords=coords,bb=bb))
        if len(kept)==2:
            break
    assert len(kept)==2
    return kept,diag


def ensembles():
    return {seq:[shape_data(r) for r in rows] for seq,rows in read(ROOT/'ensemble_selection.json')['shapes'].items()}


def starts():
    shapes = ensembles()
    protocol = read(ROOT/'protocol.json')
    center = np.array(read(ROOT/'pocket.json')['center'])
    _,_,tree = evaluation.read_receptor()
    rec_lines = [pilot.with_segment(l,'A') for l in pilot.atom_lines(pilot.RECEPTOR)]
    (ROOT/'starts').mkdir()
    poses = []
    baseline = read(PARENT/'starts.json')
    for seed in protocol['seeds']:
        for which in (1,2):
            for seq in SEQUENCES:
                # With the parent shape in every block, the replay must recover its exact two draws.
                check,_ = stream(seed,which,[shapes[seq][which-1]]*8,tree,center)
                parent = [r for r in baseline if (r['seq'],r['seed'],r['shape'])==(seq,seed,which)]
                assert [r['draw'] for r in check]==[r['draw'] for r in parent]
                kept,_ = stream(seed,which,shapes[seq],tree,center)
                for rank,entry in enumerate(kept,1):
                    sid = entry['shape']
                    shape = shapes[seq][sid-1]
                    job = f'{seq}_{seed}_g{which}_s{sid}_p{rank}'
                    path = ROOT/'starts'/(job+'.pdb')
                    ligand = [moved_line(pilot.with_segment(l,'B'),xyz) for l,xyz in zip(shape['lines'],entry['coords'])]
                    path.write_text('\n'.join(rec_lines+ligand)+'\nEND\n')
                    poses.append(dict(job=job,seq=seq,seed=seed,shape=sid,stream=which,draw=entry['draw'],coarse=entry['coarse'],
                                      path=str(path),sha256=sha(path),psf=shape['psf'],psf_sha256=shape['psf_sha256']))
    assert len(poses)==24
    dump(ROOT/'starts.json',poses)
    frozen = [ROOT/f for f in ('protocol.json','ensemble.json','ensemble_selection.json','starts.json','refine.inp')]
    dump(ROOT/'sampling_freeze.json',{str(p):sha(p) for p in frozen+[Path(__file__),Path(pilot.__file__)]})


def run():
    # Route the parent executable to this separate run directory in this process only.
    pilot.ROOT = ROOT
    pilot.run()


def evaluate():
    evaluation.ROOT = ROOT
    evaluation.main()
    shapes = ensembles()
    ref,_ = evaluation.reference_geometry()
    _,_,tree = evaluation.read_receptor()
    center = np.array(read(ROOT/'pocket.json')['center'])
    diag = []
    starts_manifest = read(ROOT/'starts.json')
    for seed in read(ROOT/'protocol.json')['seeds']:
        for which in (1,2):
            kept,counts = stream(seed,which,shapes['GRGDSP'],tree,center,ref)
            original = [r for r in starts_manifest if (r['seq'],r['seed'],r['stream'])==('GRGDSP',seed,which)]
            for entry,row in zip(kept,original,strict=True):
                coords = pilot.coordinates([l for l in pilot.atom_lines(Path(row['path'])) if l[21]=='B'])
                assert entry['draw']==row['draw'] and np.abs(coords-entry['coords']).max()<0.00051
            diag.extend(counts)
    dump(ROOT/'sampling_diagnostic.json',diag)
    for path,h in read(ROOT/'inputs.json').items():
        assert sha(Path(path))==h
    print('Coverage:',{k:sum(row[k] for row in diag) for k in ('draws','near','eligible','near_eligible')},flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action',choices=['prepare','starts','run','evaluate'])
    globals()[parser.parse_args().action]()
