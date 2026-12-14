"""Small paired GRGDSP/GRGESP docking experiment on frozen 7NXD coordinates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
import time

from Bio.PDB import PDBIO
from Bio.PDB.PICIO import read_PIC_seq
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import a5b1_candidate_explore as ex
from audit_a5b1_restraint_metal import Engine, dump, sha, moved_line, psf_atoms

ROOT = ex.BASE / 'peptide_runs/a5b1-7nxd-control-pilot-20261119'
BUNDLE = ex.BASE / 'peptide_runs/a5b1-7nxd-chemistry-recheck-20261119/bundle'
CONFIG = ex.REPO / 'config/7nxd_control_pilot.json'
SCRATCH = Path('/mnt/e/peptide_scratch/7nxd_control_pilot')
RECEPTOR = BUNDLE / 'receptor_7NXD_reviewed_cns.pdb'
PSF = BUNDLE / 'receptor_7NXD.psf'
TEMPLATE = ex.ROOT / 'common/candidate.inp'
ATOM = ('ATOM  ', 'HETATM')
BACKBONE = ('N','CA','C','O')


def atom_lines(path):
    return [line for line in path.read_text().splitlines() if line.startswith(ATOM)]


def with_segment(line, name):
    line = line.ljust(80)
    return line[:21]+name+line[22:72]+name.ljust(4)+line[76:]


def coordinates(lines):
    return np.array([[float(line[i:i+8]) for i in (30,38,46)] for line in lines])


def verify_bundle():
    roots = ex.read(BUNDLE.parent/'final_verification.json')['outputs']
    for file in (RECEPTOR, PSF, BUNDLE/'site_exclusions.json', BUNDLE/'residue_mapping.json'):
        if sha(file) != roots[str(file)]:
            raise ValueError(f'Reviewed bundle checksum mismatch: {file}')
    excluded = ex.read(BUNDLE/'site_exclusions.json')['excluded_cns_residues']
    assert 268 not in excluded and 3007 not in excluded


def topologies(seq, protocol):
    case = ROOT/'topology'/seq
    case.mkdir(parents=True)
    work = Path(tempfile.mkdtemp(dir=SCRATCH))
    ensemble = []
    for shape,(phi,psi) in enumerate(protocol['backbone_phi_psi_degrees'], 1):
        structure = read_PIC_seq(SeqRecord(Seq(seq), id='peptide'), chain='B')
        chain = structure[0]['B']
        for i,residue in enumerate(chain):
            if i:
                residue.internal_coord.set_angle('phi', -60. if residue.resname=='PRO' else phi)
                residue.internal_coord.set_angle('omg', 180.)
            if i+1 < len(seq):
                residue.internal_coord.set_angle('psi', psi)
        chain.internal_to_atom_coordinates()
        io = PDBIO()
        io.set_structure(structure)
        path = case/f'initial_{shape}.pdb'
        io.save(str(path))
        ensemble += [f'MODEL     {shape:4d}', *atom_lines(path), 'ENDMDL']
    (work/'peptide.pdb').write_text('\n'.join(ensemble)+'\nEND\n')
    (work/'workflow.cfg').write_text('run_dir="run"\nmode="local"\nncores=1\npostprocess=false\nclean=false\nmolecules=["peptide.pdb"]\n[topoaa]\n[topoaa.mol1]\ncharged_nter=true\ncharged_cter=true\n')
    exe = ex.BASE/'peptide_envs/haddock3-py311/bin/haddock3'
    env = dict(os.environ,PATH=str(exe.parent)+os.pathsep+os.environ['PATH'])
    ex.supervise([str(exe),'workflow.cfg'],work,case,300,env=env)
    shutil.copyfile(work/'workflow.cfg',case/'workflow.cfg')
    for shape in (1,2):
        folder = case/f'shape{shape}'
        folder.mkdir()
        src = work/'run/0_topoaa'/f'peptide_{shape}_haddock.pdb'
        shutil.copyfile(src,folder/'peptide.pdb')
        shutil.copyfile(src.with_suffix('.psf'),folder/'peptide.psf')
        code = ('structure @@peptide.psf end\nevaluate ($ligand_param_fname="")\n@MODULE:read_param.cns\n'
                'coor @@peptide.pdb\nparameter nbonds eps=1.0 rdie shift switch end end\n'
                'flags exclude * include bond angle impr dihe end\nminimize powell nstep=500 drop=0.001 end\n'
                'flags include vdw elec end\nminimize powell nstep=2000 drop=0.001 end\nwrite coordinates output=relaxed.pdb end\n')
        Engine(folder,folder).run('relax',code)
        geo = ex.geometry(ex.residues(folder/'relaxed.pdb'),seq,True)
        rows = psf_atoms(folder/'peptide.psf')
        seg = {r['segment_id'] for r in rows}
        charge = sum(float(r['charge']) for r in rows)
        dump(folder/'audit.json',dict(geometry=geo,charge=charge,segment=sorted(seg)))
        assert geo['passed'] and seg == {'B'} and abs(charge)<0.1


def prepare():
    verify_bundle()
    ROOT.mkdir(exist_ok=False)
    SCRATCH.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(CONFIG,ROOT/'protocol.json')
    protocol = ex.read(CONFIG)
    dump(ROOT/'inputs.json',{str(p):sha(p) for p in (CONFIG,RECEPTOR,PSF,TEMPLATE,Path(__file__))})
    for seq in [protocol['positive'],protocol['negative']]:
        topologies(seq,protocol)


def placement(seq,shape,seed,protocol,tree,center,rec_lines):
    folder = ROOT/'topology'/seq/f'shape{shape}'
    lines = atom_lines(folder/'relaxed.pdb')
    xyz = coordinates(lines)
    names = np.array([line[12:16].strip() for line in lines])
    backbone = np.isin(names,BACKBONE)
    xyz -= xyz[backbone].mean(axis=0)
    # Place both starting backbones in the same right-handed frame before sampling.
    ca = xyz[names=='CA']
    u = ca[-1]-ca[0]
    u /= np.linalg.norm(u)
    v = ca[2]-ca[0]
    v -= u*np.dot(u,v)
    v /= np.linalg.norm(v)
    xyz = xyz@np.stack([u,v,np.cross(u,v)]).T
    heavy = xyz[[not name.startswith('H') for name in names]]
    rng = np.random.default_rng([seed,shape])
    n = protocol['draws_per_shape_seed']
    matrices = Rotation.random(n, random_state=rng).as_matrix()
    direction = rng.normal(size=(n,3))
    direction /= np.linalg.norm(direction,axis=1)[:,None]
    centers = center + protocol['search_radius_A'] * direction * np.cbrt(rng.uniform(size=n))[:,None]
    ranks = np.full(n,np.inf)
    for start in range(0,n,256):
        batch = slice(start,start+256)
        points = heavy@matrices[batch] + centers[batch,None,:]
        dist = tree.query(points)[0]
        eligible = dist.min(axis=1)>=1.8
        coarse = 20*np.maximum(2.6-dist,0).__pow__(2).sum(axis=1)-(dist<4.5).sum(axis=1)
        ranks[batch] = np.where(eligible,coarse,np.inf)
    kept, poses = [], []
    for idx in np.argsort(ranks,kind='stable'):
        if not np.isfinite(ranks[idx]):
            break
        pose = xyz@matrices[idx]+centers[idx]
        if any(np.sqrt(np.mean(np.sum((pose[backbone]-other)**2,axis=1)))<2 for other in kept):
            continue
        kept.append(pose[backbone])
        job = f'{seq}_{seed}_s{shape}_p{len(kept)}'
        path = ROOT/'starts'/(job+'.pdb')
        ligand = [moved_line(with_segment(line,'B'),point) for line,point in zip(lines,pose)]
        path.write_text('\n'.join(rec_lines+ligand)+'\nEND\n')
        poses.append(dict(job=job,seq=seq,seed=seed,shape=shape,path=str(path),sha256=sha(path),
                          psf=str(folder/'peptide.psf'),psf_sha256=sha(folder/'peptide.psf'),
                          draw=int(idx),coarse=float(ranks[idx]),eligible_draws=int(np.isfinite(ranks).sum())))
        if len(kept)==2:
            return poses
    raise ValueError(f'Insufficient distinct placements: {seq} {shape} {seed}')


def starts():
    protocol = ex.read(ROOT/'protocol.json')
    verify_bundle()
    (ROOT/'starts').mkdir()
    rec_lines = [with_segment(line,'A') for line in atom_lines(RECEPTOR)]
    xyz = coordinates(rec_lines)
    keys = [(int(line[22:26]),line[12:16].strip()) for line in rec_lines]
    mg = xyz[keys.index((3007,'MG+2'))]
    asp = xyz[[keys.index((268,o)) for o in ('OD1','OD2')]].mean(axis=0)
    center = (mg+asp)/2
    tree = cKDTree(xyz[[not name.startswith('H') for _,name in keys]])
    dump(ROOT/'pocket.json',dict(center=center.tolist(),Mg=mg.tolist(),Asp=asp.tolist(),distance_A=float(np.linalg.norm(asp-mg))))
    template = TEMPLATE.read_text()
    for key in ('seg_end_2_1','fle_end_1'):
        old = f'eval (\u0024{key}=15)'
        assert template.count(old)==1
        template = template.replace(old, f'eval (\u0024{key}=6)')
    assert template.count('fix sele=(segid A) end')==2
    (ROOT/'refine.inp').write_text(template)
    poses = []
    for seed in protocol['seeds']:
        for shape in (1,2):
            for seq in (protocol['positive'],protocol['negative']):
                poses += placement(seq,shape,seed,protocol,tree,center,rec_lines)
    assert len(poses)==24
    dump(ROOT/'starts.json',poses)
    dump(ROOT/'sampling_freeze.json',{str(p):sha(p) for p in (ROOT/'protocol.json',ROOT/'starts.json',ROOT/'refine.inp',Path(__file__))})


def refine(pose):
    case = ROOT/'jobs'/pose['job']
    if (case/'result.json').is_file():
        row = ex.read(case/'result.json')
        assert sha(Path(row['output']))==row['output_sha256'] and row['sha256']==pose['sha256']
        return row
    case.mkdir(parents=True,exist_ok=True)
    # Each launch gets its own folder. Archive any previous interrupted attempt.
    if (case/'stdout.log').exists():
        attempts = case/'attempts'
        attempts.mkdir(exist_ok=True)
        old = attempts/str(len(list(attempts.iterdir()))+1)
        old.mkdir()
        for path in list(case.iterdir()):
            if path != attempts:
                path.rename(old/path.name)
    work = Path(tempfile.mkdtemp(dir=SCRATCH))
    stage = work/'run/3_flexref'
    stage.mkdir(parents=True)
    topo = work/'run/0_topoaa'
    topo.mkdir()
    assert sha(Path(pose['path']))==pose['sha256'] and sha(Path(pose['psf']))==pose['psf_sha256']
    shutil.copyfile(PSF,topo/'receptor_haddock.psf')
    shutil.copyfile(pose['psf'],topo/'peptide_haddock.psf')
    shutil.copyfile(pose['path'],stage/'start.pdb')
    output = case/'run/3_flexref'
    output.mkdir(parents=True)
    with (ROOT/'refine.inp').open() as stdin:
        ex.supervise([str(ex.cns_exec)],stage,case,360,stdin,Engine(stage,case).env)
    shutil.copyfile(stage/'flexref_1.pdb',output/'flexref_1.pdb')
    row = ex.collect_case(pose,case)
    print('Completed '+pose['job'],flush=True)
    return row


def run():
    verify_bundle()
    for path,h in ex.read(ROOT/'sampling_freeze.json').items():
        assert sha(Path(path))==h
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(refine,ex.read(ROOT/'starts.json')))
    dump(ROOT/'ranked.json',sorted(rows,key=lambda r:(r['score'],r['job'])))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['prepare','starts','run'])
    globals()[parser.parse_args().action]()

