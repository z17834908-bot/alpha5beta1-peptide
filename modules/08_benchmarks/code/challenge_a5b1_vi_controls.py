"""Independent, fixed 4WK2 challenge. Run in the archived WSL HADDOCK environment."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
import time

import numpy as np
from Bio.PDB import PDBIO
from Bio.PDB.PICIO import read_PIC_seq
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import a5b1_candidate_robustness as old
import a5b1_candidate_explore as ex
from audit_a5b1_restraint_metal import Engine, dump, moved_line, psf_atoms, sha
from audit_a5b1_haddock_native import atoms

ARCHIVE = old.ROOT
ROOT = ARCHIVE.parent / 'a5b1-vi-controls-20261120'
CONFIG = ex.REPO / 'config/a5b1_vi_challenge_20261120.json'
RULE = ex.read(CONFIG)


def freeze():
    ROOT.mkdir(exist_ok=False)
    common = ROOT / 'common'
    common.mkdir()
    shutil.copyfile(CONFIG, ROOT / 'protocol.json')
    sources = [CONFIG, Path(__file__), Path(old.__file__), Path(ex.__file__),
               ARCHIVE / 'protocol.json', ARCHIVE / 'regions.json',
               ARCHIVE / 'new_shapes/candidate_01/shape3/staged_relax.inp',
               ex.REF / 'inputs/input_manifest.json']
    for filename in ('receptor_haddock.pdb', 'receptor_haddock.psf', 'candidate.inp'):
        src = ARCHIVE / 'common' / filename
        sources.append(src)
        shutil.copyfile(src, common / filename)
    template = common / 'candidate.inp'
    content = template.read_text()
    for selector in ('seg_end_2_1', 'fle_end_1'):
        before = f'eval (\u0024{selector}=15)'
        assert content.count(before) == 1
        content = content.replace(before, f'eval (\u0024{selector}=7)')
    template.write_text(content)
    sources.extend(common.iterdir())
    sources.append(ROOT / 'protocol.json')
    dump(ROOT / 'frozen.json', {str(p.resolve()): sha(p) for p in sources})


def prepare_control(item):
    label, seq = item
    case = ROOT / 'shapes' / label
    case.mkdir(parents=True)
    ensemble = []
    for shape, angles in enumerate(RULE['phi_psi_degrees'], 1):
        structure = read_PIC_seq(SeqRecord(Seq(seq), id=label), chain='B')
        chain = structure[0]['B']
        for pos, residue in enumerate(chain, 1):
            phi, psi = angles
            if shape == 2:
                phi, psi = RULE['shape2_override_by_1based_position'].get(str(pos), angles)
            ic = residue.internal_coord
            if pos > 1:
                ic.set_angle('phi', phi)
                ic.set_angle('omg', 180)
            if pos < len(seq):
                ic.set_angle('psi', psi)
        chain.internal_to_atom_coordinates()
        io = PDBIO()
        io.set_structure(structure)
        path = case / f'start{shape}.pdb'
        io.save(str(path))
        ensemble.extend([f'MODEL     {shape:4d}', *atom_lines(path), 'ENDMDL'])
    exe = ex.BASE / 'peptide_envs/haddock3-py311/bin/haddock3'
    env = dict(os.environ, PATH=str(exe.parent) + os.pathsep + os.environ['PATH'])
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / 'peptide.pdb').write_text('\n'.join(ensemble + ['END', '']))
        cfg = ('run_dir="run"\nmode="local"\nncores=1\npostprocess=false\nclean=false\n'
               'molecules=["peptide.pdb"]\n[topoaa]\nautohis=false\ndisulphide_dist=0.0\n'
               '[topoaa.mol1]\ncharged_nter=true\ncharged_cter=true\n')
        his = [i for i, aa in enumerate(seq, 1) if aa == 'H']
        cfg += f'nhise={len(his)}\n' + ''.join(f'hise_{i}={n}\n' for i, n in enumerate(his, 1))
        (work / 'workflow.cfg').write_text(cfg)
        (case / 'workflow.cfg').write_text(cfg)
        ex.supervise([str(exe), 'workflow.cfg'], work, case, 300, env=env)
        for shape in range(1, 5):
            topology = work / 'run/0_topoaa' / f'peptide_{shape}_haddock.pdb'
            dest = case / str(shape)
            dest.mkdir()
            shutil.copyfile(topology, dest / 'peptide.pdb')
            shutil.copyfile(topology.with_suffix('.psf'), dest / 'peptide.psf')
            # Archived CNS commands for bonded then full isolated minimization.
            recipe = ARCHIVE / 'new_shapes/candidate_01/shape3/staged_relax.inp'
            code = recipe.read_text().rsplit('stop', 1)[0]
            Engine(dest, dest).run('staged_relax', code)
            residues = ex.residues(dest / 'relaxed.pdb')
            geo = ex.geometry(residues, seq, True)
            psf = dest / 'peptide.psf'
            topology_atoms = psf_atoms(psf)
            ids = {a['id']: a for a in topology_atoms}
            bonds = MMCIF2Dict(psf)
            cn = 0
            for u, v in zip(bonds['_cns_mtf_bond.id[1]'], bonds['_cns_mtf_bond.id[2]']):
                if u not in ids or v not in ids:
                    continue
                a, b = ids[u], ids[v]
                if a['residue_id'] != b['residue_id'] and {a['atom_name'], b['atom_name']} == {'C', 'N'}:
                    cn += 1
            charge = sum(float(a['charge']) for a in topology_atoms)
            assert cn == len(seq)-1 and abs(charge-seq.count('R')) < .01
            assert geo['passed'] and all(n in residues[0] for n in ('HT1','HT2','HT3'))
            assert all('HE2' in r and 'HD1' not in r for r in residues if r.resname == 'HIS')
            dump(dest / 'audit.json', dict(sequence=seq, geometry=geo, peptide_bonds=cn, charge=charge))


def atom_lines(path):
    return [line for line in path.read_text().splitlines() if line.startswith(('ATOM', 'HETATM'))]


def place():
    receptor = ROOT / 'common/receptor_haddock.pdb'
    receptor_lines = atom_lines(receptor)
    tree = cKDTree([a.coord for a in atoms(receptor).values() if a.element not in ('H','D')])
    poses = []
    out = ROOT / 'starts'
    out.mkdir()
    for label, sequence in RULE['sequences'].items():
        for shape in range(1, 5):
            dest = ROOT / 'shapes' / label / str(shape)
            path = dest / 'relaxed.pdb'
            lines = atom_lines(path)
            xyz = np.array([[float(line[i:i+8]) for i in (30,38,46)] for line in lines])
            heavy = [not line[12:16].strip().startswith(('H','D')) for line in lines]
            ca = np.array([r['CA'].coord for r in ex.residues(path)])
            center = ca.mean(0)
            axis = np.linalg.svd(ca-center, full_matrices=False)[2]
            if np.dot(axis[0],ca[-1]-ca[0]) < 0:
                axis[0] *= -1
            axis[2] = np.cross(axis[0],axis[1])
            local = (xyz-center) @ axis.T
            psf = dest / 'chainB.psf'
            psf.write_text(re.sub(r"(?m)^(\s*\d+\s+)'A'(\s+'\d+'\s+)", r"\1'B'\2", (dest/'peptide.psf').read_text()))
            for reg in ex.read(ARCHIVE / 'regions.json'):
                n = np.array(reg['outward_normal'])
                t = np.cross(n, [1.,0,0] if abs(n[0])<.8 else [0.,1,0])
                t /= np.linalg.norm(t)
                basis = np.array([t,np.cross(n,t),n])
                for rot, (yaw, roll) in enumerate(RULE['rotation_yaw_roll']):
                    turn = Rotation.from_euler('x',roll,degrees=True).as_matrix().T @ Rotation.from_euler('z',yaw,degrees=True).as_matrix().T
                    placed = local @ turn @ basis + reg['center']
                    for step in range(321):
                        final = placed + .25*step*n
                        if tree.query(final[heavy])[0].min() >= 2.6:
                            break
                    else:
                        raise ValueError('No clash-free placement')
                    job = f'{label}_s{shape}_{reg["name"]}_r{rot}'
                    pdb = out / (job+'.pdb')
                    ligand = []
                    for line, coord in zip(lines,final):
                        line = line.ljust(80)
                        ligand.append(moved_line(line[:21]+'B'+line[22:72]+'B   '+line[76:],coord))
                    pdb.write_text('\n'.join(receptor_lines+ligand+['END','']))
                    poses.append(dict(job=job,label=label,sequence=sequence,shape=shape,region=reg['name'],
                                      path=str(pdb),sha256=sha(pdb),psf=str(psf),psf_sha256=sha(psf)))
    dump(ROOT / 'poses.json',poses)


def dock(pose):
    ex.ROOT = ROOT
    assert sha(Path(pose['path'])) == pose['sha256'] and sha(Path(pose['psf'])) == pose['psf_sha256']
    row = ex.run_case(pose, time.monotonic()+200)
    reference = atoms(ROOT/'common/receptor_haddock.pdb')
    mapping = {r['new_number']:r for r in ex.read(ex.REF/'inputs/input_manifest.json')['receptor_residues']}
    metrics = old.measure(row, reference, mapping)
    dump(ROOT/'jobs'/pose['job']/'metrics.json', metrics)
    return pose['job']


def summarize():
    summaries = {}
    for label in RULE['sequences']:
        rows = [ex.read(p) for p in sorted((ROOT/'jobs').glob(label+'_s*/metrics.json'))]
        shapes = []
        coords = {}
        for r in rows:
            chain = atoms(Path(r['output']))
            coords[r['job']] = np.array([chain['B',i,n].coord for i in range(1,8) for n in ('N','CA','C','O')])
        for s in range(1,5):
            valid = [r for r in rows if r['shape']==s and r['contact_qualified']]
            best = min(valid,key=lambda r:(r['score'],r['job'])) if valid else None
            shapes.append({k:best[k] for k in ('job','score','region')} if best else None)
        clusters = [c for reg in old.REGIONS for c in old.cluster_region([r for r in rows if r['region']==reg],coords)]
        summaries[label] = dict(completed=len(rows),qualified=sum(r['contact_qualified'] for r in rows),
                                shape_winners=shapes,robust=any(c['robustness_flag'] for c in clusters),
                                score=float(np.median([r['score'] for r in shapes])) if len(rows)==48 and all(shapes) else None)
    dump(ROOT/'summary.json',summaries)
    print(json.dumps(summaries),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('freeze','prepare','run','summarize'))
    args = parser.parse_args()
    if args.stage == 'freeze':
        freeze()
    else:
        assert all(sha(Path(p))==h for p,h in ex.read(ROOT/'frozen.json').items())
        if args.stage == 'prepare':
            with ProcessPoolExecutor(4) as pool:
                list(pool.map(prepare_control,RULE['sequences'].items()))
            place()
        elif args.stage == 'run':
            poses = ex.read(ROOT/'poses.json')
            assert len(poses)==len(set(p['job'] for p in poses))==48*len(RULE['sequences'])
            with ProcessPoolExecutor(10) as pool:
                for i, job in enumerate(pool.map(dock,poses),1):
                    if i%24==0:
                        print(i,job,flush=True)
        else:
            summarize()
