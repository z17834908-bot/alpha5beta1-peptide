"""Terminal-chemistry sensitivity for the two prespecified WT/loss comparisons."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os
import shutil
import tempfile

import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBIO
from Bio.PDB.PICIO import read_PIC_seq
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

import challenge_a5b1_vi_controls as base
from challenge_a5b1_vi_controls import ex, old, atoms, sha, dump, Engine

FREE = base.ROOT
ROOT = FREE.parent / 'a5b1-vi-capped-20261120-v2'
LABELS = ('WT','H46A','R48A')
UNPATCHED_GEOMETRY = ex.geometry
UNFILTERED_RESIDUES = ex.residues


def check_geometry(residues, seq, require_terminal=True):
    """Validate the seven peptide residues, both caps, and clashes involving caps."""
    assert [residues[0].resname,residues[-1].resname] == ['ACE','CTN']
    aa = residues[1:-1]
    result = UNPATCHED_GEOMETRY(aa,seq,False)
    ac, am = residues[0], residues[-1]
    cap_dist = [float(ac['C']-aa[0]['N']),float(aa[-1]['C']-am['N'])]
    heavy = lambda r: [a for a in r if a.element not in ('H','D')]
    cap_checks = dict(
        methyl={a.name for a in ac} == {'CA','C','O'},
        amide={a.name for a in am} == {'N','H1','H2'},
        neutral_ends=not any(a in aa[0] for a in ('HT1','HT2','HT3')) and 'OXT' not in aa[-1],
        cap_CN=all(1.15<d<1.55 for d in cap_dist),
        cap_clash_free=all(cdist([a.coord for a in heavy(residues[i])],
                                 [a.coord for a in heavy(residues[j])]).min() >= 1.6
                           for i in (0,len(residues)-1) for j in range(len(residues)) if abs(i-j)>1))
    result.update(cap_checks=cap_checks,cap_CN_A=cap_dist,passed=result['passed'] and all(cap_checks.values()))
    return result


def cap_ensemble(label, seq, case):
    ensemble = []
    for s, angles in enumerate(base.RULE['phi_psi_degrees'],1):
        structure = read_PIC_seq(SeqRecord(Seq('G'+seq+'G'),id=label),chain='B')
        chain = structure[0]['B']
        for position, r in enumerate(chain):
            phi, psi = angles
            if s == 2:
                phi, psi = base.RULE['shape2_override_by_1based_position'].get(str(position),angles)
            if position:
                r.internal_coord.set_angle('phi',phi)
                r.internal_coord.set_angle('omg',180.)
            if position < 8:
                r.internal_coord.set_angle('psi',psi)
        chain.internal_to_atom_coordinates()
        io = PDBIO()
        io.set_structure(structure)
        p = case/f'seed{s}.pdb'
        io.save(str(p))
        lines = []
        for line in base.atom_lines(p):
            resnum = int(line[22:26])
            if resnum in (1,9):
                name, allowed = ('ACE',('CA','C','O')) if resnum==1 else ('CTN',('N',))
                if line[12:16].strip() not in allowed:
                    continue
                line = line[:17]+name+line[20:]
            lines.append(line)
        ensemble.extend([f'MODEL     {s:4d}',*lines,'ENDMDL'])
    return '\n'.join(ensemble+['END',''])


def capped_topology(label):
    seq = base.RULE['sequences'][label]
    case = ROOT/'shapes'/label
    case.mkdir(parents=True)
    exe = ex.BASE/'peptide_envs/haddock3-py311/bin/haddock3'
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (case/'peptide.pdb').write_text(cap_ensemble(label,seq,case))
        cfg = (FREE/'shapes'/label/'workflow.cfg').read_text().replace('=true','=false')
        # Shift histidine numbers one place for explicit ACE.
        if 'H' in seq:
            cfg = cfg.replace('hise_1=2','hise_1=3')
        (case/'workflow.cfg').write_text(cfg)
        for name in ('peptide.pdb','workflow.cfg'):
            shutil.copyfile(case/name,work/name)
        ex.supervise([str(exe),'workflow.cfg'],work,case,300,
                     env=dict(os.environ,PATH=str(exe.parent)+os.pathsep+os.environ['PATH']))
        for s in range(1,5):
            dest = case/str(s)
            dest.mkdir()
            top = work/'run/0_topoaa'/f'peptide_{s}_haddock.pdb'
            shutil.copyfile(top,dest/'peptide.pdb')
            psf = dest/'peptide.psf'
            shutil.copyfile(top.with_suffix('.psf'),psf)
            Engine(dest,dest).run('staged_relax',(FREE/'shapes'/label/str(s)/'staged_relax.inp').read_text().rsplit('stop',1)[0])
            rs = ex.residues(dest/'relaxed.pdb')
            geo = check_geometry(rs,seq)
            records = base.psf_atoms(psf)
            assert [(r['atom_name'],r['chemical_type']) for r in records if r['residue_name']=='ACE' and r['atom_name']=='CA'] == [('CA','CH3E')]
            ids = {a['id']:a for a in records}
            bonds = base.MMCIF2Dict(psf)
            links = set()
            for u,v in zip(bonds['_cns_mtf_bond.id[1]'],bonds['_cns_mtf_bond.id[2]']):
                if u in ids and v in ids:
                    a,b = sorted((ids[u],ids[v]),key=lambda r:int(r['residue_id']))
                    if a['residue_id']!=b['residue_id']:
                        links.add((int(a['residue_id']),a['atom_name'],int(b['residue_id']),b['atom_name']))
            assert links == {(i,'C',i+1,'N') for i in range(1,9)}
            charge = sum(float(a['charge']) for a in records)
            assert abs(charge-seq.count('R')) < .01
            assert all('HE2' in r and 'HD1' not in r for r in rs if r.resname=='HIS')
            dump(dest/'audit.json',dict(geometry=geo,links=sorted(links),charge=charge))
            if not geo['passed']:
                raise ValueError(f'Capped geometry failed at {label} shape {s}')


def configure():
    base.ROOT = ROOT
    base.RULE = dict(base.RULE,sequences={k:base.RULE['sequences'][k] for k in LABELS})


def prepare():
    for label in LABELS:
        capped_topology(label)
    # Placement uses the seven C-alpha coordinates for orientation, all cap heavy
    # atoms for clash avoidance, and the entire capped ligand for output.
    ex.residues = lambda p: UNFILTERED_RESIDUES(p)[1:-1]
    try:
        base.place()
    finally:
        ex.residues = UNFILTERED_RESIDUES


def dock(p):
    configure()
    ex.geometry = check_geometry
    return base.dock(p)


def freeze():
    ROOT.mkdir(exist_ok=False)
    common = ROOT/'common'
    common.mkdir()
    shutil.copyfile(FREE/'common/receptor_haddock.pdb',common/'receptor_haddock.pdb')
    shutil.copyfile(FREE/'common/receptor_haddock.psf',common/'receptor_haddock.psf')
    template = (FREE/'common/candidate.inp').read_text()
    for selector in ('seg_end_2_1','fle_end_1'):
        before = 'eval ($'+selector+'=7)'
        assert template.count(before)==1
        template = template.replace(before,'eval ($'+selector+'=9)')
    (common/'candidate.inp').write_text(template)
    dump(ROOT/'protocol.json',dict(parent=sha(FREE/'protocol.json'),reference='10.1007/s10456-021-09800-x, Peptide synthesis; 2025 assay lot caps unreported',
         labels=LABELS,chemistry='Ac-[seven L amino acids]-NH2, neutral HISE, explicit ACE/CTN',
         criteria='Same four shape median, scoring, sampling, quality checks. Caps count as ligand contacts; additionally verify cap bonds, atoms, clashes and topology. Compare WT with H46A and R48A only. Do not replace the free-ends results.',
         reason='Same-team peptide methods used both caps; chemistry sensitivity specified before inspecting free score results.'))
    inputs = [Path(__file__),Path(base.__file__),ROOT/'protocol.json',*common.iterdir(),
              *(FREE/'shapes'/label/str(s)/'staged_relax.inp' for label in LABELS for s in range(1,5)),
              *(FREE/'shapes'/label/'workflow.cfg' for label in LABELS)]
    dump(ROOT/'frozen.json',{str(p):sha(p) for p in inputs})


if __name__=='__main__':
    import sys
    configure()
    stage = sys.argv[1]
    if stage=='freeze':
        freeze()
    else:
        for manifest in (FREE/'frozen.json',ROOT/'frozen.json'):
            assert all(sha(Path(p))==h for p,h in ex.read(manifest).items())
        if stage=='prepare':
            prepare()
        elif stage=='run':
            poses = ex.read(ROOT/'poses.json')
            assert len(poses)==len(set(p['job'] for p in poses))==144
            with ProcessPoolExecutor(6) as pool:
                for i,job in enumerate(pool.map(dock,poses),1):
                    if i%24==0:
                        print(i,job,flush=True)
        else:
            raise ValueError(stage)
