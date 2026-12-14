"""Paired sensitivity tests for the original nine candidates in the fixed 4WK2 model.

Run with the archived HADDOCK Python under WSL. Prepare ring seeds first with
build_7nxd_cystine_controls.build from the workspace RDKit environment.
"""
import argparse
import os
import random
import shutil
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from Bio.PDB import PDBIO
from Bio.PDB.PICIO import read_PIC_seq
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

import challenge_a5b1_vi_caps as caps
import challenge_a5b1_vi_controls as base
from challenge_a5b1_vi_controls import Engine, MMCIF2Dict, dump, ex, old, psf_atoms, sha

ROOT = old.ROOT.parent / 'a5b1-candidate-diagnostics-20261121'
SEQS = {s['index']: s['sequence'] for s in ex.read(old.ROOT / 'shape_manifest.json')}
MOTIFS = {1: ('RR','KR'), 2: ('RDD',), 3: ('RR',), 4: ('RR','KK'), 5: ('LLL',),
          6: ('DDRK','RK'), 7: ('HH',), 8: ('KR',), 9: ('KRRR',)}
ANGLES = ((-120, 130), (-75, 145), (-60, -40), (-75, 145))
REGION_ROTATIONS = ((45, 0), (225, 180))
FORMS = ('native', 'shuffle', 'capped', 'ring', 'openring')


def shuffled(idx):
    seq = SEQS[idx]
    indices = [j for j in range(1, len(seq)-1) if seq[j] != 'C']
    rng = random.Random(20261121 + idx)
    chars = list(seq)
    for _ in range(1000):
        values = [seq[j] for j in indices]
        rng.shuffle(values)
        for j, aa in zip(indices, values):
            chars[j] = aa
        result = ''.join(chars)
        if not any(m in result for m in (*MOTIFS[idx], 'RGD')) and sum(a!=b for a,b in zip(seq,result)) >= 6:
            return result
    raise ValueError(seq)


def configure(form):
    base.ROOT = ROOT / form
    seqs = {f'{form}{i:02}': shuffled(i) if form == 'shuffle' else s for i,s in SEQS.items()
            if form not in ('ring','openring') or i <= 2}
    base.RULE = dict(base.RULE, sequences=seqs, rotation_yaw_roll=REGION_ROTATIONS)
    return seqs


def initialize(form):
    seqs = configure(form)
    folder = base.ROOT
    common = folder/'common'
    common.mkdir(parents=True)
    for name in ('candidate.inp','receptor_haddock.pdb','receptor_haddock.psf'):
        shutil.copyfile(old.ROOT/'common'/name, common/name)
    if form == 'capped':
        recipe = common/'candidate.inp'
        content = recipe.read_text()
        for field in ('seg_end_2_1', 'fle_end_1'):
            before = f'eval (${field}=15)'
            assert content.count(before)==1
            content = content.replace(before, f'eval (${field}=17)')
        recipe.write_text(content)
    dump(folder/'protocol.json', dict(form=form, sequences=seqs, shape_angles=ANGLES,
         shape2_turn={7:[-60,-30],8:[-90,0]}, all_pro_phi=-60, rotations=REGION_ROTATIONS,
         shapes='Four shared backbone recipes, or four archived ring embeddings paired across ring/openring.',
         eligibility='Archived geometry and contact rules; 4/4 shape winners required for median. Also report protein-only eligibility.',
         comparisons='Native vs one terminal-, Cys-position- and composition-matched shuffle; free vs capped; ring vs reduced using matched cyclic seeds. No shuffle treated as experimentally inactive.',
         clustering='Original complete-link rule per region. Protein contacts, side-chain distances and SASA are descriptive. No inferred affinity, solubility or activity.',
         common={p.name:sha(p) for p in common.iterdir()}, source_sha256=sha(Path(__file__))))


def backbone(seq, label, s, case, capped):
    primary = 'G'+seq+'G' if capped else seq
    structure = read_PIC_seq(SeqRecord(Seq(primary), id=label), chain='B')
    chain = structure[0]['B']
    for j, r in enumerate(chain, 1):
        pos = j - int(capped)
        phi, psi = ANGLES[s-1]
        if s==2:
            phi, psi = {7:(-60,-30),8:(-90,0)}.get(pos,(phi,psi))
        if j>1:
            r.internal_coord.set_angle('phi', -60 if r.resname=='PRO' else phi)
            r.internal_coord.set_angle('omg', 180)
        if j<len(primary):
            r.internal_coord.set_angle('psi', psi)
    chain.internal_to_atom_coordinates()
    io = PDBIO()
    io.set_structure(structure)
    path = case/f'seed{s}.pdb'
    io.save(str(path))
    lines = []
    for line in base.atom_lines(path):
        n = int(line[22:26])
        if capped and n in (1,len(primary)):
            name, keep = ('ACE',{'CA','C','O'}) if n==1 else ('CTN',{'N'})
            if line[12:16].strip() not in keep:
                continue
            line = line[:17]+name+line[20:]
        lines.append(line)
    return lines


def geometry(rs, seq, form):
    result = caps.check_geometry(rs, seq) if form=='capped' else caps.UNPATCHED_GEOMETRY(rs, seq, True)
    if form=='ring':
        sulfurs = [r['SG'] for r in rs if 'SG' in r]
        distance = float(sulfurs[0]-sulfurs[1])
        result['SS_A'] = distance
        result['passed'] = result['passed'] and 1.85 <= distance <= 2.25
    return result


def audit_topology(dest, seq, form):
    rs = ex.residues(dest/'relaxed.pdb')
    geo = geometry(rs,seq,form)
    psf = dest/'peptide.psf'
    atoms = psf_atoms(psf)
    ids = {a['id']:a for a in atoms}
    data = MMCIF2Dict(psf)
    links = set()
    for x,y in zip(data['_cns_mtf_bond.id[1]'],data['_cns_mtf_bond.id[2]']):
        if (x,y)==('-1','-1'):
            continue
        a,b = sorted([ids[x],ids[y]],key=lambda r:int(r['residue_id']))
        if a['residue_id']!=b['residue_id']:
            links.add((int(a['residue_id']),a['atom_name'],int(b['residue_id']),b['atom_name']))
    expected = {(i,'C',i+1,'N') for i in range(1,len(rs))}
    if form=='ring':
        expected.add((2,'SG',14,'SG'))
    charge = sum(float(a['charge']) for a in atoms)
    checks = dict(links=links==expected, charge=abs(charge-(seq.count('R')+seq.count('K')-seq.count('D')-seq.count('E')))<0.01,
                  thiols=all(('HG' in r)==(form!='ring') for r in rs if r.resname=='CYS'),
                  histidines=all('HE2' in r and 'HD1' not in r for r in rs if r.resname=='HIS'))
    if form=='capped':
        checks['acetyl_methyl'] = [(a['chemical_type']) for a in atoms if a['residue_name']=='ACE' and a['atom_name']=='CA']==['CH3E']
    else:
        checks['free_ends'] = all(n in rs[0] for n in ('HT1','HT2','HT3')) and 'OXT' in rs[-1]
    dump(dest/'audit.json',dict(sequence=seq, geometry=geo, checks=checks, charge=charge, links=sorted(links)))
    if not all(checks.values()) or not geo['passed']:
        raise ValueError(f'Isolated geometry or topology failed at {dest}')


def prepare_label(args):
    form,label,seq = args
    case = ROOT/form/'shapes'/label
    case.mkdir(parents=True,exist_ok=True)
    ensemble = []
    for s in range(1,5):
        if form in ('ring','openring'):
            path = ROOT/'ring-seeds'/seq/f'shape{s}.pdb'
            lines = base.atom_lines(path)
        else:
            lines = backbone(seq,label,s,case,form=='capped')
        ensemble.extend([f'MODEL     {s:4d}',*lines,'ENDMDL'])
    (case/'ensemble.pdb').write_text('\n'.join(ensemble+['END','']))
    state = 'false' if form=='capped' else 'true'
    his = [j+int(form=='capped') for j,aa in enumerate(seq,1) if aa=='H']
    cfg = ('run_dir="run"\nmode="local"\nncores=1\npostprocess=false\nclean=false\n'
           'molecules=["peptide.pdb"]\n[topoaa]\nautohis=false\n'
           f'disulphide_dist={3.0 if form=="ring" else 0.0}\n[topoaa.mol1]\ncharged_nter={state}\ncharged_cter={state}\n'
           f'nhise={len(his)}\n'+''.join(f'hise_{j}={n}\n' for j,n in enumerate(his,1)))
    (case/'workflow.cfg').write_text(cfg)
    exe = ex.BASE/'peptide_envs/haddock3-py311/bin/haddock3'
    with tempfile.TemporaryDirectory() as tmp:
        w = Path(tmp)
        shutil.copyfile(case/'ensemble.pdb',w/'peptide.pdb')
        shutil.copyfile(case/'workflow.cfg',w/'workflow.cfg')
        ex.supervise([str(exe),'workflow.cfg'],w,case,300,
                     env=dict(os.environ,PATH=str(exe.parent)+os.pathsep+os.environ['PATH']))
        for s in range(1,5):
            dest = case/str(s)
            dest.mkdir(exist_ok=True)
            top = w/'run/0_topoaa'/f'peptide_{s}_haddock.pdb'
            shutil.copyfile(top,dest/'peptide.pdb')
            shutil.copyfile(top.with_suffix('.psf'),dest/'peptide.psf')
            recipe = old.ROOT/'new_shapes/candidate_01/shape3/staged_relax.inp'
            Engine(dest,dest).run('staged_relax',recipe.read_text().rsplit('stop',1)[0])
            audit_topology(dest,seq,form)


def dock(args):
    form,p = args
    configure(form)
    ex.geometry = lambda rs,seq,require_terminal=True: geometry(rs,seq,form)
    return base.dock(p)


def run(form, workers):
    seqs = configure(form)
    if not (base.ROOT/'protocol.json').is_file():
        initialize(form)
    protocol = ex.read(base.ROOT/'protocol.json')
    assert protocol['sequences']==seqs and protocol['source_sha256']==sha(Path(__file__))
    assert all(sha(base.ROOT/'common'/n)==h for n,h in protocol['common'].items())
    if not (base.ROOT/'poses.json').is_file():
        with ProcessPoolExecutor(min(4,workers)) as pool:
            list(pool.map(prepare_label,[(form,k,v) for k,v in seqs.items()]))
        if form=='capped':
            ex.residues = lambda p: caps.UNFILTERED_RESIDUES(p)[1:-1]
        try:
            base.place()
        finally:
            ex.residues = caps.UNFILTERED_RESIDUES
    poses = ex.read(base.ROOT/'poses.json')
    assert len(poses)==len({p['job'] for p in poses})==24*len(seqs)
    missing = [p for p in poses if not (base.ROOT/'jobs'/p['job']/'metrics.json').is_file()]
    with ProcessPoolExecutor(workers) as pool:
        for i,_ in enumerate(pool.map(dock,[(form,p) for p in missing]),1):
            if i%48==0:
                print(form,i,len(missing),flush=True)
    print(form,len(poses),'done',flush=True)


if __name__=='__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('forms',nargs='+',choices=FORMS)
    cli.add_argument('--workers',type=int,default=10)
    args = cli.parse_args()
    for f in args.forms:
        run(f,args.workers)
