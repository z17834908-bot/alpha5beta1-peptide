"""Finite, explicitly exploratory docking of the nine retained non-RGD peptides.

Run with the existing WSL HADDOCK Python. Does not change reference gates or inputs.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
import time

import numpy as np
from Bio.PDB import PDBParser, PDBIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.vectors import calc_dihedral
from Bio.SeqUtils import seq1
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from haddock.core.defaults import cns_exec
from audit_a5b1_restraint_metal import dump, sha, psf_atoms, moved_line, energy_header, Engine
from audit_a5b1_haddock_native import atoms, fit
from a5b1_reference_ranking_check import supervise, score_reproduction

BASE = Path('/mnt/e/生物信息学')
REPO = BASE / 'Script'
ROOT = BASE / 'peptide_runs/a5b1-candidate-explore-20261117'
REF = BASE / 'peptide_runs/a5b1-4WK2-ranking-20261115'
MANIFEST = REPO / 'docs/a5b1_candidate_handoff_manifest_20261117.json'
PRESERVE = BASE / 'peptide_runs/a5b1-healthcheck-preserve-20261114/preservation_hashes.json'
HEAVY = dict(zip('ARNDCQEGHILKMFPSTWYV', [
    'CB','CB CG CD NE CZ NH1 NH2','CB CG OD1 ND2','CB CG OD1 OD2','CB SG',
    'CB CG CD OE1 NE2','CB CG CD OE1 OE2','','CB CG ND1 CD2 CE1 NE2',
    'CB CG1 CG2 CD1','CB CG CD1 CD2','CB CG CD CE NZ','CB CG SD CE',
    'CB CG CD1 CD2 CE1 CE2 CZ','CB CG CD','CB OG','CB OG1 CG2',
    'CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2','CB CG CD1 CD2 CE1 CE2 CZ OH','CB CG1 CG2']))


def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))


def local(p):
    return Path(p.replace('E:/', '/mnt/e/'))


def residues(p):
    return list(PDBParser(QUIET=True).get_structure('p', str(p)).get_residues())


def geometry(rs, sequence, require_terminal=False):
    actual = ''.join(seq1(r.resname, custom_map={'HSD':'H','HSE':'H'}) for r in rs)
    missing, extra = [], []
    xyz, indices = [], []
    for i, (r, s) in enumerate(zip(rs, sequence)):
        wanted = set(('N CA C O ' + HEAVY[s]).split())
        if require_terminal and i == len(sequence)-1:
            wanted.add('OXT')
        present = {a.name for a in r if a.element not in ('H','D')}
        missing.extend((i+1,n) for n in sorted(wanted-present))
        extra.extend((i+1,n) for n in sorted(present-wanted-{'OXT'}))
        for a in r:
            if a.element not in ('H','D'):
                xyz.append(a.coord); indices.append(i)
    if any(n in ('N','CA','C','CB') for _, n in missing):
        return dict(passed=False, sequence=actual, missing=missing, extra=extra)
    xyz = np.asarray(xyz)
    cn = [float(np.linalg.norm(a['C'].coord-b['N'].coord)) for a,b in zip(rs,rs[1:])]
    omega = [float(np.degrees(calc_dihedral(a['CA'].get_vector(),a['C'].get_vector(),b['N'].get_vector(),b['CA'].get_vector()))) for a,b in zip(rs,rs[1:])]
    volumes = [float(np.linalg.det(np.stack([r['N'].coord-r['CA'].coord,r['C'].coord-r['CA'].coord,r['CB'].coord-r['CA'].coord]))) for r in rs if 'CB' in r]
    dist = np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)
    np.fill_diagonal(dist,np.inf)
    nonadj = np.abs(np.asarray(indices)[:,None]-np.asarray(indices)[None,:]) > 1
    clash = int(np.sum(np.triu((dist<1.6)&nonadj,1)))
    pro = [float(np.linalg.norm(r['N'].coord-r['CD'].coord)) for r in rs if r.resname=='PRO']
    checks = dict(sequence=actual==sequence, count=len(rs)==len(sequence), atoms=not missing and not extra,
        finite=bool(np.isfinite(xyz).all()), L=all(v>0 for v in volumes),
        peptide_bonds=all(1.15<d<1.55 for d in cn), trans=all(abs(o)>145 for o in omega),
        no_severe_internal_clash=clash==0 and float(dist.min())>.95,
        pro_ring=all(1.2<d<1.7 for d in pro))
    return dict(passed=all(checks.values()),checks=checks,sequence=actual,missing=missing,extra=extra,
        peptide_CN_A=cn,omega_degrees=omega,chirality_volumes=volumes,internal_nonadjacent_clashes=clash,
        minimum_heavy_distance_A=float(dist.min()),terminal_OXT_present='OXT' in rs[-1])


def preserved():
    return [dict(file=r['file'],matches=sha(Path(r['file']))==r['sha256']) for r in read(PRESERVE)]


def audit():
    ROOT.mkdir(exist_ok=True)
    if (ROOT/'input_audit.json').exists():raise ValueError('Audit already exists')
    manifest=read(MANIFEST)
    reports=[]
    for c in manifest['candidates']:
        shapes=[]
        for h in c['historical_chains']:
            p=local(h['peptide_path']); rs=residues(p)
            shapes.append(dict(seed=h['seed_label'],path=str(p),hash_matches=sha(p)==h['peptide_sha256'],
                original_hash_matches=sha(local(h['original_prediction_path']))==h['original_prediction_sha256_at_preservation'],
                **geometry(rs,c['sequence'])))
        a,b=[np.array([r['CA'].coord for r in residues(local(h['peptide_path']))]) for h in c['historical_chains']]
        rms=fit(a,b)[2]
        reports.append(dict(index=c['inventory_index_not_rank'],candidate_id=c['candidate_id'],sequence=c['sequence'],
            history=shapes,aligned_two_shape_CA_RMSD_A=rms))
    m=read(REF/'inputs/input_manifest.json')
    records=m['receptor_residues']
    rec_audit=dict(protein_count=sum(r['polymer'] for r in records),
        sugars=dict(Counter(r['new_name'] for r in records if r['new_name'] in ('NAG','BMA','MAN'))),
        ions=dict(Counter(r['new_name'] for r in records if r['new_name'] in ('MG2','CA2'))),
        ranges={ch:[min(r['native_number'] for r in records if r['polymer'] and r['native_chain']==ch),
                    max(r['native_number'] for r in records if r['polymer'] and r['native_chain']==ch)] for ch in ('A','B')},
        archived_topology_audit_passed=read(REF/'topology_job/audit.json')['passed'])
    dump(ROOT/'input_audit.json',dict(candidates=reports,preservation=preserved(),receptor=rec_audit))
    print(json.dumps(dict(receptor=rec_audit,candidates=[dict(index=r['index'],rmsd=r['aligned_two_shape_CA_RMSD_A'],
        shapes=[dict(passed=h['passed'],checks=h.get('checks'),missing=h['missing']) for h in r['history']]) for r in reports]),ensure_ascii=False),flush=True)


def freeze():
    if (ROOT/'protocol.json').exists():
        raise ValueError('Already frozen')
    audit=read(ROOT/'input_audit.json')
    if not all(r['matches'] for r in audit['preservation']):
        raise ValueError('Preservation mismatch')
    if not all(h['checks']['sequence'] and h['checks']['atoms'] and h['checks']['L'] and h['hash_matches'] and h['original_hash_matches'] for c in audit['candidates'] for h in c['history']):
        raise ValueError('History identity failure')
    protocol=dict(scope='exploratory_only_not_validated_affinity_or_Gal3_function',
        chemistry=dict(assumption=True,stereochemistry='standard L; Gly achiral',form='linear',Cys='reduced SH; no S-S bonds',
            N_terminus='NH3+',C_terminus='COO-',Asp_Glu='negative',Lys_Arg='positive',His='neutral NE2-protonated HISE',
            pH='nominal near-neutral model, not a pKa calculation'),
        receptor='4WK2 archived alpha5beta1 head, same PSF/PDB with glycans and 6Ca+1Mg; fixed coordinates',
        region_rule='alpha5 and beta1: most outward glycan-linked ASN ND2 in each chain; third: alpha5 D227 CA as intersubunit head landmark; no ligand contact restraint',
        historical_shapes_per_candidate=2,regions=3,rotations_per_shape_region=2,rotation_degrees=[0,90],
        uniform_input_repair='all 18 historical copies: sequence-specific topology then 2000-step isolated-peptide CNS minimization, including covalent geometry; reject if any shape fails; no score-based extra repair',
        starts_per_candidate=12,total_starts=108,placement='principal peptide axis tangent to surface; radial translation until all heavy atoms >=2.6 A from receptor; same grid 0..80 A step .25 for all',
        local_minimization_steps_per_stage=500,local_stages=2,MD_steps=0,workers=4,job_timeout_seconds=180,batch_deadline_seconds=7200,
        scoring='HADDOCK EM: vdw + 0.2*elec + desolv; air=0; ascending score, then job ID',
        no_score_prescreen=True,no_RGD_topology_or_restraints=True,automatic_ion_restraints=False,
        selection='all outputs retained; raw top1 and geometry-qualified top1 separately; qualified: sequence/atoms/L/trans/CN/no intra clash; receptor max shift <=.003 A; inter-heavy min >=1.6 A; >=3 protein residue pairs within 5 A',
        convergence='compare two historical shape winners by receptor-frame backbone RMSD and contact Jaccard; not independent repeats',
        stopping='fixed 108 starts only; failed jobs archived without automatic rerun; no extensions based on scores',
        mechanism_source='https://www.nature.com/articles/s41467-025-62320-w',
        original_design_source=str(BASE/'α5β1_PepMLM_重要代码_20261112/records/decision_freeze_20261112.md'),
        frozen_at_UTC=datetime.now(timezone.utc).isoformat())
    dump(ROOT/'protocol.json',protocol)
    shutil.copyfile(ROOT/'protocol.json',REPO/'config/a5b1_candidate_explore_protocol_20261117.json')
    files=[MANIFEST,PRESERVE,REPO/'config/a5b1_retained_candidates_20261114.fasta',
        REPO/'config/a5b1_screening_gate_20261114.json',REF/'inputs/input_manifest.json',
        REF/'topology_job/run/0_topoaa/receptor_haddock.pdb',REF/'topology_job/run/0_topoaa/receptor_haddock.psf',
        BASE/'peptide_runs/a5b1-relax-before-rank-20261117/summary.json',Path(__file__)]
    dump(ROOT/'frozen_sources.json',dict(protocol_sha256=sha(ROOT/'protocol.json'),files={str(p):sha(p) for p in files}))


def topology(c):
    idx=c['inventory_index_not_rank']; case=ROOT/'topology'/f'candidate_{idx:02}'
    case.mkdir(parents=True,exist_ok=False)
    scratch=Path(tempfile.mkdtemp(prefix='a5cand_top_'))
    lines=[]
    for model,h in enumerate(c['historical_chains'],1):
        lines.append(f'MODEL     {model:4d}')
        rs=residues(local(h['peptide_path']))
        for i,r in enumerate(rs,1):
            r.id=(' ',i,' ')
        # The original isolated peptide is chain B; never use its old placement.
        io=PDBIO();io.set_structure(rs[0].get_parent());io.save(str(scratch/f'shape{model}.pdb'))
        lines.extend(x for x in (scratch/f'shape{model}.pdb').read_text().splitlines() if x.startswith('ATOM'))
        lines.append('ENDMDL')
    (scratch/'peptide.pdb').write_text('\n'.join(lines)+'\nEND\n')
    his=[i+1 for i,s in enumerate(c['sequence']) if s=='H']
    cfg='run_dir="run"\nmode="local"\nncores=1\npostprocess=false\nclean=false\nmolecules=["peptide.pdb"]\n[topoaa]\nautohis=false\ndisulphide_dist=0.0\n[topoaa.mol1]\ncharged_nter=true\ncharged_cter=true\n'
    cfg+=f'nhise={len(his)}\n'+''.join(f'hise_{i}={n}\n' for i,n in enumerate(his,1))
    (scratch/'workflow.cfg').write_text(cfg)
    shutil.copyfile(scratch/'peptide.pdb',case/'peptide_input.pdb')
    shutil.copyfile(scratch/'workflow.cfg',case/'workflow.cfg')
    exe=BASE/'peptide_envs/haddock3-py311/bin/haddock3'
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PATH=str(exe.parent)+os.pathsep+os.environ['PATH'])
    try:
        supervise([str(exe),'workflow.cfg'],scratch,case,300,env=env)
    finally:
        if (scratch/'run').exists():shutil.copytree(scratch/'run',case/'run')
    outputs=sorted((case/'run/0_topoaa').glob('peptide_*_haddock.pdb'))
    if len(outputs)!=2:raise ValueError('Need exactly two sequence-specific topologies')
    audits=[]
    for p in outputs:
        rows=psf_atoms(p.with_suffix('.psf')); ids={r['id']:r for r in rows}
        d=MMCIF2Dict(p.with_suffix('.psf'))
        bonds=[(ids[a],ids[b]) for a,b in zip(d['_cns_mtf_bond.id[1]'],d['_cns_mtf_bond.id[2]']) if a in ids and b in ids]
        ss=sum(a['atom_name']==b['atom_name']=='SG' for a,b in bonds)
        cn=sum(a['residue_id']!=b['residue_id'] and {a['atom_name'],b['atom_name']}=={'C','N'} for a,b in bonds)
        expected_charge=c['sequence'].count('R')+c['sequence'].count('K')-c['sequence'].count('D')-c['sequence'].count('E')
        charge=sum(float(r['charge']) for r in rows)
        # Same isolated-peptide relaxation for every historical shape, before receptor placement.
        repair=case/(p.stem+'_repair');repair.mkdir()
        work=Path(tempfile.mkdtemp(prefix='a5cand_repair_'))
        shutil.copyfile(p,work/'peptide.pdb');shutil.copyfile(p.with_suffix('.psf'),work/'peptide.psf')
        code=('structure @@peptide.psf end\nevaluate ($ligand_param_fname="")\n@MODULE:read_param.cns\n'
              'coor @@peptide.pdb\nparameter nbonds eps=1.0 rdie shift switch end end\n'
              'flags exclude * include bond angle impr dihe vdw elec end\n'
              'minimize powell nstep=2000 drop=0.001 nprint=100 end\n'
              'write coordinates output=relaxed.pdb end\n')
        Engine(work,repair).run('isolated_relax',code)
        relaxed=repair/'relaxed.pdb';shutil.copyfile(work/'relaxed.pdb',relaxed)
        shutil.copyfile(p.with_suffix('.psf'),relaxed.with_suffix('.psf'))
        before=residues(p);rs=residues(relaxed); geo=geometry(rs,c['sequence'],True)
        rms=fit([r['CA'].coord for r in before],[r['CA'].coord for r in rs])[2]
        terminals=all(n in rs[0] for n in ('HT1','HT2','HT3')) and 'OXT' in rs[-1]
        cysteine=all('HG' in r for r in rs if r.resname=='CYS')
        histidine=all('HE2' in r and 'HD1' not in r for r in rs if r.resname=='HIS')
        ok=geo['passed'] and ss==0 and cn==14 and abs(charge-expected_charge)<.01 and terminals and cysteine and histidine
        audits.append(dict(pdb=str(relaxed),sha256=sha(relaxed),psf_sha256=sha(relaxed.with_suffix('.psf')),geometry=geo,repair_CA_RMSD_A=rms,
            disulfides=ss,peptide_bonds=cn,charge=charge,expected_charge=expected_charge,terminals=terminals,
            reduced_Cys=cysteine,neutral_HISE=histidine,passed=ok))
    dump(case/'audit.json',audits)
    if not all(a['passed'] for a in audits):raise ValueError(f'Topology audit failed: {idx}')
    return dict(index=idx,outputs=audits)


def make_input():
    src=BASE/'peptide_runs/a5b1-relax-before-rank-20261117/common/source_zero_MD.inp'
    text=src.read_text().replace('native_start.pdb','start.pdb').replace('peptide_ensemble_1_haddock.psf','peptide_haddock.psf')
    values=dict(ambig_fname='""',unambig_fname='""',hbond_fname='""',nemsteps=500,seg_end_2_1=15,fle_end_1=15)
    for k,v in values.items():
        text,n=re.subn(r'(?m)^eval \(\$'+k+r'=[^\n]+\)$',f'eval (${k}={v})',text)
        if n<1:raise ValueError(k)
    text=text.replace('@MODULE:restrain-ions.cns','! Disabled automatic ion restraints for non-RGD candidates')
    text=text.replace('@MODULE:covalions.cns','! Disabled automatic ion bonds for non-RGD candidates')
    # Fix all receptor atoms, including sugars, ions and hydrogens in both complex minimizations.
    text=re.sub(r'(?m)^fix sele=\(\(attr store5[^\n]+$', 'fix sele=(segid A) end',text)
    if text.count('fix sele=(segid A) end')!=2:raise ValueError('Need two fixed-receptor stages')
    if 'site_prior.tbl' in text or 'metal_lower_bounds.tbl' in text or 'receptor_internal.tbl' in text:raise ValueError('Reference restraint leaked')
    return text


def generate():
    if not all(a['passed'] for p in (ROOT/'topology').glob('*/audit.json') for a in read(p)):
        raise ValueError('Every prepared shape must pass before start generation')
    common=ROOT/'common';common.mkdir(exist_ok=False)
    receptor=REF/'topology_job/run/0_topoaa/receptor_haddock.pdb'
    shutil.copyfile(receptor,common/'receptor_haddock.pdb')
    shutil.copyfile(receptor.with_suffix('.psf'),common/'receptor_haddock.psf')
    (common/'candidate.inp').write_text(make_input())
    records=read(REF/'inputs/input_manifest.json')['receptor_residues']
    recatoms=atoms(receptor); heavy=[a for a in recatoms.values() if a.element not in ('H','D')]
    xyz=np.array([a.coord for a in heavy]); center=xyz.mean(0); tree=cKDTree(xyz)
    links=read(REF/'inputs/input_manifest.json')['glycosidic_bonds']
    linked={e['residue'] for pair in links for e in pair if e['atom']=='ND2'}
    regions=[]
    for ch,label in [('A','alpha5_glycan'),('B','beta1_glycan')]:
        eligible=[r for r in records if r['polymer'] and r['native_chain']==ch and r['new_number'] in linked]
        r=max(eligible,key=lambda r:np.linalg.norm(np.array(r['atoms']['ND2'])-center))
        point=np.array(r['atoms']['ND2'])
        regions.append(dict(name=label,center=point.tolist(),source_chain=ch,source_residue=r['native_number'],receptor_residue=r['new_number']))
    r=next(r for r in records if r['polymer'] and r['native_chain']=='A' and r['native_number']==227)
    regions.append(dict(name='head_interface',center=r['atoms']['CA'],source_chain='A',source_residue=227,receptor_residue=r['new_number']))
    for reg in regions:
        n=np.array(reg['center'])-center;n/=np.linalg.norm(n);reg['outward_normal']=n.tolist()
        reg['nearby_residues']=[dict(native_chain=r['native_chain'],native_number=r['native_number'],new_number=r['new_number'],name=r['new_name']) for r in records
            if min(np.linalg.norm(np.array(v)-np.array(reg['center'])) for v in r['atoms'].values())<12]
    dump(ROOT/'regions.json',regions)
    startdir=ROOT/'starts';startdir.mkdir()
    rec_lines=[l for l in receptor.read_text().splitlines() if l.startswith(('ATOM','HETATM'))]
    poses=[]
    for c in read(MANIFEST)['candidates']:
        idx=c['inventory_index_not_rank']; top=read(ROOT/'topology'/f'candidate_{idx:02}'/'audit.json')
        for shape,t in enumerate(top,1):
            p=Path(t['pdb']); lines=[l for l in p.read_text().splitlines() if l.startswith(('ATOM','HETATM'))]
            a=atoms(p); coords=np.array([list(map(float,[l[30:38],l[38:46],l[46:54]])) for l in lines])
            mask=np.array([not l[12:16].strip().startswith(('H','D')) for l in lines]); ca=np.array([r['CA'].coord for r in residues(p)])
            origin=ca.mean(0);u,s,v=np.linalg.svd(ca-origin,full_matrices=False)
            axes=v.copy()
            if np.dot(axes[0],ca[-1]-ca[0])<0:axes[0]*=-1
            axes[2]=np.cross(axes[0],axes[1]); q=(coords-origin)@axes.T
            for reg in regions:
                n=np.array(reg['outward_normal']);temp=np.array([1.,0,0]) if abs(n[0])<.8 else np.array([0.,1,0])
                tangent=np.cross(n,temp);tangent/=np.linalg.norm(tangent);basis=np.array([tangent,np.cross(n,tangent),n])
                for rot,angle in enumerate((0,90)):
                    placed=q@Rotation.from_euler('z',angle,degrees=True).as_matrix().T@basis
                    for shift in np.arange(0,80.01,.25):
                        final=placed+np.array(reg['center'])+shift*n
                        minimum=float(tree.query(final[mask])[0].min())
                        if minimum>=2.6:break
                    else:raise ValueError('Placement failed')
                    job=f'c{idx:02}_s{shape}_{reg["name"]}_r{rot}'
                    path=startdir/(job+'.pdb')
                    # Normalize topology chain/segment from isolated molecule A to ligand B.
                    ligand=[]
                    for line,x in zip(lines,final):
                        line=line.ljust(80);line=line[:21]+'B'+line[22:72]+'B   '+line[76:]
                        ligand.append(moved_line(line,x))
                    path.write_text('\n'.join(rec_lines+ligand)+'\nEND\n')
                    # Change PSF segment through structured token substitution, not residue identity.
                    psf=Path(t['pdb']).with_suffix('.psf').read_text()
                    psf=re.sub(r"(?m)^(\s*\d+\s+)'A'(\s+'\d+'\s+)",r"\1'B'\2",psf)
                    target=common/f'c{idx:02}_s{shape}.psf'
                    if not target.exists():target.write_text(psf)
                    poses.append(dict(job=job,index=idx,candidate_id=c['candidate_id'],sequence=c['sequence'],shape=shape,region=reg['name'],rotation=angle,
                        path=str(path),sha256=sha(path),psf=str(target),psf_sha256=sha(target),initial_minimum_interheavy_A=minimum,radial_translation_A=float(shift)))
    if len(poses)!=108:raise ValueError('Budget mismatch')
    dump(ROOT/'poses.json',poses)
    shutil.copyfile(Path(__file__),ROOT/'execution_source.py')
    dump(ROOT/'frozen_run.json',dict(protocol_sha256=sha(ROOT/'protocol.json'),poses_sha256=sha(ROOT/'poses.json'),
        execution_source_sha256=sha(Path(__file__)),common={str(p):sha(p) for p in common.iterdir() if p.is_file()},frozen_UTC=datetime.now(timezone.utc).isoformat()))
    print(json.dumps(dict(poses=len(poses),regions=[{k:v for k,v in r.items() if k!='nearby_residues'} for r in regions])),flush=True)


def repair2():
    """Prospectively recorded preparation amendment; no docking scores yet exist."""
    if (ROOT/'batch_started.json').exists():raise ValueError('Cannot amend after docking')
    archive=ROOT/'preparation_v1_superseded';archive.mkdir(exist_ok=False)
    for name in ('protocol.json','frozen_sources.json','frozen_run.json','poses.json','regions.json','common','starts'):
        path=ROOT/name
        assert path.resolve().parent==ROOT.resolve()
        shutil.move(str(path),str(archive/name))
    protocol=read(archive/'protocol.json')
    protocol['uniform_input_repair']='all 18 shapes: archived first repair retained; new repair from topology output with 500 bonded-only steps then 2000 full-forcefield steps; all must pass; no docking scores seen'
    protocol['preparation_amendment_reason']='17/18 passed initial isolated relaxation; c08 shape2 failed; apply the same staged repair to all 18 before any docking, preserve superseded unrun starts'
    protocol['amended_UTC']=datetime.now(timezone.utc).isoformat()
    dump(ROOT/'protocol.json',protocol);shutil.copyfile(ROOT/'protocol.json',REPO/'config/a5b1_candidate_explore_protocol_20261117.json')
    sources=read(archive/'frozen_sources.json');sources['protocol_sha256']=sha(ROOT/'protocol.json');sources['files'][str(Path(__file__))]=sha(Path(__file__))
    dump(ROOT/'frozen_sources.json',sources)
    for c in read(MANIFEST)['candidates']:
        case=ROOT/'topology'/f'candidate_{c["inventory_index_not_rank"]:02}'
        old=read(case/'audit.json');shutil.copyfile(case/'audit.json',case/'audit_v1.json');updated=[]
        for i,record in enumerate(old,1):
            original=case/'run/0_topoaa'/f'peptide_{i}_haddock.pdb'
            dest=case/f'peptide_{i}_staged_repair';dest.mkdir()
            work=Path(tempfile.mkdtemp(prefix='a5cand_staged_'))
            shutil.copyfile(original,work/'peptide.pdb');shutil.copyfile(original.with_suffix('.psf'),work/'peptide.psf')
            code=('structure @@peptide.psf end\nevaluate ($ligand_param_fname="")\n@MODULE:read_param.cns\n'
                'coor @@peptide.pdb\nparameter nbonds eps=1.0 rdie shift switch end end\n'
                'flags exclude * include bond angle impr dihe end\nminimize powell nstep=500 drop=0.001 nprint=100 end\n'
                'flags include vdw elec end\nminimize powell nstep=2000 drop=0.001 nprint=100 end\n'
                'write coordinates output=relaxed.pdb end\n')
            Engine(work,dest).run('staged_relax',code)
            out=dest/'relaxed.pdb';shutil.copyfile(work/'relaxed.pdb',out);shutil.copyfile(original.with_suffix('.psf'),out.with_suffix('.psf'))
            geo=geometry(residues(out),c['sequence'],True)
            record.update(pdb=str(out),sha256=sha(out),psf_sha256=sha(out.with_suffix('.psf')),geometry=geo,
                passed=geo['passed'] and record['terminals'] and record['reduced_Cys'] and record['neutral_HISE'] and record['peptide_bonds']==14 and record['disulfides']==0)
            record['repair_CA_RMSD_A']=fit([r['CA'].coord for r in residues(local(c['historical_chains'][i-1]['peptide_path']))],[r['CA'].coord for r in residues(out)])[2]
            updated.append(record)
        dump(case/'audit.json',updated)
        print(json.dumps(dict(index=c['inventory_index_not_rank'],passed=[r['passed'] for r in updated])),flush=True)
    if not all(r['passed'] for p in (ROOT/'topology').glob('*/audit.json') for r in read(p)):raise ValueError('Staged repair failed')


def run_case(p,deadline):
    case=ROOT/'jobs'/p['job']
    if case.exists():
        supervision=read(case/'supervision.json')
        if supervision['returncode'] or supervision['timed_out']:raise ValueError('Archived failure is not rerun')
        return collect_case(p,case)
    case.mkdir(parents=True,exist_ok=False)
    scratch=Path(tempfile.mkdtemp(prefix='a5cand_job_')); stage=scratch/'run/3_flexref';stage.mkdir(parents=True)
    topo=scratch/'run/0_topoaa';topo.mkdir()
    shutil.copyfile(ROOT/'common/receptor_haddock.psf',topo/'receptor_haddock.psf')
    shutil.copyfile(p['psf'],topo/'peptide_haddock.psf')
    shutil.copyfile(p['path'],stage/'start.pdb')
    inp=stage/'flexref_1.inp';shutil.copyfile(ROOT/'common/candidate.inp',inp)
    dump(case/'started.json',dict(pose=p,input_sha256=sha(inp),protocol_sha256=sha(ROOT/'protocol.json'),UTC=datetime.now(timezone.utc).isoformat()))
    try:
        with inp.open() as stdin:
            supervise([str(cns_exec)],stage,case,min(180,max(.1,deadline-time.monotonic())),stdin,Engine(stage,case).env)
    finally:
        shutil.copytree(scratch/'run',case/'run')
    return collect_case(p,case)


def collect_case(p,case):
    log=(case/'stdout.log').read_text()
    if re.search(r'%\S+-(?:ERR|ERROR)|^ENERGY PROBLEM',log,re.M) or 'Program stopped at:' not in log:raise ValueError('CNS log failure')
    output=case/'run/3_flexref/flexref_1.pdb'
    score=energy_header(output)
    if not score_reproduction(output)['passed']:raise ValueError('Score does not reproduce')
    if abs(score['air'])>.001:raise ValueError('Unexpected restraint energy')
    before,after=atoms(Path(p['path'])),atoms(output)
    receptor_keys=[k for k in before if k[0]=='A']
    if set(before)!=set(after):raise ValueError('Output atom inventory differs')
    rot,trans,rms=fit([after[k].coord for k in receptor_keys],[before[k].coord for k in receptor_keys])
    if max(np.linalg.norm(before[k].coord-(after[k].coord@rot+trans)) for k in receptor_keys)>.003:raise ValueError('Fixed receptor deformed')
    # HADDOCK's final principal-axis reorientation is a rigid transform, not receptor motion.
    aligned=case/'aligned_complex.pdb';lines=[]
    for line in output.read_text().splitlines():
        if line.startswith(('ATOM','HETATM')):
            x=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])]);line=moved_line(line,x@rot+trans)
        lines.append(line)
    aligned.write_text('\n'.join(lines)+'\n')
    result=dict(**p,output=str(aligned),output_sha256=sha(aligned),raw_output=str(output),raw_output_sha256=sha(output),
        receptor_alignment_RMSD_A=rms,components=score,score=score['score'])
    dump(case/'result.json',result)
    return result


def run():
    f=read(ROOT/'frozen_run.json')
    assert f['protocol_sha256']==sha(ROOT/'protocol.json') and f['poses_sha256']==sha(ROOT/'poses.json')
    assert f['execution_source_sha256']==sha(Path(__file__))
    assert all(sha(Path(p))==h for p,h in f['common'].items())
    poses=read(ROOT/'poses.json');results=[];errors=[]
    for p in poses:
        assert sha(Path(p['path']))==p['sha256'] and sha(Path(p['psf']))==p['psf_sha256']
    if not (ROOT/'batch_started.json').exists():dump(ROOT/'batch_started.json',dict(UTC=datetime.now(timezone.utc).isoformat(),total=108))
    # Count active execution, not a wall-clock gap between user turns / WSL sessions.
    prior_seconds=sum(read(p)['elapsed_seconds'] for p in (ROOT/'jobs').glob('*/supervision.json'))/4
    deadline=time.monotonic()+max(0,7200-prior_seconds)
    # First counted production job also checks the new interface before dispatching the remaining 107.
    results.append(run_case(poses[0],deadline))
    print(json.dumps(dict(completed=1,failed=0,last=poses[0]['job'])),flush=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures={pool.submit(run_case,p,deadline):p for p in poses[1:]}
        for fu in as_completed(futures):
            p=futures[fu]
            try:results.append(fu.result())
            except Exception as exc:errors.append(dict(job=p['job'],error=str(exc)))
            dump(ROOT/'progress.json',dict(completed=len(results),failed=len(errors),total=108,errors=errors))
            print(json.dumps(dict(completed=len(results),failed=len(errors),last=p['job'])),flush=True)
    dump(ROOT/'results.json',sorted(results,key=lambda r:r['job']))
    dump(ROOT/'failures.json',errors)


def recover_timeout():
    """Explicit recovery of pre-output deadline kills after user's continue request."""
    archive=ROOT/'infrastructure_timeout_attempts';archive.mkdir(exist_ok=False)
    recovered=[]
    for case in sorted((ROOT/'jobs').iterdir()):
        s=read(case/'supervision.json')
        if s['returncode']==0:continue
        assert s['timed_out'] and s['elapsed_seconds']<2 and not (case/'run/3_flexref/flexref_1.pdb').exists()
        assert case.resolve().parent==(ROOT/'jobs').resolve()
        recovered.append(dict(job=case.name,supervision=s))
        shutil.move(str(case),str(archive/case.name))
    for name in ('progress.json','failures.json','results.json','execution_source.py','frozen_run.json'):
        shutil.copyfile(ROOT/name,archive/name)
    dump(ROOT/'timeout_recovery.json',dict(reason='user requested continue after >2h pause; wall deadline incorrectly included idle interval; fixed to active elapsed runtime',
        failed_preoutput_attempts=recovered,completed_first_output_reused=True,scientific_inputs_changed=False,UTC=datetime.now(timezone.utc).isoformat()))
    f=read(ROOT/'frozen_run.json');f['execution_source_sha256']=sha(Path(__file__))
    dump(ROOT/'frozen_run.json',f);shutil.copyfile(Path(__file__),ROOT/'execution_source.py')


def evaluate():
    reference=atoms(ROOT/'common/receptor_haddock.pdb')
    rec={k:a for k,a in reference.items() if a.element not in ('H','D')}
    mapping={r['new_number']:r for r in read(REF/'inputs/input_manifest.json')['receptor_residues']}
    allrows=[]
    for row in read(ROOT/'results.json'):
        output=Path(row['output']);aa=atoms(output)
        lr=[r for r in residues(output) if r.get_parent().id=='B'];geo=geometry(lr,row['sequence'],True)
        la=[(k,a) for k,a in aa.items() if k[0]=='B' and a.element not in ('H','D')]
        rk=list(rec);d=np.linalg.norm(np.array([aa[k].coord for k in rk])[:,None]-np.array([a.coord for k,a in la])[None,:],axis=2)
        pairs=sorted({(rk[i][1],la[j][0][1]) for i,j in np.argwhere(d<=5)})
        protein=[(a,b) for a,b in pairs if mapping[a]['polymer']]
        contacts=[dict(receptor_residue=a,native_chain=mapping[a]['native_chain'],native_number=mapping[a]['native_number'],
            receptor_name=mapping[a]['new_name'],peptide_residue=b,protein=mapping[a]['polymer']) for a,b in pairs]
        shift=max(float(np.linalg.norm(aa[k].coord-a.coord)) for k,a in reference.items())
        minimum=float(d.min());severe=int(np.sum(d<1.6))
        qualified=geo['passed'] and shift<=.003 and severe==0 and len(protein)>=3
        metrics=dict(geometry=geo,context_max_atom_shift_A=shift,minimum_interheavy_A=minimum,severe_interheavy_clashes=severe,
            protein_contact_pairs=len(protein),glycan_contact_pairs=sum(mapping[a]['new_name'] in ('NAG','MAN','BMA') for a,b in pairs),
            contacts=contacts,qualified=qualified)
        dump(output.parent/'metrics.json',metrics)
        allrows.append(dict(**row,**metrics))
    dump(ROOT/'all_metrics.json',allrows)
    reps=ROOT/'representatives';reps.mkdir(exist_ok=True)
    summaries=[]
    for c in read(MANIFEST)['candidates']:
        idx=c['inventory_index_not_rank'];rows=sorted([r for r in allrows if r['index']==idx],key=lambda r:(r['score'],r['job']))
        valid=[r for r in rows if r['qualified']];best=valid[0] if valid else None
        winners=[next((r for r in valid if r['shape']==s),None) for s in (1,2)]
        stability=None
        if all(winners):
            x,y=[atoms(Path(w['output'])) for w in winners]
            keys=[('B',i,n) for i in range(1,16) for n in ('N','CA','C','O')]
            rms=float(np.sqrt(np.mean([np.sum((x[k].coord-y[k].coord)**2) for k in keys])))
            sets=[{(p['receptor_residue'],p['peptide_residue']) for p in w['contacts'] if p['protein']} for w in winners]
            stability=dict(two_shape_winner_receptor_frame_backbone_RMSD_A=rms,contact_Jaccard=len(sets[0]&sets[1])/len(sets[0]|sets[1]),same_region=winners[0]['region']==winners[1]['region'])
        for tag,r in [('raw_top',rows[0] if rows else None),('qualified_top',best)]:
            if r:
                shutil.copyfile(r['output'],reps/f'candidate_{idx:02}_{tag}_complex.pdb')
                lines=[l for l in Path(r['output']).read_text().splitlines() if l.startswith(('ATOM','HETATM')) and l[21]=='B']
                (reps/f'candidate_{idx:02}_{tag}_peptide.pdb').write_text('\n'.join(lines)+'\nEND\n')
        summaries.append(dict(index=idx,candidate_id=c['candidate_id'],sequence=c['sequence'],completed=len(rows),failed=12-len(rows),
            qualified_count=len(valid),raw_top_job=rows[0]['job'] if rows else None,raw_top_score=rows[0]['score'] if rows else None,
            best_job=best['job'] if best else None,best_score=best['score'] if best else None,best_region=best['region'] if best else None,
            best_components=best['components'] if best else None,stability=stability,
            by_region={reg:dict(completed=sum(r['region']==reg for r in rows),qualified=sum(r['region']==reg for r in valid),
                best_score=min([r['score'] for r in valid if r['region']==reg],default=None)) for reg in ('alpha5_glycan','beta1_glycan','head_interface')}))
    complete=len(allrows)==108
    priority=sorted([c for c in summaries if c['best_score'] is not None],key=lambda c:(c['best_score'],c['index'])) if complete else []
    dump(ROOT/'summary.json',dict(exploratory_only=True,validated_method=False,all_108_completed=complete,candidates=summaries,
        exploratory_priority_indices=[c['index'] for c in priority],preservation=preserved(),new_reference_calculations=0))
    with (ROOT/'candidate_comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:
        fields=['index','candidate_id','sequence','completed','failed','qualified_count','best_job','best_score','best_region','raw_top_score']
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows({k:c[k] for k in fields} for c in summaries)
    print(json.dumps(dict(complete=complete,priority=[c['index'] for c in priority],candidates=summaries),ensure_ascii=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['audit','freeze','topology','repair2','generate','run','recover_timeout','evaluate']);args=p.parse_args()
    if args.action=='topology':
        with ThreadPoolExecutor(max_workers=4) as pool:
            for r in pool.map(topology,read(MANIFEST)['candidates']):print(json.dumps(r),flush=True)
    else:globals()[args.action]()
