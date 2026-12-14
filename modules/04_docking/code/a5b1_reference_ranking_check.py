"""One prospective 4WK2/GRGDSP transfer check; no candidate calculations.

The protocol is a separate immutable file, frozen before downloading 4WK2.
Preparation reads receptor coordinates only for modelling. Native peptide
coordinates are exported separately and opened for metrics only after ranking.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from decimal import Decimal
import gzip
import heapq
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import tempfile
import time

import numpy as np
import psutil
from Bio.PDB import MMCIFParser, PDBIO
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure
from Bio.PDB.PICIO import read_PIC_seq
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.vectors import calc_dihedral
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from haddock.core.defaults import cns_exec
import haddock

from audit_a5b1_haddock_native import atoms, fit, bond, restore_observed_receptor
from audit_a5b1_restraint_metal import dump, sha, moved_line, psf_atoms, energy_header, Engine
from a5b1_anchor_placement import unit, fibonacci_directions, circle_intersection, row_transform
from a5b1_unknown_start_reference import input_for_phase, relative_ligand_change
from audit_a5b1_conformer_selection import diversity_select
from a5b1_metal_geometry_control import selection
from prepare_a5b1_rebuilt_rules import assert_no_empty_selections
from run_a5b1_native_start_diagnostic import dynamics_steps

EXPECTED_PROTOCOL = 'ed30443e8f202bfe3be015ebeb2f6353753cfb4a46e2be862ff9c1945f10bfb7'
NAMES = ['GLY', 'ARG', 'GLY', 'ASP', 'SER', 'PRO']
HEAVY = ['N CA C O', 'N CA C O CB CG CD NE CZ NH1 NH2', 'N CA C O',
         'N CA C O CB CG OD1 OD2', 'N CA C O CB OG', 'N CA C O CB CG CD OXT']
OXYGENS = [(1,'O'),(2,'O'),(3,'O'),(4,'O'),(4,'OD1'),(4,'OD2'),(5,'O'),(5,'OG'),(6,'O'),(6,'OXT')]
CORE = [('B',i,n) for i in (2,3,4) for n in ('N','CA','C','O')]
FRAME = [('A',1132,'OG'),('A',1134,'OG'),('A',1229,'OE1')]
WEIGHTS = {'w_vdw':1.,'w_elec':.2,'w_desolv':1.,'w_air':.1,'w_bsa':0.}


def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))


def protocol(root):
    if sha(root/'protocol.json') != EXPECTED_PROTOCOL:
        raise ValueError('Prospective protocol has changed')
    return read(root/'protocol.json')


def save_model(model, path):
    for residue in model.get_residues():
        for atom in list(residue):
            if atom.is_disordered() and hasattr(atom,'child_dict'):
                chosen=max(atom.child_dict.values(),key=lambda x:((x.occupancy or 0),x.altloc=='A')).copy()
                residue.detach_child(atom.id)
                chosen.set_altloc(' ')
                chosen.disordered_flag=0
                residue.add(chosen)
    io = PDBIO()
    io.set_structure(model)
    io.save(str(path))


def heavy_manifest(manifest):
    """Compare heavy atoms while the force field supplies its own hydrogen names."""
    value=json.loads(json.dumps(manifest))
    removed=0
    for row in value['receptor_residues']:
        removed+=sum(name.startswith(('H','D')) for name in row['atoms'])
        row['atoms']={name:xyz for name,xyz in row['atoms'].items() if not name.startswith(('H','D'))}
    value['source_H_D_atoms_excluded_from_coordinate_matching']=removed
    return value


def peptide_audit(path):
    a = atoms(path)
    residues = [a['B',i,'CA'].parent for i in range(1,7)]
    checks = {'sequence': [r.resname for r in residues] == NAMES,
              'complete_heavy_atoms': all(set(s.split()) == {x.name for x in r if x.element not in ('H','D')}
                                          for r,s in zip(residues,HEAVY)),
              'charged_N_terminus': all(x in residues[0] for x in ('HT1','HT2','HT3')),
              'charged_C_terminus': 'OXT' in residues[-1]}
    xyz = np.asarray([x.coord for r in residues for x in r if x.element not in ('H','D')])
    distances = np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)
    np.fill_diagonal(distances,np.inf)
    cn = [float(np.linalg.norm(x['C'].coord-y['N'].coord)) for x,y in zip(residues,residues[1:])]
    omega = [float(np.degrees(calc_dihedral(x['CA'].get_vector(),x['C'].get_vector(),y['N'].get_vector(),y['CA'].get_vector())))
             for x,y in zip(residues,residues[1:])]
    volumes = [float(np.linalg.det(np.stack([r['N'].coord-r['CA'].coord,r['C'].coord-r['CA'].coord,r['CB'].coord-r['CA'].coord])))
               for r in residues if 'CB' in r]
    ring = float(np.linalg.norm(residues[-1]['N'].coord-residues[-1]['CD'].coord))
    checks.update({'finite':bool(np.isfinite(xyz).all()),'CN':all(1.2<x<1.5 for x in cn),
                   'trans':all(abs(x)>150 for x in omega),'L':all(x>0 for x in volumes),
                   'Pro_ring':1.25<ring<1.65,'no_internal_heavy_overlap':bool(distances.min()>.95)})
    return {'checks':checks,'passed':all(checks.values()),'peptide_CN_A':cn,'omega_degrees':omega,
            'chirality_volumes':volumes,'Pro_ring_A':ring}


def build_shapes(destination):
    rng = np.random.default_rng(20261115)
    ensemble = Structure('sequence_only')
    accepted, rejected = [], []
    templates = [(-60,-40),(-120,130),(-75,145)]
    for attempt in range(500):
        s = read_PIC_seq(SeqRecord(Seq('GRGDSP'),id='generated'),chain='B')
        chain = s[0]['B']
        torsions = []
        for i,r in enumerate(chain):
            phi,psi = templates[attempt%3] if attempt<3 else templates[int(rng.integers(3))]
            if attempt>=3:
                phi,psi = phi+rng.normal(0,15),psi+rng.normal(0,15)
                if r.resname=='GLY' and rng.random()<.35:
                    phi,psi=80+rng.normal(0,15),rng.normal(0,40)
            if r.resname=='PRO':
                phi=-60.
            if i:
                r.internal_coord.set_angle('phi',float(phi))
                r.internal_coord.set_angle('omg',180.)
            if i<5:
                r.internal_coord.set_angle('psi',float(psi))
            torsions.append([float(phi),float(psi)])
        chain.internal_to_atom_coordinates()
        xyz = np.asarray([a.coord for a in chain.get_atoms()])
        distances=np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)
        np.fill_diagonal(distances,np.inf)
        rr=list(chain)
        cn=[np.linalg.norm(x['C'].coord-y['N'].coord) for x,y in zip(rr,rr[1:])]
        ring=np.linalg.norm(rr[-1]['CD'].coord-rr[-1]['N'].coord)
        volumes=[np.linalg.det(np.stack([r['N'].coord-r['CA'].coord,r['C'].coord-r['CA'].coord,r['CB'].coord-r['CA'].coord]))
                 for r in rr if 'CB' in r]
        if not (np.isfinite(xyz).all() and distances.min()>.95 and all(1.2<x<1.5 for x in cn)
                and 1.25<ring<1.65 and all(v>0 for v in volumes)):
            rejected.append(attempt)
            continue
        for a in chain.get_atoms():
            a.coord=a.coord-xyz.mean(0)+np.array([200.,200.,200.])
        m=Model(len(accepted)); chain.detach_parent(); m.add(chain); ensemble.add(m)
        accepted.append({'attempt':attempt,'torsions':torsions})
        if len(accepted)==16:
            break
    if len(accepted)!=16:
        raise ValueError('Shape budget exhausted')
    save_model(ensemble,destination)
    return {'accepted':accepted,'rejected_attempts':rejected,'native_coordinates_used':False}


def prepare(root):
    p=protocol(root)
    target=root/'inputs'; target.mkdir(exist_ok=False)
    d=MMCIF2Dict(str(root/'4WK2.cif'))
    model=MMCIFParser(QUIET=True).get_structure('source',root/'4WK2.cif')[0]
    if [''.join(x.split()) for x in d['_entity_poly.pdbx_seq_one_letter_code_can']][-1]!='GRGDSP':
        raise ValueError('Experimental ligand identity differs from frozen protocol')
    fields=[k for k in d if k.startswith('_struct_conn.')]
    connections=[{k.split('.',1)[1]:d[k][i] for k in fields} for i,t in enumerate(d['_struct_conn.conn_type_id']) if t=='covale']
    selected={'A','B'}
    while True:
        expanded=set(selected)
        for row in connections:
            if row['ptnr1_symmetry']==row['ptnr2_symmetry']=='1_555':
                a,b=row['ptnr1_auth_asym_id'],row['ptnr2_auth_asym_id']
                if a in selected or b in selected:
                    expanded.update((a,b))
        if expanded==selected:
            break
        selected=expanded
    if 'C' in selected:
        raise ValueError('Peptide unexpectedly covalently attached')
    receptor=Model(0); chain=Chain('A'); receptor.add(chain)
    records=[]; number=3000
    for cid in ['A','B']+sorted(selected-{'A','B'}):
        for r in model[cid]:
            if r.resname in ('HOH','WAT'):
                continue
            if r.id[0]!=' ' and r.resname not in ('CA','MG','NAG','BMA','MAN'):
                raise ValueError('Unexpected receptor chemical component')
            if r.id[0]==' ':
                new_number=r.id[1]+(1000 if cid=='B' else 0)
            else:
                number+=1; new_number=number
            new=r.copy(); new.detach_parent(); new.id=(r.id[0],new_number,' '); new.segid='A'
            for a in list(new):
                if a.is_disordered():
                    best=max(a.child_dict.values(),key=lambda x:((x.occupancy or 0),x.altloc=='A')).copy()
                    new.detach_child(a.id); best.set_altloc(' '); best.disordered_flag=0; new.add(best)
            if r.resname in ('CA','MG'):
                new.resname=r.resname+'2'; a=next(new.get_atoms()); new.detach_child(a.id)
                a.id=a.name=r.resname+'+2'; a.fullname=f'{a.name:<4}'; new.add(a)
            chain.add(new)
            records.append({'native_chain':cid,'native_number':r.id[1],'native_name':r.resname,
                'new_number':new_number,'new_name':new.resname,'polymer':r.id[0]==' ',
                'atoms':{a.name:[float(v) for v in a.coord] for a in new}})
    bonds=[]
    for row in connections:
        if not (row['ptnr1_auth_asym_id'] in selected and row['ptnr2_auth_asym_id'] in selected
                and row['ptnr1_symmetry']==row['ptnr2_symmetry']=='1_555'):
            continue
        ends=[]
        for i in (1,2):
            matches=[r for r in records if r['native_chain']==row[f'ptnr{i}_auth_asym_id']
                     and r['native_number']==int(row[f'ptnr{i}_auth_seq_id']) and r['native_name']==row[f'ptnr{i}_label_comp_id']]
            if len(matches)!=1:
                raise ValueError('Ambiguous covalent glycan mapping')
            ends.append({'residue':matches[0]['new_number'],'atom':row[f'ptnr{i}_label_atom_id']})
        bonds.append(ends)
    save_model(receptor,target/'receptor.pdb')
    # Export answers without deriving any docking prior from their coordinates.
    answer=Model(0); answer_chain=Chain('B'); answer.add(answer_chain)
    full_answer=Model(0); full_chain=Chain('B'); full_answer.add(full_chain)
    source_ligand=[r for r in model['C'] if r.id[0]==' ']
    if [r.resname for r in source_ligand]!=NAMES:
        raise ValueError('Resolved reference chemistry is not GRGDSP')
    for i,r in enumerate(source_ligand,1):
        new=r.copy(); new.detach_parent(); new.id=(' ',i,' '); new.segid='B'; full_chain.add(new)
        if i in (2,3,4):
            answer_chain.add(new.copy())
    evaluation=root/'evaluation_only'; evaluation.mkdir()
    save_model(answer,evaluation/'native_core.pdb'); save_model(full_answer,evaluation/'native_full.pdb')
    shapes=build_shapes(target/'peptide_ensemble.pdb')
    manifest={'receptor_residues':records,'glycosidic_bonds':bonds,'ligand_sequence':'GRGDSP',
        'source_sha256':sha(root/'4WK2.cif'),'attached_chains':sorted(selected),'shape_generation':shapes,
        'reference_atom_coordinates_used_for_starting_shapes_or_selection':False}
    dump(target/'input_manifest.json',manifest)
    mg=[r for r in records if r['new_name']=='MG2']
    if len(mg)!=1:
        raise ValueError('Expected exactly one deposited MIDAS magnesium')
    spec={'Mg':['A',mg[0]['new_number'],'MG+2'],'source_sha256':sha(root/'4WK2.cif'),
          'ion_counts':dict(Counter(r['new_name'] for r in records if r['new_name'] in ('MG2','CA2'))),
          'glycan_residues':sum(r['new_name'] in ('NAG','BMA','MAN') for r in records),
          'polymer_residues':sum(r['polymer'] for r in records),'protocol_sha256':sha(root/'protocol.json')}
    aa=atoms(target/'receptor.pdb')
    if aa['A',227,'CA'].parent.resname!='ASP' or any(tuple(k) not in aa for k in FRAME):
        raise ValueError('Mechanism receptor residue mapping failed')
    if any(('A',i,'CA') not in aa for i in p['regional_prior_residues']):
        raise ValueError('Fixed regional prior does not map to this receptor')
    common=root/'common'; (common/'data/3_flexref').mkdir(parents=True)
    table=common/'data/3_flexref'
    regional=' or\n '.join(f'resid {i}' for i in p['regional_prior_residues'])
    (table/'site_prior.tbl').write_text(f'assign (segid A and ({regional})) (segid B and resid 1:6) 2.0 2.0 0.0\n'
        'assign (segid A and resid 227 and (name OD1 or name OD2)) (segid B and resid 2 and (name NE or name NH1 or name NH2)) 3.5 3.5 0.0\n'
        f'assign {selection(spec["Mg"])} (segid B and resid 4 and (name OD1 or name OD2)) 2.4 2.4 0.0\n')
    constraints=[]
    ca=[(r,np.asarray(r['atoms']['CA'])) for r in records if r['polymer'] and 'CA' in r['atoms']]
    for i,(r,x) in enumerate(ca):
        for offset in (1,20,100):
            if i+offset<len(ca):
                q,y=ca[i+offset]; constraints.append((['A',r['new_number'],'CA'],['A',q['new_number'],'CA'],float(np.linalg.norm(x-y))))
    for r in records:
        if r['new_name'] in ('MG2','CA2'):
            name,x=next(iter(r['atoms'].items())); x=np.asarray(x)
            neighbors=sorted((float(np.linalg.norm(np.asarray(y)-x)),q['new_number'],n)
                             for q in records if q['polymer'] for n,y in q['atoms'].items() if n.startswith(('O','N')))
            constraints.extend((['A',r['new_number'],name],['A',number,n],distance) for distance,number,n in neighbors[:4])
    (table/'receptor_internal.tbl').write_text(''.join(f'assign {selection(a)} {selection(b)} {distance:.4f} 0.100 0.100\n' for a,b,distance in constraints))
    for b in ('OD1','OD2'):
        (common/f'geometry_{b}.tbl').write_text(geometry_table(spec,b))
    old=root.parent/'a5b1-metal-geometry-20261114/source_zero_MD.inp'
    text=old.read_text()
    for name,value in dict(WEIGHTS,seg_end_2_1=6,fle_end_1=6).items():
        text,n=re.subn(r'(?m)^eval \(\$'+name+r'=[^\n]+\)$',f'eval (${name}={value})',text)
        if n!=1:
            raise ValueError('Expected one CNS assignment for '+name)
    (common/'source_zero_MD.inp').write_text(text)
    package=Path(haddock.__file__).parent
    defaults=package/'modules/refinement/emref/defaults.yaml'
    import yaml
    installed=yaml.safe_load(defaults.read_text())
    actual={k:float(installed[k]['default']) for k in WEIGHTS}
    if actual!=WEIGHTS:
        raise ValueError('Official EM defaults differ from frozen preset')
    spec.update({'official_EM_defaults_sha256':sha(defaults),'official_EM_defaults':actual,
                 'old_template_sha256':sha(old),'prepared_UTC':datetime.now(timezone.utc).isoformat()})
    dump(root/'preparation.json',spec)
    shutil.copyfile(root.parent/'a5b1-ranking-resources-20261115.json',root/'resources.json')
    print(json.dumps(spec),flush=True)


def geometry_pairs(spec, branch):
    if branch not in ('OD1','OD2'):
        raise ValueError('Invalid equivalent oxygen branch')
    pairs=[]
    for i,n in OXYGENS:
        low,high=(1.8,2.4) if (i,n)==(4,branch) else ((3.,1000.) if i==4 and n in ('OD1','OD2') else (2.8,1000.))
        pairs.append((spec['Mg'],['B',i,n],low,high))
    pairs.extend((k,['B',4,branch],2.2,1000.) for k in FRAME)
    return pairs


def geometry_table(spec, branch):
    lines=[]
    for a,b,low,high in geometry_pairs(spec,branch):
        center=(low+high)/2 if high<1000 else high
        lines.append(f'assign {selection(a)} {selection(b)} {center:.4f} {center-low:.4f} {high-center:.4f}\n')
    return ''.join(lines)


def supervise(command,cwd,archive,seconds,stdin=None,env=None):
    start=time.monotonic(); peak=0; timed_out=False
    with (archive/'stdout.log').open('w') as out,(archive/'stderr.log').open('w') as err:
        process=subprocess.Popen(command,cwd=cwd,stdout=out,stderr=err,stdin=stdin,env=env,start_new_session=True)
        while process.poll() is None:
            try:
                children=psutil.Process(process.pid).children(recursive=True)
                peak=max(peak,sum(x.memory_info().rss for x in [psutil.Process(process.pid),*children]))
            except psutil.Error:
                pass
            if time.monotonic()-start>seconds:
                timed_out=True; os.killpg(process.pid,signal.SIGKILL); break
            time.sleep(.5)
        process.wait()
    result={'returncode':process.returncode,'timed_out':timed_out,'elapsed_seconds':time.monotonic()-start,'RSS_peak_bytes':peak}
    dump(archive/'supervision.json',result)
    if process.returncode or timed_out:
        raise RuntimeError('Execution failed; archived, do not silently restart')
    return result


def topology(root):
    protocol(root)
    archive=root/'topology_job'; archive.mkdir(exist_ok=False)
    scratch=Path(tempfile.mkdtemp(prefix='a5b1_4wk2_topology_'))
    for name in ('receptor.pdb','peptide_ensemble.pdb'):
        shutil.copyfile(root/'inputs'/name,scratch/name)
    config=('run_dir="run"\nmode="local"\nncores=4\npostprocess=false\nclean=false\n'
            'molecules=["receptor.pdb","peptide_ensemble.pdb"]\n[topoaa]\nlog_level="normal"\n'
            '[topoaa.mol2]\ncharged_nter=true\ncharged_cter=true\n')
    (scratch/'workflow.cfg').write_text(config); (archive/'workflow.cfg').write_text(config)
    dump(archive/'execution_started.json',{'protocol_sha256':sha(root/'protocol.json'),
        'script_sha256':sha(Path(__file__)),'native_peptide_coordinates_supplied':False})
    exe=Path('/mnt/e/生物信息学/peptide_envs/haddock3-py311/bin/haddock3')
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PATH=str(exe.parent)+os.pathsep+os.environ.get('PATH',''))
    supervise([str(exe),'workflow.cfg'],scratch,archive,300,env=env)
    shutil.copytree(scratch/'run',archive/'run')
    audit_topology(root)


def audit_topology(root):
    """Audit existing products; this action never launches a CNS calculation."""
    protocol(root)
    archive=root/'topology_job'
    topo=archive/'run/0_topoaa'
    original_manifest=read(root/'inputs/input_manifest.json')
    normalized=heavy_manifest(original_manifest)
    if normalized['source_H_D_atoms_excluded_from_coordinate_matching']:
        dump(archive/'input_manifest_before_H_name_normalization.json',original_manifest)
        dump(root/'inputs/input_manifest.json',normalized)
    if not (archive/'restoration.json').exists():
        staging=Path(tempfile.mkdtemp(prefix='a5b1_4wk2_restore_'))
        shutil.copyfile(topo/'receptor_haddock.pdb',staging/'receptor_haddock.pdb')
        restoration=restore_observed_receptor(root/'inputs',staging)
        shutil.copyfile(staging/'receptor_haddock.pdb',topo/'receptor_haddock.pdb')
        dump(archive/'restoration.json',restoration)
    manifest=read(root/'inputs/input_manifest.json'); spec=read(root/'preparation.json')
    aa=atoms(topo/'receptor_haddock.pdb')
    observed={('A',r['new_number'],n):np.asarray(x) for r in manifest['receptor_residues'] for n,x in r['atoms'].items()}
    d=MMCIF2Dict(topo/'receptor_haddock.psf')
    rows=psf_atoms(topo/'receptor_haddock.psf')
    ids={r['id']:(r['segment_id'],int(r['residue_id']),r['atom_name']) for r in rows}
    edges={bond(ids[x],ids[y]) for x,y in zip(d['_cns_mtf_bond.id[1]'],d['_cns_mtf_bond.id[2]']) if (x,y)!=('-1','-1')}
    proteins=[r for r in manifest['receptor_residues'] if r['polymer']]
    expected_polymer={bond(('A',r['new_number'],'C'),('A',q['new_number'],'N')) for r,q in zip(proteins,proteins[1:])
                      if r['native_chain']==q['native_chain'] and 'C' in r['atoms'] and 'N' in q['atoms']
                      and np.linalg.norm(np.asarray(r['atoms']['C'])-q['atoms']['N'])<1.8}
    actual_polymer={e for e in edges if e[0][1]!=e[1][1] and {e[0][2],e[1][2]}=={'C','N'}}
    cysteines=[r for r in proteins if 'SG' in r['atoms']]
    expected_ss={bond(('A',r['new_number'],'SG'),('A',q['new_number'],'SG')) for i,r in enumerate(cysteines) for q in cysteines[i+1:]
                 if np.linalg.norm(np.asarray(r['atoms']['SG'])-q['atoms']['SG'])<2.2}
    actual_ss={e for e in edges if e[0][1]!=e[1][1] and e[0][2]==e[1][2]=='SG'}
    sugars={r['new_number'] for r in manifest['receptor_residues'] if r['new_name'] in ('NAG','BMA','MAN')}
    expected_glyco={bond(*[('A',e['residue'],e['atom']) for e in ends]) for ends in manifest['glycosidic_bonds']}
    actual_glyco={e for e in edges if e[0][1]!=e[1][1] and (e[0][1] in sugars or e[1][1] in sugars)}
    ions=[r for r in rows if r['residue_name'] in ('CA2','MG2')]
    ligands=sorted(topo.glob('peptide_ensemble_*_haddock.pdb'))
    ligand_reports=[dict(file=x.name,**peptide_audit(x),charge=sum(float(r['charge']) for r in psf_atoms(x.with_suffix('.psf')))) for x in ligands]
    # This installed force field gives terminal Pro a partial charge of -1.085,
    # also present in the archived RGDNP controls. Do not demand an invented
    # integer sum or edit the installed charges to make that check pass.
    charge_reference=root.parent/'a5b1-anchor-placement-20261115/common/0_topoaa/peptide_ensemble_1_haddock.psf'
    reference_charge=sum(float(r['charge']) for r in psf_atoms(charge_reference))
    missing=set(observed)-set(aa)
    checks={'all_observed_atoms':not missing,'observed_atoms_unchanged':bool(not missing and max(np.linalg.norm(aa[k].coord-v) for k,v in observed.items())<.002),
        'ion_count_charge':dict(Counter(r['residue_name'] for r in ions))==spec['ion_counts'] and all(float(r['charge'])==2 for r in ions),
        'glycan_edges':expected_glyco==actual_glyco,'polymer_edges':expected_polymer==actual_polymer,'disulfides':expected_ss==actual_ss,
        'full_ligands':len(ligands)==16 and all(r['passed'] and abs(r['charge']-reference_charge)<1e-5 for r in ligand_reports)}
    dump(archive/'audit.json',{'checks':checks,'passed':all(checks.values()),'ligands':ligand_reports,
        'partial_charge_reference':str(charge_reference),'partial_charge_reference_sha256':sha(charge_reference),
        'partial_charge_sum_expected_from_same_installed_forcefield':reference_charge,
        'expected_disulfides':len(expected_ss),'expected_glycosidic_bonds':len(expected_glyco),
        'missing_glycan_edges':list(expected_glyco-actual_glyco),'extra_glycan_edges':list(actual_glyco-expected_glyco),
        'missing_polymer_edges':list(expected_polymer-actual_polymer),'extra_polymer_edges':list(actual_polymer-expected_polymer)})
    if not all(checks.values()):
        raise ValueError('Reference topology gate failed; stop')
    common=root/'common/0_topoaa'; common.mkdir()
    for name in ('receptor_haddock.psf','peptide_ensemble_1_haddock.psf'):
        shutil.copyfile(topo/name,common/name)
    print(json.dumps({'topology_checks':checks}),flush=True)


def generate(root):
    protocol(root)
    if not read(root/'topology_job/audit.json')['passed']:
        raise ValueError('Topology not accepted')
    spec=read(root/'preparation.json'); topo=root/'topology_job/run/0_topoaa'
    receptor=topo/'receptor_haddock.pdb'; rec=atoms(receptor)
    mg=rec[tuple(spec['Mg'])].coord.astype(float)
    d_ox=[rec['A',227,n].coord.astype(float) for n in ('OD1','OD2')]
    frame=np.asarray([rec[k].coord for k in FRAME],dtype=float)
    axis1=unit(np.mean(d_ox,axis=0)-mg); axis2=unit(frame[0]-mg-np.dot(frame[0]-mg,axis1)*axis1)
    basis=np.asarray([axis1,axis2,np.cross(axis1,axis2)])
    targets=mg+2.1*fibonacci_directions(42,basis)
    targets=targets[np.min(np.linalg.norm(targets[:,None]-frame[None],axis=2),axis=1)>=2.2]
    tree=cKDTree(np.asarray([a.coord for a in rec.values() if a.element not in ('H','D')]))
    receptor_lines=[x for x in receptor.read_text().splitlines(True) if x.startswith(('ATOM  ','HETATM'))]
    starts=root/'starting_poses'; starts.mkdir(exist_ok=False)
    shapes={}; poses=[]; statistics=[]; unique=0
    for conformer in range(1,17):
        template=topo/f'peptide_ensemble_{conformer}_haddock.pdb'
        a=atoms(template); keys=[k for k,v in a.items() if v.element not in ('H','D')]; index={k:i for i,k in enumerate(keys)}
        xyz0=np.asarray([a[k].coord for k in keys],dtype=float); core_indices=[index[k] for k in CORE]
        shapes[conformer]=xyz0[core_indices].tolist(); heap=[]; tried=0; clear_count=0
        phi=np.arange(24)*2*np.pi/24
        for near in ('OD1','OD2'):
            first=xyz0[index['B',4,near]]; far_index=index['B',4,'OD2' if near=='OD1' else 'OD1']
            other_o=[index['B',i,n] for i,n in OXYGENS if not(i==4 and n in ('OD1','OD2'))]
            for arg in ('NH1','NH2'):
                second=xyz0[index['B',2,arg]]; separation=np.linalg.norm(second-first); source_axis=unit(second-first)
                for target_first in targets:
                    for receptor_o in d_ox:
                        circle=circle_intersection(target_first,receptor_o,separation,3.2,24,basis[1])
                        for target_second in circle:
                            target_axis=unit(target_second-target_first)
                            initial=Rotation.align_vectors([target_axis],[source_axis])[0].as_matrix()
                            q=(xyz0-first)@initial.T; parallel=(q@target_axis)[:,None]*target_axis; perpendicular=q-parallel
                            xyz=parallel[None]+np.cos(phi)[:,None,None]*perpendicular[None]+np.sin(phi)[:,None,None]*np.cross(target_axis,q)[None]+target_first
                            tried+=24
                            valid=np.linalg.norm(xyz[:,far_index]-mg,axis=1)>=3.
                            valid&=np.min(np.linalg.norm(xyz[:,other_o]-mg,axis=2),axis=1)>=2.8
                            ids=np.flatnonzero(valid)
                            if not len(ids): continue
                            distances=tree.query(xyz[ids].reshape(-1,3),k=1,workers=1)[0].reshape(len(ids),len(keys))
                            clear=np.min(distances,axis=1)>=1.6; ids=ids[clear]; distances=distances[clear]; clear_count+=len(ids)
                            ranks=20*np.sum(np.maximum(2.4-distances,0)**2,axis=1)-np.sum(distances<4.5,axis=1)
                            for j,rank in zip(ids,ranks):
                                unique+=1
                                if len(heap)>=1024 and rank>=-heap[0][0]: continue
                                matrix,translation=row_transform(first,second,target_first,target_second,phi[j])
                                candidate={'coarse_score':float(rank),'matrix':matrix.tolist(),'translation':translation.tolist(),
                                           'core':xyz[j,core_indices].tolist(),'near':near,'Arg_atom':arg}
                                item=(-float(rank),unique,candidate)
                                if len(heap)<1024: heapq.heappush(heap,item)
                                else: heapq.heapreplace(heap,item)
        kept=[]
        for _,_,candidate in sorted(heap,key=lambda x:(-x[0],x[1])):
            if all(np.sqrt(np.mean(np.sum((np.asarray(candidate['core'])-np.asarray(x['core']))**2,axis=1)))>=1.5 for x in kept):
                kept.append(candidate)
                if len(kept)==4: break
        for i,candidate in enumerate(kept,1):
            name=f'anchor_{conformer:02d}_{i}.pdb'; path=starts/name
            matrix=np.asarray(candidate['matrix']); translation=np.asarray(candidate['translation'])
            lines=[moved_line(x,np.asarray([float(x[j:j+8]) for j in (30,38,46)])@matrix+translation)
                   for x in template.read_text().splitlines(True) if x.startswith(('ATOM  ','HETATM'))]
            path.write_text('REMARK sequence-only GRGDSP placed using receptor anchors\n'+''.join(receptor_lines+lines)+'END\n')
            poses.append({'file':name,'conformer_id':conformer,'path':str(path),'sha256':sha(path),'generation':candidate})
        statistics.append({'conformer':conformer,'transforms':tried,'clear':clear_count,'exported':len(kept)})
        print(json.dumps(statistics[-1]),flush=True)
    dump(root/'starting_shapes.json',shapes); dump(root/'poses.json',poses)
    dump(root/'generation_summary.json',{'statistics':statistics,'exported':len(poses),'transforms':sum(r['transforms'] for r in statistics),
        'shapes_exported':len({r['conformer_id'] for r in poses}),'native_peptide_used':False})
    if len({r['conformer_id'] for r in poses})<4:
        raise ValueError('Grid exhausted without four shapes; stop')
    dump(root/'frozen_inputs.json',{'protocol_sha256':sha(root/'protocol.json'),'script_sha256':sha(Path(__file__)),
        'common':{str(x.relative_to(root/'common')):sha(x) for x in (root/'common').rglob('*') if x.is_file()},
        'poses_sha256':sha(root/'poses.json'),'starting_shapes_sha256':sha(root/'starting_shapes.json')})


def weighted_score(components):
    return sum(WEIGHTS['w_'+name]*components[name] for name in ('vdw','elec','desolv','air','bsa'))


def score_reproduction(path):
    """CNS prints six significant digits, including integer-looking large values."""
    text=path.read_text()
    energies=re.search(r'^REMARK energies:\s*(.+)$',text,re.M)[1].split(',')
    score_token=re.search(r'REMARK HADDOCK score:\s*(\S+)',text)[1]
    desolv_token=re.search(r'REMARK Desolvation energy:\s*(\S+)',text)[1]
    half_unit=lambda token: .5*float(Decimal(10)**Decimal(token.strip()).as_tuple().exponent)
    bound=(half_unit(score_token)+half_unit(energies[5])+.2*half_unit(energies[6])+
           half_unit(desolv_token)+.1*half_unit(energies[7]))
    components=energy_header(path)
    error=abs(weighted_score(components)-components['score'])
    return {'error':error,'printed_rounding_bound':bound,'passed':error<=bound+1e-8}


def run_case(root,pose,branch,phase,deadline):
    frozen=read(root/'frozen_inputs.json'); common=root/'common'; spec=read(root/'preparation.json')
    if sha(Path(pose['path']))!=pose['sha256'] or any(sha(common/n)!=h for n,h in frozen['common'].items()):
        raise ValueError('Frozen input changed')
    case=root/(phase+'_jobs')/(Path(pose['file']).stem+'_'+branch); case.mkdir(parents=True,exist_ok=False)
    scratch=Path(tempfile.mkdtemp(prefix='a5b1_4wk2_'+phase+'_'))
    shutil.copytree(common/'0_topoaa',scratch/'run/0_topoaa'); shutil.copytree(common/'data',scratch/'run/data')
    shutil.copyfile(common/f'geometry_{branch}.tbl',scratch/'run/data/3_flexref/metal_lower_bounds.tbl')
    stage=scratch/'run/3_flexref'; stage.mkdir(); shutil.copyfile(pose['path'],stage/'start.pdb')
    inp=stage/'flexref_1.inp'; inp.write_text(input_for_phase((common/'source_zero_MD.inp').read_text(),phase))
    dump(case/'execution_started.json',{'protocol_sha256':sha(root/'protocol.json'),'input_sha256':sha(inp),
         'script_sha256':sha(Path(__file__)),'native_peptide_coordinates_supplied':False,'phase':phase,'pose':pose['file'],'branch':branch})
    env=Engine(stage,case).env
    try:
        with inp.open() as stdin:
            supervise([str(cns_exec)],stage,case,min(90 if phase=='score' else 180,max(.1,deadline-time.monotonic())),stdin,env)
    finally:
        shutil.copytree(scratch/'run',case/'run')
    return collect_case(root,pose,branch,phase,case)


def collect_case(root,pose,branch,phase,case):
    spec=read(root/'preparation.json')
    log=(case/'stdout.log').read_text()
    (case/'stdout.log.gz').write_bytes(gzip.compress(log.encode()))
    assert_no_empty_selections(log)
    if dynamics_steps(log)!=0 or 'OUTPUT: flexref_1.pdb' not in log or 'Program stopped at:' not in log or re.search(r'%\S+-(?:ERR|ERROR)|^ENERGY PROBLEM',log,re.M):
        raise ValueError('Invalid CNS execution')
    output=case/'run/3_flexref/flexref_1.pdb'; components=energy_header(output)
    if not score_reproduction(output)['passed']:
        raise ValueError('Printed CNS score does not reproduce full frozen EM preset')
    change=relative_ligand_change(case/'run/3_flexref/start.pdb',output)
    if phase=='score' and change['ligand_heavy_max_change_A']>.003:
        raise ValueError('Scoring moved complex coordinates')
    a=atoms(output); pairs=[]
    for left,right,lo,hi in geometry_pairs(spec,branch):
        distance=float(np.linalg.norm(a[tuple(left)].coord-a[tuple(right)].coord))
        pairs.append({'left':left,'right':right,'distance_A':distance,'lower_A':lo,'upper_A':hi,'violation_A':max(lo-distance,distance-hi,0.)})
    result={'file':pose['file'],'conformer_id':pose['conformer_id'],'branch':branch,'score':components['score'],
        'score_components':components,'output':str(output),'sha256':sha(output),'coordinate_change':change,
        'chemistry':peptide_audit(output),'soft_geometry':pairs,'native_peptide_supplied':False,'MD_steps':0}
    dump(case/'result.json',result)
    return result


def calculate(root,phase):
    protocol(root); frozen=read(root/'frozen_inputs.json')
    expected_script=frozen.get('stage_script_sha256',{}).get(phase,frozen['script_sha256'])
    if expected_script!=sha(Path(__file__)) or frozen['poses_sha256']!=sha(root/'poses.json') or frozen['starting_shapes_sha256']!=sha(root/'starting_shapes.json'):
        raise ValueError('Frozen calculation code or input changed')
    poses=read(root/'poses.json')
    if phase=='refine':
        pre=read(root/'frozen_preselection.json')
        if pre['score_results_sha256']!=sha(root/'score_results.json'):
            raise ValueError('Preselection changed')
        poses=[r for r in poses if r['file'] in {x['file'] for x in pre['selected']}]
    (root/(phase+'_jobs')).mkdir(exist_ok=False)
    deadline=time.monotonic()+(900 if phase=='score' else 480)
    tasks=[(p,b) for p in poses for b in ('OD1','OD2')]; results=[]
    if phase=='score':
        first=tasks.pop(0); results.append(run_case(root,*first,phase,deadline))
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures=[pool.submit(run_case,root,p,b,phase,deadline) for p,b in tasks]
        for future in as_completed(futures):
            results.append(future.result())
            if len(results)%16==0 or len(results)==2*len(poses):
                print(json.dumps({'phase':phase,'completed':len(results),'total':2*len(poses)}),flush=True)
    freeze_selection(root,phase,results,poses)


def freeze_selection(root,phase,results,poses):
    results.sort(key=lambda x:(x['file'],x['branch'])); dump(root/(phase+'_results.json'),results)
    selected=[min([r for r in results if r['file']==p['file']],key=lambda x:(x['score'],x['branch'])) for p in poses]
    if phase=='score':
        shapes={int(k):np.asarray(v) for k,v in read(root/'starting_shapes.json').items()}
        selected=diversity_select(selected,shapes,count=4,minimum_rmsd=.5)
        dump(root/'frozen_preselection.json',{'native_answer_used':False,'selected':selected,'score_results_sha256':sha(root/'score_results.json'),
            'protocol_sha256':sha(root/'protocol.json')})
    else:
        selected.sort(key=lambda x:(x['score'],x['file']))
        dump(root/'frozen_final_selection.json',{'native_answer_used':False,'selected':selected,
             'preselection_sha256':sha(root/'frozen_preselection.json'),'refine_results_sha256':sha(root/'refine_results.json')})
    print(json.dumps({'phase':phase,'frozen_order':[(x['file'],x['branch'],x['score']) for x in selected]}),flush=True)


def collect_score(root):
    """Collect already-finished CNS outputs; never repeat a computation."""
    protocol(root)
    if (root/'summary.json').exists() or (root/'frozen_preselection.json').exists():
        raise ValueError('Selection or native evaluation already exists')
    poses=read(root/'poses.json'); results=[]; existing=0
    for pose in poses:
        for branch in ('OD1','OD2'):
            case=root/'score_jobs'/(Path(pose['file']).stem+'_'+branch)
            status=read(case/'supervision.json')
            if status['returncode'] or status['timed_out']:
                raise ValueError('Unfinished CNS job: cannot collect')
            if (case/'result.json').exists():
                existing+=1; result=read(case/'result.json')
            else:
                result=collect_case(root,pose,branch,'score',case)
            results.append(result)
    freeze_selection(root,'score',results,poses)
    dump(root/'score_collection.json',{'existing_result_records':existing,'recovered_existing_outputs':len(results)-existing,
        'new_CNS_executions':0,'reason':'Six-significant-digit CNS printing needs a magnitude-dependent rounding check; ranking still uses the original CNS score',
        'native_metrics_read':False,'new_parameters_or_coordinates':False})


def evaluate(root, protocol_validator=protocol, evaluation_metadata=None):
    protocol_validator(root); frozen=read(root/'frozen_final_selection.json')
    if frozen['refine_results_sha256']!=sha(root/'refine_results.json') or frozen['preselection_sha256']!=sha(root/'frozen_preselection.json'):
        raise ValueError('Final ranking changed')
    # Native peptide metrics are loaded for the first time after ranking freeze.
    native={k:a.coord for k,a in atoms(root/'evaluation_only/native_core.pdb').items() if a.element not in ('H','D')}
    manifest=read(root/'inputs/input_manifest.json'); spec=read(root/'preparation.json')
    rec={('A',r['new_number'],n):np.asarray(x) for r in manifest['receptor_residues'] for n,x in r['atoms'].items()}
    proteins={r['new_number'] for r in manifest['receptor_residues'] if r['polymer']}
    local=[k for k,x in rec.items() if k[1] in proteins and k[2]=='CA' and np.min(np.linalg.norm(x-np.asarray(list(native.values())),axis=1))<=12]
    native_pairs={(rk[1],lk[1]) for rk,rv in rec.items() if rk[1] in proteins for lk,lv in native.items() if np.linalg.norm(rv-lv)<=5}
    def metric(path):
        aa=atoms(path); rotation,translation,local_error=fit([aa[k].coord for k in local],[rec[k] for k in local])
        rmsd=float(np.sqrt(np.mean([np.sum((aa[k].coord@rotation+translation-native[k])**2) for k in CORE])))
        ra=[(k,a) for k,a in aa.items() if k[0]=='A' and a.element not in ('H','D')]
        la=[(k,a) for k,a in aa.items() if k[0]=='B' and a.element not in ('H','D')]
        distances=np.linalg.norm(np.asarray([a.coord for k,a in ra])[:,None]-np.asarray([a.coord for k,a in la])[None],axis=2)
        pairs={(ra[i][0][1],la[j][0][1]) for i,j in np.argwhere(distances<=5) if ra[i][0][1] in proteins and la[j][0][1] in (2,3,4)}
        shifts=[float(np.linalg.norm(aa[k].coord@rotation+translation-v)) for k,v in rec.items() if k[2] in ('MG+2','CA+2')]
        missing=set(rec)-set(aa)
        asp=min(float(np.linalg.norm(aa[tuple(spec['Mg'])].coord-aa['B',4,n].coord)) for n in ('OD1','OD2'))
        chemistry=peptide_audit(path); recall=len(pairs&native_pairs)/len(native_pairs)
        severe=int(np.sum(distances<1.6))
        context=not missing and local_error<=1 and max(shifts)<=.5 and len(shifts)==sum(spec['ion_counts'].values())
        structural=bool(context and rmsd<=2.5 and recall>=.5 and severe==0 and chemistry['passed'])
        return {'core_RMSD_A':rmsd,'contacts_recovered':len(pairs&native_pairs),'contacts_total':len(native_pairs),
                'contact_recall':recall,'severe_overlap_count':severe,'Asp_Mg_A':asp,'local_receptor_CA_RMSD_A':local_error,
                'metal_max_shift_A':max(shifts),'context_passed':bool(context),'chemistry_passed':chemistry['passed'],
                'structural_passed':structural,'joint_passed':bool(structural and 1.6<=asp<=3.)}
    results=read(root/'refine_results.json')
    rows=[dict(file=r['file'],branch=r['branch'],score=r['score'],soft_geometry_violations=[x for x in r['soft_geometry'] if x['violation_A']>1e-6],
               **metric(Path(r['output']))) for r in results]
    chosen=[next(r for r in rows if (r['file'],r['branch'])==(s['file'],s['branch'])) for s in frozen['selected']]
    # Coverage is a postselection diagnostic; never used to change the run.
    initial=[dict(file=r['file'],**metric(Path(r['path']))) for r in read(root/'poses.json')]
    dump(root/'postselection_start_coverage.json',initial)
    summary={'reference':'4WK2 / full GRGDSP; primary resolved RGD core','prospective_protocol':True,
        'independent_condition_transfer':True,'diverse_independent_benchmark':False,'local_fit_CA_count':len(local),
        'score_top1':chosen[0],'selected_top4':chosen,'all_local_outputs':rows,
        'score_top1_joint_passed':chosen[0]['joint_passed'],'selected_top4_joint_pass_count':sum(r['joint_passed'] for r in chosen),
        'all_eight_joint_pass_count':sum(r['joint_passed'] for r in rows),'generated_start_joint_pass_count':sum(r['joint_passed'] for r in initial),
        'new_scores':len(read(root/'score_results.json')),'new_local_minima':len(rows),'new_MD_steps':0,
        'candidate_runs':0,'candidate_ranking_approved':False,'full_method_validated':False,'stop_completed':True,
        'protocol_sha256':sha(root/'protocol.json'),'final_ranking_sha256':sha(root/'frozen_final_selection.json')}
    if evaluation_metadata:
        summary.update(evaluation_metadata)
        summary['selected_topN']=summary.pop('selected_top4')
        summary['selected_topN_joint_pass_count']=summary.pop('selected_top4_joint_pass_count')
        summary['all_local_joint_pass_count']=summary.pop('all_eight_joint_pass_count')
        summary['selected_start_count']=len(chosen)
    dump(root/'summary.json',summary)
    print(json.dumps({k:v for k,v in summary.items() if k not in ('all_local_outputs','selected_top4')},indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--action',choices=['prepare','topology','audit-topology','generate','score','collect-score','refine','evaluate'],required=True)
    args=parser.parse_args()
    if args.action in ('score','refine'):
        calculate(args.root,args.action)
    else:
        {'prepare':prepare,'topology':topology,'audit-topology':audit_topology,'generate':generate,'collect-score':collect_score,'evaluate':evaluate}[args.action](args.root)
