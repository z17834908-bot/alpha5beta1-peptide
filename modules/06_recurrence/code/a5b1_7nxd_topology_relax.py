"""New 7NXD topology and bounded receptor-only constrained minimization."""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import time

import numpy as np
from Bio.PDB import PDBParser, PDBIO
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from scipy.spatial import cKDTree
import haddock
from haddock.core.defaults import cns_exec
import prepare_a5b1_7nxd_receptor as prep
from audit_a5b1_restraint_metal import psf_atoms

p = prep.prior
ROOT = p.BASE/'peptide_runs/a5b1-7nxd-topology-relax-20261119'
WORK = Path('/mnt/e/peptide_scratch/a5b1_7nxd_topology_relax_20261119')
PKG = Path(haddock.__file__).parent
STEM = 'a5b1_7nxd_topology_relax_20261119'


def atom_key(atom):
    return (int(atom.parent.id[1]), atom.name)


def read_atoms(path):
    return {atom_key(a): a for a in PDBParser(QUIET=True).get_structure('x', path).get_atoms()}


def signature(psf):
    raw = p.MMCIF2Dict(psf)
    aa = psf_atoms(psf)
    ids = {a['id']:(int(a['residue_id']), a['atom_name']) for a in aa}
    edges = {tuple(sorted((ids[i], ids[j]))) for i,j in zip(raw['_cns_mtf_bond.id[1]'],raw['_cns_mtf_bond.id[2]']) if i in ids and j in ids}
    return aa, edges


def initialize():
    WORK.mkdir(parents=True,exist_ok=False)
    for name in ('inputs', 'topology', 'relaxation', 'final'):
        (ROOT/name).mkdir(exist_ok=False)
    frozen = p.read(prep.ROOT/'frozen_sources.json')
    for file in prep.ROOT.rglob('*'):
        if file.is_file():
            frozen[str(file)] = p.sha(file)
    p.dump(ROOT/'frozen_sources.json', frozen)
    protocol = dict(date='2026-11-19', frozen_UTC=datetime.now(timezone.utc).isoformat(),
        scope='One new 7NXD-specific topology and one receptor-only constrained minimization; no candidate docking, no MD.',
        gaps='No missing residues built. Preserve six observed fragments. Neutral incomplete termini per HADDOCK, not chemical ACE/NME caps; not an explicit-solvent MD-ready system.',
        boundary='Freeze every observed heavy atom in any residue having a heavy atom within 8 A of a fragment endpoint CA. Exclude these residues from future site proposals; absence of other missing material is not accessibility.',
        fixed='All protein N/CA/C/O, all metals, all declared metal donor heavy atoms, and boundary-near heavy atoms.',
        forcefield='Installed HADDOCK protein-allhdg5-4, carbohydrate and ion parameters; charge/type/bond tables archived. No 4WK2 PSF reused. No automatic runtime ion covalent patches.',
        completion='Restore all 12805 observed coordinates after topoaa, then minimize only model-added H for <=500 steps.',
        relaxation='Same completed starting structure, all non-fixed observed heavy atoms under CNS harmonic restraint weight 10. <=2000 Powell steps; bonded, vdw and harmonic terms only, no electrostatics without solvent.',
        interpretation='Steric and bonded geometry repair only, not a full free-energy minimization. Neutral termini are a boundary approximation.',
        gate=dict(backbone_and_fixed_max_A=.002, heavy_max_displacement_A=1.5, crosslink_distance_change_A=.2,
                  peptide_CN_min_A=1.15, peptide_CN_max_A=1.55, no_chirality_sign_flip=True,
                  heavy_vdw_overlap_A=.4, nonincreasing_overlap_count=True),
        topology_gate='All 77 declared covalent/disulfide connections and 1589 peptide bonds; no other cross-residue covalent bonds. All observed heavy atoms retained.',
        resource_limits=dict(ncores=2, topology_timeout_seconds=1200, each_CNS_timeout_seconds=900),
        ranking_changed=False, method_validated=False, Gal3_function_proven=False)
    p.dump(ROOT/'protocol.json', protocol)
    src = PDBParser(QUIET=True).get_structure('src', prep.ROOT/'receptor/7NXD_observed_segmented.pdb')[0]
    out = Model(0)
    chain = Chain('A');out.add(chain)
    mapping=[]
    for record in p.read(prep.ROOT/'residue_mapping.json'):
        r=next(r for r in src[record['output_chain']] if r.id[1]==record['output_number'])
        num=(record['canonical']+(1000 if record['source_chain']=='B' else 0)) if record['polymer'] else 3001+sum(not m['polymer'] for m in mapping)
        new=r.copy();new.id=(r.id[0],num,' ');new.segid='A'
        renames={}
        if r.resname in ('CA','MG'):
            new.resname=r.resname+'2'
            atom=next(new.get_atoms());new.detach_child(atom.id)
            atom.id=atom.name=r.resname+'+2';atom.fullname=f'{atom.name:<4}';new.add(atom)
            renames[r.resname]=atom.name
        chain.add(new)
        mapping.append(dict(**record,cns_number=num,cns_name=new.resname,atom_renames=renames))
    io=PDBIO();io.set_structure(out);io.save(str(WORK/'receptor.pdb'))
    shutil.copyfile(WORK/'receptor.pdb',ROOT/'inputs/receptor.pdb')
    p.dump(ROOT/'inputs/residue_mapping.json',mapping)
    by_source={r['source']:r for r in mapping}
    connections=[]
    for c in p.read(prep.ROOT/'connections.json'):
        ends=[]
        for e in c['endpoints']:
            m=by_source[e['source']]
            ends.append([m['cns_number'],m['atom_renames'].get(e['atom'],e['atom'])])
        connections.append(dict(id=c['id'],type=c['type'],ends=ends,observed_distance_A=c['observed_distance_A']))
    p.dump(ROOT/'inputs/connections.json',connections)
    observed=read_atoms(WORK/'receptor.pdb')
    endpoint_keys=[]
    for seg in p.read(prep.ROOT/'receptor_audit.json')['segments']:
        offset=1000 if seg['source_chain']=='B' else 0
        endpoint_keys.extend((n+offset,'CA') for n in (seg['canonical_start'],seg['canonical_end']))
    tree=cKDTree([observed[k].coord for k in endpoint_keys])
    boundary=sorted({k[0] for k,a in observed.items() if tree.query(a.coord)[0]<=8})
    donors={tuple(k) for c in connections if c['type']=='metalc' for k in c['ends']}
    fixed=sorted(k for k,a in observed.items() if k[0] in boundary or k in donors or (k[0]<3000 and k[1] in ('N','CA','C','O')) or a.element in ('CA','MG'))
    p.dump(ROOT/'inputs/boundary_policy.json',dict(endpoint_CA_keys=endpoint_keys,boundary_radius_A=8,excluded_cns_residues=boundary,fixed_atom_keys=fixed,
        limits='Spatial mask around observed fragment ends only; does not model the volume of missing loops, glycan extensions or membrane.'))
    config='run_dir = "run"\nmode = "local"\nncores = 2\npostprocess = false\nclean = false\nmolecules = ["receptor.pdb"]\n[topoaa]\nlog_level = "normal"\nset_bfactor = false\nautotoppar = false\n[topoaa.mol1]\ncharged_nter = false\ncharged_cter = false\n'
    (WORK/'topology.cfg').write_text(config)
    (ROOT/'inputs/topology.cfg').write_text(config)
    p.dump(ROOT/'parameter_provenance.json',{str(f):p.sha(f) for base in (PKG/'cns/toppar',PKG/'modules/topology/topoaa/cns',PKG/'modules/refinement/emref/cns') for f in base.glob('*') if f.is_file()})
    print(json.dumps(dict(frozen_files=len(frozen),observed_atoms=len(observed),boundary_residues=len(boundary),fixed_atoms=len(fixed))),flush=True)


def topology():
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PATH=str(Path(os.sys.executable).parent)+os.pathsep+os.environ.get('PATH',''))
    command=[str(Path(os.sys.executable).parent/'haddock3'),'topology.cfg']
    start=time.monotonic()
    with (ROOT/'topology/stdout.log').open('w') as stdout,(ROOT/'topology/stderr.log').open('w') as stderr:
        run=subprocess.run(command,cwd=WORK,env=env,stdout=stdout,stderr=stderr,timeout=1200)
    p.dump(ROOT/'topology/execution.json',dict(command=command,returncode=run.returncode,seconds=time.monotonic()-start))
    shutil.copytree(WORK/'run',ROOT/'topology/run',dirs_exist_ok=True)
    assert run.returncode==0,'Inspect topology logs'
    folder=WORK/'run/0_topoaa'
    psf=next(folder.glob('*.psf'));pdb=next(folder.glob('*_haddock.pdb'))
    shutil.copyfile(psf,WORK/'receptor.psf')
    shutil.copyfile(pdb,WORK/'topology_generated.pdb')
    validate_topology()


def validate_topology():
    psf=WORK/'receptor.psf';pdb=WORK/'topology_generated.pdb'
    aa,edges=signature(psf)
    known=read_atoms(WORK/'receptor.pdb');gen=read_atoms(pdb)
    # Atom naming aliases are determined explicitly, never by nearest coordinate.
    alias={k:(k[0],'CD') if k[1]=='CD1' and (k[0],'CD') in gen else k for k in known}
    assert all(v in gen for v in alias.values()),[k for k,v in alias.items() if v not in gen]
    p.dump(ROOT/'topology/observed_atom_aliases.json',[dict(source=list(k),topology=list(v)) for k,v in alias.items()])
    expected=set()
    for c in p.read(ROOT/'inputs/connections.json'):
        if c['type']!='metalc':
            expected.add(tuple(sorted(alias[tuple(k)] for k in c['ends'])))
    for b in p.read(prep.ROOT/'peptide_connectivity.json'):
        offset=1000 if b['chain']=='B' else 0
        expected.add(tuple(sorted(((b['left']+offset,'C'),(b['right']+offset,'N')))))
    cross={e for e in edges if e[0][0]!=e[1][0]}
    extras=sorted(cross-expected);missing=sorted(expected-cross)
    heavy_generated={k for k,a in gen.items() if a.element not in ('H','D')}
    report=dict(atom_count=len(aa),observed_atoms=len(known),generated_heavy_atoms=len(heavy_generated),extra_heavy_atoms=sorted(heavy_generated-set(alias.values())),
        expected_cross_residue_bonds=len(expected),actual_cross_residue_bonds=len(cross),extra_cross_residue_bonds=extras,missing_cross_residue_bonds=missing,
        total_charge=sum(float(a['charge']) for a in aa),all_passed=not extras and not missing and heavy_generated==set(alias.values()))
    p.dump(ROOT/'topology/topology_verification.json',report)
    assert report['all_passed'],report
    inv={v:k for k,v in alias.items()}
    lines=[]
    for line in pdb.read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            k=(int(line[22:26]),line[12:16].strip())
            if k in inv:
                atom=known[inv[k]]
                line=line[:30]+''.join(f'{v:8.3f}' for v in atom.coord)+f'{atom.occupancy:6.2f}{atom.bfactor:6.2f}'+line[66:]
            lines.append(line)
    (WORK/'restored.pdb').write_text('\n'.join(lines)+'\nEND\n')
    for name in ('receptor.psf','topology_generated.pdb','restored.pdb'):
        shutil.copyfile(WORK/name,ROOT/'topology'/name)
    print(json.dumps(report),flush=True)


def patch_declared_disulfides():
    restore_scratch()
    report=p.read(ROOT/'topology/topology_verification.json')
    assert not report['extra_cross_residue_bonds'] and not report['extra_heavy_atoms']
    missing={tuple(tuple(k) for k in edge) for edge in report['missing_cross_residue_bonds']}
    declared={tuple(sorted(tuple(k) for k in c['ends'])) for c in p.read(ROOT/'inputs/connections.json') if c['type']=='disulf'}
    assert missing and missing<=declared,'Only deposited missing disulfides may be patched'
    shutil.copyfile(ROOT/'topology/topology_verification.json',ROOT/'topology/autodetection_verification.json')
    code='structure @@receptor.psf end\ntopology @@TOPPAR:protein-allhdg5-4.top end\ncoor @@topology_generated.pdb\n'
    for a,b in sorted(missing):
        code+=f'patch DISU reference=1=(segid A and resid {a[0]}) reference=2=(segid A and resid {b[0]}) end\n'
    code+='write structure output=declared_patched.psf end\nwrite coor output=declared_patched.pdb end\n'
    cns_run('declared_disulfide_patch',code)
    shutil.copyfile(WORK/'declared_patched.psf',WORK/'receptor.psf')
    shutil.copyfile(WORK/'declared_patched.pdb',WORK/'topology_generated.pdb')
    p.dump(ROOT/'topology/explicit_declared_patches.json',dict(reason='Automatic 2.2 A cutoff missed deposited disulfide; restore source chemistry, do not loosen distance detection.',patches=sorted(missing)))
    validate_topology()


def restore_scratch():
    """Recover only from archived copies when WSL removes ephemeral /tmp."""
    if WORK.exists():
        return
    WORK.mkdir(parents=True,exist_ok=False)
    shutil.copyfile(ROOT/'inputs/receptor.pdb',WORK/'receptor.pdb')
    generated=ROOT/'topology/run/0_topoaa'
    for name,fallback in [('receptor.psf',next(generated.glob('*.psf'))),('topology_generated.pdb',next(generated.glob('*_haddock.pdb')))]:
        source=ROOT/'topology'/name
        shutil.copyfile(source if source.exists() else fallback,WORK/name)
    for name in ('restored.pdb',):
        if (ROOT/'topology'/name).exists():
            shutil.copyfile(ROOT/'topology'/name,WORK/name)
    p.dump(ROOT/'scratch_recovery.json',dict(reason='Ephemeral WSL /tmp directory disappeared between invocations; restore archived topology without rerunning generation.',persistent_scratch=str(WORK)))


def cns_run(name,code):
    env=dict(os.environ,TOPPAR=str(PKG/'cns/toppar'),MODULE=str(PKG/'modules/refinement/emref/cns'),MODDIR='.',OMP_NUM_THREADS='1')
    code+='\nstop\n'
    (ROOT/'relaxation'/f'{name}.inp').write_text(code)
    start=time.monotonic()
    run=subprocess.run([str(cns_exec)],input=code,text=True,capture_output=True,cwd=WORK,env=env,timeout=900)
    (ROOT/'relaxation'/f'{name}.out.gz').write_bytes(gzip.compress(run.stdout.encode()))
    (ROOT/'relaxation'/f'{name}.stderr').write_text(run.stderr)
    record=dict(returncode=run.returncode,seconds=time.monotonic()-start)
    p.dump(ROOT/'relaxation'/f'{name}_execution.json',record)
    assert run.returncode==0 and 'Program stopped at:' in run.stdout and not re.search(r'%\S+-(?:ERR|ERROR)',run.stdout),name+' CNS error'
    return run.stdout


def relax():
    restore_scratch()
    assert p.read(ROOT/'topology/topology_verification.json')['all_passed']
    header='structure @@receptor.psf end\nevaluate ($ligand_param_fname="")\n@MODULE:read_param.cns\n'
    energy='flags exclude * include bond angl dihe impr vdw harm end\nenergy end\n'
    first=header+'coor @@restored.pdb\nfix select=(not hydrogen) end\n'+energy
    first+='display GEOMETRY_INITIAL $ener $bond $angl $dihe $impr $vdw\nminimize powell nstep=500 drop=0.01 end\n'+energy
    first+='display GEOMETRY_H_COMPLETE $ener $bond $angl $dihe $impr $vdw\nwrite coor output=h_completed.pdb end\n'
    hlog=cns_run('hydrogen_completion',first)
    alias={tuple(r['source']):tuple(r['topology']) for r in p.read(ROOT/'topology/observed_atom_aliases.json')}
    aa,_=signature(WORK/'receptor.psf')
    serial={ (int(r['residue_id']),r['atom_name']):int(r['id']) for r in aa}
    fixed=[alias[tuple(k)] for k in p.read(ROOT/'inputs/boundary_policy.json')['fixed_atom_keys']]
    second=header+'coor @@h_completed.pdb\ndo (store1=0) (all)\n'
    second+=''.join(f'do (store1=1) (id {serial[k]})\n' for k in fixed)
    second+='fix select=(attribute store1 > 0) end\ndo (refx=x) (all)\ndo (refy=y) (all)\ndo (refz=z) (all)\nrestraints harmonic exponent=2 end\ndo (harm=0) (all)\ndo (harm=10) (not hydrogen and attribute store1 = 0)\n'
    second+=energy+'display GEOMETRY_BEFORE $ener $bond $angl $dihe $impr $vdw\n'
    second+='minimize powell nstep=2000 drop=0.01 end\n'+energy
    second+='display GEOMETRY_AFTER $ener $bond $angl $dihe $impr $vdw\nwrite coor output=relaxed.pdb end\n'
    log=cns_run('restrained_receptor',second)
    for name in ('h_completed.pdb','relaxed.pdb'):
        shutil.copyfile(WORK/name,ROOT/'relaxation'/name)
    markers={m[1]:[float(v) for v in m[2].split()] for m in re.finditer(r'^GEOMETRY_(\w+)\s+([^\n]+)$',hlog+'\n'+log,re.M)}
    p.dump(ROOT/'relaxation/energies.json',dict(columns=['total','bond','angle','dihedral','improper','vdw'],values=markers,
        note='Same CNS geometry-only potential; no electrostatic, solvent, affinity or docking score.'))
    print(json.dumps(markers),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['initialize','topology','patch_declared_disulfides','relax'])
    globals()[parser.parse_args().action]()
