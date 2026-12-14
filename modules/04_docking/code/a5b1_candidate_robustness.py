"""Frozen orientation/shape sensitivity expansion; never overwrite prior runs."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from datetime import datetime, timezone
import csv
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
import a5b1_candidate_explore as ex
from audit_a5b1_restraint_metal import dump,sha,psf_atoms,Engine,moved_line
from audit_a5b1_haddock_native import atoms,fit
from run_a5b1_native_start_diagnostic import dynamics_steps

PARENT=ex.ROOT
ROOT=ex.BASE/'peptide_runs/a5b1-candidate-robustness-20261117'
REPO=ex.REPO
read=ex.read
REGIONS=('alpha5_glycan','beta1_glycan','head_interface')


def freeze():
    ROOT.mkdir(exist_ok=False)
    assert read(PARENT/'final_verification.json')['all_passed']
    assert all(r['matches'] for r in ex.preserved())
    protocol=dict(id='a5b1_candidate_shape_orientation_expansion_v1',scope='exploratory sensitivity, not independent method validation',
        chemistry=read(PARENT/'protocol.json')['chemistry'],receptor='unchanged archived 4WK2 head PDB/PSF; sugars and 6Ca+1Mg fixed',
        regions='same three predefined landmarks, no reference/candidate coordinate restraints',
        shapes={'1':'prior repaired history seed20261112','2':'prior repaired history seed20261113',
            '3':'sequence-built initial alpha-like phi=-60 psi=-40','4':'sequence-built initial extended phi=-75 psi=145'},
        generated_shapes_are='sensitivity probes, not independent predictions or equilibrated solution structures',
        new_shape_preparation='sequence-specific topology; all new shapes 500 bonded-only plus 2000 full-forcefield isolated minimization; no extra score-guided retries',
        orientation_yaw_roll_degrees=[[0,0],[90,0],[180,180],[270,180]],
        placement='same principal-axis frame and outward-ray 0..80 A in .25 A steps; minimum initial receptor-peptide heavy distance 2.6 A',
        total_per_candidate=48,total=432,reused_results=108,new_jobs=324,
        same_CNS_input_as_parent=True,minimization='2 stages, <=500 steps/stage; 0 MD steps; standard scoring free-energy subroutine retained',
        score='vdw + .2*elec + desolv; no AIR; ascending score then job ID',
        workers=4,per_job_timeout_seconds=180,active_batch_seconds=7200,
        invalid_geometry='sequence/heavy atoms/L/trans/CN/internal clashes or receptor deformation >.003A or interface heavy overlap <1.6A',
        contact_handling='geometry-valid >=3 protein+glycan residue pairs is contact-qualified; additionally report protein>=3 and glycan>=3, never discard glycan-only as biological failure',
        primary_comparison='median of best contact-qualified score from each of four shapes, all regions pooled; require all four shapes represented',
        secondary_comparison='best individual score and protein-contact-only best score; not interchangeable with primary ranking',
        cluster_rule='within each candidate/region: best 3 contact-qualified results per shape, within 10 score units of regional best; deterministic score-ordered complete-link clustering; all backbone pair RMSD <=4 A in receptor frame AND all contact Jaccard >=.30',
        robustness_flag='cluster covers >=3 distinct starting shapes and includes a generated shape; heuristic sensitivity flag only, not affinity/function/validation',
        stopping='no additional starts or altered thresholds after results; execution failures preserved and batch stops dispatching; completed artifacts collected rather than rerun',
        no_new_reference_calculations=True,method_validation_flags_unchanged=True,frozen_UTC=datetime.now(timezone.utc).isoformat())
    dump(ROOT/'protocol.json',protocol)
    shutil.copyfile(ROOT/'protocol.json',REPO/'config/a5b1_candidate_robustness_protocol_20261117.json')
    shutil.copyfile(ex.BASE/'peptide_runs/a5b1-robustness-resources-20261117.json',ROOT/'resources.json')
    shutil.copyfile(PARENT/'regions.json',ROOT/'regions.json')
    common=ROOT/'common';common.mkdir()
    for n in ('candidate.inp','receptor_haddock.pdb','receptor_haddock.psf'):
        shutil.copyfile(PARENT/'common'/n,common/n)
    files=[ex.MANIFEST,ex.PRESERVE,REPO/'config/a5b1_retained_candidates_20261114.fasta',REPO/'config/a5b1_screening_gate_20261114.json',
        PARENT/'summary.json',PARENT/'results.json',PARENT/'all_metrics.json',PARENT/'final_verification.json',
        ex.BASE/'peptide_runs/a5b1-relax-before-rank-20261117/summary.json',ex.REF/'inputs/input_manifest.json',Path(ex.__file__)]
    # Freeze every prior candidate artifact before doing any new work.
    parent_hashes={str(p):sha(p) for p in PARENT.rglob('*') if p.is_file()}
    dump(ROOT/'frozen_parent.json',dict(protocol_sha256=sha(ROOT/'protocol.json'),sources={str(p):sha(p) for p in files},parent_files=parent_hashes))
    print(json.dumps(dict(new_jobs=324,reused=108,prior_files_frozen=len(parent_hashes))),flush=True)


def audit_peptide(p,sequence):
    rs=ex.residues(p);geo=ex.geometry(rs,sequence,True)
    psf=p.with_suffix('.psf');rows=psf_atoms(psf);ids={r['id']:r for r in rows};d=MMCIF2Dict(psf)
    pairs=[(ids[a],ids[b]) for a,b in zip(d['_cns_mtf_bond.id[1]'],d['_cns_mtf_bond.id[2]']) if a in ids and b in ids]
    cn=sum(a['residue_id']!=b['residue_id'] and {a['atom_name'],b['atom_name']}=={'C','N'} for a,b in pairs)
    ss=sum(a['atom_name']==b['atom_name']=='SG' for a,b in pairs)
    charge=sum(float(r['charge']) for r in rows);expected=sequence.count('K')+sequence.count('R')-sequence.count('D')-sequence.count('E')
    chemistry=dict(sequence_geometry=geo['passed'],fourteen_peptide_bonds=cn==14,no_disulfides=ss==0,
        charge_correct=abs(charge-expected)<.01,N_terminal=all(n in rs[0] for n in ('HT1','HT2','HT3')),
        C_terminal='OXT' in rs[-1],Cys_SH=all('HG' in r for r in rs if r.resname=='CYS'),
        His_NE2=all('HE2' in r and 'HD1' not in r for r in rs if r.resname=='HIS'))
    return dict(pdb=str(p),sha256=sha(p),psf_sha256=sha(psf),charge=charge,geometry=geo,checks=chemistry,passed=all(chemistry.values()))


def prepare_candidate(c):
    idx=c['inventory_index_not_rank'];case=ROOT/'new_shapes'/f'candidate_{idx:02}';case.mkdir(parents=True,exist_ok=False)
    work=Path(tempfile.mkdtemp(prefix='a5rob_top_'));lines=[];templates=[]
    for model,(phi,psi) in enumerate(((-60.,-40.),(-75.,145.)),1):
        s=read_PIC_seq(SeqRecord(Seq(c['sequence']),id='candidate'),chain='B');chain=s[0]['B']
        for i,r in enumerate(chain):
            if i:
                r.internal_coord.set_angle('phi',-60. if r.resname=='PRO' else phi)
                r.internal_coord.set_angle('omg',180.)
            if i<14:r.internal_coord.set_angle('psi',psi)
        chain.internal_to_atom_coordinates()
        io=PDBIO();io.set_structure(s);p=case/f'initial_shape{model+2}.pdb';io.save(str(p));templates.append(dict(path=str(p),sha256=sha(p),phi=phi,psi=psi))
        lines+=[f'MODEL     {model:4d}']+[l for l in p.read_text().splitlines() if l.startswith('ATOM')]+['ENDMDL']
    (work/'peptide.pdb').write_text('\n'.join(lines)+'\nEND\n')
    his=[i+1 for i,a in enumerate(c['sequence']) if a=='H']
    cfg='run_dir="run"\nmode="local"\nncores=1\npostprocess=false\nclean=false\nmolecules=["peptide.pdb"]\n[topoaa]\nautohis=false\ndisulphide_dist=0.0\n[topoaa.mol1]\ncharged_nter=true\ncharged_cter=true\n'
    cfg+=f'nhise={len(his)}\n'+''.join(f'hise_{i}={n}\n' for i,n in enumerate(his,1))
    (work/'workflow.cfg').write_text(cfg);(case/'workflow.cfg').write_text(cfg);shutil.copyfile(work/'peptide.pdb',case/'topology_input.pdb')
    exe=ex.BASE/'peptide_envs/haddock3-py311/bin/haddock3'
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PATH=str(exe.parent)+os.pathsep+os.environ['PATH'])
    try:ex.supervise([str(exe),'workflow.cfg'],work,case,300,env=env)
    finally:
        if (work/'run').exists():shutil.copytree(work/'run',case/'run')
    results=[]
    for i in (1,2):
        original=case/'run/0_topoaa'/f'peptide_{i}_haddock.pdb';dest=case/f'shape{i+2}';dest.mkdir()
        scratch=Path(tempfile.mkdtemp(prefix='a5rob_relax_'))
        shutil.copyfile(original,scratch/'peptide.pdb');shutil.copyfile(original.with_suffix('.psf'),scratch/'peptide.psf')
        code=('structure @@peptide.psf end\nevaluate ($ligand_param_fname="")\n@MODULE:read_param.cns\n'
            'coor @@peptide.pdb\nparameter nbonds eps=1.0 rdie shift switch end end\n'
            'flags exclude * include bond angle impr dihe end\nminimize powell nstep=500 drop=0.001 nprint=100 end\n'
            'flags include vdw elec end\nminimize powell nstep=2000 drop=0.001 nprint=100 end\nwrite coordinates output=relaxed.pdb end\n')
        Engine(scratch,dest).run('staged_relax',code)
        p=dest/'relaxed.pdb';shutil.copyfile(scratch/'relaxed.pdb',p);shutil.copyfile(original.with_suffix('.psf'),p.with_suffix('.psf'))
        results.append(dict(shape=i+2,**audit_peptide(p,c['sequence'])))
    dump(case/'audit.json',dict(index=idx,candidate_id=c['candidate_id'],sequence=c['sequence'],templates=templates,results=results))
    if not all(r['passed'] for r in results):raise ValueError(f'New shapes failed: candidate {idx}')
    print(json.dumps(dict(candidate=idx,prepared_shapes=2,passed=True)),flush=True)
    return results


def prepare():
    if (ROOT/'shape_manifest.json').exists():raise ValueError('Shapes already prepared')
    candidates=read(ex.MANIFEST)['candidates']
    with ThreadPoolExecutor(max_workers=4) as pool:
        new=list(pool.map(prepare_candidate,candidates))
    rows=[]
    for c,new_rows in zip(candidates,new):
        idx=c['inventory_index_not_rank'];historical=read(PARENT/'topology'/f'candidate_{idx:02}'/'audit.json')
        for shape,h in enumerate(historical,1):rows.append(dict(index=idx,candidate_id=c['candidate_id'],sequence=c['sequence'],shape=shape,origin='historical',**audit_peptide(Path(h['pdb']),c['sequence'])))
        for r in new_rows:rows.append(dict(index=idx,candidate_id=c['candidate_id'],sequence=c['sequence'],origin='sequence_probe',**r))
    assert len(rows)==36 and all(r['passed'] for r in rows)
    diversity=[]
    for c in candidates:
        subset=[s for s in rows if s['index']==c['inventory_index_not_rank']]
        for i,a in enumerate(subset):
            for b in subset[i+1:]:
                x,y=[np.array([r['CA'].coord for r in ex.residues(s['pdb'])]) for s in (a,b)]
                diversity.append(dict(index=c['inventory_index_not_rank'],shape_a=a['shape'],shape_b=b['shape'],CA_fit_RMSD_A=fit(x,y)[2]))
    dump(ROOT/'shape_manifest.json',rows);dump(ROOT/'shape_diversity.json',diversity)


def orientation_matrix(which):
    yaw,roll=read(ROOT/'protocol.json')['orientation_yaw_roll_degrees'][which]
    return Rotation.from_euler('x',roll,degrees=True).as_matrix().T@Rotation.from_euler('z',yaw,degrees=True).as_matrix().T


def generate():
    shapes=read(ROOT/'shape_manifest.json');assert len(shapes)==36 and all(s['passed'] for s in shapes)
    common=ROOT/'common';startdir=ROOT/'starts';startdir.mkdir(exist_ok=False)
    receptor=common/'receptor_haddock.pdb';ra=atoms(receptor);tree=cKDTree([a.coord for a in ra.values() if a.element not in ('H','D')])
    rec_lines=[l for l in receptor.read_text().splitlines() if l.startswith(('ATOM','HETATM'))]
    oldposes={p['job']:p for p in read(PARENT/'poses.json')};oldresults={r['job']:r for r in read(PARENT/'results.json')}
    poses=[];reuse=[]
    for s in shapes:
        idx=s['index'];shape=s['shape'];p=Path(s['pdb']);lines=[l for l in p.read_text().splitlines() if l.startswith(('ATOM','HETATM'))]
        xyz=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in lines]);mask=np.array([not l[12:16].strip().startswith(('H','D')) for l in lines])
        ca=np.array([r['CA'].coord for r in ex.residues(p)]);origin=ca.mean(0);axes=np.linalg.svd(ca-origin,full_matrices=False)[2]
        if np.dot(axes[0],ca[-1]-ca[0])<0:axes[0]*=-1
        axes[2]=np.cross(axes[0],axes[1]);q=(xyz-origin)@axes.T
        psf=p.with_suffix('.psf').read_text();psf=re.sub(r"(?m)^(\s*\d+\s+)'A'(\s+'\d+'\s+)",r"\1'B'\2",psf)
        target=common/f'c{idx:02}_s{shape}.psf';target.write_text(psf)
        for reg in read(ROOT/'regions.json'):
            n=np.array(reg['outward_normal']);temp=np.array([1.,0,0]) if abs(n[0])<.8 else np.array([0.,1,0]);t=np.cross(n,temp);t/=np.linalg.norm(t)
            basis=np.array([t,np.cross(n,t),n])
            for orientation in range(4):
                job=f'c{idx:02}_s{shape}_{reg["name"]}_r{orientation}'
                if shape<=2 and orientation<=1:
                    old=oldposes[job];r=oldresults[job]
                    assert sha(Path(old['path']))==old['sha256'] and sha(Path(r['output']))==r['output_sha256']
                    assert target.read_text()==Path(old['psf']).read_text()
                    inp=PARENT/'jobs'/job/'run/3_flexref/flexref_1.inp'
                    assert sha(inp)==sha(common/'candidate.inp')
                    poses.append(dict(**old,reused=True,origin='historical'))
                    reuse.append(dict(**r,reused=True,origin='historical',original_case=str(PARENT/'jobs'/job)))
                    continue
                placed=q@orientation_matrix(orientation)@basis
                for shift in np.arange(0,80.01,.25):
                    final=placed+np.array(reg['center'])+shift*n;minimum=float(tree.query(final[mask])[0].min())
                    if minimum>=2.6:break
                else:raise ValueError('Placement failed')
                ligand=[]
                for line,x in zip(lines,final):
                    line=line.ljust(80);line=line[:21]+'B'+line[22:72]+'B   '+line[76:];ligand.append(moved_line(line,x))
                path=startdir/(job+'.pdb');path.write_text('\n'.join(rec_lines+ligand)+'\nEND\n')
                poses.append(dict(job=job,index=idx,candidate_id=s['candidate_id'],sequence=s['sequence'],shape=shape,region=reg['name'],rotation=orientation*90,
                    roll=0 if orientation<2 else 180,origin=s['origin'],path=str(path),sha256=sha(path),psf=str(target),psf_sha256=sha(target),
                    initial_minimum_interheavy_A=minimum,radial_translation_A=float(shift),reused=False))
    assert len(poses)==432 and len(reuse)==108 and sum(not p['reused'] for p in poses)==324
    dump(ROOT/'poses.json',poses);dump(ROOT/'reused_results.json',reuse)
    sources={Path(__file__),Path(ex.__file__)}
    import sys
    sources.update(Path(m.__file__).resolve() for m in sys.modules.values() if getattr(m,'__file__',None) and Path(m.__file__).resolve().parent==Path(__file__).resolve().parent)
    snap=ROOT/'source_snapshots';snap.mkdir()
    for p in sources:shutil.copyfile(p,snap/p.name)
    dump(ROOT/'frozen_run.json',dict(protocol_sha256=sha(ROOT/'protocol.json'),sources={str(p):sha(p) for p in sources},
        records={n:sha(ROOT/n) for n in ('poses.json','reused_results.json','shape_manifest.json','shape_diversity.json','regions.json')},
        common={str(p):sha(p) for p in common.iterdir() if p.is_file()},frozen_UTC=datetime.now(timezone.utc).isoformat()))
    print(json.dumps(dict(total=432,new=324,reused=108)),flush=True)


def check_frozen():
    f=read(ROOT/'frozen_run.json');assert sha(ROOT/'protocol.json')==f['protocol_sha256']
    for group in ('sources','common'):
        assert all(sha(Path(p))==h for p,h in f[group].items()),group
    assert all(sha(ROOT/n)==h for n,h in f['records'].items())
    return f


def run():
    check_frozen();ex.ROOT=ROOT
    poses=read(ROOT/'poses.json');rows=read(ROOT/'reused_results.json');todo=[];failures=[]
    for p in poses:
        assert sha(Path(p['path']))==p['sha256'] and sha(Path(p['psf']))==p['psf_sha256']
        if p['reused']:continue
        case=ROOT/'jobs'/p['job']
        if (case/'result.json').exists():
            r=read(case/'result.json');assert sha(Path(r['output']))==r['output_sha256'];rows.append(r)
        elif case.exists():
            sup=read(case/'supervision.json')
            if sup['returncode'] or sup['timed_out']:raise ValueError('Unresolved archived failure, no automatic restart')
            rows.append(ex.collect_case(p,case))
        else:todo.append(p)
    previous=sum(read(p)['elapsed_seconds'] for p in (ROOT/'jobs').glob('*/supervision.json'))/4
    remaining=7200-previous
    if remaining<=0:raise ValueError('Active budget exhausted')
    deadline=time.monotonic()+remaining
    if not (ROOT/'batch_started.json').exists():dump(ROOT/'batch_started.json',dict(UTC=datetime.now(timezone.utc).isoformat(),new_jobs=324,reused=108))
    # Interleave candidates instead of completing the entire first candidate first.
    todo.sort(key=lambda p:(p['shape'],p['region'],p['rotation'],p['index']))
    queue=iter(todo)
    with ThreadPoolExecutor(max_workers=4) as pool:
        active={}
        def submit():
            if time.monotonic()>=deadline:failures.append(dict(error='Active deadline reached'));return
            p=next(queue,None)
            if p is not None:active[pool.submit(ex.run_case,p,deadline)]=p
        for _ in range(4):submit()
        while active:
            done,_=wait(active,return_when=FIRST_COMPLETED)
            for fu in done:
                p=active.pop(fu)
                try:rows.append(fu.result())
                except Exception as exc:failures.append(dict(job=p['job'],error=str(exc)))
                if not failures:submit()
            dump(ROOT/'progress.json',dict(completed=len(rows),new_completed=len(rows)-108,reused=108,total=432,failed=len(failures),active=len(active),errors=failures))
            if len(rows)%16<4 or not active:print(json.dumps(dict(completed=len(rows),new_completed=len(rows)-108,failed=len(failures))),flush=True)
    dump(ROOT/'results.json',sorted(rows,key=lambda r:r['job']));dump(ROOT/'failures.json',failures)
    if failures or len(rows)!=432:raise RuntimeError('Batch incomplete, preserved for inspection')


def contact_flags(geometry_good,protein,glycan):
    return dict(contact_qualified=bool(geometry_good and protein+glycan>=3),
        protein_qualified=bool(geometry_good and protein>=3),glycan_qualified=bool(geometry_good and glycan>=3))


def measure(row,reference,mapping):
    aa=atoms(Path(row['output']));rk=[k for k,a in reference.items() if a.element not in ('H','D')]
    la=[(k,a) for k,a in aa.items() if k[0]=='B' and a.element not in ('H','D')]
    d=np.linalg.norm(np.array([aa[k].coord for k in rk])[:,None]-np.array([a.coord for k,a in la])[None,:],axis=2)
    pairs=sorted({(rk[i][1],la[j][0][1]) for i,j in np.argwhere(d<=5)})
    contacts=[dict(receptor_residue=a,native_chain=mapping[a]['native_chain'],native_number=mapping[a]['native_number'],receptor_name=mapping[a]['new_name'],peptide_residue=b,protein=mapping[a]['polymer']) for a,b in pairs]
    geo=ex.geometry([r for r in ex.residues(row['output']) if r.get_parent().id=='B'],row['sequence'],True)
    shift=max(float(np.linalg.norm(aa[k].coord-a.coord)) for k,a in reference.items());minimum=float(d.min())
    protein=sum(p['protein'] for p in contacts);glycan=sum(p['receptor_name'] in ('NAG','MAN','BMA') for p in contacts)
    good=geo['passed'] and shift<=.003 and minimum>=1.6
    return dict(**row,geometry=geo,context_max_atom_shift_A=shift,minimum_interheavy_A=minimum,protein_pairs=protein,glycan_pairs=glycan,
        geometry_passed=good,contacts=contacts,**contact_flags(good,protein,glycan))


def pair_metrics(a,b,coords):
    rms=float(np.sqrt(np.mean(np.sum((coords[a['job']]-coords[b['job']])**2,axis=1))))
    contacts=lambda r:{(c['receptor_residue'],c['peptide_residue']) for c in r['contacts'] if c['protein'] or c['receptor_name'] in ('NAG','BMA','MAN')}
    x,y=contacts(a),contacts(b);jacc=len(x&y)/len(x|y) if x|y else 0.
    return rms,jacc


def cluster_region(rows,coords):
    valid=[r for r in rows if r['contact_qualified']]
    if not valid:return []
    best=min(r['score'] for r in valid);pool=[]
    for s in range(1,5):pool+=sorted([r for r in valid if r['shape']==s and r['score']<=best+10],key=lambda r:(r['score'],r['job']))[:3]
    pool.sort(key=lambda r:(r['score'],r['job']));groups=[]
    for r in pool:
        for group in groups:
            if all(pair_metrics(r,q,coords)[0]<=4 and pair_metrics(r,q,coords)[1]>=.30 for q in group):group.append(r);break
        else:groups.append([r])
    reports=[]
    for group in groups:
        shapes=sorted({r['shape'] for r in group});pairs=[pair_metrics(a,b,coords) for i,a in enumerate(group) for b in group[i+1:]]
        reports.append(dict(jobs=[r['job'] for r in group],shapes=shapes,size=len(group),shape_count=len(shapes),best_score=min(r['score'] for r in group),
            worst_pair_RMSD_A=max((r[0] for r in pairs),default=0.),lowest_contact_Jaccard=min((r[1] for r in pairs),default=1.),
            robustness_flag=len(shapes)>=3 and any(s>=3 for s in shapes)))
    return sorted(reports,key=lambda g:(-g['shape_count'],g['best_score'],g['jobs'][0]))


def evaluate():
    check_frozen();rows=read(ROOT/'results.json');assert len(rows)==432
    reference=atoms(ROOT/'common/receptor_haddock.pdb');mapping={r['new_number']:r for r in read(ex.REF/'inputs/input_manifest.json')['receptor_residues']}
    measured=[];coords={};cached=ROOT/'metrics';cached.mkdir(exist_ok=True)
    for r in rows:
        dest=cached/(r['job']+'.json')
        if dest.exists():
            m=read(dest);assert m['output_sha256']==r['output_sha256']
        else:m=measure(r,reference,mapping);dump(dest,m)
        measured.append(m);a=atoms(Path(r['output']));coords[r['job']]=np.array([a['B',i,n].coord for i in range(1,16) for n in ('N','CA','C','O')])
    dump(ROOT/'all_metrics.json',measured)
    summaries=[];all_clusters=[];reps=ROOT/'representatives';reps.mkdir(exist_ok=True)
    for c in read(ex.MANIFEST)['candidates']:
        idx=c['inventory_index_not_rank'];sub=[r for r in measured if r['index']==idx]
        val=sorted([r for r in sub if r['contact_qualified']],key=lambda r:(r['score'],r['job']))
        shape_best=[next((r for r in val if r['shape']==s),None) for s in range(1,5)]
        median=float(np.median([r['score'] for r in shape_best])) if all(shape_best) else None
        perreg={};clusters=[]
        for reg in REGIONS:
            subreg=[r for r in sub if r['region']==reg];cl=cluster_region(subreg,coords)
            for g in cl:g.update(index=idx,region=reg)
            clusters+=cl
            perreg[reg]=dict(completed=len(subreg),contact_qualified=sum(r['contact_qualified'] for r in subreg),protein_qualified=sum(r['protein_qualified'] for r in subreg),
                glycan_qualified=sum(r['glycan_qualified'] for r in subreg),best_score=min((r['score'] for r in subreg if r['contact_qualified']),default=None))
        protein=next((r for r in val if r['protein_qualified']),None)
        for label,r in [('best_contact',val[0] if val else None),('best_protein',protein)]:
            if r:
                shutil.copyfile(r['output'],reps/f'candidate_{idx:02}_{label}_complex.pdb')
                lines=[l for l in Path(r['output']).read_text().splitlines() if l.startswith(('ATOM','HETATM')) and l[21]=='B']
                (reps/f'candidate_{idx:02}_{label}_peptide.pdb').write_text('\n'.join(lines)+'\nEND\n')
        summaries.append(dict(index=idx,candidate_id=c['candidate_id'],sequence=c['sequence'],completed=len(sub),new_completed=sum(not r['reused'] for r in sub),
            geometry_passed=sum(r['geometry_passed'] for r in sub),contact_qualified=len(val),protein_qualified=sum(r['protein_qualified'] for r in sub),glycan_qualified=sum(r['glycan_qualified'] for r in sub),
            primary_median_score=median,best_score=val[0]['score'] if val else None,best_job=val[0]['job'] if val else None,best_region=val[0]['region'] if val else None,
            best_protein_score=protein['score'] if protein else None,best_protein_job=protein['job'] if protein else None,
            shape_best=[dict(shape=s,job=r['job'],score=r['score'],region=r['region'],protein_pairs=r['protein_pairs'],glycan_pairs=r['glycan_pairs']) if r else dict(shape=s,job=None) for s,r in enumerate(shape_best,1)],
            robustness_flag=any(g['robustness_flag'] for g in clusters),max_cluster_shape_support=max((g['shape_count'] for g in clusters),default=0),by_region=perreg))
        all_clusters+=clusters
    ordered=sorted([c for c in summaries if c['primary_median_score'] is not None],key=lambda c:(c['primary_median_score'],c['index']))
    dump(ROOT/'clusters.json',all_clusters)
    dump(ROOT/'summary.json',dict(total=432,new=324,reused=108,candidates=summaries,primary_median_order=[c['index'] for c in ordered],
        best_individual_order=[c['index'] for c in sorted(summaries,key=lambda c:(c['best_score'] is None,c['best_score'] or 0,c['index']))],
        heuristic_robust_candidates=[c['index'] for c in summaries if c['robustness_flag']],method_validated=False,Gal3_function_proven=False))
    fields=['index','candidate_id','sequence','completed','new_completed','geometry_passed','contact_qualified','protein_qualified','glycan_qualified',
        'primary_median_score','best_score','best_region','best_protein_score','robustness_flag','max_cluster_shape_support']
    with (ROOT/'candidate_comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows({k:c[k] for k in fields} for c in summaries)
    print(json.dumps(dict(primary_order=[c['index'] for c in ordered],robust_candidates=[c['index'] for c in summaries if c['robustness_flag']]),ensure_ascii=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['freeze','prepare','generate','run','evaluate']);args=p.parse_args();globals()[args.action]()
