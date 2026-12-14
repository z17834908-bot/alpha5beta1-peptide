"""Bounded, explicitly RGD-specific metal-geometry/local-refinement controls."""
import argparse
import gzip
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.vectors import calc_dihedral
from haddock.core.defaults import cns_exec
from audit_a5b1_haddock_native import atoms, ligand_geometry_audit
from audit_a5b1_restraint_metal import Engine, dump, markers, moved_line, noe_block, sha
from evaluate_a5b1_haddock_native import evaluate_pose, prepare_reference
from manage_a5b1_diverse_control import physical_assignments
from prepare_a5b1_rebuilt_rules import assert_no_empty_selections
from run_a5b1_native_start_diagnostic import dynamics_steps

OXYGENS=[(1,'O'),(2,'O'),(3,'O'),(3,'OD1'),(3,'OD2'),(4,'O'),(4,'OD1'),(5,'O'),(5,'OXT')]
FRAME=[(1132,'OG'),(1134,'OG'),(1229,'OE1')]
BOUNDS={'near':[1.8,2.4],'other_Asp_min':3.0,'other_oxygen_min':2.8,'receptor_oxygen_separation_min':2.2}


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def geometry_pairs(near):
    if near not in ('OD1','OD2'):
        raise ValueError('Only the two equivalent Asp carboxylate oxygens are supported')
    mg=('A',3010,'MG+2')
    rows=[]
    for resid,name in OXYGENS:
        if resid==3 and name==near:
            lower,upper=BOUNDS['near']
        elif resid==3 and name in ('OD1','OD2'):
            lower,upper=BOUNDS['other_Asp_min'],1000.
        else:
            lower,upper=BOUNDS['other_oxygen_min'],1000.
        rows.append((mg,('B',resid,name),lower,upper))
    rows.extend((('A',resid,name),('B',3,near),BOUNDS['receptor_oxygen_separation_min'],1000.)
                for resid,name in FRAME)
    return rows


def selection(key):
    chain,resid,name=key
    return f'(segid {chain} and resid {resid} and name "{name}")'


def geometry_table(near):
    lines=[]
    for left,right,lower,upper in geometry_pairs(near):
        target=(lower+upper)/2 if upper<1000 else upper
        lines.append(f'assign {selection(left)} {selection(right)} {target:.4f} {target-lower:.4f} {upper-target:.4f}\n')
    return ''.join(lines)


def geometry_measurements(coords,near):
    rows=[]
    for left,right,lower,upper in geometry_pairs(near):
        distance=float(np.linalg.norm(coords[left]-coords[right]))
        violation=max(lower-distance,distance-upper,0.)
        rows.append({'left':left,'right':right,'distance_A':distance,'lower_A':lower,'upper_A':upper,'violation_A':violation})
    return {'near_oxygen':near,'all_pairs_within_guidance':all(r['violation_A']<1e-6 for r in rows),
            'squared_violation_sum_A2':sum(r['violation_A']**2 for r in rows),'pairs':rows}


def coords(path):
    return {key:atom.coord for key,atom in atoms(path).items()}


def verify_sequence(path):
    a=atoms(path)
    names=[a['B',i,'CA'].parent.resname for i in range(1,6)]
    if names!=['ARG','GLY','ASP','ASN','PRO']:
        raise ValueError('This prototype only accepts complete RGDNP controls')
    actual={(key[1],key[2]) for key,atom in a.items() if key[0]=='B' and atom.element=='O'}
    if actual!=set(OXYGENS):
        raise ValueError('Unexpected oxygen/terminal chemistry')


def swapped_labels(text):
    out=[]
    for line in text.splitlines(True):
        if line.startswith(('ATOM  ','HETATM')) and line[21]=='B' and int(line[22:26])==3:
            name=line[12:16].strip()
            if name in ('OD1','OD2'):
                line=line[:12]+(' OD2' if name=='OD1' else ' OD1')+line[16:]
        out.append(line)
    return ''.join(out)


def prepare(workspace,root):
    root.mkdir(parents=True,exist_ok=False)
    base=workspace/'peptide_runs'
    old=base/'a5b1-native-start-diagnostic-20261114'
    prototype={'id':'rgd_single_oxygen_geometry_v2','design_after_previous_results_inspected':True,
        'RGD_specific_mechanism_prior':True,'installed_forcefield_modified':False,
        'geometry_bounds_A':BOUNDS,'hbon_force_scale':1000,'weights_not_searched':True,
        'equivalent_oxygen_branches':['OD1','OD2'],'branch_selection':'lowest final HADDOCK score, filename breaks ties; never experimental RMSD',
        'coordinates_of_experimental_peptide_used_in_controls':True,'independent_blind_validation':False,
        '4WK0_role':'Previously inspected independent experimental geometry used as a compatibility check; not held-out validation.',
        'direction_model':'minimum O--O separations from 3 receptor-site oxygens; excludes occupied regions, not a complete angular/water model',
        'local_control_sources':['native_reference','v1_local_metal_lost','wrong_dual_oxygen_score_first'],
        'maximum_new_local_minimum_controls':6,'new_dynamics_steps':0,'new_rigidbody_sampling':0,
        'stop':'Static control failure stops refinement. Otherwise one batch of three starts times two equivalent-oxygen branches only; no new seeds or weight search.',
        'original_acceptance_gates_unchanged':True,'candidate_count_retained':9,'new_candidate_runs':0,
        'candidate_ranking_approved':False,'source_reference_paper':'https://pmc.ncbi.nlm.nih.gov/articles/PMC3317794/'}
    dump(root/'protocol.json',prototype)
    shutil.copytree(old/'prepared_run',root/'prepared_run')
    # Use the already tested zero-MD CNS workflow and unchanged minimizer.
    shutil.copyfile(old/'local_minimum_control/run/3_flexref/flexref_1.inp',root/'source_zero_MD.inp')
    inputs=Path(read(old/'preparation.json')['inputs'])
    native=base/'a5b1-restraint-metal-audit-20261114-v5/native_completion_1.pdb'
    sources={'native_reference':native,
        'v1_local_metal_lost':old/'local_minimum_control/run/3_flexref/flexref_1.pdb',
        'wrong_dual_oxygen_score_first':base/'a5b1-conformer-selection-20261114/diverse_flexref/run/3_flexref/flexref_2.pdb'}
    poses=root/'poses'
    poses.mkdir()
    for name,p in sources.items():
        verify_sequence(p)
        shutil.copyfile(p,poses/(name+'.pdb'))
    text=native.read_text()
    (poses/'native_swapped.pdb').write_text(swapped_labels(text))
    a=coords(native)
    mg=a['A',3010,'MG+2']
    near=a['B',3,'OD1']-mg
    near=near/np.linalg.norm(near)
    occupied=a['A',1132,'OG']-mg
    occupied=occupied/np.linalg.norm(occupied)
    synthetic={'synthetic_overclose':{('B',3,'OD1'):mg+1.4*near},
        'synthetic_wrong_Asn':{('B',4,'OD1'):mg+2.1*near},
        'synthetic_occupied_direction':{('B',3,'OD1'):mg+2.1*occupied}}
    for name,changes in synthetic.items():
        lines=[]
        for line in text.splitlines(True):
            if line.startswith(('ATOM  ','HETATM')):
                key=(line[21],int(line[22:26]),line[12:16].strip())
                if key in changes:
                    line=moved_line(line,changes[key])
            lines.append(line)
        (poses/(name+'.pdb')).write_text(''.join(lines))
    lines=[]
    for line in text.splitlines(True):
        if line.startswith(('ATOM  ','HETATM')) and line[21]=='B':
            line=moved_line(line,[float(line[i:i+8])+(80 if i==30 else 0) for i in (30,38,46)])
        lines.append(line)
    (poses/'synthetic_far.pdb').write_text(''.join(lines))
    for branch in ('OD1','OD2'):
        (root/f'geometry_{branch}.tbl').write_text(geometry_table(branch))
    heldout=base/'a5b1-rule-rebuild-20261114/checked_v1/4WK0.cif'
    model=MMCIFParser(QUIET=True).get_structure('independent',heldout)[0]
    h={('A',3010,'MG+2'):model['B'][('H_MG',501,' ')]['MG'].coord}
    for i,name in FRAME:
        h['A',i,name]=model['B'][i-1000][name].coord
    for i,resid in enumerate((1524,1525,1526),1):
        for atom in model['C'][resid]:
            h['B',i,atom.name]=atom.coord
    # Only resolved RGD atoms are available here; no fake complete peptide.
    heldout_rows=[]
    for branch in ('OD1','OD2'):
        pairs=[]
        for left,right,lower,upper in geometry_pairs(branch):
            if left in h and right in h:
                d=float(np.linalg.norm(h[left]-h[right]))
                pairs.append({'left':left,'right':right,'distance_A':d,'lower_A':lower,'upper_A':upper,
                    'violation_A':max(lower-d,d-upper,0.)})
        heldout_rows.append({'branch':branch,'all_resolved_pairs_within_guidance':all(r['violation_A']<1e-6 for r in pairs),'pairs':pairs})
    dump(root/'4WK0_geometry_compatibility.json',{'source':str(heldout),'sha256':sha(heldout),
        'previously_seen_design_datum':True,'full_redocking':False,'branches':heldout_rows})
    prep=read(old/'preparation.json')
    dump(root/'preparation.json',{'inputs':str(inputs),'source_zero_MD_sha256':sha(root/'source_zero_MD.inp'),
        'poses':{p.stem:{'path':str(p),'sha256':sha(p)} for p in poses.glob('*.pdb')},
        'branch_table_sha256':{b:sha(root/f'geometry_{b}.tbl') for b in ('OD1','OD2')},
        'original_installed_sources_sha256':prep['installed_sources_sha256'],
        'source_CNS_binary':prep['CNS_executable'],'source_CNS_sha256':prep['CNS_sha256'],
        'frozen_copy_sha256':{str(p.relative_to(root/'prepared_run')):sha(p) for p in (root/'prepared_run').rglob('*') if p.is_file()},
        'script_sha256_at_preparation':sha(Path(__file__))})
    print(json.dumps({'prepared':True,'poses':8,'branches':2,'maximum_local_minima':6}))


def static(root):
    destination=root/'static'
    destination.mkdir(exist_ok=False)
    prep=read(root/'preparation.json')
    scratch=Path(tempfile.mkdtemp(prefix='a5b1_geometry_static_'))
    for name,source in [('receptor.psf',root/'prepared_run/0_topoaa/receptor_haddock.psf'),
                        ('ligand.psf',root/'prepared_run/0_topoaa/peptide_ensemble_1_haddock.psf'),
                        ('patch_start.pdb',root/'poses/native_reference.pdb')]:
        shutil.copyfile(source,scratch/name)
        shutil.copyfile(source,destination/name)
    engine=Engine(scratch,destination)
    rows=[]
    for name,record in sorted(prep['poses'].items()):
        source=Path(record['path'])
        if sha(source)!=record['sha256']:
            raise ValueError('Frozen pose changed')
        shutil.copyfile(source,scratch/'pose.pdb')
        branch_rows=[]
        for branch in ('OD1','OD2'):
            if sha(root/f'geometry_{branch}.tbl')!=prep['branch_table_sha256'][branch]:
                raise ValueError('Frozen geometry table changed')
            log=engine.run(name+'_'+branch,engine.header('pose.pdb')+noe_block((root/f'geometry_{branch}.tbl').read_text(),'GEOMETRY',1000))
            assert_no_empty_selections(log)
            measured=geometry_measurements(coords(source),branch)
            branch_rows.append({'near_oxygen':branch,'CNS_geometry_energy':markers(log)['GEOMETRY'][0],**measured})
        rows.append({'pose':name,'source_sha256':record['sha256'],'branches':branch_rows,
                     'minimum_CNS_geometry_energy':min(r['CNS_geometry_energy'] for r in branch_rows)})
    index={r['pose']:r for r in rows}
    heldout=read(root/'4WK0_geometry_compatibility.json')
    checks={'native_unpenalized':index['native_reference']['minimum_CNS_geometry_energy']==0,
        'swapped_oxygen_labels_same_energy':abs(index['native_reference']['minimum_CNS_geometry_energy']-index['native_swapped']['minimum_CNS_geometry_energy'])<1e-6,
        'native_matches_literal_guidance':any(r['all_pairs_within_guidance'] for r in index['native_reference']['branches']),
        'known_Mg_loss_detected':index['v1_local_metal_lost']['minimum_CNS_geometry_energy']>0,
        'actual_double_oxygen_pose_detected':index['wrong_dual_oxygen_score_first']['minimum_CNS_geometry_energy']>0,
        'synthetic_failures_detected':all(index[n]['minimum_CNS_geometry_energy']>0 for n in index if n.startswith('synthetic_')),
        'independent_resolved_geometry_compatible':any(r['all_resolved_pairs_within_guidance'] for r in heldout['branches'])}
    dump(root/'static_summary.json',{'checks':checks,'passed':all(checks.values()),'rows':rows,'CNS_static_calls':engine.calls,
        'new_pose_sampling':0,'native_coordinates_used_for_diagnostics':True})
    print(json.dumps({'checks':checks,'passed':all(checks.values()),'static_CNS_calls':len(engine.calls)},indent=2))
    if not all(checks.values()):
        raise ValueError('Static geometry checks failed; no refinements allowed')


def refinement_input(text):
    if text.count('coor @@native_start.pdb')!=1 or text.count('eval ($input_pdb_filename_1="native_start.pdb")')!=1:
        raise ValueError('Expected the archived zero-MD input')
    text=text.replace('coor @@native_start.pdb','coor @@start.pdb').replace('input_pdb_filename_1="native_start.pdb"','input_pdb_filename_1="start.pdb"')
    audit=('noe scale dist 0 scale ambi 0 scale hbon 1000 end\nflags exclude * include noe end\n'
           'energy end\ndisplay AUDIT_FINAL_GEOMETRY $noe\nprint threshold=0.0 noe\nstop\n')
    text,n=re.subn(r'(?m)^stop\s*\Z',audit,text)
    if n!=1:
        raise ValueError('Unexpected final stop in archived CNS input')
    return text


def select_by_score(group):
    return min(group,key=lambda row:(row['evaluation']['score'],row['branch']))


def refine(root):
    if not read(root/'static_summary.json')['passed']:
        raise ValueError('Static gate has not passed')
    destination=root/'refinements'
    destination.mkdir(exist_ok=False)
    prep=read(root/'preparation.json')
    protocol=read(root/'protocol.json')
    source=root/'source_zero_MD.inp'
    if sha(source)!=prep['source_zero_MD_sha256']:
        raise ValueError('Frozen zero-MD CNS input changed')
    dump(root/'refinement_execution_started.json',{'cases':protocol['local_control_sources'],'branches':['OD1','OD2'],
        'script_sha256':sha(Path(__file__)),'new_MD_steps':0,'candidate_runs':0})
    shutil.copyfile(Path(__file__),root/'launch_a5b1_metal_geometry_control.py')
    reference=prepare_reference(Path(prep['inputs']))
    results=[]
    for name in protocol['local_control_sources']:
        for branch in ('OD1','OD2'):
            case=destination/f'{name}_{branch}'
            case.mkdir()
            scratch=Path(tempfile.mkdtemp(prefix='a5b1_geometry_local_'))
            shutil.copytree(root/'prepared_run',scratch/'run')
            stage=scratch/'run/3_flexref'
            shutil.copyfile(root/'poses'/f'{name}.pdb',stage/'start.pdb')
            shutil.copyfile(root/f'geometry_{branch}.tbl',scratch/'run/data/3_flexref/metal_lower_bounds.tbl')
            inp=stage/'flexref_1.inp'
            inp.write_text(refinement_input(source.read_text()))
            if physical_assignments(inp)!=physical_assignments(source):
                raise ValueError('Unexpected physical parameter change')
            engine=Engine(stage,case)
            start=time.monotonic()
            try:
                with inp.open() as stdin,(stage/'flexref_1.out').open('w') as stdout,(stage/'flexref_1.err').open('w') as stderr:
                    p=subprocess.run([str(cns_exec)],
                        stdin=stdin,stdout=stdout,stderr=stderr,cwd=stage,env=engine.env,timeout=180)
            except subprocess.TimeoutExpired:
                dump(case/'timeout.json',{'seconds':time.monotonic()-start})
                shutil.copytree(scratch/'run',case/'run')
                raise
            shutil.copytree(scratch/'run',case/'run')
            stage=case/'run/3_flexref'
            log=(stage/'flexref_1.out').read_text()
            (stage/'flexref_1.out.gz').write_bytes(gzip.compress(log.encode()))
            assert_no_empty_selections(log)
            if p.returncode or 'Program stopped at:' not in log or 'OUTPUT: flexref_1.pdb' not in log or dynamics_steps(log)!=0:
                raise ValueError('Local refinement failed or unexpectedly executed dynamics')
            if re.search(r'%\S+-(?:ERR|ERROR)|%CNSsolve-ERR|^ENERGY PROBLEM, THE SYSTEM IS BLOWING UP',log,re.M):
                raise ValueError('CNS error during local refinement')
            pdb=stage/'flexref_1.pdb'
            geometry=ligand_geometry_audit(pdb)
            a=atoms(pdb)
            omega=[float(np.degrees(calc_dihedral(*[a[k].get_vector() for k in
                [('B',i,'CA'),('B',i,'C'),('B',i+1,'N'),('B',i+1,'CA')]]))) for i in range(1,5)]
            evaluation=evaluate_pose(pdb,reference)
            contact=1.6<=evaluation['Mg_Asp_OD_min_A']<=3.0
            result={'case':name,'branch':branch,'elapsed_seconds':time.monotonic()-start,'new_MD_steps':0,
                'output':str(pdb),'output_sha256':sha(pdb),'CNS_input_sha256':sha(stage/'flexref_1.inp'),
                'runtime_geometry_restraint_energy':markers(log)['FINAL_GEOMETRY'][0],
                'literal_geometry':geometry_measurements({k:v.coord for k,v in a.items()},branch),
                'ligand_geometry':geometry,'peptide_omega_degrees':omega,'all_peptide_bonds_trans':all(abs(x)>150 for x in omega),
                'evaluation':evaluation,'original_Asp_contact_passed':contact,
                'joint_original_passed':evaluation['passed'] and contact and geometry['passed'] and all(abs(x)>150 for x in omega),
                'physical_assignments_match_zero_MD_source':physical_assignments(stage/'flexref_1.inp')==physical_assignments(source),
                'Asp_oxygen_Mg_A':{n:float(np.linalg.norm(a['B',3,n].coord-a['A',3010,'MG+2'].coord)) for n in ('OD1','OD2')}}
            dump(case/'result.json',result)
            results.append(result)
            print(json.dumps({'completed_case':name,'branch':branch,'score':evaluation['score']},ensure_ascii=False),flush=True)
    selected=[]
    for name in protocol['local_control_sources']:
        group=[r for r in results if r['case']==name]
        first=select_by_score(group)
        selected.append(first)
    result={'profile':protocol['id'],'diagnostic_only':True,'native_coordinates_used_in_retention_controls':True,
        'blind_redocking_success':False,'selection_uses_native_RMSD':False,'new_local_minimum_results':len(results),
        'new_MD_steps':0,'new_rigidbody_sampling':0,'new_candidate_runs':0,'candidate_count_retained':9,
        'candidate_rank_updated':False,'candidate_ranking_approved':False,'all_results':results,'selected_by_score':selected,
        'native_retention_joint_passed':next(r for r in selected if r['case']=='native_reference')['joint_original_passed'],
        'lost_Mg_control_joint_passed':next(r for r in selected if r['case']=='v1_local_metal_lost')['joint_original_passed'],
        'wrong_pose_control_joint_passed':next(r for r in selected if r['case']=='wrong_dual_oxygen_score_first')['joint_original_passed'],
        'no_further_sampling_this_round':True}
    dump(root/'geometry_refinement_summary.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('all_results','selected_by_score')},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workspace',type=Path,default=Path('/mnt/e/生物信息学'))
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--action',choices=['prepare','static','refine'],required=True)
    args=parser.parse_args()
    if args.action=='prepare':
        prepare(args.workspace,args.root)
    elif args.action=='static':
        static(args.root)
    else:
        refine(args.root)
