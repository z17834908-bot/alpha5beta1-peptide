"""Bounded sidechain/backbone coverage repair on the already-seen 4WK2 reference."""
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import heapq
import json
from pathlib import Path
import shutil
import time

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import a5b1_reference_ranking_check as reference
from a5b1_reference_ranking_check import CORE, FRAME, OXYGENS, read, peptide_audit
from a5b1_anchor_placement import unit, fibonacci_directions, circle_intersection, row_transform
from audit_a5b1_haddock_native import atoms
from audit_a5b1_restraint_metal import dump, sha, moved_line, psf_atoms

EXPECTED_PROTOCOL='b9b458c388d68628e93d9a23f88da8088366d3e741cbde87cc15125e78571d2f'


def protocol(root):
    if sha(root/'protocol.json')!=EXPECTED_PROTOCOL:
        raise ValueError('Frozen repair protocol changed')
    return read(root/'protocol.json')


def angle(x):
    a,b,c,d=x
    u=c-b; u=u/np.linalg.norm(u)
    v=a-b-np.dot(a-b,u)*u; w=d-c-np.dot(d-c,u)*u
    return np.degrees(np.arctan2(np.dot(np.cross(u,v),w),np.dot(v,w)))


def downstream(graph,b,c):
    seen={c}; todo=[c]
    while todo:
        node=todo.pop()
        for nxt in graph[node]:
            if (node==c and nxt==b) or (node==b and nxt==c):continue
            if nxt not in seen:seen.add(nxt);todo.append(nxt)
    if b in seen:raise ValueError('Rotation would break a ring')
    return sorted(seen)


def set_torsion(x,indices,selected,target):
    _,b,c,_=indices
    current=angle(x[indices]); delta=np.radians((target-current+180)%360-180)
    rotation=Rotation.from_rotvec(delta*unit(x[c]-x[b])).as_matrix()
    out=x.copy(); out[selected]=(out[selected]-x[b])@rotation.T+x[b]
    error=abs((angle(out[indices])-target+180)%360-180)
    if error>1e-7:raise ValueError('Torsion sign or rotation error')
    return out


def topology_graph(psf,keys):
    rows=psf_atoms(psf); mapping={r['id']:keys.index(('B',int(r['residue_id']),r['atom_name'])) for r in rows}
    d=MMCIF2Dict(psf); edges=[]; graph={i:set() for i in range(len(keys))}
    for a,b in zip(d['_cns_mtf_bond.id[1]'],d['_cns_mtf_bond.id[2]']):
        if (a,b)==('-1','-1'):continue
        i,j=mapping[a],mapping[b];edges.append((i,j));graph[i].add(j);graph[j].add(i)
    return graph,np.asarray(edges)


def prepare(root):
    protocol(root)
    parent=root.parent/'a5b1-4WK2-ranking-20261115'
    if not read(parent/'final_provenance.json')['all_checks_passed']:
        raise ValueError('Parent archive incomplete')
    shutil.copytree(parent/'common',root/'common')
    shutil.copyfile(parent/'preparation.json',root/'preparation.json')
    (root/'inputs').mkdir();shutil.copyfile(parent/'inputs/input_manifest.json',root/'inputs/input_manifest.json')
    topo=parent/'topology_job/run/0_topoaa'
    receptor=root/'receptor.pdb';shutil.copyfile(topo/'receptor_haddock.pdb',receptor)
    out=root/'conformers';out.mkdir()
    rng=np.random.default_rng(37219);records=[]
    torsions={}
    for i in range(1,7):
        if 1<i<6:torsions[f'phi{i}']=[('B',i-1,'C'),('B',i,'N'),('B',i,'CA'),('B',i,'C')]
        if i<6:torsions[f'psi{i}']=[('B',i,'N'),('B',i,'CA'),('B',i,'C'),('B',i+1,'N')]
    for i,chain in [(2,['N','CA','CB','CG','CD','NE','CZ']),(4,['N','CA','CB','CG','OD1'])]:
        for j in range(len(chain)-3):torsions[f'chi{i}_{j+1}']=[('B',i,n) for n in chain[j:j+4]]
    for arm in ('sidechain_only','backbone_and_sidechain'):
        for parent_id in range(1,17):
            source=topo/f'peptide_ensemble_{parent_id}_haddock.pdb';a=atoms(source);keys=list(a)
            x0=np.asarray([a[k].coord for k in keys],dtype=float)
            graph,edges=topology_graph(source.with_suffix('.psf'),keys)
            rotations={name:([keys.index(k) for k in kk],downstream(graph,keys.index(kk[1]),keys.index(kk[2]))) for name,kk in torsions.items()}
            heavy=[j for j,k in enumerate(keys) if a[k].element not in ('H','D')]
            lines=[l for l in source.read_text().splitlines(True) if l.startswith(('ATOM  ','HETATM'))]
            line_keys=[('B',int(l[22:26]),l[12:16].strip()) for l in lines]
            lengths=np.linalg.norm(x0[edges[:,0]]-x0[edges[:,1]],axis=1);accepted=0;rejects=0
            for attempt in range(256):
                targets={};x=x0.copy()
                if arm=='backbone_and_sidechain':
                    for i in range(1,6):
                        if i in (1,3):phi,psi=rng.uniform(-180,180,2)
                        else:
                            phi,psi=np.asarray([(-60,-40),(-120,130),(-75,145)])[rng.integers(3)]+rng.uniform(-20,20,2)
                        if f'phi{i}' in rotations:targets[f'phi{i}']=float(phi)
                        targets[f'psi{i}']=float(psi)
                for name in rotations:
                    if name.startswith('chi'):
                        targets[name]=float(rng.uniform(-180,180) if name=='chi4_2' else rng.choice([-60.,60.,180.])+rng.uniform(-15,15))
                for name,target in targets.items():
                    ids,mobile=rotations[name];x=set_torsion(x,ids,mobile,target)
                dd=np.linalg.norm(x[heavy,None]-x[None,heavy],axis=2);np.fill_diagonal(dd,np.inf)
                if dd.min()<=.95:rejects+=1;continue
                change=float(np.max(np.abs(np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1)-lengths)))
                if change>1e-7:raise ValueError('Torsion rotations changed bond lengths')
                cid=len(records)+1;path=out/f'conformer_{cid:03d}.pdb'
                path.write_text('REMARK generic torsion resampling; no experimental peptide coordinates\n'+''.join(moved_line(l,x[keys.index(k)]) for l,k in zip(lines,line_keys))+'END   \n')
                audit=peptide_audit(path)
                if not audit['passed']:
                    raise ValueError('Generated chemistry failed; stop rather than regenerate after evaluation')
                parsed=atoms(path);saved=np.asarray([parsed[k].coord for k in keys])
                round_change=float(np.max(np.abs(np.linalg.norm(saved[edges[:,0]]-saved[edges[:,1]],axis=1)-lengths)))
                if round_change>.003:raise ValueError('PDB rotation changed bonds beyond rounding')
                records.append({'conformer_id':cid,'arm':arm,'parent_id':parent_id,'attempt':attempt,'file':path.name,'path':str(path),
                    'sha256':sha(path),'parent_sha256':sha(source),'torsion_targets':targets,'bond_change_A':round_change,'chemistry':audit})
                accepted+=1
                if accepted==4:break
            if accepted!=4:raise ValueError('Fixed conformer attempt budget exhausted')
            print(json.dumps({'arm':arm,'parent':parent_id,'accepted':accepted,'rejected':rejects}),flush=True)
    dump(root/'conformer_manifest.json',records)
    dump(root/'reuse_manifest.json',{'parent':str(parent),'receptor_sha256':sha(receptor),'topology_regeneration':0,
        'new_conformer_count':len(records),'native_peptide_used_in_generation':False,
        'common':{str(p.relative_to(root/'common')):sha(p) for p in (root/'common').rglob('*') if p.is_file()},
        'preparation_sha256':sha(root/'preparation.json'),'input_manifest_sha256':sha(root/'inputs/input_manifest.json')})


def place_one(root,record):
    rec=atoms(root/'receptor.pdb');spec=read(root/'preparation.json')
    mg=rec[tuple(spec['Mg'])].coord.astype(float);dox=[rec['A',227,n].coord.astype(float) for n in ('OD1','OD2')]
    frame=np.asarray([rec[k].coord for k in FRAME],dtype=float)
    axis1=unit(np.mean(dox,axis=0)-mg);axis2=unit(frame[0]-mg-np.dot(frame[0]-mg,axis1)*axis1)
    basis=np.asarray([axis1,axis2,np.cross(axis1,axis2)])
    targets=mg+2.1*fibonacci_directions(42,basis)
    targets=targets[np.min(np.linalg.norm(targets[:,None]-frame[None],axis=2),axis=1)>=2.2]
    tree=cKDTree(np.asarray([a.coord for a in rec.values() if a.element not in ('H','D')]))
    source=Path(record['path']);a=atoms(source);keys=[k for k,v in a.items() if v.element not in ('H','D')]
    index={k:i for i,k in enumerate(keys)};xyz0=np.asarray([a[k].coord for k in keys],dtype=float);core_ids=[index[k] for k in CORE]
    heap=[];tried=0;clear_count=0;unique=0;phi=np.arange(24)*2*np.pi/24
    for near in ('OD1','OD2'):
        first=xyz0[index['B',4,near]];far_index=index['B',4,'OD2' if near=='OD1' else 'OD1']
        other_o=[index['B',i,n] for i,n in OXYGENS if not(i==4 and n in ('OD1','OD2'))]
        for arg in ('NH1','NH2'):
            second=xyz0[index['B',2,arg]];separation=np.linalg.norm(second-first);source_axis=unit(second-first)
            for target_first in targets:
                for receptor_o in dox:
                    circle=circle_intersection(target_first,receptor_o,separation,3.2,24,basis[1])
                    for target_second in circle:
                        target_axis=unit(target_second-target_first);initial=Rotation.align_vectors([target_axis],[source_axis])[0].as_matrix()
                        q=(xyz0-first)@initial.T;parallel=(q@target_axis)[:,None]*target_axis;perpendicular=q-parallel
                        xyz=parallel[None]+np.cos(phi)[:,None,None]*perpendicular[None]+np.sin(phi)[:,None,None]*np.cross(target_axis,q)[None]+target_first
                        tried+=24
                        valid=np.linalg.norm(xyz[:,far_index]-mg,axis=1)>=3.
                        valid&=np.min(np.linalg.norm(xyz[:,other_o]-mg,axis=2),axis=1)>=2.8
                        ids=np.flatnonzero(valid)
                        if not len(ids):continue
                        distances=tree.query(xyz[ids].reshape(-1,3),k=1,workers=1)[0].reshape(len(ids),len(keys))
                        clear=np.min(distances,axis=1)>=1.6;ids=ids[clear];distances=distances[clear];clear_count+=len(ids)
                        ranks=20*np.sum(np.maximum(2.4-distances,0)**2,axis=1)-np.sum(distances<4.5,axis=1)
                        for j,rank in zip(ids,ranks):
                            unique+=1
                            if len(heap)>=1024 and rank>=-heap[0][0]:continue
                            matrix,translation=row_transform(first,second,target_first,target_second,phi[j])
                            candidate={'coarse_score':float(rank),'matrix':matrix.tolist(),'translation':translation.tolist(),'core':xyz[j,core_ids].tolist(),'near':near,'Arg_atom':arg}
                            item=(-float(rank),unique,candidate)
                            if len(heap)<1024:heapq.heappush(heap,item)
                            else:heapq.heapreplace(heap,item)
    kept=[]
    for _,_,candidate in sorted(heap,key=lambda x:(-x[0],x[1])):
        if all(np.sqrt(np.mean(np.sum((np.asarray(candidate['core'])-np.asarray(x['core']))**2,axis=1)))>=1.5 for x in kept):
            kept.append(candidate)
            if len(kept)==2:break
    receptor_lines=[x for x in (root/'receptor.pdb').read_text().splitlines(True) if x.startswith(('ATOM  ','HETATM'))]
    poses=[]
    for i,c in enumerate(kept,1):
        path=root/'starting_poses'/f'repair_{record["conformer_id"]:03d}_{i}.pdb'
        matrix=np.asarray(c['matrix']);translation=np.asarray(c['translation'])
        lines=[moved_line(x,np.asarray([float(x[j:j+8]) for j in (30,38,46)])@matrix+translation) for x in source.read_text().splitlines(True) if x.startswith(('ATOM  ','HETATM'))]
        path.write_text('REMARK new generic sidechain/backbone placement\n'+''.join(receptor_lines+lines)+'END   \n')
        poses.append({'file':path.name,'path':str(path),'sha256':sha(path),'conformer_id':record['conformer_id'],'arm':record['arm'],'generation':c})
    return {'conformer_id':record['conformer_id'],'arm':record['arm'],'transforms':tried,'clear':clear_count,'exported':len(poses)},poses


def generate(root):
    protocol(root);records=read(root/'conformer_manifest.json');(root/'starting_poses').mkdir(exist_ok=False)
    statistics=[];poses=[]
    with ProcessPoolExecutor(max_workers=4) as pool:
        futures=[pool.submit(place_one,root,r) for r in records]
        for future in as_completed(futures):
            stats,pp=future.result();statistics.append(stats);poses.extend(pp)
            if len(statistics)%8==0:print(json.dumps({'shapes_placed':len(statistics),'exports_so_far':len(poses)}),flush=True)
    statistics.sort(key=lambda r:r['conformer_id']);poses.sort(key=lambda r:r['file'])
    dump(root/'generation_summary.json',{'statistics':statistics,'exported':len(poses),'transforms':sum(r['transforms'] for r in statistics),
        'shapes_exported':sum(r['exported']>0 for r in statistics),'native_peptide_used':False})
    dump(root/'poses.json',poses)
    if len(poses)<4:raise ValueError('Insufficient placements; stop')
    script=Path(__file__);deps=[script,Path(reference.__file__)]
    dump(root/'frozen_inputs.json',{'protocol_sha256':sha(root/'protocol.json'),'script_sha256':sha(script),
        'dependency_sha256':{str(p):sha(p) for p in deps},'poses_sha256':sha(root/'poses.json'),
        'conformer_manifest_sha256':sha(root/'conformer_manifest.json'),
        'common':{str(p.relative_to(root/'common')):sha(p) for p in (root/'common').rglob('*') if p.is_file()}})
    for p in deps:shutil.copyfile(p,root/('launch_'+p.name))


def placement_select(rows,coordinates,count=12,minimum=1.):
    selected=[]
    for row in sorted(rows,key=lambda r:(r['score'],r['file'])):
        x=np.asarray(coordinates[row['file']])
        if all(np.sqrt(np.mean(np.sum((x-coordinates[s['file']])**2,axis=1)))>=minimum for s in selected):
            selected.append(row)
            if len(selected)==count:break
    if len(selected)<4:raise ValueError('Fewer than four different placements')
    return selected


def calculate(root,phase):
    protocol(root);frozen=read(root/'frozen_inputs.json');p=protocol(root)
    if any(sha(Path(n))!=h for n,h in frozen['dependency_sha256'].items()) or sha(root/'poses.json')!=frozen['poses_sha256']:
        raise ValueError('Frozen source or inputs changed')
    poses=read(root/'poses.json')
    if phase=='refine':
        pre=read(root/'frozen_preselection.json')
        if pre['score_results_sha256']!=sha(root/'score_results.json'):raise ValueError('Selection input changed')
        poses=[r for r in poses if r['file'] in {s['file'] for s in pre['selected']}]
    (root/(phase+'_jobs')).mkdir(exist_ok=False)
    deadline=time.monotonic()+p['scoring_deadline_seconds' if phase=='score' else 'refinement_deadline_seconds']
    tasks=[(r,b) for r in poses for b in ('OD1','OD2')];results=[]
    if phase=='score':
        first=tasks.pop(0);results.append(reference.run_case(root,*first,phase,deadline))
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures=[pool.submit(reference.run_case,root,r,b,phase,deadline) for r,b in tasks]
        for future in as_completed(futures):
            results.append(future.result())
            if len(results)%32==0 or len(results)==2*len(poses):
                print(json.dumps({'phase':phase,'completed':len(results),'total':2*len(poses)}),flush=True)
    results.sort(key=lambda r:(r['file'],r['branch']));dump(root/(phase+'_results.json'),results)
    selected=[min([r for r in results if r['file']==s['file']],key=lambda r:(r['score'],r['branch'])) for s in poses]
    if phase=='score':
        coords={r['file']:np.asarray(r['generation']['core']) for r in poses}
        selected=placement_select(selected,coords)
        dump(root/'frozen_preselection.json',{'native_answer_used':False,'selected':selected,'score_results_sha256':sha(root/'score_results.json'),
            'protocol_sha256':sha(root/'protocol.json'),'selection_metric':'RGD backbone receptor-frame placement distance, not optimally fitted intrinsic shape'})
    else:
        selected.sort(key=lambda r:(r['score'],r['file']))
        dump(root/'frozen_final_selection.json',{'native_answer_used':False,'selected':selected,
            'refine_results_sha256':sha(root/'refine_results.json'),'preselection_sha256':sha(root/'frozen_preselection.json')})
    print(json.dumps({'phase':phase,'selected':[(r['file'],r['branch'],r['score']) for r in selected]}),flush=True)


def evaluate(root):
    protocol(root)
    parent=root.parent/'a5b1-4WK2-ranking-20261115'
    shutil.copytree(parent/'evaluation_only',root/'evaluation_only')
    reference.evaluate(root,protocol_validator=protocol,evaluation_metadata={
        'prospective_protocol':False,'rules_frozen_before_this_attempt':True,
        'independent_condition_transfer':False,'development_repair_after_native_diagnosis':True,
        'new_method_independently_validated':False})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--action',choices=['prepare','generate','score','refine','evaluate'],required=True);args=parser.parse_args()
    if args.action in ('score','refine'):calculate(args.root,args.action)
    else:{'prepare':prepare,'generate':generate,'evaluate':evaluate}[args.action](args.root)
