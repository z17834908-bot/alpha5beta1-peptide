"""Deterministic two-anchor placement from receptor geometry and independent conformers."""
import argparse
import heapq
from pathlib import Path
import shutil
import json

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from audit_a5b1_haddock_native import atoms
from audit_a5b1_restraint_metal import dump,moved_line,sha
from audit_a5b1_conformer_selection import CORE
from a5b1_metal_geometry_control import OXYGENS,FRAME,verify_sequence


def unit(vector):
    length=np.linalg.norm(vector)
    if length<1e-9:
        raise ValueError('Degenerate geometric axis')
    return vector/length


def fibonacci_directions(count,basis):
    i=np.arange(count)
    z=1-2*(i+0.5)/count
    phi=i*np.pi*(3-np.sqrt(5))
    r=np.sqrt(1-z*z)
    return np.column_stack((r*np.cos(phi),r*np.sin(phi),z))@basis


def circle_intersection(first,second,first_radius,second_radius,count,reference_axis):
    separation=np.linalg.norm(second-first)
    if separation<1e-9 or separation>first_radius+second_radius or separation<abs(first_radius-second_radius):
        return np.empty((0,3))
    axis=(second-first)/separation
    offset=(first_radius**2-second_radius**2+separation**2)/(2*separation)
    radius=np.sqrt(max(first_radius**2-offset**2,0.))
    p=reference_axis-np.dot(reference_axis,axis)*axis
    if np.linalg.norm(p)<1e-8:
        p=np.eye(3)[np.argmin(np.abs(axis))]
        p=p-np.dot(p,axis)*axis
    p=unit(p)
    q=np.cross(axis,p)
    theta=np.arange(count)*2*np.pi/count
    return first+offset*axis+radius*(np.cos(theta)[:,None]*p+np.sin(theta)[:,None]*q)


def row_transform(source_first,source_second,target_first,target_second,twist):
    source_axis=unit(source_second-source_first)
    target_axis=unit(target_second-target_first)
    initial=Rotation.align_vectors([target_axis],[source_axis])[0].as_matrix()
    additional=Rotation.from_rotvec(twist*target_axis).as_matrix()
    matrix=(additional@initial).T
    return matrix,target_first-source_first@matrix


def prepare(workspace,root,recycled):
    root.mkdir(parents=True,exist_ok=False)
    parameters={'id':'receptor_two_anchor_grid_v1','designed_after_old_64_recycling_failed':True,
        'experimental_peptide_coordinates_used':False,'native_error_used_for_selection':False,
        'known_RGD_site_and_mechanism_priors':True,'magnesium_radius_A':2.1,'Arg_N_to_alpha5_Asp_O_radius_A':3.2,
        'Mg_sphere_directions':42,'Arg_intersection_circle_samples':24,'anchor_axis_twist_samples':24,
        'anchor_atom_choices':{'Asp':['OD1','OD2'],'Arg':['NH1','NH2'],'alpha5_Asp227':['OD1','OD2']},
        'hard_geometry':{'other_Asp_O_Mg_min_A':3.0,'other_peptide_O_Mg_min_A':2.8,'near_O_receptor_O_min_A':2.2},
        'hard_receptor_heavy_overlap_min_A':1.6,
        'coarse_score':'20 * sum(max(2.4 - nearest_receptor_heavy_distance,0)^2) - count(peptide heavy atoms within 4.5 A of receptor)',
        'coarse_score_is_not_physical_binding_energy':True,'maximum_candidates_stored_per_conformer':1024,
        'maximum_exported_poses_per_conformer':4,'within_conformer_pose_core_separation_A':1.5,
        'max_possible_transforms':16*8*42*24*24,'maximum_exported_poses':64,
        'stop':'One fixed grid; no tuning or new conformers if the grid fails. Then at most 128 CNS scores and 8 local refinements using frozen v2 geometry.'}
    dump(root/'generation_protocol.json',parameters)
    if not (recycled/'unknown_start_summary.json').exists():
        raise ValueError('Complete and archive the existing-pose test first')
    old=json.loads((recycled/'preparation.json').read_text())
    parent=Path(old['parent'])
    topo=parent/'run/0_topoaa'
    receptor=topo/'receptor_haddock.pdb'
    rec=atoms(receptor)
    mg=rec['A',3010,'MG+2'].coord.astype(float)
    d_ox=[rec['A',227,name].coord.astype(float) for name in ('OD1','OD2')]
    frame=np.asarray([rec['A',i,n].coord for i,n in FRAME],dtype=float)
    axis1=unit(np.mean(d_ox,axis=0)-mg)
    axis2=unit(frame[0]-mg-np.dot(frame[0]-mg,axis1)*axis1)
    basis=np.asarray([axis1,axis2,np.cross(axis1,axis2)])
    directions=fibonacci_directions(42,basis)
    targets=mg+2.1*directions
    targets=targets[np.min(np.linalg.norm(targets[:,None]-frame[None,:],axis=2),axis=1)>=2.2]
    heavy_rec=np.asarray([a.coord for a in rec.values() if a.element not in ('H','D')])
    tree=cKDTree(heavy_rec)
    receptor_lines=[line for line in receptor.read_text().splitlines(True) if line.startswith(('ATOM  ','HETATM'))]
    starts=root/'starting_poses'
    starts.mkdir()
    poses=[]
    statistics=[]
    shapes={}
    unique=0
    for conformer in range(1,17):
        template=topo/f'peptide_ensemble_{conformer}_haddock.pdb'
        verify_sequence(template)
        a={k:v for k,v in atoms(template).items() if k[0]=='B'}
        heavy_keys=[k for k,v in a.items() if v.element not in ('H','D')]
        heavy=np.asarray([a[k].coord for k in heavy_keys],dtype=float)
        index={k:i for i,k in enumerate(heavy_keys)}
        core_indices=[index['B',i,n] for i,n in CORE]
        oxygen_indices=[index['B',i,n] for i,n in OXYGENS]
        shapes[conformer]=heavy[core_indices].tolist()
        phi=np.arange(24)*2*np.pi/24
        heap=[]
        tried=0
        geometry_count=0
        overlap_count=0
        for near_name in ('OD1','OD2'):
            source_first=heavy[index['B',3,near_name]]
            far_name='OD2' if near_name=='OD1' else 'OD1'
            far_index=index['B',3,far_name]
            non_Asp_O=[index['B',i,n] for i,n in OXYGENS if not(i==3 and n in ('OD1','OD2'))]
            for arg_name in ('NH1','NH2'):
                source_second=heavy[index['B',1,arg_name]]
                separation=np.linalg.norm(source_second-source_first)
                source_axis=unit(source_second-source_first)
                for target_first in targets:
                    for receptor_O_number,target_receptor_O in enumerate(d_ox):
                        circle=circle_intersection(target_first,target_receptor_O,separation,3.2,24,basis[1])
                        for circle_number,target_second in enumerate(circle):
                            target_axis=unit(target_second-target_first)
                            initial=Rotation.align_vectors([target_axis],[source_axis])[0].as_matrix()
                            q=(heavy-source_first)@initial.T
                            parallel=(q@target_axis)[:,None]*target_axis
                            perpendicular=q-parallel
                            cross=np.cross(target_axis,q)
                            xyz=(parallel[None]+np.cos(phi)[:,None,None]*perpendicular[None]+
                                 np.sin(phi)[:,None,None]*cross[None]+target_first)
                            tried+=24
                            valid=(np.linalg.norm(xyz[:,far_index]-mg,axis=1)>=3.0)
                            valid&=(np.min(np.linalg.norm(xyz[:,non_Asp_O]-mg,axis=2),axis=1)>=2.8)
                            ids=np.flatnonzero(valid)
                            geometry_count+=len(ids)
                            if not len(ids):
                                continue
                            distances=tree.query(xyz[ids].reshape(-1,3),k=1,workers=1)[0].reshape(len(ids),len(heavy))
                            clear=np.min(distances,axis=1)>=1.6
                            ids=ids[clear]
                            distances=distances[clear]
                            overlap_count+=len(ids)
                            ranks=20*np.sum(np.maximum(2.4-distances,0.)**2,axis=1)-np.sum(distances<4.5,axis=1)
                            for j,rank in zip(ids,ranks):
                                unique+=1
                                if len(heap)>=1024 and rank>=-heap[0][0]:
                                    continue
                                matrix,translation=row_transform(source_first,source_second,target_first,target_second,phi[j])
                                candidate={'coarse_score':float(rank),'matrix':matrix.tolist(),'translation':translation.tolist(),
                                    'core':xyz[j,core_indices].tolist(),'near_oxygen':near_name,'Arg_atom':arg_name,
                                    'receptor_Asp_O':('OD1','OD2')[receptor_O_number],
                                    'target_Asp_O':target_first.tolist(),'target_Arg_N':target_second.tolist(),
                                    'circle_sample':circle_number,'twist_sample':int(j)}
                                item=(-float(rank),unique,candidate)
                                if len(heap)<1024:
                                    heapq.heappush(heap,item)
                                else:
                                    heapq.heapreplace(heap,item)
        kept=[]
        for _,_,candidate in sorted(heap,key=lambda item:(-item[0],item[1])):
            if all(np.sqrt(np.mean(np.sum((np.asarray(candidate['core'])-np.asarray(p['core']))**2,axis=1)))>=1.5 for p in kept):
                kept.append(candidate)
                if len(kept)==4:
                    break
        for number,candidate in enumerate(kept,1):
            name=f'anchor_{conformer:02d}_{number}.pdb'
            matrix=np.asarray(candidate['matrix'])
            translation=np.asarray(candidate['translation'])
            ligand_lines=[]
            for line in template.read_text().splitlines(True):
                if line.startswith(('ATOM  ','HETATM')) and line[21]=='B':
                    xyz=np.asarray([float(line[s:s+8]) for s in (30,38,46)])@matrix+translation
                    ligand_lines.append(moved_line(line,xyz))
            p=starts/name
            p.write_text('REMARK receptor two-anchor placement; no experimental peptide coordinates\n'+''.join(receptor_lines+ligand_lines)+'END\n')
            poses.append({'file':name,'conformer_id':conformer,'path':str(p),'sha256':sha(p),'source':str(template),
                          'template_sha256':sha(template),'generation':candidate})
        statistics.append({'conformer':conformer,'transforms_tested':tried,'passed_metal_geometry':geometry_count,
                           'passed_heavy_overlap_filter':overlap_count,'exported':len(kept)})
        print(json.dumps(statistics[-1]),flush=True)
    dump(root/'generation_summary.json',{'statistics':statistics,'total_transforms_tested':sum(r['transforms_tested'] for r in statistics),
        'exported_poses':len(poses),'feasible_conformers':sum(r['exported']>0 for r in statistics),
        'Mg_directions_remaining_after_receptor_oxygen_exclusion':len(targets),
        'native_peptide_coordinates_used':False,'native_error_used_for_selection':False})
    if len(poses)<4 or len({p['conformer_id'] for p in poses})<4:
        raise ValueError('Fixed grid did not provide four starting conformers; stop without tuning')
    common=root/'common'
    shutil.copytree(recycled/'common',common)
    dump(root/'starting_shapes.json',shapes)
    protocol=json.loads((recycled/'protocol.json').read_text())
    protocol.update({'id':'v2_receptor_two_anchor_placement','existing_starting_poses':0,'new_geometric_starting_poses':len(poses),
        'independent_blind_benchmark':False,'generation_protocol_sha256':sha(root/'generation_protocol.json'),
        'maximum_new_scoring_jobs':2*len(poses),
        'stop':'One frozen receptor-based placement grid and one score/refine round only; no tuning, new conformers or added rounds.'})
    dump(root/'protocol.json',protocol)
    dump(root/'preparation.json',{'parent':str(parent),'parent_job_sha256':sha(parent/'job.json'),
        'evaluation_inputs_external':old['evaluation_inputs_external'],'prototype':old['prototype'],
        'prototype_protocol_sha256':old['prototype_protocol_sha256'],
        'common_sha256':{str(p.relative_to(common)):sha(p) for p in common.rglob('*') if p.is_file()},
        'starting_shapes_sha256':sha(root/'starting_shapes.json'),'poses':poses,
        'receptor_coordinate_source':str(receptor),'receptor_source_sha256':sha(receptor),
        'script_sha256_at_preparation':sha(Path(__file__))})
    print(json.dumps({'exported':len(poses),'answer_coordinates_used':False,'ready_for_frozen_scoring':True}))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workspace',type=Path,default=Path('/mnt/e/生物信息学'))
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--recycled',type=Path,required=True)
    args=parser.parse_args()
    prepare(args.workspace,args.root,args.recycled)
