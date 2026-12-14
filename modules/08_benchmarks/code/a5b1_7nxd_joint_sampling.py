"""Joint backbone/sidechain proposals for the frozen 7NXD paired controls."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import shutil

import numpy as np

import a5b1_7nxd_backbone_coverage as ensemble
import a5b1_7nxd_control_pilot as pilot
import evaluate_7nxd_control_pilot as evaluation
from a5b1_coverage_repair import angle, downstream, set_torsion, topology_graph
from audit_a5b1_restraint_metal import dump, moved_line, sha

ROOT = ensemble.ROOT.parent/'a5b1-7nxd-joint-sampling-20261119'
CONFIG = pilot.ex.REPO/'config/7nxd_joint_sampling.json'
read = pilot.ex.read


def normalize(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)


def perpendicular(x):
    axis = np.eye(3)[np.argmin(abs(x),axis=-1)]
    return normalize(np.cross(x,axis))


def prepare_shape(shape, seq):
    keys = [(int(l[22:26]),l[12:16].strip()) for l in shape['lines']]
    psf = Path(shape['psf'])
    graph,bonds = topology_graph(psf,[('B',*k) for k in keys])
    coords = shape['xyz']
    torsions = []
    def add(kind,keys4):
        ids = [keys.index(k) for k in keys4]
        torsions.append((kind,ids,downstream(graph,ids[1],ids[2]),angle(coords[ids])))
    for i in range(2,6):
        add('backbone',[(i-1,'C'),(i,'N'),(i,'CA'),(i,'C')])
        add('backbone',[(i,'N'),(i,'CA'),(i,'C'),(i+1,'N')])
    acid = ['N','CA','CB','CG','OD1'] if seq=='GRGDSP' else ['N','CA','CB','CG','CD','OE1']
    for res,names in [(2,['N','CA','CB','CG','CD','NE','CZ']),(4,acid)]:
        for j in range(len(names)-3):
            kind = 'acid_plane' if res==4 and j==len(names)-4 else 'chi'
            add(kind,[(res,n) for n in names[j:j+4]])
    pairs = [(i,j) for i in shape['heavy'] for j in shape['heavy'] if i<j and j not in graph[i]
             and not graph[i].intersection(graph[j])]
    acid_names = ('OD1','OD2') if seq=='GRGDSP' else ('OE1','OE2')
    return dict(**shape,keys=keys,torsions=torsions,pairs=np.array(pairs),bonds=bonds,
                arg=[keys.index((2,a)) for a in ('NH1','NH2')],acid=[keys.index((4,a)) for a in acid_names],
                oxy=[i for i,(_,n) in enumerate(keys) if n.startswith('O')])


def flexible_shape(shape,variant,rng):
    coords = shape['xyz'].copy()
    for kind,ids,mobile,initial in shape['torsions']:
        if variant==0:
            target = initial
        elif kind=='backbone':
            target = initial+rng.uniform(-25,25)
        elif kind=='acid_plane':
            target = rng.uniform(-180,180)
        else:
            target = rng.choice([-60,60,180])+rng.uniform(-15,15)
        coords = set_torsion(coords,ids,mobile,target)
    pairs = shape['pairs']
    if np.square(coords[pairs[:,0]]-coords[pairs[:,1]]).sum(axis=1).min()<1.6**2:
        return None
    edges = shape['bonds']
    original = shape['xyz']
    delta = lambda x:np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1)
    assert np.max(np.abs(delta(original)-delta(coords)))<1e-7
    return coords


def transforms(coords,shape,mg,asp,count,rng):
    """Construct proper rotations about both contact sites on intersecting spheres."""
    acid_choice = rng.integers(0,2,count)
    arg_choice = rng.integers(0,2,count)
    source = coords[np.array(shape['acid'])[acid_choice]]
    arg = coords[np.array(shape['arg'])[arg_choice]]
    length = np.linalg.norm(arg-source,axis=1)
    target = mg+normalize(rng.normal(size=(count,3)))*rng.uniform(2.0,2.4,(count,1))
    asp_target = asp[rng.integers(0,2,count)]
    radius = rng.uniform(2.7,3.6,count)
    axis = normalize(asp_target-target)
    separation = np.linalg.norm(asp_target-target,axis=1)
    offset = (length**2+separation**2-radius**2)/(2*separation)
    feasible = np.flatnonzero(np.abs(offset)<=length)
    phase,twist = rng.uniform(-np.pi,np.pi,(2,count))
    tangent = perpendicular(axis)
    side = tangent*np.cos(phase[:,None])+np.cross(axis,tangent)*np.sin(phase[:,None])
    vec = (offset[:,None]*axis+np.sqrt(np.maximum(0,length**2-offset**2))[:,None]*side)
    a = normalize(arg-source)[feasible]
    b = normalize(vec[feasible])
    s = perpendicular(a)
    t = perpendicular(b)
    phi = twist[feasible,None]
    t = np.cos(phi)*t+np.sin(phi)*np.cross(b,t)
    matrix = np.stack([a,s,np.cross(a,s)],axis=1).transpose(0,2,1)@np.stack([b,t,np.cross(b,t)],axis=1)
    translation = target[feasible]-(source[feasible,None]@matrix)[:,0]
    assert np.allclose(np.linalg.det(matrix),1)
    arg_end = (arg[feasible,None]@matrix)[:,0]+translation
    assert np.allclose(np.linalg.norm(arg_end-asp_target[feasible],axis=1),radius[feasible])
    return feasible,matrix,translation,acid_choice[feasible]


def generate_group(args):
    seq,seed = args
    spec = read(CONFIG)
    base = ensemble.ensembles()[seq]
    rec,rec_keys,tree = evaluation.read_receptor()
    mg = rec[3007,'MG+2']
    asp = np.array([rec[268,o] for o in ('OD1','OD2')])
    stats = Counter()
    poses,metadata,ranks = [],[],[]
    key_order = None
    for sid,raw in enumerate(base,1):
        shape = prepare_shape(raw,seq)
        if key_order is None:
            key_order = shape['keys']
        assert key_order==shape['keys']
        for variant in range(spec['torsion_proposals_per_parent']):
            stats['torsion_proposals']+=1
            coords = flexible_shape(shape,variant,np.random.default_rng([seed,sid,variant,1]))
            if coords is None:
                continue
            stats['internally_clear']+=1
            n = spec['orientation_attempts_per_proposal']
            stats['orientation_attempts']+=n
            draw,mat,trans,acid_choice = transforms(coords,shape,mg,asp,n,np.random.default_rng([seed,sid,variant,2]))
            stats['sphere_solutions']+=len(draw)
            if not len(draw):
                continue
            oxygen = coords[shape['oxy']]@mat+trans[:,None]
            gaps = np.linalg.norm(oxygen-mg,axis=2)
            near = [shape['oxy'].index(i) for i in shape['acid']]
            gaps[np.arange(len(draw)),np.array(near)[acid_choice]] = np.inf
            ids = np.flatnonzero(gaps.min(axis=1)>=2.8)
            if not len(ids):
                continue
            heavy = coords[shape['heavy']]@mat[ids]+trans[ids,None]
            distances = tree.query(heavy,distance_upper_bound=5.001)[0]
            for j in np.flatnonzero(distances.min(axis=1)>=1.8):
                k = ids[j]
                hits = tree.query_ball_point(heavy[j],5)
                contacts = {(key_order[a][0],rec_keys[b][0]) for a,neighbors in zip(shape['heavy'],hits)
                            for b in neighbors if rec_keys[b][0]<3000}
                if len(contacts)<3:
                    continue
                d = distances[j]
                ranks.append(float(20*np.square(np.maximum(2.6-d,0)).sum()-(d<4.5).sum()))
                poses.append(coords@mat[k]+trans[k])
                metadata.append([sid,variant,draw[k]])
    group = ROOT/'groups'/f'{seq}_{seed}'
    group.mkdir(parents=True)
    xyz = np.asarray(poses,dtype=np.float32)
    stats['eligible']=len(xyz)
    dump(group/'stats.json',dict(stats))
    dump(group/'keys.json',key_order)
    np.savez_compressed(group/'eligible.npz',xyz=xyz,labels=np.array(metadata),coarse=np.array(ranks))
    order = np.argsort(ranks,kind='stable')
    bb = base[0]['backbone']
    selected = []
    for idx in order:
        if any(np.sqrt(np.square(xyz[idx,bb]-xyz[other,bb]).sum(axis=1).mean())<2 for other in selected):
            continue
        selected.append(int(idx))
        if len(selected)==4:
            break
    if len(selected)!=4:
        raise ValueError(f'Only {len(selected)} distinct poses for {seq}/{seed}; see archived pool')
    rows = [write_start(seq,seed,idx,metadata[idx],xyz[idx],base,group,rank+1) for rank,idx in enumerate(selected)]
    print(seq,seed,dict(stats),flush=True)
    return rows


def write_start(seq,seed,idx,label,coords,base,group,rank):
    sid,variant,draw = map(int,label)
    shape = base[sid-1]
    name = f'{seq}_{seed}_p{rank}'
    path = group/(name+'.pdb')
    receptor = [pilot.with_segment(l,'A') for l in pilot.atom_lines(pilot.RECEPTOR)]
    ligand = [moved_line(pilot.with_segment(l,'B'),p) for l,p in zip(shape['lines'],coords,strict=True)]
    path.write_text('\n'.join(receptor+ligand)+'\nEND\n')
    geo = pilot.ex.geometry([r for r in pilot.ex.residues(path) if r.parent.id=='B'],seq,True)
    assert geo['passed'],geo
    return dict(job=name,seq=seq,seed=seed,shape=sid,variant=variant,draw=draw,pool_index=idx,
                path=str(path),sha256=sha(path),psf=shape['psf'],psf_sha256=shape['psf_sha256'])


def prepare():
    pilot.verify_bundle()
    ROOT.mkdir(exist_ok=False)
    shutil.copyfile(CONFIG,ROOT/'joint_protocol.json')
    shutil.copyfile(ensemble.ROOT/'refine.inp',ROOT/'refine.inp')
    protocol = read(ensemble.ROOT/'protocol.json')
    protocol['search'] = read(CONFIG)['placement']
    protocol['refinement'] = read(CONFIG)['selection']
    protocol.pop('draws_per_shape_seed')
    protocol.pop('search_radius_A')
    protocol.pop('backbone_phi_psi_degrees')
    protocol.pop('search_center')
    dump(ROOT/'protocol.json',protocol)
    files = [Path(__file__),Path(pilot.__file__),Path(ensemble.__file__),CONFIG,pilot.RECEPTOR,pilot.PSF,
             ensemble.ROOT/'ensemble_selection.json',ensemble.ROOT/'summary.json',ROOT/'refine.inp']
    dump(ROOT/'inputs.json',{str(p):sha(p) for p in files})
    with ProcessPoolExecutor(max_workers=3) as pool:
        groups = list(pool.map(generate_group,[(seq,seed) for seed in protocol['seeds'] for seq in ensemble.SEQUENCES]))
    dump(ROOT/'starts.json',[r for group in groups for r in group])
    frozen = [ROOT/f for f in ('joint_protocol.json','protocol.json','starts.json','inputs.json','refine.inp')]
    frozen += list((ROOT/'groups').glob('*/eligible.npz'))
    dump(ROOT/'sampling_freeze.json',{str(p):sha(p) for p in frozen})


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action',choices=['prepare','run'])
    if parser.parse_args().action=='prepare':
        prepare()
    else:
        pilot.ROOT=ROOT
        pilot.run()
