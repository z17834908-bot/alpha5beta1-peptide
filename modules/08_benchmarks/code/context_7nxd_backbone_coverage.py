"""Reference transfer and shape comparisons performed only after ranking the ensemble."""
from collections import Counter

from Bio.PDB import MMCIFParser
import numpy as np
from scipy.spatial.transform import Rotation

import a5b1_7nxd_backbone_coverage as task
from audit_a5b1_haddock_native import fit

def trace_near_placements(shapes, ref, receptor, tree):
    result = []
    diag = task.read(task.ROOT/'sampling_diagnostic.json')
    center = np.array(task.read(task.ROOT/'pocket.json')['center'])
    for seed,which in sorted({(r['seed'],r['stream']) for r in diag if r['near_eligible']}):
        rng = np.random.default_rng([seed,which])
        rotations = Rotation.random(8192,random_state=rng).as_matrix()
        dirs = rng.normal(size=(8192,3))
        dirs /= np.linalg.norm(dirs,axis=1)[:,None]
        shifts = center+7*dirs*np.cbrt(rng.uniform(size=8192))[:,None]
        passing,near = [],[]
        for block in range(4):
            sid = which+block*2
            shape = shapes[sid-1]
            block_start = block*2048
            batch = slice(block_start,block_start+2048)
            xyz = shape['xyz']@rotations[batch]+shifts[batch,None,:]
            d = tree.query(xyz[:,shape['heavy']])[0]
            scores = 20*np.square(np.maximum(2.6-d,0)).sum(axis=1)-(d<4.5).sum(axis=1)
            rms = np.sqrt(np.square(xyz[:,shape['core']]-ref).sum(axis=2).mean(axis=1))
            eligible = d.min(axis=1)>=1.8
            passing.extend((float(scores[i]),block_start+int(i)) for i in np.flatnonzero(eligible))
            for i in np.flatnonzero(eligible & (rms<=2.5)):
                atoms = {(int(l[22:26]),l[12:16].strip()):p for l,p in zip(shape['lines'],xyz[i])}
                mg = min(np.linalg.norm(atoms[4,o]-receptor[3007,'MG+2']) for o in ('OD1','OD2'))
                salt = min(np.linalg.norm(atoms[2,n]-receptor[268,o]) for n in ('NH1','NH2') for o in ('OD1','OD2'))
                near.append(dict(seed=seed,stream=which,shape=sid,draw=block_start+int(i),rms_A=float(rms[i]),
                                 min_gap_A=float(d[i].min()),acid_to_Mg_A=float(mg),Arg_to_Asp268_A=float(salt)))
        ordered = [idx for _,idx in sorted(passing)]
        for row in near:
            row.update(coarse_rank=ordered.index(row['draw'])+1,eligible_in_stream=len(ordered))
        result.extend(near)
    assert len(result)==sum(r['near_eligible'] for r in diag)
    return result


def main():
    root = task.ROOT
    summary = task.read(root/'summary.json')
    ref, audit = task.evaluation.reference_geometry()
    assert summary['alignment']==audit
    receptor,rec_keys,tree = task.evaluation.read_receptor()
    model = MMCIFParser(QUIET=True).get_structure('4WK2',audit['file'])[0]
    lig = [(i,a.name,a.coord) for i,r in enumerate(model['C'],1) for a in r if a.element not in ('H','D')]
    xyz = np.array([point for _,_,point in lig])@np.array(audit['rotation'])+np.array(audit['translation'])
    gaps,idx = tree.query(xyz)
    closest = []
    for i in np.argsort(gaps)[:5]:
        closest.append(dict(pep=[lig[i][0],lig[i][1]],receptor=rec_keys[idx[i]],gap_A=float(gaps[i])))
    fits = []
    core_fits = []
    ensembles = task.ensembles()
    trace = trace_near_placements(ensembles['GRGDSP'],ref,receptor,tree)
    for seq,shapes in ensembles.items():
        for i,shape in enumerate(shapes):
            core = shape['xyz'][shape['core']]
            _,_,error = fit(core,ref)
            core_fits.append(dict(seq=seq,shape=i+1,internal_core_RMSD_A=float(error)))
            for j in range(i):
                other = shapes[j]
                _,_,pair_error = fit(shape['xyz'][shape['backbone']],other['xyz'][other['backbone']])
                fits.append(dict(seq=seq,shape=i+1,other=j+1,full_backbone_RMSD_A=float(pair_error)))
    old = task.read(task.PARENT/'near_reference_clashes.json')
    counts = {name:Counter() for name in ('lig_res','rec_res')}
    for pose in old['poses']:
        pairs = [p for p in pose['clashes'] if p['ligand_backbone'] and p['receptor_type']=='protein_backbone']
        for name,table in counts.items():
            table.update({p[name] for p in pairs})
    old_starts = {r['sha256']:r['job'] for r in task.read(task.PARENT/'starts.json')}
    matches = {r['job']:old_starts[r['sha256']] for r in task.read(root/'starts.json') if r['sha256'] in old_starts}
    old_scores = {r['job']:r['score'] for r in task.read(task.PARENT/'ranked.json')}
    new_scores = {r['job']:r['score'] for r in task.read(root/'ranked.json')}
    for a,b in matches.items():
        assert abs(new_scores[a]-old_scores[b])<0.001
    task.dump(root/'context_diagnostic.json',dict(
        reference_transfer='All deposited peptide heavy atoms transformed using the same 70-CA fit. Post-ranking diagnostic.',
        n_heavy=len(xyz),n_atoms_below_prefilter=int(sum(gaps<1.8)),closest=closest,
        inter_shape_fits=fits,core_fits=core_fits,near_eligible_poses=trace,old_backbone_clash_pose_counts=counts,
        repeated_starts=matches,max_repeated_score_difference=max(abs(new_scores[a]-old_scores[b]) for a,b in matches.items())))
    print('Reference transfer:',len(xyz),'atoms;',int(sum(gaps<1.8)),'closer than 1.8 A.',closest[:1])


if __name__=='__main__':
    main()
