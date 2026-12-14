"""Replay the six positive rigid searches after ranking to localize loss of pose coverage."""
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.spatial.transform import Rotation
from a5b1_7nxd_control_pilot import ROOT, ex, dump, BACKBONE, atom_lines, coordinates
from evaluate_7nxd_control_pilot import read_receptor, reference_geometry


def main():
    summary = ex.read(ROOT/'summary.json')
    assert (ROOT/'ranked.json').is_file() and summary['n_refined']==24
    protocol = ex.read(ROOT/'protocol.json')
    ref,_ = reference_geometry()
    _,rec_keys,tree = read_receptor()
    center = np.asarray(ex.read(ROOT/'pocket.json')['center'])
    chosen = ex.read(ROOT/'starts.json')
    rows = []
    near_reference = []
    for shape in (1,2):
        lines = atom_lines(ROOT/'topology/GRGDSP'/f'shape{shape}'/'relaxed.pdb')
        names = [l[12:16].strip() for l in lines]
        keys = [(int(l[22:26]),name) for l,name in zip(lines,names)]
        xyz = coordinates(lines)
        xyz -= xyz[np.isin(names,BACKBONE)].mean(axis=0)
        ca = xyz[np.isin(names,['CA'])]
        u = ca[-1]-ca[0]
        u /= np.linalg.norm(u)
        v = ca[2]-ca[0]
        v -= u*np.dot(u,v)
        v /= np.linalg.norm(v)
        xyz = xyz@np.stack([u,v,np.cross(u,v)]).T
        core_ids = [keys.index((i,n)) for i in (2,3,4) for n in BACKBONE]
        heavy = [i for i,name in enumerate(names) if not name.startswith('H')]
        for seed in protocol['seeds']:
            rng = np.random.default_rng([seed,shape])
            n = protocol['draws_per_shape_seed']
            mats = Rotation.random(n,random_state=rng).as_matrix()
            dirs = rng.normal(size=(n,3))
            dirs /= np.linalg.norm(dirs,axis=1)[:,None]
            shifts = center+protocol['search_radius_A']*dirs*np.cbrt(rng.uniform(size=n))[:,None]
            all_rms, all_gaps = [], []
            for i in range(0,n,256):
                points = xyz@mats[i:i+256]+shifts[i:i+256,None,:]
                rms_batch = np.sqrt(((points[:,core_ids]-ref)**2).sum(axis=2).mean(axis=1))
                all_rms.extend(rms_batch)
                all_gaps.extend(tree.query(points[:,heavy])[0].min(axis=1))
                for offset in np.flatnonzero(rms_batch<=2.5):
                    pairs = []
                    for lig_id, neighbours in zip(heavy,tree.query_ball_point(points[offset,heavy],1.8)):
                        lig_res,lig_name = keys[lig_id]
                        for index in neighbours:
                            rec_res,rec_name = rec_keys[index]
                            distance = float(np.linalg.norm(points[offset,lig_id]-tree.data[index]))
                            if distance>=1.8:
                                continue
                            pair_type = ('protein_backbone' if rec_res<3000 and rec_name in BACKBONE else
                                         'protein_sidechain' if rec_res<3000 else
                                         'metal' if rec_name.endswith('+2') else 'sugar')
                            pairs.append(dict(lig_res=lig_res,lig_atom=lig_name,rec_res=rec_res,rec_atom=rec_name,
                                              ligand_backbone=lig_name in (*BACKBONE,'OXT'),receptor_type=pair_type,
                                              distance_A=distance))
                    near_reference.append(dict(seed=seed,shape=shape,draw=int(i+offset),
                                               rms_A=float(rms_batch[offset]),clashes=pairs))
            rms, gaps = np.asarray(all_rms), np.asarray(all_gaps)
            eligible = gaps>=1.8
            starts = [r for r in chosen if r['seq']=='GRGDSP' and r['shape']==shape and r['seed']==seed]
            assert len(starts)==2 and all(r['eligible_draws']==sum(eligible) for r in starts)
            for row in starts:
                idx = row['draw']
                written = coordinates([l for l in atom_lines(Path(row['path'])) if l[21]=='B'])
                assert np.abs(written-(xyz@mats[idx]+shifts[idx])).max()<0.00051
            rows.append(dict(seed=seed,shape=shape,total=n,rms_pass=int(sum(rms<=2.5)),eligible=int(sum(eligible)),
                        eligible_rms_pass=int(sum((rms<=2.5)&eligible)),minimum_rms_A=float(rms.min()),
                        minimum_eligible_rms_A=float(rms[eligible].min()),selected_passing_rms=sum(bool(rms[r['draw']]<=2.5) for r in starts)))
    has_bb = sum(any(p['ligand_backbone'] and p['receptor_type']=='protein_backbone' for p in r['clashes']) for r in near_reference)
    affected = Counter()
    for r in near_reference:
        affected.update({p['receptor_type'] for p in r['clashes']})
    dump(ROOT/'near_reference_clashes.json',dict(poses=near_reference,pose_count_by_receptor_type=dict(affected),
        n_with_protein_peptide_backbone_clash=has_bb))
    dump(ROOT/'positive_sampling_diagnostic.json',dict(posthoc=True,source='Exact replay verified against all 12 selected starting coordinate sets',batches=rows))
    print(rows,flush=True)


if __name__=='__main__':
    main()

