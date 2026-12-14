"""Read the frozen score ranking, then assess paired controls against a reference pose."""
import csv
from pathlib import Path

from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

import a5b1_7nxd_control_pilot as pilot
from a5b1_7nxd_control_pilot import ex, ROOT, BUNDLE, dump, sha, BACKBONE
from audit_a5b1_haddock_native import fit, atoms


def reference_geometry():
    ref_path = ex.REF/'4WK2.cif'
    model = MMCIFParser(QUIET=True).get_structure('4WK2',ref_path)[0]
    ligand = list(model['C'])
    assert ''.join(seq1(r.resname) for r in ligand)=='GRGDSP'
    ligand_tree = cKDTree([a.coord for r in ligand for a in r if a.element not in ('H','D')])
    mapping = {(r['source_chain'],r['source_author_number']):r for r in
               ex.read(BUNDLE/'residue_mapping.json') if r['polymer']}
    rec = atoms(BUNDLE/'receptor_7NXD_reviewed_heavy.pdb')
    source, target, ids = [], [], []
    for ch in ('A','B'):
        for r in model[ch]:
            if r.id[0]!=' ' or 'CA' not in r or ligand_tree.query(r['CA'].coord)[0]>12:
                continue
            m = mapping.get((ch,r.id[1]))
            if m is None or m['name']!=r.resname:
                continue
            assert m['canonical']==r.id[1]+(41 if ch=='A' else 20)
            source.append(r['CA'].coord)
            target.append(rec[m['output_chain'],m['output_number'],'CA'].coord)
            ids.append([ch,m['canonical']])
    assert len(ids)>=10 and {ch for ch,_ in ids}=={'A','B'}
    rot,trans,rms = fit(source,target)
    core = np.asarray([r[name].coord for r in ligand[1:4] for name in BACKBONE])@rot+trans
    audit = dict(file=str(ref_path),sha256=sha(ref_path),fit_CA=ids,fit_count=len(ids),
                 fit_rmsd_A=float(rms),rotation=rot.tolist(),translation=trans.tolist())
    return core,audit


def read_receptor():
    lines = pilot.atom_lines(pilot.RECEPTOR)
    rec = {(int(l[22:26]),l[12:16].strip()):point for l,point in zip(lines,pilot.coordinates(lines))}
    rec_heavy = {k:p for k,p in rec.items() if not k[1].startswith('H')}
    return rec, list(rec_heavy), cKDTree(list(rec_heavy.values()))


def measure(row,ref,rec,rec_keys,tree):
    entries = atoms(Path(row['output']))
    lig = {k[1:]:a for k,a in entries.items() if k[0]=='B'}
    fixed_shifts = [np.linalg.norm(entries['A',n,name].coord-xyz) for (n,name),xyz in rec.items()]
    heavy = {k:a.coord for k,a in lig.items() if not k[1].startswith('H')}
    contacts = set()
    for key,nearby in zip(heavy,tree.query_ball_point(list(heavy.values()),5)):
        contacts.update((key[0],rec_keys[i][0]) for i in nearby if rec_keys[i][0]<3000)
    min_dist = float(tree.query(list(heavy.values()))[0].min())
    geo = ex.geometry([lig[i,'CA'].parent for i in range(1,7)],row['seq'],True)
    good = geo['passed'] and min_dist>=1.6 and len(contacts)>=3
    acid = ('OD1','OD2') if row['seq']=='GRGDSP' else ('OE1','OE2')
    mg_gap = float(min(np.linalg.norm(heavy[4,o]-rec[3007,'MG+2']) for o in acid))
    salt_gap = float(cdist([heavy[2,n] for n in ('NH1','NH2')],[rec[268,o] for o in ('OD1','OD2')]).min())
    core = np.asarray([heavy[i,n] for i in (2,3,4) for n in BACKBONE])
    rms = float(np.sqrt(np.mean(np.sum((ref-core)**2,axis=1))))
    start_atoms = {(int(l[22:26]),l[12:16].strip()):np.array([float(l[i:i+8]) for i in (30,38,46)])
                   for l in pilot.atom_lines(Path(row['path'])) if l[21]=='B'}
    start_core = np.asarray([start_atoms[i,n] for i in (2,3,4) for n in BACKBONE])
    initial_rms = float(np.sqrt(np.mean(np.sum((ref-start_core)**2,axis=1))))
    return dict(job=row['job'],sequence=row['seq'],seed=row['seed'],shape=row['shape'],score=row['score'],
                vdw=row['components']['vdw'],elec=row['components']['elec'],desolv=row['components']['desolv'],
                qualified=bool(good),peptide_geometry=geo['passed'],min_interheavy_A=min_dist,
                protein_contact_pairs=len(contacts),acid_to_Mg_A=mg_gap,Arg_to_Asp268_A=salt_gap,
                initial_core_RMSD_A=initial_rms,core_backbone_RMSD_A=rms,joint_geometry=bool(good and 1.6<=mg_gap<=3.0 and salt_gap<=4.0 and rms<=2.5),
                max_receptor_shift_after_PDB_roundtrip_A=float(max(fixed_shifts)),pose=row['output'])


def main():
    pilot.verify_bundle()
    ranked = ex.read(ROOT/'ranked.json')
    starts = ex.read(ROOT/'starts.json')
    assert len(ranked)==len(starts)==24 and {r['job'] for r in ranked}=={r['job'] for r in starts}
    assert all(sha(Path(r['output']))==r['output_sha256'] for r in ranked)
    ref,audit = reference_geometry()
    rec,keys,tree = read_receptor()
    rows = [measure(r,ref,rec,keys,tree) for r in ranked]
    protocol = ex.read(ROOT/'protocol.json')
    pairs = []
    for seed in protocol['seeds']:
        winners = []
        for seq in (protocol['positive'],protocol['negative']):
            group = [r for r in rows if r['seed']==seed and r['sequence']==seq]
            assert len(group)==4
            winners.append(min(group,key=lambda r:(r['score'],r['job'])))
        pos,neg = winners
        pairs.append(dict(seed=seed,positive=pos,negative=neg,negative_minus_positive=neg['score']-pos['score'],
                          discrimination=pos['score']<neg['score'] and pos['qualified'] and neg['qualified']))
    separated = sum(p['discrimination'] for p in pairs)
    recovered = sum(p['positive']['joint_geometry'] for p in pairs)
    groups = {seq:[r for r in rows if r['sequence']==seq] for seq in (protocol['positive'],protocol['negative'])}
    summary = dict(protocol_sha256=sha(ROOT/'protocol.json'),ranking_sha256=sha(ROOT/'ranked.json'),
                   input_checksums=ex.read(ROOT/'inputs.json'),alignment=audit,paired_results=pairs,
                   n_refined=len(rows),n_qualified=sum(r['qualified'] for r in rows),
                   positive_direction_pairs=separated,positive_pose_recoveries=recovered,
                   joint_success=bool(separated==3 and recovered>=2),
                   min_positive_RMSD_A=min(r['core_backbone_RMSD_A'] for r in groups[protocol['positive']]),
                   positive_joint_all=sum(r['joint_geometry'] for r in groups[protocol['positive']]),
                   max_exported_receptor_error_A=max(r['max_receptor_shift_after_PDB_roundtrip_A'] for r in rows))
    dump(ROOT/'summary.json',summary)
    with (ROOT/'all_poses.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print('Qualified, discrimination pairs, positive recoveries:',summary['n_qualified'],separated,recovered,flush=True)
    for p in pairs:
        print(p['seed'],p['positive']['score'],p['negative']['score'],p['positive']['core_backbone_RMSD_A'],flush=True)


if __name__=='__main__':
    main()

