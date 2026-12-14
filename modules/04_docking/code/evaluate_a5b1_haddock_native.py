"""Score-ranked native-core evaluation. Native answers are read only here."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from audit_a5b1_haddock_native import atoms, fit


def haddock_score(path):
    with path.open() as handle:
        for line in handle:
            if line.startswith('REMARK HADDOCK score:'):
                score = float(line.split(':',1)[1])
                if not np.isfinite(score):
                    raise ValueError('Non-finite score')
                return score
            if line.startswith(('ATOM','HETATM')):
                break
    raise ValueError(f'No HADDOCK score in {path}')


def prepare_reference(inputs):
    manifest = json.loads((inputs/'input_manifest.json').read_text())
    receptor = {('A',r['new_number'],name): np.asarray(xyz)
                for r in manifest['receptor_residues'] for name,xyz in r['atoms'].items()}
    protein_ids = {r['new_number'] for r in manifest['receptor_residues'] if r['polymer']}
    ligand = {k:a.coord for k,a in atoms(inputs/'native_peptide_EVALUATION_ONLY.pdb').items() if a.element not in ('H','D')}
    ligand_xyz = np.asarray(list(ligand.values()))
    local = [k for k in receptor if k[1] in protein_ids and k[2]=='CA'
             and np.linalg.norm(receptor[k]-ligand_xyz,axis=1).min() <= 12]
    backbone = [k for k in ligand if k[2] in ('N','CA','C','O')]
    contact_pairs = {(rk[1],lk[1]) for rk,rv in receptor.items() if rk[1] in protein_ids
                     for lk,lv in ligand.items() if np.linalg.norm(rv-lv) <= 5}
    return manifest,receptor,ligand,local,backbone,contact_pairs


def evaluate_pose(path, reference, require_score=True):
    """Check geometry; explicitly scoreless reference diagnostics may opt out.

    Docking ranking callers keep the default and still require a finite score.
    """
    manifest,receptor,ligand,local,backbone,native_pairs = reference
    output = atoms(path)
    missing = [k for k in [*receptor,*ligand] if k not in output]
    if missing:
        return {'file':path.name,'passed':False,'missing_native_atoms':missing}
    rotation,translation,local_rmsd = fit([output[k].coord for k in local],[receptor[k] for k in local])
    core_rmsd = float(np.sqrt(np.mean([np.sum((output[k].coord @ rotation+translation-ligand[k])**2) for k in backbone])))
    protein_ids = {r['new_number'] for r in manifest['receptor_residues'] if r['polymer']}
    # Include only experimentally resolved ligand residue ids for contact recall.
    core_ids = {k[1] for k in ligand}
    rec_atoms = [(k,a) for k,a in output.items() if k[0]=='A' and a.element not in ('H','D')]
    lig_atoms = [(k,a) for k,a in output.items() if k[0]=='B' and a.element not in ('H','D')]
    rec_xyz,lig_xyz = np.asarray([a.coord for _,a in rec_atoms]),np.asarray([a.coord for _,a in lig_atoms])
    distance = np.linalg.norm(rec_xyz[:,None]-lig_xyz[None,:],axis=2)
    pred_pairs = {(rec_atoms[i][0][1],lig_atoms[j][0][1]) for i,j in np.argwhere(distance <= 5)
                  if rec_atoms[i][0][1] in protein_ids and lig_atoms[j][0][1] in core_ids}
    recall = len(native_pairs & pred_pairs)/len(native_pairs)
    severe = []
    coordination = []
    for i,j in np.argwhere(distance < 3):
        rk,ra = rec_atoms[i]
        lk,la = lig_atoms[j]
        d = float(distance[i,j])
        # Metal--O distances 1.6..3 A can be coordination. A distance below
        # 1.6 A still fails the geometry gate, even for a metal and oxygen.
        if ra.element in ('MG','CA') and la.element=='O' and d >= 1.6:
            coordination.append({'metal':rk,'ligand':lk,'distance_A':d})
        elif d < 1.6:
            severe.append({'receptor':rk,'ligand':lk,'distance_A':d})
    metal_shifts = [float(np.linalg.norm(output[k].coord @ rotation+translation-v))
                    for k,v in receptor.items() if k[2] in ('CA+2','MG+2')]
    mg = next(output[k].coord for k in receptor if k[2]=='MG+2')
    asp = [a.coord for k,a in lig_atoms if k[1]==3 and k[2] in ('OD1','OD2')]
    mg_asp = min(float(np.linalg.norm(mg-v)) for v in asp)
    context_ok = local_rmsd <= 1 and max(metal_shifts) <= .5 and len(metal_shifts)==6
    return {'file':path.name,'score':haddock_score(path) if require_score else None,'native_core_backbone_rmsd_A':core_rmsd,
            'native_protein_residue_pair_contact_recall':recall,'native_contact_pairs':len(native_pairs),
            'recovered_contact_pairs':len(native_pairs & pred_pairs),'severe_overlap_count':len(severe),
            'severe_overlaps':severe,'metal_oxygen_contacts':coordination,'Mg_Asp_OD_min_A':mg_asp,
            'local_receptor_CA_rmsd_A':local_rmsd,'metal_max_displacement_A':max(metal_shifts),
            'context_retained':context_ok,'passed':bool(context_ok and core_rmsd <= 2.5 and recall >= .5 and not severe)}


def evaluate(inputs, poses, output):
    reference = prepare_reference(inputs)
    files = list(poses.glob('*.pdb'))
    if not files:
        raise ValueError('No pose PDBs')
    # Freeze score-only ordering before loading any native answer into a pose.
    files.sort(key=lambda p:(haddock_score(p),p.name))
    ranking = [{'file':p.name,'score':haddock_score(p)} for p in files]
    output.mkdir(parents=True,exist_ok=False)
    (output/'score_only_ranking.json').write_text(json.dumps(ranking,indent=2)+'\n')
    rows = [dict(rank=i+1,**evaluate_pose(path,reference)) for i,path in enumerate(files)]
    top4 = rows[:4]
    valid = [r for r in rows if 'native_core_backbone_rmsd_A' in r]
    result = {'models':len(rows),'top1':rows[0],'top4_any_passed':any(r['passed'] for r in top4),
              'coordinate_file_unique_count':len({hashlib.sha256(''.join(line[12:54] for line in p.read_text().splitlines()
                   if line.startswith(('ATOM','HETATM'))).encode()).hexdigest() for p in files}),
              'top4':top4,'passed_models_all':sum(r['passed'] for r in rows),
              'oracle_best_RMSD_sampling_diagnostic_only':min(valid,key=lambda r:r['native_core_backbone_rmsd_A']) if valid else None,
              'all_rows':rows,'thresholds':'Prespecified exploratory structural gate in protocol.json; not activity or affinity.'}
    (output/'evaluation.json').write_text(json.dumps(result,indent=2)+'\n')
    compact = {k:v for k,v in result.items() if k not in ('all_rows','top4')}
    print(json.dumps(compact,indent=2))
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--poses',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    evaluate(args.inputs,args.poses,args.output)
