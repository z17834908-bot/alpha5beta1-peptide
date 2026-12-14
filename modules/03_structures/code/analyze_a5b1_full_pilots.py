"""Review validated full cofolds and the explicitly truncated RGDNP control.

Contact and overlap distances are review heuristics, never activity labels.
The target control is compared to the two native ASU receptor/ligand copies.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'))
from peptide_design.structures.context import sequence_map
from peptide_design.structures.interfaces import (chain_sequence, evaluate_prediction,
    pair_geometry, polymer_residues, read_structure, site_jaccard)


def fit(moving, fixed):
    moving, fixed = np.asarray(moving), np.asarray(fixed)
    center_m, center_f = moving.mean(0), fixed.mean(0)
    u, _, vt = np.linalg.svd((moving-center_m).T@(fixed-center_f))
    rot = u@np.diag([1,1,np.linalg.det(u@vt)])@vt
    offset = center_f-center_m@rot
    rmsd = np.sqrt(np.mean(np.sum((moving@rot+offset-fixed)**2, axis=1)))
    return rot, offset, float(rmsd)


def ca(chain):
    return np.asarray([residue['CA'].coord for residue in polymer_residues(chain)],dtype=float)


def compare_full(first, second, chains):
    a, b = read_structure(first['pdb']), read_structure(second['pdb'])
    receptor_a = np.concatenate([ca(a[chain['chain_id']]) for chain in chains[:2]])
    receptor_b = np.concatenate([ca(b[chain['chain_id']]) for chain in chains[:2]])
    rot, shift, rmsd = fit(receptor_b, receptor_a)
    peptide_a, peptide_b = ca(a['C']), ca(b['C'])
    result = {'first':first['pilot'], 'second':second['pilot'], 'receptor_CA_rmsd_A':rmsd,
              'peptide_CA_rmsd_after_receptor_fit_A':float(np.sqrt(np.mean(np.sum((peptide_b@rot+shift-peptide_a)**2,axis=1)))),
              'contact_site_jaccard':site_jaccard(first['metrics']['contact_sites_canonical'],second['metrics']['contact_sites_canonical']),
              'per_chain_CA_rmsd_A':{chain['chain_id']:fit(ca(b[chain['chain_id']]),ca(a[chain['chain_id']]))[2] for chain in chains[:2]}}
    anchor_a, anchor_b = [], []
    for chain in chains[:2]:
        sites = set(first['metrics']['contact_sites_canonical'][chain['role']])|set(second['metrics']['contact_sites_canonical'][chain['role']])
        for site in sorted(sites):
            index = site-chain['canonical_start']
            anchor_a.append(ca(a[chain['chain_id']])[index])
            anchor_b.append(ca(b[chain['chain_id']])[index])
    result['union_contact_CA_anchor_count'] = len(anchor_a)
    if len(anchor_a) >= 6:
        rot, shift, local_rmsd = fit(anchor_b,anchor_a)
        result.update(contact_frame_CA_rmsd_A=local_rmsd,
                      peptide_CA_rmsd_after_contact_frame_fit_A=float(np.sqrt(np.mean(np.sum((peptide_b@rot+shift-peptide_a)**2,axis=1)))))
    return result


def native_control_review(predicted_pdb, chains, metrics, reference_path):
    predicted, native = read_structure(predicted_pdb), read_structure(reference_path)
    rows = []
    for ligand_id, receptor_ids in [('G',('C','D')),('I',('A','B'))]:
        native_sites, moving, fixed, mappings = {}, [], [], {}
        for expected, native_id in zip(chains[:2],receptor_ids):
            mapping = sequence_map(expected['sequence'],chain_sequence(native[native_id]))
            inverse = {value:key for key,value in mapping.items()}
            geom = pair_geometry(native[ligand_id],native[native_id])
            sites = {position-1 for position in geom['right_contact_residues_1based']}
            native_sites[expected['role']] = sorted(expected['canonical_start']+inverse[index] for index in sites if index in inverse)
            mappings[expected['role']] = {'matched_residues':len(mapping), 'native_resolved_residues':len(polymer_residues(native[native_id])),
                                        'native_contact_residues':len(sites), 'mapped_native_contact_residues':len(native_sites[expected['role']])}
            pred_res, native_res = polymer_residues(predicted[expected['chain_id']]), polymer_residues(native[native_id])
            for i,j in sorted(mapping.items()):
                if any(abs(j-site)<=8 for site in sites) and 'CA' in pred_res[i] and 'CA' in native_res[j]:
                    moving.append(pred_res[i]['CA'].coord)
                    fixed.append(native_res[j]['CA'].coord)
        row = {'native_ligand_chain':ligand_id, 'native_receptor_chains':receptor_ids,
               'native_resolved_ligand_sequence':chain_sequence(native[ligand_id]),
               'mapping':mappings,'native_contact_sites_canonical':native_sites,
               'contact_site_jaccard':site_jaccard(metrics['contact_sites_canonical'],native_sites),
               'receptor_local_CA_anchors':len(moving)}
        if len(moving)>=10:
            rot,shift,rmsd = fit(moving,fixed)
            ligand_map = sequence_map(chains[2]['sequence'],chain_sequence(native[ligand_id]))
            pred_res,native_res = polymer_residues(predicted['C']),polymer_residues(native[ligand_id])
            coords_p,coords_n = [],[]
            for i,j in sorted(ligand_map.items()):
                for atom in ('N','CA','C','O'):
                    if atom in pred_res[i] and atom in native_res[j]:
                        coords_p.append(pred_res[i][atom].coord)
                        coords_n.append(native_res[j][atom].coord)
            row.update(receptor_local_CA_rmsd_A=rmsd, mapped_peptide_backbone_atoms=len(coords_p),
                       peptide_backbone_rmsd_after_receptor_fit_A=float(np.sqrt(np.mean(np.sum((np.asarray(coords_p)@rot+shift-np.asarray(coords_n))**2,axis=1)))) if coords_p else None)
        rows.append(row)
    return {'reference':str(reference_path),'reference_sha256':hashlib.sha256(reference_path.read_bytes()).hexdigest(),
            'ASU_copies':rows,'limitations':['Only resolved RGD/RGDN atoms can be compared to the 5-aa RGDNP prediction.',
            'Frozen 623+445 headpiece differs from the full 954+708 ectodomains.',
            'Native ions, glycans and Fab are absent from cofold inputs.'], 'binding_or_activation_validated':False}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--workspace',type=Path,required=True)
    args=parser.parse_args()
    stage=args.workspace/'peptide_runs/a5b1-stage3-20261112'
    manifest=json.loads((stage/'manifest.json').read_text(encoding='utf-8'))
    target=json.loads((stage/'quality_control/target_RGDNP_headpiece/control.json').read_text(encoding='utf-8'))
    reference=args.workspace/'α5β1_第三步筛选_核心代码_20261112/references/3VI4.cif'
    rows=[]
    for job_file in sorted(args.root.glob('*/job.json')):
        job=json.loads(job_file.read_text(encoding='utf-8'))
        if job['kind'] not in ('full','target') or not (job_file.parent/'supervision.json').exists():continue
        supervision=json.loads((job_file.parent/'supervision.json').read_text(encoding='utf-8'))
        if supervision['exit_code']!=0 or not supervision['validation']['passed']:continue
        chains=target['chains'] if job['kind']=='target' else next(item['chains'] for item in manifest['jobs'] if item['job_label']==job['frozen_manifest_job'])
        for score_file in sorted((job_file.parent/'output').glob('*_scores_rank_*.json')):
            pdb_file=score_file.with_name(score_file.name.replace('_scores_','_unrelaxed_')).with_suffix('.pdb')
            metrics=evaluate_prediction(pdb_file,score_file,chains)
            row={'pilot':job_file.parent.name,'kind':job['kind'],'seed':job['seed'],'pdb':str(pdb_file),'scores':str(score_file),
                 'metrics':metrics,'chains':supervision['validation']['models'][0]['chains']}
            if job['kind']=='target':row['native_reference_comparison']=native_control_review(pdb_file,chains,metrics,reference)
            rows.append(row)
    full=[row for row in rows if row['kind']=='full']
    pairs=[]
    if len(full)>=2:
        chains=next(item['chains'] for item in manifest['jobs'] if item['job_label']=='a5_head_s2')
        pairs=[compare_full(full[i],full[j],chains) for i in range(len(full)) for j in range(i+1,len(full))]
    result={'models':rows,'full_seed_comparisons':pairs,'binding_or_activation_validated':False,
            'contact_cutoff_A':5.0,'severe_overlap_cutoff_A_exclusive':2.0}
    (args.root/'full_structure_review.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'reviewed_models':len(rows),'seed_comparisons':len(pairs)},indent=2))


if __name__=='__main__':main()
