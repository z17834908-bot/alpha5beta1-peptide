"""Audit all completed and intermediate calibration predictions, including failures.

Never select a favorable recycle as a validated candidate. Native context is an
inventory of resolved atoms, not a complete model of glycans or solution ions.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'))
from peptide_design.structures.interfaces import evaluate_prediction, read_structure, site_jaccard
from analyze_a5b1_full_pilots import ca, fit, native_control_review


def native_context(reference):
    model = read_structure(reference)
    copies = []
    for ligand_id, receptor_ids in [('G', ['C', 'D']), ('I', ['A', 'B'])]:
        ligand = model[ligand_id]
        coords = np.asarray([
            atom.coord for residue in ligand for atom in residue if atom.element not in ('H', 'D')])
        neighbors = []
        for chain in model:
            for residue in chain:
                if residue.id[0] == ' ' or residue.resname in ('HOH', 'WAT'):
                    continue
                atoms = np.asarray([atom.coord for atom in residue if atom.element not in ('H', 'D')])
                if not atoms.size:
                    continue
                distance = float(np.sqrt(((coords[:, None, :] - atoms[None, :, :])**2).sum(-1)).min())
                if distance <= 8:
                    neighbors.append({'chain': chain.id, 'residue': residue.resname,
                                      'number': residue.id[1], 'nearest_peptide_heavy_atom_A': distance})
        copies.append({'ligand_chain': ligand_id, 'receptor_chains': receptor_ids,
                       'resolved_heteroresidues_within_8A': sorted(neighbors, key=lambda x: x['nearest_peptide_heavy_atom_A'])})
    return {'reference_sha256': hashlib.sha256(reference.read_bytes()).hexdigest(), 'copies': copies,
            'native_context_fully_reproduced_in_AF2': False,
            'notes': ['Only resolved heteroresidues are inventoried; missing glycans remain unknown.',
                      'AF2/ColabFold cofold inputs used here do not explicitly model these non-protein atoms.',
                      'Context differences are potential explanations, not an established cause of failure.']}


def compare_coordinates(first, second, chains):
    a, b = read_structure(first['pdb']), read_structure(second['pdb'])
    receptor_a = np.concatenate([ca(a[c['chain_id']]) for c in chains[:2]])
    receptor_b = np.concatenate([ca(b[c['chain_id']]) for c in chains[:2]])
    rot, shift, rmsd = fit(receptor_b, receptor_a)
    peptide_a, peptide_b = ca(a['C']), ca(b['C'])
    return {'first': first['label'], 'second': second['label'], 'receptor_CA_rmsd_A': rmsd,
            'peptide_CA_rmsd_after_receptor_fit_A': float(np.sqrt(np.mean(np.sum((peptide_b@rot+shift-peptide_a)**2, axis=1)))),
            'per_chain_CA_rmsd_A': {chain['chain_id']: fit(ca(b[chain['chain_id']]), ca(a[chain['chain_id']]))[2] for chain in chains},
            'contact_site_jaccard': site_jaccard(first['metrics']['contact_sites_canonical'], second['metrics']['contact_sites_canonical']),
            'peptide_plddt_max_abs_difference': float(np.max(np.abs(np.asarray(first['plddt'])[-len(chains[2]['sequence']):] -
                                                                          np.asarray(second['plddt'])[-len(chains[2]['sequence']):])))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workspace', type=Path, required=True)
    parser.add_argument('--root', type=Path, required=True)
    args = parser.parse_args()
    stage = args.workspace/'peptide_runs/a5b1-stage3-20261112'
    manifest = json.loads((stage/'manifest.json').read_text(encoding='utf-8'))
    target = json.loads((stage/'quality_control/target_RGDNP_headpiece/control.json').read_text(encoding='utf-8'))
    reference = args.workspace/'α5β1_第三步筛选_核心代码_20261112/references/3VI4.cif'
    full_chains = next(job['chains'] for job in manifest['jobs'] if job['job_label'] == 'a5_head_s2')
    records, models, non_af2_jobs = [], [], []
    for job_file in sorted(args.root.glob('*/job.json')):
        root = job_file.parent
        job = json.loads(job_file.read_text(encoding='utf-8'))
        if job.get('kind') not in ('control', 'full', 'target'):
            non_af2_jobs.append({'job': str(job_file), 'purpose': job.get('purpose'),
                                 'acceptance_record_exists': (root/'acceptance.json').is_file()})
            continue
        supervision = json.loads((root/'supervision.json').read_text(encoding='utf-8')) if (root/'supervision.json').exists() else None
        records.append({'pilot': root.name, 'kind': job['kind'], 'seed': job['seed'],
                        'input_sha256': job['input_sha256'], 'backend': job.get('trace_backend') or 'original',
                        'bfloat16': job.get('bfloat16', True), 'supervision': supervision})
        # ColabFold renames intermediate PDBs during final ranking. Geometry
        # analysis of a live directory can race with those renames; only inspect
        # models once the supervisor has recorded process completion.
        if supervision is None:
            continue
        if job['kind'] not in ('target', 'full'):
            continue
        chains = target['chains'] if job['kind'] == 'target' else full_chains
        sources = []
        for score in sorted((root/'trace').glob('*_scores.json')):
            recycle = int(re.search(r'_r(\d+)_scores.json$', score.name).group(1))
            candidates = list((root/'output').glob(f'*_unrelaxed_*seed_{job["seed"]}.r{recycle}.pdb'))
            if len(candidates) != 1:
                raise ValueError(f'Expected exactly one PDB for trace {score}, got {len(candidates)}')
            sources.append((f'r{recycle}', candidates[0], score, recycle))
        if supervision and supervision['exit_code'] == 0 and supervision['validation']['passed']:
            for score in sorted((root/'output').glob('*_scores_rank_*.json')):
                sources.append(('final', score.with_name(score.name.replace('_scores_', '_unrelaxed_')).with_suffix('.pdb'), score, None))
        for suffix, pdb, scores, recycle in sources:
            confidence = json.loads(scores.read_text(encoding='utf-8'))
            row = {'label': f'{root.name}/{suffix}', 'pilot': root.name, 'kind': job['kind'],
                   'seed': job['seed'], 'recycle': recycle, 'is_final': suffix == 'final',
                   'pdb': str(pdb), 'scores': str(scores),
                   'plddt': confidence['plddt'], 'metrics': evaluate_prediction(pdb, scores, chains),
                   'chain_mean_plddt': {}}
            offset = 0
            for chain in chains:
                length = len(chain['sequence'])
                row['chain_mean_plddt'][chain['role']] = float(np.mean(confidence['plddt'][offset:offset+length]))
                offset += length
            if job['kind'] == 'target':
                row['native_comparison'] = native_control_review(pdb, chains, row['metrics'], reference)
            models.append(row)
    # Compare final original-target pose with the archived compact-target pose.
    old_review = json.loads((args.workspace/'peptide_runs/a5b1-memory-rerun-20261112/full_structure_review.json').read_text(encoding='utf-8'))
    comparisons = []
    for row in models:
        if not row['is_final']:
            continue
        wanted = 'compact-cuda_async-v3-target' if row['kind'] == 'target' else 'compact-cuda_async-v3-full-seed20261113'
        matches = [old for old in old_review['models'] if old['pilot'] == wanted and old['seed'] == row['seed']]
        if matches:
            old = dict(matches[0], label='archive/'+wanted)
            old['plddt'] = json.loads(Path(old['scores']).read_text(encoding='utf-8'))['plddt']
            comparisons.append(compare_coordinates(old, row, target['chains'] if row['kind'] == 'target' else full_chains))
    # Preserve successive-recycle geometry, including any collapse at the end.
    for pilot in sorted({row['pilot'] for row in models}):
        intermediate = sorted([row for row in models if row['pilot'] == pilot and row['recycle'] is not None], key=lambda x: x['recycle'])
        for first, second in zip(intermediate, intermediate[1:]):
            comparisons.append(compare_coordinates(first, second, target['chains'] if first['kind'] == 'target' else full_chains))
    # Match the two current numerical backends at the same seed and recycle.
    backend_map = {record['pilot']: record['backend'] for record in records}
    current_full = [row for row in models if row['kind'] == 'full']
    for first in current_full:
        if backend_map[first['pilot']] != 'compact':
            continue
        for second in current_full:
            if (backend_map[second['pilot']] == 'original' and first['seed'] == second['seed']
                    and first['is_final'] == second['is_final'] and first['recycle'] == second['recycle']):
                comparison = compare_coordinates(first, second, full_chains)
                comparison['comparison_type'] = 'matched_current_backends'
                comparisons.append(comparison)
    for row in models:
        row.pop('plddt')
    result = {'protocol': 'a5b1-calibration-diagnostics-20261114-v1', 'pilots': records, 'models': models,
              'non_af2_jobs': non_af2_jobs,
              'coordinate_comparisons': comparisons, 'native_context': native_context(reference),
              'reference_pose_calibration_passed': False,
              'binding_activation_or_Gal3_mimicry_validated': False,
              'candidate_biological_rejection_allowed': False,
              'gate_note': 'Review continuous metrics; the script never promotes a candidate automatically.'}
    (args.root/'calibration_analysis.json').write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'pilots': len(records), 'reviewed_models': len(models), 'coordinate_comparisons': len(comparisons)}, indent=2))


if __name__ == '__main__':
    main()
