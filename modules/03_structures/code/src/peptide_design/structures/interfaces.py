"""Measure peptide interfaces without confusing receptor confidence with binding.

Distance cutoffs are configurable review heuristics. Geometry and confidence
describe a predicted pose; neither establishes affinity, specificity or agonism.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1
from scipy.spatial import cKDTree


def read_structure(path):
    path = Path(path)
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() in ('.cif', '.mmcif') else PDBParser(QUIET=True)
    structure = parser.get_structure('complex', str(path))
    if len(list(structure)) != 1:
        raise ValueError('Expected one coordinate model')
    return structure[0]


def polymer_residues(chain):
    return [r for r in chain if r.id[0] == ' ']


def chain_sequence(chain):
    sequence = ''.join(seq1(r.resname, undef_code='X') for r in polymer_residues(chain))
    if not sequence or set(sequence)-set('ACDEFGHIKLMNPQRSTVWY'):
        raise ValueError('Empty or nonstandard polymer chain')
    return sequence


def _heavy_atoms(chain):
    coords, residue_indices = [], []
    for i, residue in enumerate(polymer_residues(chain)):
        atoms = [a for a in residue if a.element not in ('H', 'D')]
        if not atoms:
            raise ValueError('Polymer residue has no heavy atom coordinates')
        for atom in atoms:
            coords.append(atom.coord)
            residue_indices.append(i)
    return np.asarray(coords, dtype=float), np.asarray(residue_indices, dtype=int)


def cysteine_sulfur_geometry(chain):
    residues=[(i+1,r) for i,r in enumerate(polymer_residues(chain)) if r.resname=='CYS' and 'SG' in r]
    return [{'position_1':i,'position_2':j,'SG_distance_A':float(np.linalg.norm(a['SG'].coord-b['SG'].coord))}
            for n,(i,a) in enumerate(residues) for j,b in residues[n+1:]]


def pair_geometry(left_chain, right_chain, *, contact_A=5.0, clash_A=2.0):
    if not 0 < clash_A < contact_A:
        raise ValueError('Require 0 < clash_A < contact_A')
    left, li = _heavy_atoms(left_chain)
    right, ri = _heavy_atoms(right_chain)
    if not np.isfinite(left).all() or not np.isfinite(right).all():
        raise ValueError('Nonfinite atom coordinates')
    left_tree, right_tree = cKDTree(left), cKDTree(right)
    neighbors = left_tree.query_ball_tree(right_tree, contact_A)
    pairs = sorted({(int(li[i]), int(ri[j])) for i, js in enumerate(neighbors) for j in js})
    overlaps = left_tree.query_ball_tree(right_tree, np.nextafter(clash_A, 0))
    return {
        'contact_cutoff_A': contact_A, 'severe_overlap_cutoff_A_exclusive': clash_A,
        'residue_pairs_0based': pairs,
        'contact_residue_pair_count': len(pairs),
        'left_contact_residues_1based': sorted({i+1 for i, _ in pairs}),
        'right_contact_residues_1based': sorted({j+1 for _, j in pairs}),
        'heavy_atom_contact_pairs': sum(len(js) for js in neighbors),
        'severe_overlap_heavy_atom_pairs': sum(len(js) for js in overlaps),
        'min_heavy_atom_distance_A': float(np.min(right_tree.query(left, k=1)[0])),
    }


def validate_prediction(pdb_path, scores_path, expected_chains):
    model = read_structure(pdb_path)
    expected_ids = [c['chain_id'] for c in expected_chains]
    if len(set(expected_ids)) != len(expected_ids) or set(c.id for c in model) != set(expected_ids):
        raise ValueError('Missing, extra or duplicate chain identity')
    if [c.id for c in model] != expected_ids:
        raise ValueError('Chain order differs from recorded PAE index order')
    for chain in expected_chains:
        seq = chain['sequence']
        if hashlib.sha256(seq.encode()).hexdigest() != chain['sequence_sha256']:
            raise ValueError('Expected chain sequence checksum mismatch')
        if chain_sequence(model[chain['chain_id']]) != seq:
            raise ValueError('Output chain sequence differs or is truncated')
    scores = json.loads(Path(scores_path).read_text(encoding='utf-8'))
    length = sum(len(c['sequence']) for c in expected_chains)
    plddt = np.asarray(scores['plddt'], dtype=float)
    pae = np.asarray(scores['pae'], dtype=float)
    if plddt.shape != (length,) or pae.shape != (length, length):
        raise ValueError('Confidence arrays do not cover all recorded chains')
    if (not np.isfinite(plddt).all() or not np.isfinite(pae).all()
            or np.any(plddt < 0) or np.any(plddt > 100) or np.any(pae < 0)):
        raise ValueError('Invalid/nonfinite confidence values')
    for name in ('ptm', 'iptm'):
        if name in scores and (not np.isfinite(scores[name]) or not 0 <= scores[name] <= 1):
            raise ValueError(f'Invalid {name}')
    return model, scores, plddt, pae


def evaluate_prediction(pdb_path, scores_path, expected_chains, *, contact_A=5.0, clash_A=2.0):
    model, scores, plddt, pae = validate_prediction(pdb_path, scores_path, expected_chains)
    peptides = [c for c in expected_chains if c['role'] == 'peptide']
    receptors = [c for c in expected_chains if c['role'] != 'peptide']
    if len(peptides) != 1 or len(receptors) != 2:
        raise ValueError('Require one peptide plus two receptor chains')
    offsets, cursor = {}, 0
    for chain in expected_chains:
        offsets[chain['chain_id']] = cursor
        cursor += len(chain['sequence'])
    peptide = peptides[0]
    pid = peptide['chain_id']
    pidx = np.arange(offsets[pid], offsets[pid]+len(peptide['sequence']))
    pairs, total_overlaps, contacted_peptide, receptor_sites = {}, 0, set(), {}
    contact_pae = []
    for receptor in receptors:
        rid = receptor['chain_id']
        ridx = np.arange(offsets[rid], offsets[rid]+len(receptor['sequence']))
        geometry = pair_geometry(model[pid], model[rid], contact_A=contact_A, clash_A=clash_A)
        local_pae = [float((pae[pidx[i], ridx[j]]+pae[ridx[j], pidx[i]])/2)
                     for i, j in geometry['residue_pairs_0based']]
        geometry['bidirectional_contact_pair_pae_mean_A'] = float(np.mean(local_pae)) if local_pae else None
        geometry['bidirectional_all_cross_pae_mean_A'] = float((pae[np.ix_(pidx, ridx)].mean()+pae[np.ix_(ridx, pidx)].mean())/2)
        geometry['receptor_contact_residues_canonical'] = [receptor.get('canonical_start', 1)+i-1 for i in geometry['right_contact_residues_1based']]
        pairs[receptor['role']] = geometry
        contact_pae.extend(local_pae)
        total_overlaps += geometry['severe_overlap_heavy_atom_pairs']
        contacted_peptide.update(geometry['left_contact_residues_1based'])
        receptor_sites[receptor['role']] = geometry['receptor_contact_residues_canonical']
    receptor_pair = pair_geometry(model[receptors[0]['chain_id']], model[receptors[1]['chain_id']], contact_A=contact_A, clash_A=clash_A)
    return {
        'global_ptm': scores.get('ptm'), 'global_iptm': scores.get('iptm'),
        'peptide_mean_plddt': float(plddt[pidx].mean()),
        'peptide_min_plddt': float(plddt[pidx].min()),
        'contact_peptide_residue_count': len(contacted_peptide),
        'contact_peptide_residues_1based': sorted(contacted_peptide),
        'peptide_interface_mean_plddt': float(plddt[pidx[[i-1 for i in sorted(contacted_peptide)]]].mean()) if contacted_peptide else None,
        'bidirectional_contact_pair_pae_mean_A': float(np.mean(contact_pae)) if contact_pae else None,
        'peptide_receptor_severe_overlap_pairs': total_overlaps,
        'peptide_receptor_interfaces': pairs,
        'receptor_receptor_geometry': receptor_pair,
        'contact_sites_canonical': receptor_sites,
        'structural_binding_validated': False,
        'glycan_or_ion_occlusion_evaluated': False,
        'affinity_or_activation_evidence': None,
    }


def provisional_flags(metrics, thresholds):
    flags = []
    if metrics['peptide_mean_plddt'] < thresholds['peptide_mean_plddt_min']:
        flags.append('low_peptide_confidence')
    if metrics['contact_peptide_residue_count'] < thresholds['contact_peptide_residues_min']:
        flags.append('few_or_no_peptide_contacts')
    pae = metrics['bidirectional_contact_pair_pae_mean_A']
    if pae is None or pae > thresholds['bidirectional_contact_pair_pae_mean_max_A']:
        flags.append('uncertain_peptide_receptor_placement')
    if metrics['peptide_receptor_severe_overlap_pairs'] > thresholds['severe_overlap_pairs_max']:
        flags.append('severe_heavy_atom_overlap')
    return flags


def evaluate_subunit_prediction(pdb_path, scores_path, expected_chains, *, contact_A=5.0, clash_A=2.0):
    """Explicit fallback: a complete extracellular subunit plus peptide, not a heterodimer."""
    model, scores, plddt, pae = validate_prediction(pdb_path, scores_path, expected_chains)
    if len(expected_chains) != 2 or expected_chains[1]['role'] != 'peptide':
        raise ValueError('Subunit fallback requires receptor then peptide')
    receptor, peptide = expected_chains
    n = len(receptor['sequence'])
    geometry = pair_geometry(model[peptide['chain_id']], model[receptor['chain_id']], contact_A=contact_A, clash_A=clash_A)
    contact_pae = [float((pae[n+i,j]+pae[j,n+i])/2) for i,j in geometry['residue_pairs_0based']]
    sites = [receptor['canonical_start']+i-1 for i in geometry['right_contact_residues_1based']]
    return {
        'prediction_scope': 'complete_single_ectodomain_plus_peptide; heterodimer not cofolded',
        'intrapeptide_cysteine_SG_distances': cysteine_sulfur_geometry(model[peptide['chain_id']]),
        'cysteine_redox_or_disulfide_state_explicitly_modeled': False,
        'global_ptm': scores.get('ptm'), 'global_iptm': scores.get('iptm'),
        'receptor_mean_plddt': float(plddt[:n].mean()),
        'receptor_contact_site_mean_plddt': float(plddt[[i-1 for i in geometry['right_contact_residues_1based']]].mean()) if geometry['right_contact_residues_1based'] else None,
        'peptide_mean_plddt': float(plddt[n:].mean()), 'peptide_min_plddt': float(plddt[n:].min()),
        'contact_peptide_residue_count': len(geometry['left_contact_residues_1based']),
        'contact_peptide_residues_1based': geometry['left_contact_residues_1based'],
        'bidirectional_contact_pair_pae_mean_A': float(np.mean(contact_pae)) if contact_pae else None,
        'peptide_receptor_severe_overlap_pairs': geometry['severe_overlap_heavy_atom_pairs'],
        'interface_geometry': geometry, 'contact_sites_canonical': {receptor['role']: sites},
        'structural_binding_validated': False, 'affinity_or_activation_evidence': None,
    }


def site_jaccard(first, second):
    a = {(role, index) for role, sites in first.items() for index in sites}
    b = {(role, index) for role, sites in second.items() for index in sites}
    return len(a & b)/len(a | b) if a | b else None
