"""Map subunit/peptide poses to experimental heterodimer coordinates for review.

Unresolved receptor regions cannot be assessed. This does not create an intact
heterodimer prediction, complete glycan model, or an activation-state prediction.
"""
import copy

import numpy as np
from Bio.Align import PairwiseAligner
from Bio.PDB import Superimposer
from scipy.spatial import cKDTree

from .interfaces import chain_sequence, polymer_residues, read_structure


def sequence_map(full_sequence, resolved_sequence):
    aligner=PairwiseAligner()
    aligner.mode='global';aligner.match_score=2;aligner.mismatch_score=-4
    aligner.open_gap_score=-8;aligner.extend_gap_score=-0.2
    alignment=aligner.align(full_sequence,resolved_sequence)[0]
    mapping={}
    for i,j in zip(*alignment.indices):
        if i>=0 and j>=0 and full_sequence[i]==resolved_sequence[j]:
            mapping[int(i)]=int(j)
    return mapping


def _obstacle_metrics(peptide_coords, atoms, cutoff=2.0):
    coords=np.asarray([a.coord for a in atoms if a.element not in ('H','D')],dtype=float)
    if not len(coords):
        return {'atom_overlap_pairs_lt2A':0,'min_distance_A':None,'obstacle_atom_count':0}
    tree=cKDTree(coords)
    return {'atom_overlap_pairs_lt2A':sum(len(x) for x in tree.query_ball_point(peptide_coords,np.nextafter(cutoff,0))),
            'min_distance_A':float(tree.query(peptide_coords)[0].min()),'obstacle_atom_count':len(coords)}


def map_to_reference(predicted_model, expected_chains, metrics, reference_path, *, alpha_chain='A', beta_chain='B'):
    receptor,peptide=expected_chains
    reference=read_structure(reference_path)
    role=receptor['role'];own=alpha_chain if role=='a5_ecto' else beta_chain
    other=beta_chain if role=='a5_ecto' else alpha_chain
    resolved=polymer_residues(reference[own]);predicted=polymer_residues(predicted_model[receptor['chain_id']])
    mapping=sequence_map(receptor['sequence'],chain_sequence(reference[own]))
    identity=len(mapping)/len(resolved)
    sites=[i-receptor['canonical_start'] for i in metrics['contact_sites_canonical'][role]]
    covered=[i for i in sites if i in mapping]
    result={'reference_file':str(reference_path),'reference_chain':own,'opposite_chain':other,
            'resolved_receptor_residues':len(resolved),'full_subunit_residues':len(predicted),
            'matched_resolved_sequence_fraction':identity,
            'predicted_contact_site_coverage':len(covered)/len(sites) if sites else None,
            'heterodimer_cofolded':False,'unresolved_regions_assessable':False,
            'reference_state_note':'7NWL open headpiece coordinates with fibronectin/Fv; full entity sequence is not full coordinate coverage'}
    if not sites or len(covered)<3 or len(covered)/len(sites)<0.8 or identity<0.9:
        result.update(mapping_status='contact_region_not_sufficiently_resolved',frame_rmsd_A=None,
                      opposite_subunit=None,resolved_glycans=None,fibronectin=None)
        return result,None
    anchors=[i for i in mapping if any(abs(i-site)<=15 for site in covered)
             and 'CA' in predicted[i] and 'CA' in resolved[mapping[i]]]
    if len(anchors)<10:
        result.update(mapping_status='insufficient_local_alignment_anchors',frame_rmsd_A=None,
                      opposite_subunit=None,resolved_glycans=None,fibronectin=None)
        return result,None
    sup=Superimposer()
    sup.set_atoms([resolved[mapping[i]]['CA'] for i in anchors],[predicted[i]['CA'] for i in anchors])
    transformed=copy.deepcopy(predicted_model[peptide['chain_id']])
    sup.apply(list(transformed.get_atoms()))
    coords=np.asarray([a.coord for a in transformed.get_atoms() if a.element not in ('H','D')])
    sugars={'NAG','MAN','BMA','FUC','GAL','GLC','SIA','NDG','FUL','BGC'}
    glycan_atoms=[a for c in reference for r in c if r.resname in sugars for a in r]
    opposite_atoms=[a for r in polymer_residues(reference[other]) for a in r]
    fn_atoms=[a for r in polymer_residues(reference['C']) for a in r] if 'C' in reference else []
    result.update(mapping_status='reviewable_local_fit' if sup.rms<=3.0 else 'unreliable_local_fit',
                  frame_rmsd_A=float(sup.rms),alignment_anchor_residues=len(anchors),
                  opposite_subunit=_obstacle_metrics(coords,opposite_atoms),
                  resolved_glycans=_obstacle_metrics(coords,glycan_atoms),
                  fibronectin=_obstacle_metrics(coords,fn_atoms),
                  glycan_scope='resolved sugars only; missing glycan branches are not inferred',
                  overlap_interpretation='pose/conformation review; never an automatic biological rejection')
    return result,transformed
