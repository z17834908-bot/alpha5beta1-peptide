import copy
import importlib.util
import json
from pathlib import Path

import pytest

from peptide_design.candidates import CandidateRegistry
from peptide_design.properties import (ReviewRules, choose_representatives, position_identity,
                                       review_flags, sequence_properties)


def candidate(seq, **kwargs):
    return CandidateRegistry().add_candidate(seq, **kwargs).candidate


def test_free_peptide_mass_and_charge_and_unknown_predictions():
    # One glycine has no peptide bond: independent reference average mass.
    properties = sequence_properties(candidate('G'))
    assert properties['molecular_weight_average_Da'] == pytest.approx(75.0666, abs=0.001)
    assert properties['molecular_weight_monoisotopic_Da'] == pytest.approx(75.032028, abs=0.001)
    assert properties['gravy_kyte_doolittle'] == pytest.approx(-0.4)
    assert properties['toxicity_prediction'] is None
    assert properties['binding_affinity'] is None
    acidic = sequence_properties(candidate('DDDDDDDDDDDDDDD'))
    assert acidic['isoelectric_point'] < 4.05  # no clipping to the Biopython default
    assert acidic['charge_pH6_5'] > acidic['charge_pH7_4'] > acidic['charge_pH8_0']


def test_chemistry_and_identity_not_silently_reinterpreted():
    c = candidate('ACDEFGHIKLMNPQR')
    original = copy.deepcopy(c)
    sequence_properties(c)
    assert c == original
    with pytest.raises(ValueError):
        sequence_properties(candidate('ACDEFGHIKLMNPQR', c_terminus='amide'))
    c['identity_hash'] = 'a'*64
    with pytest.raises(ValueError):
        sequence_properties(c)


def test_explicit_threshold_boundaries_and_validation():
    rules = ReviewRules()
    p = {'shannon_entropy_bits': 2.5, 'max_single_residue_fraction': 0.4,
         'max_homopolymer_run': 3, 'hydrophobic_fraction_AVILMFWY': 0.6,
         'gravy_kyte_doolittle': 1.0, 'charge_pH7_4': -5.0}
    assert review_flags(p, rules) == []
    p['max_homopolymer_run'] = 4
    assert review_flags(p, rules) == ['homopolymer_run']
    for kwargs in [{'entropy_min': float('nan')}, {'homopolymer_min': 3.5},
                   {'max_residue_fraction': 2.0}, {'absolute_charge_max': -1}]:
        with pytest.raises(ValueError):
            ReviewRules(**kwargs)


def test_selection_is_within_arm_and_pairwise_diverse():
    rows = [
        {'arm_id': 'a', 'candidate_id': 'a1', 'sequence': 'AAAAAAAAAAAAAAA', 'pseudo_perplexity': 100},
        {'arm_id': 'a', 'candidate_id': 'a2', 'sequence': 'AAAAAAAAAAAAAAG', 'pseudo_perplexity': 101},
        {'arm_id': 'a', 'candidate_id': 'a3', 'sequence': 'GGGGGGGGGGGGGGG', 'pseudo_perplexity': 102},
        {'arm_id': 'b', 'candidate_id': 'b1', 'sequence': 'GGGGGGGGGGGGGGG', 'pseudo_perplexity': 1},
    ]
    selected = choose_representatives(rows, max_per_arm=2, identity_threshold=0.8)
    assert [r['candidate_id'] for r in selected] == ['a1', 'a3', 'b1']
    assert position_identity('A'*15, 'A'*12+'G'*3) == 0.8
    with pytest.raises(ValueError):
        position_identity('A', 'AA')


@pytest.fixture
def screen_module():
    path = Path(__file__).resolve().parents[1]/'scripts/screen_a5b1_stage2.py'
    spec = importlib.util.spec_from_file_location('stage2_screen_test', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_scope_and_empty_arm_do_not_force_recommendations(screen_module):
    p = sequence_properties(candidate('ACDEFGHIKLMNPQR'))
    p.update(arm_id='tail', sample_index=0, candidate_id='x', sequence='ACDEFGHIKLMNPQR', pseudo_perplexity=1)
    protocol = {'arm_scopes': {'tail': 'intracellular_delivery_unresolved'},
                'max_representatives_per_arm': 2, 'position_identity_threshold': 0.8}
    rows = screen_module.apply_review([p], ReviewRules(), protocol)
    assert rows[0]['disposition'] == 'intracellular_hold'
    assert screen_module.pick(rows, protocol, 'eligible_for_structure_review') == []


def test_raw_provenance_mismatch_stops_audit(tmp_path, screen_module):
    folder = tmp_path/'arms/a/pilot'
    (folder/'candidates').mkdir(parents=True)
    (tmp_path/'reports').mkdir()
    c = candidate('ACDEFGHIKLMNPQR')
    (folder/'candidates/candidates.jsonl').write_text(json.dumps(c)+'\n', encoding='utf-8')
    screen_module.write_json(folder/'sample_00000.json',
                             {'status': 'generated', 'index': 0, 'seed': 10, 'sequence': c['sequence'], 'pseudo_perplexity': 2.0})
    screen_module.write_json(folder/'filters.json', {'records': [{'candidate_id': c['candidate_id'], 'status': 'retained'}]})
    row = {'arm_id': 'a', 'member_id': 'A', 'sample_index': 0, 'seed': 10,
           'target_version': 'v1', 'candidate_id': c['candidate_id'], 'identity_hash': c['identity_hash'],
           'sequence': c['sequence'], 'length_aa': 15, 'pseudo_perplexity': 2,
           'basic_filter_status': 'retained', 'wet_material_match': 'test', 'ppl_rank_within_arm': 1}
    screen_module.write_csv(tmp_path/'reports/candidates.csv', [row])
    manifest = {'arms': [{'arm_id': '__demo__'}, {'arm_id': 'a', 'count': 1, 'seed': 10}]}
    assert len(screen_module.audit_inputs(tmp_path, manifest, 15)) == 1
    row['seed'] = 11
    screen_module.write_csv(tmp_path/'reports/candidates.csv', [row])
    with pytest.raises(ValueError, match='Source identity/filter mismatch'):
        screen_module.audit_inputs(tmp_path, manifest, 15)
