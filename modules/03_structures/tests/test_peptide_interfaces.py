import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest
from Bio.PDB import PDBIO
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

from peptide_design.structures.interfaces import (evaluate_prediction, pair_geometry,
    provisional_flags, read_structure, site_jaccard, validate_prediction)
from peptide_design.structures.inputs import combine_receptor_msa, subunit_peptide_msa, serialize_unpaired_chains, trim_msa_to_declared_prefix
from peptide_design.structures.context import sequence_map


@pytest.fixture
def prediction(tmp_path):
    structure = Structure('synthetic_test_fixture')
    model = Model(0)
    structure.add(model)
    chains = []
    for cid, role, seq, residue, y in [('A','a5_ecto','AA','ALA',0),
                                      ('B','b1_ecto','GG','GLY',15),
                                      ('C','peptide','KK','LYS',3)]:
        chain = Chain(cid)
        model.add(chain)
        for i in range(2):
            res = Residue((' ',i+1,' '),residue,' ')
            res.add(Atom('CA',np.array([i*4.0,y,0.0]),95,1,' ',' CA ',i+1,element='C'))
            chain.add(res)
        chains.append({'chain_id':cid,'role':role,'sequence':seq,
                       'sequence_sha256':hashlib.sha256(seq.encode()).hexdigest(),'canonical_start':42})
    pdb = tmp_path/'fixture.pdb'
    io = PDBIO();io.set_structure(structure);io.save(str(pdb))
    scores = tmp_path/'scores.json'
    scores.write_text(json.dumps({'plddt':[95,95,95,95,30,30],
                                 'pae':(np.ones((6,6))*25).tolist(),'ptm':0.9,'iptm':0.95}))
    return pdb,scores,chains


def test_high_receptor_confidence_cannot_rescue_low_peptide(prediction):
    pdb,scores,chains = prediction
    result=evaluate_prediction(pdb,scores,chains)
    assert result['global_iptm'] == 0.95
    assert result['peptide_mean_plddt'] == 30
    assert result['contact_peptide_residue_count'] == 2
    assert result['peptide_receptor_interfaces']['b1_ecto']['contact_residue_pair_count'] == 0
    assert result['peptide_receptor_interfaces']['a5_ecto']['receptor_contact_residues_canonical'] == [42,43]
    thresholds={'peptide_mean_plddt_min':70,'contact_peptide_residues_min':3,
                'bidirectional_contact_pair_pae_mean_max_A':10,'severe_overlap_pairs_max':0}
    assert set(provisional_flags(result,thresholds)) == {
        'low_peptide_confidence','few_or_no_peptide_contacts','uncertain_peptide_receptor_placement'}
    assert result['affinity_or_activation_evidence'] is None


def test_chain_mismatch_and_truncated_pae_are_rejected(prediction):
    pdb,scores,chains=prediction
    wrong=[dict(c) for c in chains]
    wrong[0]['sequence']='GG';wrong[0]['sequence_sha256']=hashlib.sha256(b'GG').hexdigest()
    with pytest.raises(ValueError,match='sequence differs'):
        validate_prediction(pdb,scores,wrong)
    value=json.loads(scores.read_text());value['pae']=[[0]];scores.write_text(json.dumps(value))
    with pytest.raises(ValueError,match='Confidence arrays'):
        validate_prediction(pdb,scores,chains)


def test_far_peptide_and_overlap_are_distinguished(prediction):
    pdb,_,_=prediction
    model=read_structure(pdb)
    for atom in model['C'].get_atoms():
        atom.coord += np.array([1000.,0,0])
    assert pair_geometry(model['C'],model['A'])['contact_residue_pair_count'] == 0
    assert pair_geometry(model['C'],model['A'])['severe_overlap_heavy_atom_pairs'] == 0
    for left,right in zip(model['C'].get_atoms(),model['A'].get_atoms()):
        left.coord=right.coord.copy()
    assert pair_geometry(model['C'],model['A'])['severe_overlap_heavy_atom_pairs'] == 2


def test_contact_consistency_does_not_score_empty_sites_as_perfect():
    assert site_jaccard({}, {}) is None
    assert site_jaccard({'a':[1,2]}, {'a':[2,3]}) == pytest.approx(1/3)
    assert site_jaccard({'a':[1]}, {'b':[1]}) == 0


def test_exit_zero_without_coordinates_is_not_prediction_success(tmp_path):
    path=Path(__file__).resolve().parents[1]/'scripts/run_colabfold_offline.py'
    spec=importlib.util.spec_from_file_location('offline_wrapper_test',path)
    wrapper=importlib.util.module_from_spec(spec);spec.loader.exec_module(wrapper)
    with pytest.raises(RuntimeError,match='without a completed query'):
        wrapper.require_output_artifacts(tmp_path,['job'])
    (tmp_path/'job.done.txt').touch()
    (tmp_path/'job_scores_rank_001.json').write_text('{}')
    with pytest.raises(RuntimeError,match='without coordinates'):
        wrapper.require_output_artifacts(tmp_path,['job'])


def test_receptor_msa_reuse_preserves_insertions_and_peptide_gaps():
    receptor='#2,2\t1,1\n>a\tb\nAAGG\n>paired\nAaAGG\n>unpaired\nAA--\n'
    combined=combine_receptor_msa(receptor,['AA','GG'],'KR')
    assert combined.startswith('#2,2,2\t1,1,1\n>a\tb\tpeptide\nAAGGKR\n')
    assert 'AaAGG--' in combined
    assert 'AA----' in combined
    assert combined.endswith('----KR\n')
    with pytest.raises(ValueError,match='query sequence mismatch'):
        combine_receptor_msa(receptor,['GG','AA'],'KR')


def test_subunit_msa_and_reference_residue_mapping_preserve_gaps():
    combined=subunit_peptide_msa('>q\nACDE\n>hit\nACdDE\n','ACDE','KR')
    assert combined.startswith('#4,2\t1,1\n>receptor\tpeptide\nACDEKR')
    assert 'ACdDE--' in combined and combined.endswith('----KR\n')
    assert sequence_map('ACDEFGHIK','ACEFGHIK') == {0:0,1:1,3:2,4:3,5:4,6:5,7:6,8:7}


def test_three_chain_unpaired_msa_keeps_all_receptor_columns():
    value=serialize_unpaired_chains(['>a\nAC\n>h\nAcC\n','>b\nGG\n','>p\nKR\n'],['AC','GG','KR'])
    assert value.startswith('#2,2,2\t1,1,1\n>query_0\tquery_1\tquery_2\nACGGKR')
    assert 'AcC----' in value and '--GG--' in value and '----KR' in value


def test_explicit_prefix_control_preserves_aligned_columns_and_insertions():
    assert trim_msa_to_declared_prefix('>q\nACDE\n>h\nAcC-DE\n',3) == '>q\nACD\n>h\nAcC-\n'
    with pytest.raises(ValueError,match='shorter'):
        trim_msa_to_declared_prefix('>q\nAC\n',3)


def test_actual_msa_clamping_cannot_be_reported_as_validated_screen():
    path=Path(__file__).resolve().parents[1]/'scripts/analyze_a5b1_subunit_screen.py'
    spec=importlib.util.spec_from_file_location('analysis_config_test',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    settings={'max_msa':'64:128','use_bfloat16':True,'use_fuse':False,'use_fast_kernels':False}
    actual={'max_seq':64,'max_extra_seq':128,'num_recycles':3,'num_models':1,'num_seeds':2,
            'use_bfloat16':True,'use_fuse':False,'use_fast_kernels':False}
    calibration={'status':'passed','production_settings':settings}
    assert module.check_run_configuration(actual,calibration)==settings
    actual.update(max_seq=1,max_extra_seq=1)
    with pytest.raises(ValueError,match='Actual MSA depth'):
        module.check_run_configuration(actual,calibration)
