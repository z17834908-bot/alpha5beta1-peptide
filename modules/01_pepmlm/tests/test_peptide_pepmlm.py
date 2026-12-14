import json
import pytest
from peptide_design.generators.pepmlm import PepMLMGenerator
from peptide_design.schemas import PeptideDataError


@pytest.fixture
def backend(tmp_path):
    for name in ('vocab.txt','tokenizer_config.json','special_tokens_map.json','pytorch_model.bin'):
        (tmp_path/name).write_text('TEST ONLY - not a model')
    (tmp_path/'config.json').write_text(json.dumps({'max_position_embeddings':32}))
    return PepMLMGenerator(tmp_path)


def test_budget_and_length_not_silently_truncated(backend):
    backend.validate_inputs('ACDE',length_aa=15)
    for seq in ('ACX','A'*31,'alpha5:beta1',''):
        with pytest.raises(PeptideDataError): backend.validate_inputs(seq)
    for args in ({'count':True},{'count':0},{'top_k':34},{'length_aa':101},{'seed':-1}):
        with pytest.raises(PeptideDataError): backend.validate_inputs('ACDE',**args)


def test_missing_weights_fail_before_any_loading(backend):
    (backend.model_dir/'pytorch_model.bin').unlink()
    with pytest.raises(PeptideDataError) as error: backend.validate_inputs('ACDE')
    assert error.value.error_code=='model.weights_missing'
    assert backend.model is None


def test_research_requires_confirmed_target(backend,tmp_path):
    with pytest.raises(PeptideDataError,match='not been frozen'):
        backend.generate(target_sequence='ACDE',target_version='reference',output_dir=tmp_path/'out',
                         project_mode='research',input_status='reference_unconfirmed')
    assert not (tmp_path/'out').exists()
    assert backend.model is None
