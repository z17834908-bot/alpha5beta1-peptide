import copy
import pytest
from peptide_design.candidates import CandidateRegistry
from peptide_design.filters import FilterRules,filter_candidates,bounded_sample
from peptide_design.schemas import PeptideDataError


def candidate(seq,**kwargs):
    return CandidateRegistry().add_candidate(seq,**kwargs).candidate


def test_pass_duplicate_and_chemistry():
    c=candidate('ACDEFGHIKLMN')
    modified=candidate('ACDEFGHIKLMN',n_terminus='acetyl')
    result=filter_candidates([c,c,modified])
    assert (result['retained'],result['excluded'],result['error'])==(1,2,0)
    assert result['records'][1]['reasons']==['exact_chemical_duplicate']
    assert 'unsupported_chemical_form' in result['records'][2]['reasons']
    assert 'exact_chemical_duplicate' not in result['records'][2]['reasons']


def test_multiple_reasons_no_default_speculative_thresholds():
    c=candidate('AAAAAAAAAAAA')
    assert filter_candidates([c])['retained']==1
    result=filter_candidates([c],rules=FilterRules(max_length=11,excluded_motifs=('AAA',),max_identical_run=3))
    assert len(result['records'][0]['reasons'])==3
    assert c['sequence']=='AAAAAAAAAAAA'


def test_invalid_all_fail_and_accounting():
    result=filter_candidates([{'sequence':'X'}, {'sequence':''},candidate('ACDE')])
    assert (result['retained'],result['excluded'],result['error'])==(0,1,2)
    assert result['attempts']==3
    assert 'invalid_amino_acids' in result['records'][0]['reasons']


def test_sampling_budget_and_stop():
    c=candidate('ACDEFGHIKLMN');recorded=[]
    result=bounded_sample(lambda index:c,target_count=3,max_attempts=5,on_record=recorded.append)
    assert result['attempts']==5 and result['retained']==1 and result['shortfall']==2
    assert result['duplicate_count']==4 and len(recorded)==5
    assert result['stop_reason']=='sampling_budget_exhausted'
    result=bounded_sample(lambda index:c,target_count=1,max_attempts=100)
    assert result['attempts']==1 and result['stop_reason']=='target_reached'


def test_backend_failure_does_not_repeat_oom():
    def draw(i): raise PeptideDataError('resource.unavailable','OOM')
    result=bounded_sample(draw,target_count=5,max_attempts=100)
    assert result['attempts']==1 and result['error']==1 and result['stop_reason']=='backend_unavailable'
    with pytest.raises(ValueError): FilterRules(max_identical_run=0)
    with pytest.raises(ValueError): bounded_sample(draw,target_count=True,max_attempts=1)


def test_wrong_identity_hash_not_used_for_deduplication():
    c=copy.deepcopy(candidate('ACDEFGHIKLMN'));c['identity_hash']='a'*64
    result=filter_candidates([c])
    assert result['error']==1 and result['retained']==0
