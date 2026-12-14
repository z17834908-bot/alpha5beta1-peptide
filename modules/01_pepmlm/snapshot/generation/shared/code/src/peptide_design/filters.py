"""Auditable candidate filtering and strictly bounded sampling."""
from __future__ import annotations

import copy
from dataclasses import dataclass
from typing import Callable, Mapping

from .candidates import STANDARD_AA, candidate_id_for_identity
from .schemas import PeptideDataError, validate_record


@dataclass(frozen=True)
class FilterRules:
    min_length: int = 10
    max_length: int = 20
    excluded_motifs: tuple[str, ...] = ()
    max_identical_run: int | None = None

    def __post_init__(self):
        if type(self.min_length) is not int or type(self.max_length) is not int or not 1 <= self.min_length <= self.max_length <= 100:
            raise ValueError("Length limits must be integers between 1 and 100.")
        if self.max_identical_run is not None and (type(self.max_identical_run) is not int or self.max_identical_run < 1):
            raise ValueError("Repeated-residue constraint must be a positive integer or None.")
        if any(not m or set(m)-STANDARD_AA for m in self.excluded_motifs):
            raise ValueError("Excluded motifs must be explicit standard-amino-acid sequences.")


def evaluate_candidate(candidate: Mapping, *, rules: FilterRules, seen: set[str] | None = None) -> dict:
    """Keep invalid inputs and every triggered reason; never repair chemistry."""
    original = copy.deepcopy(candidate)
    reasons = []
    sequence = candidate.get('sequence') if isinstance(candidate, Mapping) else None
    if not isinstance(sequence, str) or not sequence or set(sequence)-STANDARD_AA:
        reasons.append('invalid_amino_acids')
    elif not rules.min_length <= len(sequence) <= rules.max_length:
        reasons.append('length_outside_configured_range')
    try:
        validate_record('candidate', candidate)
    except (PeptideDataError, TypeError) as exc:
        return {'status':'error','reasons':reasons+['invalid_candidate_record'], 'error':str(exc),'input':original}
    chemistry = candidate['chemical_identity']
    expected = candidate_id_for_identity(sequence, **{key:chemistry[key] for key in
        ('n_terminus','c_terminus','residue_modifications','stereochemistry','cyclization')})
    if (candidate['candidate_id'] != expected or candidate['identity_hash'] != expected[4:]
            or candidate['length_aa'] != len(sequence)):
        return {'status':'error','reasons':reasons+['chemical_identity_mismatch'],'input':original}
    supported = (candidate['chemical_form']=='linear_standard_l_aa'
        and chemistry['n_terminus']['name']=='free' and chemistry['c_terminus']['name']=='free'
        and not chemistry['residue_modifications'] and chemistry['cyclization']['kind']=='none'
        and all(x['configuration'] in ('L','ACHIRAL') for x in chemistry['stereochemistry']))
    if not supported: reasons.append('unsupported_chemical_form')
    identity = candidate['identity_hash']
    if seen is not None and identity in seen: reasons.append('exact_chemical_duplicate')
    if sequence:
        for motif in rules.excluded_motifs:
            if motif in sequence: reasons.append('configured_synthesis_exclusion:'+motif)
        if rules.max_identical_run is not None and any(a*(rules.max_identical_run+1) in sequence for a in STANDARD_AA):
            reasons.append('configured_identical_residue_run')
    if seen is not None: seen.add(identity)
    return {'status':'excluded' if reasons else 'retained','reasons':reasons,
            'candidate_id':candidate['candidate_id'],'identity_hash':identity,'input':original}


def filter_candidates(candidates, *, rules=FilterRules()):
    seen = set()
    records = [dict(evaluate_candidate(candidate,rules=rules,seen=seen), index=index)
               for index,candidate in enumerate(candidates)]
    return _summary(records, 'input_exhausted')


def _summary(records, reason):
    counts = {s:sum(row['status']==s for row in records) for s in ('retained','excluded','error')}
    duplicates = sum('exact_chemical_duplicate' in row['reasons'] for row in records)
    assert len(records)==sum(counts.values())
    return {'attempts':len(records),**counts,'duplicate_count':duplicates,
            'duplicate_fraction':duplicates/len(records) if records else 0.0,
            'stop_reason':reason,'records':records,
            'retained_candidates':[row['input'] for row in records if row['status']=='retained']}


def bounded_sample(draw: Callable[[int], Mapping], *, target_count: int, max_attempts: int,
                   rules=FilterRules(), on_record: Callable[[dict],None] | None = None):
    """The caller persists model provenance; this function never synthesizes substitutes."""
    if type(target_count) is not int or type(max_attempts) is not int or target_count<1 or max_attempts<1:
        raise ValueError('Target and sampling budget must be positive integers.')
    records=[];seen=set();retained=0;reason='sampling_budget_exhausted'
    for index in range(max_attempts):
        fatal=False
        try:
            candidate=draw(index)
            row=evaluate_candidate(candidate,rules=rules,seen=seen)
        except PeptideDataError as exc:
            row={'status':'error','reasons':['generation_error'], 'error':exc.to_record(),'input':None}
            fatal=exc.error_code in ('resource.unavailable','environment.missing_dependency','model.weights_missing','model.load_failed')
        row['index']=index;records.append(row)
        if on_record is not None: on_record(copy.deepcopy(row))
        retained += row['status']=='retained'
        if fatal:
            reason='backend_unavailable';break
        if retained>=target_count:
            reason='target_reached';break
    result=_summary(records,reason)
    result.update(target_count=target_count,shortfall=max(0,target_count-retained),max_attempts=max_attempts)
    return result
