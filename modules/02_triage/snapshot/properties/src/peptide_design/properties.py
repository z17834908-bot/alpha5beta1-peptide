"""Sequence descriptors and explicit, exploratory triage for free linear L peptides.

These rules prioritize review; they are not validated solubility, toxicity,
binding, or activity classifiers. No candidate is deleted or chemically edited.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass
from itertools import groupby
import math

from .filters import FilterRules, evaluate_candidate


@dataclass(frozen=True)
class ReviewRules:
    entropy_min: float = 2.5
    max_residue_fraction: float = 0.4
    homopolymer_min: int = 4
    hydrophobic_fraction_max: float = 0.6
    gravy_max: float = 1.0
    absolute_charge_max: float = 5.0

    def __post_init__(self):
        for key, value in asdict(self).items():
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError(f"{key} must be finite and numeric")
        if not 0 <= self.entropy_min <= math.log2(20):
            raise ValueError("entropy_min is outside the 20-residue entropy range")
        if not 0 < self.max_residue_fraction <= 1 or not 0 < self.hydrophobic_fraction_max <= 1:
            raise ValueError("Fractions must be in (0, 1]")
        if type(self.homopolymer_min) is not int or self.homopolymer_min < 2:
            raise ValueError("homopolymer_min must be an integer >= 2")
        if self.absolute_charge_max <= 0:
            raise ValueError("absolute_charge_max must be positive")


def sequence_properties(candidate: dict) -> dict:
    """Use Biopython, preserving the explicit free-end, reduced chemistry.

    pI uses a [0,14] search interval to avoid the library default lower bound.
    Instability index and secondary-structure fractions are intentionally omitted:
    this workflow has no validation supporting their use as 15-mer filters.
    """
    from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    check = evaluate_candidate(candidate, rules=FilterRules(min_length=1, max_length=100))
    if check['status'] != 'retained':
        raise ValueError(f"Unsupported/invalid candidate: {check['reasons']}")
    seq = candidate['sequence']
    counts = Counter(seq)
    length = len(seq)
    analysis = ProteinAnalysis(seq)
    window = min(5, length)
    return {
        'molecular_weight_average_Da': analysis.molecular_weight(),
        'molecular_weight_monoisotopic_Da': ProteinAnalysis(seq, monoisotopic=True).molecular_weight(),
        'charge_pH6_5': analysis.charge_at_pH(6.5),
        'charge_pH7_4': analysis.charge_at_pH(7.4),
        'charge_pH8_0': analysis.charge_at_pH(8.0),
        'isoelectric_point': IsoelectricPoint(seq).pi(pH=7.0, min_=0.0, max_=14.0),
        'gravy_kyte_doolittle': analysis.gravy(),
        'hydropathy_window_aa': window,
        'max_window5_gravy': max(ProteinAnalysis(seq[i:i+window]).gravy() for i in range(length-window+1)),
        'hydrophobic_fraction_AVILMFWY': sum(counts[a] for a in 'AVILMFWY') / length,
        'shannon_entropy_bits': -sum((n/length)*math.log2(n/length) for n in counts.values()),
        'max_single_residue_fraction': max(counts.values()) / length,
        'max_homopolymer_run': max(len(list(g)) for _, g in groupby(seq)),
        'cysteine_count': counts['C'],
        'cysteine_positions_1based': [i for i, a in enumerate(seq, 1) if a == 'C'],
        'chemistry_assumption': 'free_N_free_C_linear_all_L_reduced_no_disulfide',
        'solubility_prediction': None,
        'aggregation_prediction': None,
        'toxicity_prediction': None,
        'hemolysis_prediction': None,
        'binding_affinity': None,
        'structure_prediction': None,
        'activation_evidence': None,
    }


def review_flags(properties: dict, rules: ReviewRules) -> list[str]:
    """All comparisons are explicit; correlated descriptors are not summed."""
    tests = (
        (properties['shannon_entropy_bits'] < rules.entropy_min, 'low_composition_entropy'),
        (properties['max_single_residue_fraction'] > rules.max_residue_fraction, 'single_residue_enrichment'),
        (properties['max_homopolymer_run'] >= rules.homopolymer_min, 'homopolymer_run'),
        (properties['hydrophobic_fraction_AVILMFWY'] > rules.hydrophobic_fraction_max, 'hydrophobic_enrichment'),
        (properties['gravy_kyte_doolittle'] > rules.gravy_max, 'high_mean_hydropathy'),
        (abs(properties['charge_pH7_4']) > rules.absolute_charge_max, 'extreme_net_charge'),
    )
    return [name for triggered, name in tests if triggered]


def chemistry_notes(properties: dict) -> list[str]:
    n = properties['cysteine_count']
    if not n:
        return []
    # Two Cys do not imply a cyclized peptide. Changing redox/ends changes identity.
    return ['free_thiol_redox_and_oligomerization_review',
            'odd_cysteine_count' if n % 2 else 'even_cysteines_disulfide_not_assumed']


def position_identity(left: str, right: str) -> float:
    if not left or len(left) != len(right):
        raise ValueError("Position identity requires nonempty equal-length sequences")
    return sum(a == b for a, b in zip(left, right)) / len(left)


def choose_representatives(rows: list[dict], *, max_per_arm: int, identity_threshold: float) -> list[dict]:
    """Select within each arm by PPL, then remove direct near-duplicate choices.

    No cross-arm PPL comparison, no combined score, and no forced minimum quota.
    Each selected pair within an arm is below the configured identity threshold.
    """
    if type(max_per_arm) is not int or max_per_arm < 1:
        raise ValueError("max_per_arm must be a positive integer")
    if not 0 < identity_threshold <= 1:
        raise ValueError("identity_threshold must be in (0, 1]")
    selected = []
    for arm in sorted({r['arm_id'] for r in rows}):
        chosen = []
        ordered = sorted((r for r in rows if r['arm_id'] == arm),
                         key=lambda r: (r['pseudo_perplexity'], r['candidate_id']))
        for row in ordered:
            if all(position_identity(row['sequence'], other['sequence']) < identity_threshold for other in chosen):
                chosen.append(row)
                if len(chosen) == max_per_arm:
                    break
        selected.extend(chosen)
    return selected
