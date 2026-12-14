from __future__ import annotations

import pytest
from rdkit import Chem

from peptide_design.chemistry import inspect_smiles_support, sequence_to_chemistry
from peptide_design.schemas import PeptideDataError


def test_all_twenty_standard_residues_build_and_round_trip_without_stereo_loss() -> None:
    sequence = "ACDEFGHIKLMNPQRSTVWY"
    result = sequence_to_chemistry(sequence)

    assert result["sequence"] == sequence
    assert result["round_trip_sequence"] == sequence
    assert result["chemical_form"] == "linear_standard_l_aa"
    assert result["terminal_groups"] == {
        "n_terminus": "neutral_primary_amine",
        "c_terminus": "neutral_carboxylic_acid",
    }
    assert result["molecular_formula"] == "C107H159N29O30S2"
    assert result["molecular_weight_da"] == pytest.approx(2395.756, abs=0.001)
    assert result["counts"] == {
        "residue_count": 20,
        "smiles_character_count": len(result["canonical_smiles"]),
        "sequence_token_count": 20,
        "model_token_count": None,
    }
    assert result["toolkit"]["name"] == "RDKit"


def test_whitespace_and_case_normalize_without_changing_chemistry() -> None:
    compact = sequence_to_chemistry("ACDE")
    spaced = sequence_to_chemistry(" ac\n de ")
    assert spaced["sequence"] == "ACDE"
    assert spaced["canonical_smiles"] == compact["canonical_smiles"]
    assert spaced["molecular_formula"] == compact["molecular_formula"]


@pytest.mark.parametrize(
    "chemistry",
    [
        {"n_terminus": "acetyl"},
        {"c_terminus": "amide"},
        {"residue_modifications": [{"position": 1, "name": "oxidation"}]},
        {"stereochemistry": {1: "D"}},
        {"cyclization": "head_to_tail"},
    ],
)
def test_nonstandard_chemistry_is_rejected_instead_of_silently_rewritten(chemistry) -> None:
    with pytest.raises(PeptideDataError):
        sequence_to_chemistry("AC", **chemistry)


def test_smiles_support_requires_exact_supported_chemistry() -> None:
    supported = sequence_to_chemistry("ACD")
    candidate = {"sequence": "ACD", "chemical_identity": supported["chemical_identity"]}
    accepted = inspect_smiles_support(supported["canonical_smiles"], candidate=candidate)
    assert accepted["support_status"] == "supported"
    assert accepted["fasta_structure_compatible"] is True
    assert accepted["sequence"] == "ACD"
    unlinked = inspect_smiles_support(supported["canonical_smiles"])
    assert unlinked["support_status"] == "unsupported"
    assert unlinked["fasta_structure_compatible"] is False

    capped_identity = {
        **supported["chemical_identity"],
        "n_terminus": {"name": "acetyl", "support_status": "recognized"},
    }
    capped = inspect_smiles_support(supported["canonical_smiles"], candidate={"sequence": "ACD", "chemical_identity": capped_identity})
    assert capped["support_status"] == "unsupported"
    assert capped["fasta_structure_compatible"] is False

    alanine = Chem.MolFromSmiles(sequence_to_chemistry("A")["canonical_smiles"])
    chiral_atom = next(atom for atom in alanine.GetAtoms() if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED)
    chiral_atom.SetChiralTag(
        Chem.ChiralType.CHI_TETRAHEDRAL_CCW
        if chiral_atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW
        else Chem.ChiralType.CHI_TETRAHEDRAL_CW
    )
    d_alanine = Chem.MolToSmiles(alanine, canonical=True, isomericSmiles=True)
    d_candidate = {
        "sequence": "A",
        "chemical_identity": {
            "n_terminus": "free",
            "c_terminus": "free",
            "stereochemistry": {1: "D"},
            "cyclization": "none",
        },
    }
    rejected = inspect_smiles_support(d_alanine, candidate=d_candidate)
    assert rejected["support_status"] == "unsupported"
    assert rejected["fasta_structure_compatible"] is False

    ethanol = inspect_smiles_support("CCO")
    assert ethanol["support_status"] == "unsupported"
    assert ethanol["fasta_structure_compatible"] is False


def test_invalid_smiles_returns_a_field_specific_error() -> None:
    with pytest.raises(PeptideDataError, match="could not parse") as error:
        inspect_smiles_support("not a smiles")
    assert error.value.field_or_candidate == "smiles"
