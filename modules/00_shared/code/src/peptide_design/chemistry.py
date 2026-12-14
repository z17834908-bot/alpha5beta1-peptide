"""Explicit, limited peptide sequence/SMILES conversion using RDKit."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from .candidates import normalize_candidate_identity
from .schemas import PeptideDataError

try:
    from rdkit import Chem, rdBase
    from rdkit.Chem import Descriptors, rdMolDescriptors
except ImportError as exc:  # Keep importing the package possible in a non-chemistry environment.
    Chem = None  # type: ignore[assignment]
    Descriptors = None  # type: ignore[assignment]
    rdBase = None  # type: ignore[assignment]
    rdMolDescriptors = None  # type: ignore[assignment]
    _RDKIT_IMPORT_ERROR: str | None = str(exc)
else:
    _RDKIT_IMPORT_ERROR = None


def _require_rdkit() -> None:
    if Chem is None or Descriptors is None or rdBase is None or rdMolDescriptors is None:
        raise PeptideDataError(
            "environment.missing_dependency",
            f"RDKit is required for peptide chemistry conversion: {_RDKIT_IMPORT_ERROR}",
            field_or_candidate="chemistry.rdkit",
            next_action="Use the configured peptide core environment with RDKit installed.",
        )


def _unsupported(message: str, field: str, action: str) -> PeptideDataError:
    return PeptideDataError(
        "input.invalid",
        message,
        field_or_candidate=field,
        next_action=action,
    )


def _sequence_from_fasta(molecule: Any) -> str | None:
    """Extract one residue-letter sequence from RDKit's single-molecule FASTA text."""
    try:
        fasta = Chem.MolToFASTA(molecule)
    except Exception:
        return None
    records = [
        line.strip()
        for line in fasta.splitlines()
        if line.strip() and not line.lstrip().startswith(">")
    ]
    if len(records) != 1:
        return None
    return "".join(records[0].split()).upper() or None


def sequence_to_chemistry(
    sequence: str,
    *,
    n_terminus: Any = "free",
    c_terminus: Any = "free",
    residue_modifications: Any = None,
    stereochemistry: Any = "L",
    cyclization: Any = "none",
) -> dict[str, Any]:
    """Build a neutral, linear, standard L-amino-acid peptide and report its identity.

    This v1 conversion supports free N-terminal amines and free C-terminal carboxylic
    acids only. It never approximates capped, D, modified, or cyclic chemistry.
    """
    _require_rdkit()
    normalized, identity = normalize_candidate_identity(
        sequence,
        n_terminus=n_terminus,
        c_terminus=c_terminus,
        residue_modifications=residue_modifications,
        stereochemistry=stereochemistry,
        cyclization=cyclization,
    )
    if identity["n_terminus"]["name"] != "free" or identity["c_terminus"]["name"] != "free":
        raise _unsupported(
            "Only free N-terminal amines and free C-terminal carboxylic acids are supported.",
            "chemical_identity.termini",
            "Keep the full chemical identity and route capped peptides to an explicitly validated chemistry backend.",
        )
    if identity["residue_modifications"]:
        raise _unsupported(
            "Residue modifications are not supported by the standard-sequence converter.",
            "chemical_identity.residue_modifications",
            "Preserve this candidate as an unsupported chemistry record; do not send it through the FASTA structure path.",
        )
    if identity["cyclization"]["kind"] != "none":
        raise _unsupported(
            "Cyclic peptides are not supported by the linear-sequence converter.",
            "chemical_identity.cyclization",
            "Preserve the ring-closure definition and use a validated cyclic-peptide backend.",
        )
    expected_stereo = ["ACHIRAL" if residue == "G" else "L" for residue in normalized]
    observed_stereo = [item["configuration"] for item in identity["stereochemistry"]]
    if observed_stereo != expected_stereo:
        raise _unsupported(
            "Only L stereochemistry for chiral standard residues is supported.",
            "chemical_identity.stereochemistry",
            "Keep D/nonstandard stereochemistry explicit and stop before sequence-based structure prediction.",
        )

    molecule = Chem.MolFromFASTA(normalized)
    if molecule is None:
        raise PeptideDataError(
            "artifact.invalid",
            "RDKit could not construct a molecule from the validated peptide sequence.",
            field_or_candidate="sequence",
            next_action="Preserve the input and inspect the RDKit version and sequence conversion logs.",
        )
    try:
        Chem.SanitizeMol(molecule)
        canonical_smiles = Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)
        molecular_formula = rdMolDescriptors.CalcMolFormula(molecule)
        molecular_weight_da = float(Descriptors.MolWt(molecule))
    except Exception as exc:
        raise PeptideDataError(
            "artifact.invalid",
            f"RDKit failed to calculate peptide chemistry: {exc}",
            field_or_candidate="sequence",
            next_action="Preserve the input and review the chemistry backend error before retrying.",
        ) from exc

    round_trip = _sequence_from_fasta(molecule)
    if round_trip != normalized:
        raise PeptideDataError(
            "artifact.invalid",
            f"Sequence/structure round trip changed the residue sequence ({round_trip!r}).",
            field_or_candidate="sequence",
            next_action="Do not use this structure; verify the RDKit residue mapping and version.",
        )

    residue_count = len(normalized)
    smiles_character_count = len(canonical_smiles)
    return {
        "schema_version": 1,
        "sequence": normalized,
        "chemical_form": "linear_standard_l_aa",
        "chemical_identity": identity,
        "terminal_groups": {
            "n_terminus": "neutral_primary_amine",
            "c_terminus": "neutral_carboxylic_acid",
        },
        "canonical_smiles": canonical_smiles,
        "molecular_formula": molecular_formula,
        "molecular_weight_da": molecular_weight_da,
        "counts": {
            "residue_count": residue_count,
            "smiles_character_count": smiles_character_count,
            "sequence_token_count": residue_count,
            "model_token_count": None,
        },
        "round_trip_sequence": round_trip,
        "toolkit": {"name": "RDKit", "version": rdBase.rdkitVersion},
        "support_status": "supported",
    }


def inspect_smiles_support(smiles: str, *, candidate: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Check whether a SMILES exactly matches the supported neutral linear peptide form.

    A standalone SMILES cannot reliably encode residue names or terminal chemistry.
    Pass its full candidate identity to verify exact chemistry; without that record,
    keep it out of FASTA-only structure paths.
    """
    _require_rdkit()
    if not isinstance(smiles, str) or not smiles.strip():
        raise _unsupported("SMILES must be a non-empty string.", "smiles", "Provide a valid isomeric SMILES string.")
    molecule = Chem.MolFromSmiles(smiles.strip())
    if molecule is None:
        raise _unsupported("RDKit could not parse the supplied SMILES.", "smiles", "Correct the SMILES while preserving stereochemistry and terminal groups.")
    canonical_smiles = Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)
    if not isinstance(candidate, Mapping) or not isinstance(candidate.get("sequence"), str):
        return {
            "schema_version": 1,
            "input_smiles": smiles,
            "canonical_smiles": canonical_smiles,
            "sequence": None,
            "support_status": "unsupported",
            "fasta_structure_compatible": False,
            "reason": "A standalone SMILES has no linked candidate identity to verify its residue and terminal chemistry.",
        }
    identity = candidate.get("chemical_identity")
    if not isinstance(identity, Mapping):
        return {
            "schema_version": 1,
            "input_smiles": smiles,
            "canonical_smiles": canonical_smiles,
            "sequence": candidate["sequence"],
            "support_status": "unsupported",
            "fasta_structure_compatible": False,
            "reason": "The linked candidate has no chemical_identity record.",
        }
    try:
        rebuilt = sequence_to_chemistry(
            candidate["sequence"],
            n_terminus=identity.get("n_terminus", "free"),
            c_terminus=identity.get("c_terminus", "free"),
            residue_modifications=identity.get("residue_modifications"),
            stereochemistry=identity.get("stereochemistry", "L"),
            cyclization=identity.get("cyclization", "none"),
        )
    except PeptideDataError as exc:
        return {
            "schema_version": 1,
            "input_smiles": smiles,
            "canonical_smiles": canonical_smiles,
            "sequence": candidate["sequence"],
            "support_status": "unsupported",
            "fasta_structure_compatible": False,
            "reason": exc.message,
        }
    supported = canonical_smiles == rebuilt["canonical_smiles"]
    return {
        "schema_version": 1,
        "input_smiles": smiles,
        "canonical_smiles": canonical_smiles,
        "sequence": rebuilt["sequence"],
        "support_status": "supported" if supported else "unsupported",
        "fasta_structure_compatible": supported,
        "reason": None if supported else "SMILES differs from the supported neutral, linear, all-L peptide structure.",
    }
