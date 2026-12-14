"""Stable peptide identity, provenance, and FASTA/CSV import-export helpers."""

from __future__ import annotations

import csv
import copy
import hashlib
import io
import json
import math
import os
import re
import tempfile
import unicodedata
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping

from .schemas import PeptideDataError, dump_json, validate_record


STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
CSV_COLUMNS = (
    "candidate_id", "sequence", "chemical_identity_json", "chemical_form",
    "canonical_smiles", "created_round", "parent_ids_json", "display_name",
)
CSV_INPUT_COLUMNS = frozenset(CSV_COLUMNS)
_N_TERMINUS_ALIASES = {
    "free": "free", "none": "free", "h": "free",
    "acetyl": "acetyl", "n-acetyl": "acetyl", "acetylated": "acetyl",
    "formyl": "formyl", "n-formyl": "formyl",
}
_C_TERMINUS_ALIASES = {
    "free": "free", "none": "free", "oh": "free",
    "amide": "amide", "amidated": "amide", "c-amide": "amide",
}
_MODIFICATION_ALIASES = {
    "oxidation": "oxidation", "oxidized": "oxidation",
    "phosphorylation": "phosphorylation", "phospho": "phosphorylation",
    "methylation": "methylation", "methyl": "methylation",
    "acetylation": "acetylation", "deamidation": "deamidation",
}
_CYC_ALIASES = {
    "none": "none", "linear": "none", "head-to-tail": "head_to_tail",
    "head_to_tail": "head_to_tail", "head2tail": "head_to_tail",
    "disulfide": "disulfide", "sidechain": "sidechain",
}
_ID_RE = re.compile(r"^[A-Za-z][A-Za-z0-9._:-]{0,127}$")
_SHA_RE = re.compile(r"^[a-f0-9]{64}$")


def _invalid(message: str, field: str, action: str) -> PeptideDataError:
    return PeptideDataError("input.invalid", message, field_or_candidate=field, next_action=action)


def _text(value: Any, *, field: str, allow_empty: bool = False, max_length: int = 4096) -> str:
    if not isinstance(value, str):
        raise _invalid(f"{field} must be text.", field, "Provide a text value or leave the optional field empty.")
    value = unicodedata.normalize("NFC", value.strip())
    if not value and not allow_empty:
        raise _invalid(f"{field} cannot be empty.", field, "Provide a non-empty value.")
    if len(value) > max_length:
        raise _invalid(f"{field} exceeds {max_length} characters.", field, "Shorten the value without removing identity-relevant information.")
    return value


def _raw_label(value: Any, *, field: str, max_length: int = 4096, allow_empty: bool = False) -> str:
    if not isinstance(value, str):
        raise _invalid(f"{field} must be text.", field, "Provide a text value or leave the optional field empty.")
    value = unicodedata.normalize("NFC", value)
    if not allow_empty and not value.strip():
        raise _invalid(f"{field} cannot be empty.", field, "Provide a non-empty value.")
    if len(value) > max_length:
        raise _invalid(f"{field} exceeds {max_length} characters.", field, "Shorten the value without removing identity-relevant information.")
    return value


def _canonical_json(value: Any, *, field: str = "candidate") -> str:
    try:
        return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
    except (TypeError, ValueError) as exc:
        raise _invalid(f"{field} cannot be represented as finite JSON: {exc}", field, "Use JSON-compatible values and finite numbers.") from exc


def _sequence(value: Any) -> str:
    if not isinstance(value, str):
        raise _invalid("Candidate sequence must be text.", "sequence", "Provide a peptide sequence using the 20 standard amino-acid letters.")
    sequence = "".join(value.split()).upper()
    if not sequence:
        raise _invalid("Candidate sequence cannot be empty.", "sequence", "Provide a non-empty peptide sequence.")
    unsupported = sorted(set(sequence) - STANDARD_AA)
    if unsupported:
        raise _invalid(
            f"Candidate sequence contains unsupported symbols: {''.join(unsupported)}.",
            "sequence",
            "Use standard amino-acid letters; encode chemical modifications and stereochemistry in their explicit fields.",
        )
    if len(sequence) > 100:
        raise _invalid("Candidate sequence exceeds the v1 schema limit of 100 amino acids.", "sequence", "Keep the full sequence and request a schema/backend limit review; do not truncate it.")
    return sequence


def _position(value: Any, length: int, field: str) -> int:
    if type(value) is not int or value < 1 or value > length:
        raise _invalid(f"{field} must be an integer from 1 through {length}.", field, "Use a 1-based residue position within the full peptide sequence.")
    return value


def _terminus(value: Any, aliases: Mapping[str, str], field: str) -> dict[str, str]:
    if isinstance(value, Mapping):
        value = value.get("name")
    raw = _raw_label(value if value is not None else "free", field=field, max_length=256)
    known = aliases.get(raw.strip().casefold())
    return {"name": known or raw, "support_status": "recognized" if known else "unsupported"}


def _normalize_modifications(value: Any, length: int) -> list[dict[str, Any]]:
    if value is None:
        return []
    if not isinstance(value, (list, tuple)):
        raise _invalid("residue_modifications must be a list of position/name objects.", "residue_modifications", "Provide a list such as [{\"position\": 4, \"name\": \"oxidation\"}].")
    result: list[dict[str, Any]] = []
    seen: set[str] = set()
    for index, item in enumerate(value, start=1):
        if not isinstance(item, Mapping):
            raise _invalid(f"Residue modification {index} must be an object.", f"residue_modifications[{index}]", "Provide position and name fields.")
        position = _position(item.get("position"), length, f"residue_modifications[{index}].position")
        raw_name = _raw_label(item.get("name"), field=f"residue_modifications[{index}].name", max_length=256)
        normalized_name = _MODIFICATION_ALIASES.get(raw_name.strip().casefold(), raw_name)
        details = item.get("details", {})
        if not isinstance(details, Mapping):
            raise _invalid("Modification details must be an object.", f"residue_modifications[{index}].details", "Store extra modification fields in a JSON object.")
        extra = {key: val for key, val in item.items() if key not in {"position", "name", "support_status", "details"}}
        details = json.loads(_canonical_json({**dict(details), **extra}, field=f"residue_modifications[{index}].details"))
        normalized = {
            "position": position,
            "name": normalized_name,
            "support_status": "recognized" if raw_name.strip().casefold() in _MODIFICATION_ALIASES else "unsupported",
            "details": dict(details),
        }
        key = _canonical_json(normalized)
        if key in seen:
            raise _invalid("The same residue modification was supplied more than once.", f"residue_modifications[{index}]", "Keep one row per unique modification on a residue.")
        seen.add(key)
        result.append(normalized)
    return sorted(result, key=lambda row: (row["position"], row["name"].casefold(), _canonical_json(row["details"])))


def _normalize_stereochemistry(value: Any, sequence: str) -> list[dict[str, Any]]:
    length = len(sequence)
    assignments: dict[int, Any] = {}
    if value is None:
        value = "L"
    if isinstance(value, str):
        assignments = {position: value for position in range(1, length + 1)}
    elif isinstance(value, Mapping):
        for raw_position, configuration in value.items():
            if type(raw_position) is int:
                position = raw_position
            elif isinstance(raw_position, str) and raw_position.isdecimal():
                position = int(raw_position)
            else:
                raise _invalid("Stereochemistry keys must be residue positions.", "stereochemistry", "Use integer 1-based residue positions.")
            if position in assignments:
                raise _invalid("Stereochemistry positions must be unique.", "stereochemistry", "Use each 1-based position at most once.")
            assignments[position] = configuration
    elif isinstance(value, (list, tuple)):
        for index, item in enumerate(value, start=1):
            if not isinstance(item, Mapping):
                raise _invalid(f"Stereochemistry entry {index} must be an object.", f"stereochemistry[{index}]", "Use position and configuration fields.")
            position = item.get("position")
            if type(position) is not int or position in assignments:
                raise _invalid("Stereochemistry positions must be unique integers.", f"stereochemistry[{index}].position", "Use each 1-based position at most once.")
            assignments[position] = item.get("configuration")
    else:
        raise _invalid("stereochemistry must be L/D text, a position map, or a list of assignments.", "stereochemistry", "Represent each non-default stereocenter by its position and configuration.")
    extra_positions = set(assignments) - set(range(1, length + 1))
    if extra_positions:
        raise _invalid(f"Stereochemistry positions fall outside the sequence: {sorted(extra_positions)}.", "stereochemistry", "Use positions within the full peptide sequence.")
    result: list[dict[str, Any]] = []
    for position in range(1, length + 1):
        default = "achiral" if sequence[position - 1] == "G" else "L"
        configuration = _raw_label(assignments.get(position, default), field=f"stereochemistry[{position}].configuration", max_length=64)
        normalized = configuration.strip().upper()
        if sequence[position - 1] == "G":
            if normalized == "D":
                raise _invalid("Glycine has no L/D stereocenter.", f"stereochemistry[{position}]", "Remove the D assignment or document a nonstandard glycine derivative as a residue modification.")
            if normalized == "L":
                normalized = "ACHIRAL"
            known = normalized == "ACHIRAL"
        else:
            if normalized == "ACHIRAL":
                raise _invalid("Only glycine is achiral among the 20 standard amino acids.", f"stereochemistry[{position}]", "Use L or D for this residue.")
            known = normalized in {"L", "D"}
        result.append({"position": position, "configuration": normalized if known else configuration, "support_status": "recognized" if known else "unsupported"})
    return result


def _normalize_cyclization(value: Any, sequence: str) -> dict[str, Any]:
    length = len(sequence)
    if value is None:
        value = "none"
    if isinstance(value, str):
        raw_kind, raw_positions, details = value, [], {}
    elif isinstance(value, Mapping):
        raw_kind = value.get("kind", "none")
        raw_positions = value.get("residue_positions", value.get("positions", []))
        details = value.get("details", {})
        extra = {key: val for key, val in value.items() if key not in {"kind", "residue_positions", "positions", "support_status", "details"}}
        if not isinstance(details, Mapping):
            raise _invalid("Cyclization details must be an object.", "cyclization.details", "Store extra ring-closure information in an object.")
        details = {**dict(details), **extra}
    else:
        raise _invalid("cyclization must be a name or an object.", "cyclization", "Provide a closure kind and, where relevant, residue positions.")
    kind_raw = _raw_label(raw_kind, field="cyclization.kind", max_length=128)
    kind = _CYC_ALIASES.get(kind_raw.strip().casefold(), kind_raw)
    if not isinstance(raw_positions, (list, tuple)):
        raise _invalid("Cyclization residue_positions must be a list.", "cyclization.residue_positions", "Use the participating 1-based residue positions.")
    original_positions = [_position(item, length, "cyclization.residue_positions") for item in raw_positions]
    if len(original_positions) != len(set(original_positions)):
        raise _invalid("Cyclization residue_positions must be unique.", "cyclization.residue_positions", "List each participating residue once.")
    positions = sorted(original_positions)
    recognized = kind in {"none", "head_to_tail", "disulfide", "sidechain"}
    if recognized and kind in {"none", "head_to_tail"} and positions:
        raise _invalid(f"{kind} cyclization does not take residue_positions.", "cyclization.residue_positions", "Remove the position list or choose a residue-linked cyclization kind.")
    if kind == "disulfide" and (len(positions) < 2 or len(positions) % 2):
        raise _invalid("Disulfide cyclization requires an even number of participating residues.", "cyclization.residue_positions", "Specify each disulfide-connected residue once.")
    if kind == "disulfide" and any(sequence[position - 1] != "C" for position in positions):
        raise _invalid("Disulfide positions must refer to cysteine residues.", "cyclization.residue_positions", "Use the sequence positions of the cysteine residues joined by disulfide bonds.")
    if kind == "disulfide" and len(positions) > 2 and not (isinstance(details, Mapping) and details.get("bonds")):
        raise _invalid("Multiple disulfide bridges require explicit bond pairs.", "cyclization.details.bonds", "Record each cysteine pair so the chemical identity is unambiguous.")
    if kind == "disulfide" and isinstance(details, Mapping) and details.get("bonds") is not None:
        bonds = details["bonds"]
        if not isinstance(bonds, (list, tuple)):
            raise _invalid("Disulfide bonds must be a list of residue-position pairs.", "cyclization.details.bonds", "Provide pairs such as [[2, 8], [5, 11]].")
        normalized_bonds: list[list[int]] = []
        for index, pair in enumerate(bonds, start=1):
            if not isinstance(pair, (list, tuple)) or len(pair) != 2:
                raise _invalid(f"Disulfide bond {index} must contain two positions.", f"cyclization.details.bonds[{index}]", "Provide two cysteine positions per bond.")
            positions_for_bond = sorted(_position(item, length, f"cyclization.details.bonds[{index}]") for item in pair)
            if positions_for_bond[0] == positions_for_bond[1] or any(sequence[position - 1] != "C" for position in positions_for_bond):
                raise _invalid(f"Disulfide bond {index} must connect two distinct cysteine positions.", f"cyclization.details.bonds[{index}]", "Use distinct cysteine residues for each bond.")
            normalized_bonds.append(positions_for_bond)
        normalized_bonds.sort()
        flattened = sorted(position for pair in normalized_bonds for position in pair)
        if len(flattened) != len(set(flattened)) or flattened != positions:
            raise _invalid("Disulfide bond pairs must cover each listed residue exactly once.", "cyclization.details.bonds", "Make bond pairs consistent with residue_positions.")
        details = {**dict(details), "bonds": normalized_bonds}
    if kind == "sidechain" and len(positions) != 2:
        raise _invalid("Sidechain cyclization requires exactly two residue positions.", "cyclization.residue_positions", "Specify the two residues joined by the sidechain closure.")
    if not isinstance(details, Mapping):
        raise _invalid("Cyclization details must be an object.", "cyclization.details", "Store extra ring-closure information in an object.")
    normalized_details = json.loads(_canonical_json(dict(details), field="cyclization.details"))
    return {"kind": kind, "residue_positions": positions, "support_status": "recognized" if recognized else "unsupported", "details": normalized_details}


def normalize_candidate_identity(
    sequence: str,
    *,
    n_terminus: Any = "free",
    c_terminus: Any = "free",
    residue_modifications: Any = None,
    stereochemistry: Any = "L",
    cyclization: Any = "none",
) -> tuple[str, dict[str, Any]]:
    """Canonicalize the chemical descriptor without claiming synthesis or score support."""
    normalized_sequence = _sequence(sequence)
    length = len(normalized_sequence)
    identity = {
        "identity_version": 1,
        "n_terminus": _terminus(n_terminus, _N_TERMINUS_ALIASES, "n_terminus"),
        "c_terminus": _terminus(c_terminus, _C_TERMINUS_ALIASES, "c_terminus"),
        "residue_modifications": _normalize_modifications(residue_modifications, length),
        "stereochemistry": _normalize_stereochemistry(stereochemistry, normalized_sequence),
        "cyclization": _normalize_cyclization(cyclization, normalized_sequence),
    }
    if identity["cyclization"]["kind"] == "head_to_tail" and (
        identity["n_terminus"]["name"] != "free" or identity["c_terminus"]["name"] != "free"
    ):
        raise _invalid("Head-to-tail cyclization is incompatible with capped termini.", "cyclization", "Use free termini for a head-to-tail closure or select a different cyclization.")
    return normalized_sequence, identity


def _candidate_record(
    sequence: str,
    identity: Mapping[str, Any],
    *,
    created_round: str,
    parent_ids: Iterable[str] = (),
    canonical_smiles: str | None = None,
) -> dict[str, Any]:
    identity_key = {
        "identity_version": identity["identity_version"],
        "n_terminus": identity["n_terminus"]["name"],
        "c_terminus": identity["c_terminus"]["name"],
        "residue_modifications": [
            {key: value for key, value in modification.items() if key != "support_status"}
            for modification in identity["residue_modifications"]
        ],
        "stereochemistry": [
            {key: value for key, value in assignment.items() if key != "support_status"}
            for assignment in identity["stereochemistry"]
        ],
        "cyclization": {key: value for key, value in identity["cyclization"].items() if key != "support_status"},
    }
    identity_payload = {"identity_version": 1, "sequence": sequence, "chemical_identity": identity_key}
    identity_hash = hashlib.sha256(_canonical_json(identity_payload).encode("utf-8")).hexdigest()
    candidate_id = f"pep_{identity_hash}"
    parents = list(parent_ids)
    if any(not isinstance(parent, str) or not parent for parent in parents):
        raise _invalid("Candidate parent_ids must contain non-empty strings.", "parent_ids", "Use candidate IDs as parent references.")
    if len(parents) != len(set(parents)):
        raise _invalid("Candidate parent_ids must be unique.", "parent_ids", "List each parent candidate once.")
    if candidate_id in parents:
        raise _invalid("A candidate cannot be its own parent.", "parent_ids", "Remove the candidate itself from its lineage list.")
    has_nondefault_chemistry = (
        identity["n_terminus"]["name"] != "free"
        or identity["c_terminus"]["name"] != "free"
        or bool(identity["residue_modifications"])
        or any(item["configuration"] != ("ACHIRAL" if sequence[item["position"] - 1] == "G" else "L") for item in identity["stereochemistry"])
        or identity["cyclization"]["kind"] != "none"
    )
    chemical_form = "modified_peptide" if has_nondefault_chemistry else "linear_standard_l_aa"
    if identity["cyclization"]["kind"] != "none":
        chemical_form = "cyclic_peptide"
    record = {
        "schema_version": 1,
        "candidate_id": candidate_id,
        "sequence": sequence,
        "canonical_smiles": canonical_smiles,
        "chemical_form": chemical_form,
        "length_aa": len(sequence),
        "identity_hash": identity_hash,
        "created_round": created_round,
        "parent_ids": sorted(parents),
        "chemical_identity": dict(identity),
    }
    validate_record("candidate", record)
    return record


def candidate_id_for_identity(sequence: str, **chemistry: Any) -> str:
    """Return the content-derived ID; source names, file order, and round are excluded."""
    normalized_sequence, identity = normalize_candidate_identity(sequence, **chemistry)
    return _candidate_record(normalized_sequence, identity, created_round="round_1")["candidate_id"]


def _edit_similarity(left: str, right: str) -> float:
    if not left or not right:
        return 0.0
    previous = list(range(len(right) + 1))
    for row, left_aa in enumerate(left, start=1):
        current = [row]
        for column, right_aa in enumerate(right, start=1):
            current.append(min(current[-1] + 1, previous[column] + 1, previous[column - 1] + (left_aa != right_aa)))
        previous = current
    return 1.0 - previous[-1] / max(len(left), len(right))


@dataclass(frozen=True)
class CandidateRegistration:
    candidate: Mapping[str, Any]
    relationship: str
    similar_candidate_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class CandidateArtifacts:
    directory: Path
    candidates_path: Path
    generation_events_path: Path
    sources_path: Path


class CandidateRegistry:
    """Deduplicate exact chemical identities and keep their provenance as separate records."""

    def __init__(self, *, similarity_threshold: float = 0.8) -> None:
        if isinstance(similarity_threshold, bool) or not isinstance(similarity_threshold, (int, float)) or not 0 < similarity_threshold <= 1:
            raise _invalid("similarity_threshold must be greater than 0 and at most 1.", "similarity_threshold", "Choose an edit-similarity threshold in (0, 1].")
        self.similarity_threshold = float(similarity_threshold)
        self.candidates: dict[str, dict[str, Any]] = {}
        self.generation_events: list[dict[str, Any]] = []
        self.sources: list[dict[str, Any]] = []
        self._source_ids: set[str] = set()
        self._event_ids: set[str] = set()

    def add_candidate(
        self,
        sequence: str,
        *,
        created_round: str = "round_1",
        n_terminus: Any = "free",
        c_terminus: Any = "free",
        residue_modifications: Any = None,
        stereochemistry: Any = "L",
        cyclization: Any = "none",
        parent_ids: Iterable[str] = (),
        canonical_smiles: str | None = None,
    ) -> CandidateRegistration:
        normalized_sequence, identity = normalize_candidate_identity(
            sequence,
            n_terminus=n_terminus,
            c_terminus=c_terminus,
            residue_modifications=residue_modifications,
            stereochemistry=stereochemistry,
            cyclization=cyclization,
        )
        proposed = _candidate_record(
            normalized_sequence,
            identity,
            created_round=created_round,
            parent_ids=parent_ids,
            canonical_smiles=canonical_smiles,
        )
        existing = self.candidates.get(proposed["candidate_id"])
        if existing is not None:
            if existing["sequence"] != proposed["sequence"] or existing["chemical_identity"] != proposed["chemical_identity"]:
                raise _invalid("Candidate identity hash collision detected.", proposed["candidate_id"], "Preserve both input records and report the hash collision.")
            if existing["canonical_smiles"] and proposed["canonical_smiles"] and existing["canonical_smiles"] != proposed["canonical_smiles"]:
                raise _invalid("The same candidate identity was assigned conflicting canonical SMILES.", proposed["candidate_id"], "Resolve the conflicting structure translation before merging the records.")
            if not existing["canonical_smiles"]:
                existing["canonical_smiles"] = proposed["canonical_smiles"]
            existing["parent_ids"] = sorted(set(existing["parent_ids"]) | set(proposed["parent_ids"]))
            validate_record("candidate", existing)
            return CandidateRegistration(dict(existing), "exact_duplicate")

        same_sequence = sorted(
            candidate_id for candidate_id, record in self.candidates.items()
            if record["sequence"] == normalized_sequence
        )
        similar = tuple(sorted(
            candidate_id for candidate_id, record in self.candidates.items()
            if record["sequence"] != normalized_sequence
            and min(len(record["sequence"]), len(normalized_sequence)) >= 5
            and _edit_similarity(record["sequence"], normalized_sequence) >= self.similarity_threshold
        ))
        relationship = "same_sequence_different_chemistry" if same_sequence else ("similar_sequence" if similar else "new")
        self.candidates[proposed["candidate_id"]] = proposed
        return CandidateRegistration(dict(proposed), relationship, tuple(same_sequence) or similar)

    def add_source(
        self,
        candidate_id: str,
        *,
        source_type: str,
        source_uri: str,
        source_sha256: str,
        record_sha256: str,
        record_locator: str,
        original_sequence: str,
        display_name: str | None = None,
    ) -> dict[str, Any]:
        if candidate_id not in self.candidates:
            raise _invalid("Candidate source refers to an unknown candidate_id.", "candidate_id", "Register the candidate before attaching its import or source record.")
        source_id_digest = hashlib.sha256(f"{source_sha256}\0{record_locator}\0{candidate_id}".encode("utf-8")).hexdigest()
        source_id = f"source_{source_id_digest}"
        if source_id in self._source_ids:
            return next(row for row in self.sources if row["source_id"] == source_id)
        record = {
            "schema_version": 1,
            "source_id": source_id,
            "candidate_id": candidate_id,
            "source_type": source_type,
            "source_uri": _text(source_uri, field="source_uri", max_length=2048),
            "source_sha256": source_sha256,
            "record_sha256": record_sha256,
            "record_locator": _text(record_locator, field="record_locator", max_length=512),
            "display_name": None if display_name is None else _raw_label(display_name, field="display_name", allow_empty=True, max_length=512),
            "original_sequence": _sequence(original_sequence),
        }
        validate_record("candidate_source", record)
        self.sources.append(record)
        self._source_ids.add(source_id)
        return record

    def add_generation_event(
        self,
        candidate_id: str,
        *,
        generator: str,
        source_revision: str,
        target_version: str,
        weights_sha256: str | None = None,
        seed: int | None = None,
        parameters: Mapping[str, Any] | None = None,
        parent_ids: Iterable[str] = (),
        raw_output: Any = None,
        native_score: float | None = None,
        native_score_name: str | None = None,
        event_id: str | None = None,
    ) -> dict[str, Any]:
        if candidate_id not in self.candidates:
            raise _invalid("Generation event refers to an unknown candidate_id.", "candidate_id", "Register the candidate before adding its generation provenance.")
        if weights_sha256 is not None and (not isinstance(weights_sha256, str) or not _SHA_RE.fullmatch(weights_sha256)):
            raise _invalid("weights_sha256 must be a lowercase SHA256 or null when unknown.", "weights_sha256", "Record the actual weight file hash; do not invent a placeholder hash.")
        if seed is not None and (type(seed) is not int or seed < 0):
            raise _invalid("Generation seed must be a non-negative integer or null.", "seed", "Record the actual seed or use null when unavailable.")
        if (native_score is None) != (native_score_name is None):
            raise _invalid("native_score and native_score_name must be supplied together.", "native_score", "Record both the model-native value and its name, or leave both absent.")
        if native_score is not None and (isinstance(native_score, bool) or not isinstance(native_score, (int, float)) or not math.isfinite(float(native_score))):
            raise _invalid("native_score must be a finite number.", "native_score", "Keep generated scores finite and label their native definition.")
        parents = list(parent_ids)
        if any(not isinstance(parent, str) or not parent for parent in parents) or len(parents) != len(set(parents)):
            raise _invalid("Generation event parent_ids must contain unique non-empty IDs.", "parent_ids", "List each parent candidate once.")
        if candidate_id in parents:
            raise _invalid("A candidate cannot be its own generation parent.", "parent_ids", "Remove the generated candidate from its parent list.")
        parents.sort()
        params = dict(parameters or {})
        _canonical_json(params, field="parameters")
        _canonical_json(raw_output, field="raw_output")
        identifier = event_id or f"event_{uuid.uuid4().hex}"
        if not isinstance(identifier, str) or not _ID_RE.fullmatch(identifier) or identifier in self._event_ids:
            raise _invalid("Generation event ID is invalid or already in use.", "event_id", "Supply a unique stable event ID or allow a new UUID to be generated.")
        event = {
            "schema_version": 1,
            "event_id": identifier,
            "candidate_id": candidate_id,
            "generator": _text(generator, field="generator", max_length=128),
            "source_revision": _text(source_revision, field="source_revision", max_length=256),
            "weights_sha256": weights_sha256,
            "target_version": _text(target_version, field="target_version", max_length=128),
            "seed": seed,
            "parameters": params,
            "parent_ids": parents,
            "raw_output": raw_output,
            "native_score": native_score,
            "native_score_name": native_score_name,
        }
        if native_score is not None:
            event["score_semantics"] = "generator_native"
        validate_record("generation_event", event)
        self.generation_events.append(event)
        self._event_ids.add(identifier)
        return event

    def write_jsonl(self, directory: str | Path) -> CandidateArtifacts:
        destination = Path(directory).expanduser().resolve(strict=False)
        if destination.exists():
            raise _invalid(f"Candidate output directory already exists: {destination}.", "directory", "Choose a new directory; registry export does not overwrite existing provenance.")
        parent = destination.parent
        parent.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(prefix=f".{destination.name}.candidates-", dir=parent))
        moved = False
        try:
            files = {
                "candidates.jsonl": sorted(self.candidates.values(), key=lambda row: row["candidate_id"]),
                "generation_events.jsonl": sorted(self.generation_events, key=lambda row: row["event_id"]),
                "candidate_sources.jsonl": sorted(self.sources, key=lambda row: row["source_id"]),
            }
            for filename, records in files.items():
                for row in records:
                    kind = "candidate" if filename == "candidates.jsonl" else ("generation_event" if filename == "generation_events.jsonl" else "candidate_source")
                    validate_record(kind, row)
                (staging / filename).write_text("".join(dump_json(row) + "\n" for row in records), encoding="utf-8")
            if destination.exists():
                raise _invalid(f"Candidate output directory appeared during export: {destination}.", "directory", "Choose a new directory.")
            os.replace(staging, destination)
            moved = True
        except (OSError, ValueError) as exc:
            if isinstance(exc, PeptideDataError):
                raise
            raise _invalid(f"Could not write candidate registry: {exc}", "directory", "Check the output parent and retry with a new directory.") from exc
        finally:
            if not moved and staging.exists():
                for child in staging.iterdir():
                    if child.is_file():
                        child.unlink()
                staging.rmdir()
        return CandidateArtifacts(
            destination,
            destination / "candidates.jsonl",
            destination / "generation_events.jsonl",
            destination / "candidate_sources.jsonl",
        )


def _input_file(path: str | Path, allowed_suffixes: set[str]) -> Path:
    source = Path(path).expanduser().resolve(strict=False)
    if not source.is_file() or source.suffix.lower() not in allowed_suffixes:
        raise _invalid(f"Input file is missing or has an unsupported extension: {source}.", "source_path", f"Provide an existing file ending in {', '.join(sorted(allowed_suffixes))}.")
    try:
        with source.open("rb") as handle:
            handle.read(1)
    except OSError as exc:
        raise _invalid(f"Input file is not readable: {exc}", "source_path", "Check file permissions and retry.") from exc
    return source


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
    except OSError as exc:
        raise _invalid(f"Cannot hash source file: {exc}", "source_path", "Check the source file and its read permissions.") from exc
    return digest.hexdigest()


def _uri(path: Path, supplied: str | None) -> str:
    result = path.as_uri() if supplied is None else _text(supplied, field="source_uri", max_length=2048)
    if len(result) > 2048:
        raise _invalid("source_uri exceeds 2048 characters.", "source_uri", "Use a shorter URI while retaining the original source identity.")
    return result


def import_fasta(
    path: str | Path,
    registry: CandidateRegistry,
    *,
    source_uri: str | None = None,
    created_round: str = "round_1",
) -> list[CandidateRegistration]:
    """Import unmodified standard peptide sequences and retain one source record per FASTA entry."""
    source = _input_file(path, {".fa", ".faa", ".fasta", ".fas"})
    try:
        from Bio import SeqIO

        with source.open("r", encoding="utf-8-sig") as handle:
            fasta_records = list(SeqIO.parse(handle, "fasta"))
    except (OSError, UnicodeError, ValueError) as exc:
        raise _invalid(f"Cannot parse FASTA input: {exc}", "fasta", "Check FASTA syntax and encoding.") from exc
    if not fasta_records:
        raise _invalid("FASTA input contains no records.", "fasta", "Provide at least one peptide sequence.")
    file_hash = _file_sha256(source)
    uri = _uri(source, source_uri)
    prepared: list[tuple[str, str, str, str]] = []
    for index, row in enumerate(fasta_records, start=1):
        sequence = _sequence(str(row.seq))
        locator = f"record:{index};id:{row.id}"
        display = str(row.description)
        record_sha = hashlib.sha256(f"{row.description}\n{sequence}".encode("utf-8")).hexdigest()
        normalized_sequence, identity = normalize_candidate_identity(sequence)
        _candidate_record(normalized_sequence, identity, created_round=created_round)
        prepared.append((sequence, locator, display, record_sha))
    results = []
    for sequence, locator, display, record_sha in prepared:
        registration = registry.add_candidate(sequence, created_round=created_round)
        registry.add_source(registration.candidate["candidate_id"], source_type="fasta", source_uri=uri, source_sha256=file_hash, record_sha256=record_sha, record_locator=locator, original_sequence=sequence, display_name=display)
        results.append(registration)
    return results


def _parse_csv_json(value: str | None, *, field: str, default: Any) -> Any:
    if value is None or not value.strip():
        return default
    try:
        return json.loads(value)
    except json.JSONDecodeError as exc:
        raise _invalid(f"{field} is not valid JSON: {exc}", field, "Use valid JSON in this CSV field.") from exc


def import_csv(
    path: str | Path,
    registry: CandidateRegistry,
    *,
    source_uri: str | None = None,
    created_round: str = "round_1",
) -> list[CandidateRegistration]:
    """Import strict candidate CSV rows; unknown modification labels remain verbatim and unsupported."""
    source = _input_file(path, {".csv"})
    file_hash = _file_sha256(source)
    uri = _uri(source, source_uri)
    try:
        with source.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, strict=True)
            headers = reader.fieldnames
            if not headers or len(headers) != len(set(headers)):
                raise _invalid("Candidate CSV header is empty or contains duplicate columns.", "csv.header", "Use each documented column name once.")
            unknown = sorted(set(headers) - CSV_INPUT_COLUMNS)
            if unknown or "sequence" not in headers:
                raise _invalid(f"Candidate CSV header is invalid; unknown={unknown}, sequence_present={'sequence' in headers}.", "csv.header", f"Allowed columns are: {', '.join(CSV_COLUMNS)}.")
            rows = list(reader)
    except (OSError, UnicodeError, csv.Error) as exc:
        raise _invalid(f"Cannot parse candidate CSV: {exc}", "csv", "Check CSV quoting and UTF-8 encoding.") from exc
    if not rows:
        raise _invalid("Candidate CSV contains no data rows.", "csv", "Provide at least one candidate row.")

    prepared: list[dict[str, Any]] = []
    for line_number, row in enumerate(rows, start=2):
        if None in row:
            raise _invalid(f"Candidate CSV row {line_number} has more values than the header.", f"csv.row[{line_number}]", "Correct the row width and quote embedded delimiters.")
        raw_sequence = row.get("sequence") or ""
        sequence = _sequence(raw_sequence)
        chemistry = _parse_csv_json(row.get("chemical_identity_json"), field=f"csv.row[{line_number}].chemical_identity_json", default={})
        if not isinstance(chemistry, Mapping):
            raise _invalid("chemical_identity_json must encode an object.", f"csv.row[{line_number}].chemical_identity_json", "Export a normalized chemical_identity object as JSON.")
        parents = _parse_csv_json(row.get("parent_ids_json"), field=f"csv.row[{line_number}].parent_ids_json", default=[])
        if not isinstance(parents, list) or any(not isinstance(parent, str) for parent in parents):
            raise _invalid("parent_ids_json must be a JSON list of candidate IDs.", f"csv.row[{line_number}].parent_ids_json", "Provide a JSON string list or leave the field empty.")
        normalized_sequence, normalized_identity = normalize_candidate_identity(
            sequence,
            n_terminus=chemistry.get("n_terminus", "free"),
            c_terminus=chemistry.get("c_terminus", "free"),
            residue_modifications=chemistry.get("residue_modifications", []),
            stereochemistry=chemistry.get("stereochemistry", "L"),
            cyclization=chemistry.get("cyclization", "none"),
        )
        round_id = row.get("created_round") or created_round
        proposed = _candidate_record(normalized_sequence, normalized_identity, created_round=round_id, parent_ids=parents, canonical_smiles=row.get("canonical_smiles") or None)
        asserted_id = (row.get("candidate_id") or "").strip()
        if asserted_id and asserted_id != proposed["candidate_id"]:
            raise _invalid(f"Candidate CSV row {line_number} candidate_id does not match its chemical identity.", f"csv.row[{line_number}].candidate_id", "Re-export the ID from the canonical candidate identity; do not edit identity fields under a stale ID.")
        asserted_form = (row.get("chemical_form") or "").strip()
        if asserted_form and asserted_form != proposed["chemical_form"]:
            raise _invalid(f"Candidate CSV row {line_number} chemical_form conflicts with its normalized identity.", f"csv.row[{line_number}].chemical_form", "Correct the form label or identity fields before import.")
        prepared.append({
            "sequence": normalized_sequence,
            "chemistry": normalized_identity,
            "created_round": round_id,
            "parent_ids": parents,
            "canonical_smiles": row.get("canonical_smiles") or None,
            "candidate_id": proposed["candidate_id"],
            "display_name": row.get("display_name") or None,
            "locator": f"row:{line_number}",
            "record_sha256": hashlib.sha256(_canonical_json(row, field=f"csv.row[{line_number}]").encode("utf-8")).hexdigest(),
            "original_sequence": sequence,
        })
    snapshot = (
        copy.deepcopy(registry.candidates),
        copy.deepcopy(registry.generation_events),
        copy.deepcopy(registry.sources),
        set(registry._source_ids),
        set(registry._event_ids),
    )
    registrations: list[CandidateRegistration] = []
    try:
        for item in prepared:
            identity = item["chemistry"]
            registration = registry.add_candidate(
                item["sequence"], created_round=item["created_round"],
                n_terminus=identity["n_terminus"]["name"], c_terminus=identity["c_terminus"]["name"],
                residue_modifications=identity["residue_modifications"], stereochemistry=identity["stereochemistry"],
                cyclization=identity["cyclization"], parent_ids=item["parent_ids"], canonical_smiles=item["canonical_smiles"],
            )
            if registration.candidate["candidate_id"] != item["candidate_id"]:
                raise _invalid("Imported candidate identity changed during registration.", "candidate_id", "Preserve the candidate registry and report the normalization discrepancy.")
            registry.add_source(registration.candidate["candidate_id"], source_type="csv", source_uri=uri, source_sha256=file_hash, record_sha256=item["record_sha256"], record_locator=item["locator"], original_sequence=item["original_sequence"], display_name=item["display_name"])
            registrations.append(registration)
    except Exception:
        registry.candidates, registry.generation_events, registry.sources, registry._source_ids, registry._event_ids = snapshot
        raise
    return registrations


def _write_new_file(path: str | Path, contents: str) -> Path:
    destination = Path(path).expanduser().resolve(strict=False)
    if destination.exists():
        raise _invalid(f"Output file already exists: {destination}.", "output_path", "Choose a new file path; exports do not overwrite existing data.")
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, temp_name = tempfile.mkstemp(prefix=f".{destination.name}.", suffix=".tmp", dir=destination.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            handle.write(contents)
        if destination.exists():
            raise _invalid(f"Output file appeared during export: {destination}.", "output_path", "Choose a new file path.")
        os.replace(temp_name, destination)
    except PeptideDataError:
        try:
            Path(temp_name).unlink(missing_ok=True)
        except OSError:
            pass
        raise
    except OSError as exc:
        try:
            Path(temp_name).unlink(missing_ok=True)
        except OSError:
            pass
        raise _invalid(f"Cannot write export file: {exc}", "output_path", "Check output directory permissions and choose a new path.") from exc
    return destination


def export_csv(registry: CandidateRegistry, path: str | Path) -> Path:
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=CSV_COLUMNS, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    for candidate in sorted(registry.candidates.values(), key=lambda row: row["candidate_id"]):
        names = sorted({
            row["display_name"]
            for row in registry.sources
            if row["candidate_id"] == candidate["candidate_id"] and row["display_name"]
        })
        writer.writerow({
            "candidate_id": candidate["candidate_id"],
            "sequence": candidate["sequence"],
            "chemical_identity_json": _canonical_json(candidate.get("chemical_identity", {})),
            "chemical_form": candidate["chemical_form"],
            "canonical_smiles": candidate.get("canonical_smiles") or "",
            "created_round": candidate["created_round"],
            "parent_ids_json": _canonical_json(candidate["parent_ids"]),
            "display_name": names[0] if names else "",
        })
    return _write_new_file(path, output.getvalue())


def export_fasta(registry: CandidateRegistry, path: str | Path) -> Path:
    lines: list[str] = []
    for candidate in sorted(registry.candidates.values(), key=lambda row: row["candidate_id"]):
        identity = candidate.get("chemical_identity")
        if identity is None:
            plain = candidate["chemical_form"] == "linear_standard_l_aa"
        else:
            plain = (
                identity["n_terminus"]["name"] == "free"
                and identity["c_terminus"]["name"] == "free"
                and not identity["residue_modifications"]
                and all(
                    item["configuration"] == ("ACHIRAL" if candidate["sequence"][item["position"] - 1] == "G" else "L")
                    and item["support_status"] == "recognized"
                    for item in identity["stereochemistry"]
                )
                and identity["cyclization"]["kind"] == "none"
            )
        if not plain:
            raise _invalid("FASTA cannot represent modifications, non-L stereochemistry, or cyclization without data loss.", candidate["candidate_id"], "Export the full candidate chemistry to CSV or a candidate registry JSONL package.")
        lines.extend([f">{candidate['candidate_id']}", candidate["sequence"]])
    return _write_new_file(path, "".join(line + "\n" for line in lines))
