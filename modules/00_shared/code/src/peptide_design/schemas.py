"""Versioned peptide records, validation helpers, and structured errors."""

from __future__ import annotations

import copy
import json
from pathlib import Path, PurePosixPath, PureWindowsPath
from typing import Any, Iterable, Mapping


SCHEMA_VERSION = 1
SCHEMA_DIR = Path(__file__).resolve().parent / "schema_defs"
RECORD_SCHEMA_PATH = SCHEMA_DIR / "peptide_records.schema.json"
CONFIG_SCHEMA_PATH = SCHEMA_DIR / "peptide_config.schema.json"

RECORD_DEFINITIONS = {
    "project": "Project",
    "target": "Target",
    "candidate": "Candidate",
    "candidate_source": "CandidateSource",
    "generation_event": "GenerationEvent",
    "property_score": "PropertyScore",
    "structure_result": "StructureResult",
    "measurement": "Measurement",
    "iteration_decision": "IterationDecision",
    "artifact": "Artifact",
    "error": "ErrorRecord",
}

ERROR_CODES = (
    "input.invalid",
    "schema.unsupported_version",
    "schema.unknown_record_type",
    "environment.missing_dependency",
    "model.weights_missing",
    "model.load_failed",
    "resource.unavailable",
    "service.unavailable",
    "external.execution_failed",
    "artifact.invalid",
    "experiment.qc_failed",
)


class PeptideDataError(ValueError):
    """An input or schema error that can be presented by CLI and web callers."""

    def __init__(
        self,
        error_code: str,
        message: str,
        *,
        field_or_candidate: str | None = None,
        retryable: bool = False,
        next_action: str = "Review the input and correct the reported field.",
        log_path: str | None = None,
    ) -> None:
        super().__init__(message)
        if error_code not in ERROR_CODES:
            raise ValueError(f"Unknown peptide error code: {error_code}")
        self.error_code = error_code
        self.message = message
        self.field_or_candidate = field_or_candidate
        self.retryable = bool(retryable)
        self.next_action = next_action
        self.log_path = log_path

    def to_record(self) -> dict[str, Any]:
        """Return the stable, versioned error shape used by API responses."""
        return {
            "schema_version": SCHEMA_VERSION,
            "error_code": self.error_code,
            "message": self.message,
            "field_or_candidate": self.field_or_candidate,
            "retryable": self.retryable,
            "next_action": self.next_action,
            "log_path": self.log_path,
        }


def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise RuntimeError(f"Cannot load peptide schema {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise RuntimeError(f"Peptide schema root must be an object: {path}")
    return value


def _record_schema(record_type: str) -> dict[str, Any]:
    definition = RECORD_DEFINITIONS.get(record_type)
    if definition is None:
        raise PeptideDataError(
            "schema.unknown_record_type",
            f"Unknown peptide record type: {record_type}",
            field_or_candidate="record_type",
            next_action=f"Choose one of: {', '.join(sorted(RECORD_DEFINITIONS))}.",
        )
    schema = copy.deepcopy(_read_json(RECORD_SCHEMA_PATH))
    schema["$ref"] = f"#/$defs/{definition}"
    return schema


def _schema_errors(schema: dict[str, Any], instance: Any) -> list[Any]:
    try:
        from jsonschema import Draft202012Validator, FormatChecker
    except ImportError as exc:
        raise PeptideDataError(
            "environment.missing_dependency",
            "JSON Schema validation requires the jsonschema package.",
            field_or_candidate="jsonschema",
            retryable=False,
            next_action="Install the pinned peptide core requirements and rerun validation.",
        ) from exc
    Draft202012Validator.check_schema(schema)
    validator = Draft202012Validator(schema, format_checker=FormatChecker())
    return sorted(
        validator.iter_errors(instance),
        key=lambda error: tuple(str(part) for part in error.absolute_path),
    )


def _version_error(instance: Any, *, field: str = "schema_version") -> None:
    if not isinstance(instance, Mapping):
        return
    version = instance.get(field)
    if version is not None and (type(version) is not int or version != SCHEMA_VERSION):
        raise PeptideDataError(
            "schema.unsupported_version",
            f"Unsupported schema_version {version!r}; expected {SCHEMA_VERSION}.",
            field_or_candidate=field,
            next_action="Migrate the record explicitly to schema version 1 before importing it.",
        )


def _raise_validation_errors(errors: list[Any]) -> None:
    if not errors:
        return
    messages: list[str] = []
    first_path: str | None = None
    for error in errors:
        path = "/" + "/".join(str(part) for part in error.absolute_path)
        if path == "/":
            path = "record"
        if first_path is None:
            first_path = path
        messages.append(f"{path}: {error.message}")
    raise PeptideDataError(
        "input.invalid",
        "; ".join(messages),
        field_or_candidate=first_path,
        next_action="Correct the listed fields to match the versioned peptide schema.",
    )


def validate_record(record_type: str, record: Any) -> dict[str, Any]:
    """Validate one v1 record and return it unchanged."""
    _version_error(record)
    schema = _record_schema(record_type)
    _raise_validation_errors(_schema_errors(schema, record))
    return record


def validate_config(config: Any) -> dict[str, Any]:
    """Validate the versioned pipeline configuration."""
    _version_error(config)
    schema = _read_json(CONFIG_SCHEMA_PATH)
    _raise_validation_errors(_schema_errors(schema, config))
    return config


def migrate_record(
    record: Mapping[str, Any],
    *,
    record_type: str,
    from_version: int,
    to_version: int = SCHEMA_VERSION,
) -> dict[str, Any]:
    """Apply only a declared migration; v1 is currently the sole supported shape."""
    if from_version != SCHEMA_VERSION or to_version != SCHEMA_VERSION:
        raise PeptideDataError(
            "schema.unsupported_version",
            f"No migration is defined from schema {from_version} to {to_version}.",
            field_or_candidate="schema_version",
            next_action="Export or transform the record with a documented migration before importing it.",
        )
    migrated = dict(record)
    migrated["schema_version"] = SCHEMA_VERSION
    return validate_record(record_type, migrated)


def validate_unique_ids(
    records: Iterable[Mapping[str, Any]],
    *,
    id_field: str,
) -> None:
    """Reject repeated stable IDs within a record collection."""
    seen: set[str] = set()
    for index, record in enumerate(records):
        identifier = record.get(id_field)
        if not isinstance(identifier, str) or not identifier:
            raise PeptideDataError(
                "input.invalid",
                f"Record {index} has no valid {id_field}.",
                field_or_candidate=f"/{index}/{id_field}",
                next_action="Assign a stable identifier before adding the record.",
            )
        if identifier in seen:
            raise PeptideDataError(
                "input.invalid",
                f"Duplicate {id_field}: {identifier}",
                field_or_candidate=identifier,
                next_action="Keep one identity record and attach additional provenance as separate events.",
            )
        seen.add(identifier)


def validate_relative_path(value: str) -> str:
    """Require an artifact path to be canonical, relative, and traversal-free."""
    if not isinstance(value, str) or not value or "\\" in value or "\x00" in value:
        raise PeptideDataError(
            "artifact.invalid",
            "Artifact paths must be non-empty relative POSIX paths.",
            field_or_candidate="relative_path",
            next_action="Store a path relative to the run directory using forward slashes.",
        )
    posix = PurePosixPath(value)
    windows = PureWindowsPath(value)
    if (
        posix.is_absolute()
        or windows.is_absolute()
        or windows.drive
        or any(part in {"", ".", ".."} for part in posix.parts)
        or posix.as_posix() != value
    ):
        raise PeptideDataError(
            "artifact.invalid",
            f"Artifact path is not a safe relative path: {value!r}",
            field_or_candidate="relative_path",
            next_action="Use a canonical path below the run directory without drive letters or parent segments.",
        )
    return value


def dump_json(value: Any, *, pretty: bool = False) -> str:
    """Serialize standards-compliant JSON; reject NaN and infinity."""
    try:
        return json.dumps(
            value,
            ensure_ascii=False,
            allow_nan=False,
            indent=2 if pretty else None,
            separators=None if pretty else (",", ":"),
        )
    except (TypeError, ValueError) as exc:
        raise PeptideDataError(
            "input.invalid",
            f"Value cannot be serialized as finite JSON: {exc}",
            field_or_candidate="record",
            next_action="Replace NaN or Infinity with an explicit status and null value.",
        ) from exc
