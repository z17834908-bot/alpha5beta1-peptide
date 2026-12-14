"""Import, normalize, and audit peptide assay CSV/XLSX data."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping

from openpyxl import load_workbook

from .assay_schema import MEASUREMENT_FIELDS, SAMPLE_FIELDS, validate_assay_row
from .schemas import PeptideDataError, validate_record, validate_relative_path
from .state import RunDirectoryLock, atomic_write_json


STORE_FILENAME = "peptide_experiment_store.json"
STORE_VERSION = 1
_KINDS = {"sample", "measurement", "bundle"}
_NON_MEASURED = {"not_detected", "below_detection", "above_range", "failed", "missing", "pending"}
_KD_FACTORS = {
    "M": 1.0,
    "mM": 1e-3,
    "uM": 1e-6,
    "µM": 1e-6,
    "μM": 1e-6,
    "nM": 1e-9,
    "pM": 1e-12,
}
_UNIT_OUTPUTS = {
    "%": "percent",
    "percent": "percent",
    "ratio": "dimensionless",
    "dimensionless": "dimensionless",
    "fraction": "fraction",
    "AU": "a.u.",
    "a.u.": "a.u.",
    "RU": "RU",
    "count": "count",
    "Da": "Da",
    "kDa": "kDa",
    "h": "h",
    "min": "min",
    "s": "s",
    "mm": "mm",
    "ng/mL": "ng/mL",
    "pg/mL": "pg/mL",
}
_ENDPOINT_UNITS = {
    "spr_response": {"RU", "a.u.", "AU", "count"},
    "p_fak_ratio": {"ratio", "dimensionless", "fraction", "%", "percent"},
    "scratch_closure": {"%", "percent", "ratio", "dimensionless", "fraction"},
    "tube_formation": {"count", "%", "percent", "ratio", "dimensionless", "fraction", "a.u.", "AU", "mm"},
    "cell_viability": {"%", "percent", "ratio", "dimensionless", "fraction", "a.u.", "AU", "count"},
}
_ASSAY_ENDPOINTS = {
    "SPR": {"kd", "spr_response", "other"},
    "p_FAK": {"p_fak_ratio", "other"},
    "scratch": {"scratch_closure", "other"},
    "tube_formation": {"tube_formation", "other"},
    "cell_viability": {"cell_viability", "other"},
}
_NUMERIC_FIELDS = {
    "sample": {"purity_percent", "mass_expected_da", "mass_observed_da"},
    "measurement": {
        "raw_value", "lower_limit", "upper_limit", "fit_quality_value", "fit_error_value",
        "total_fak_value", "control_value", "dose_value", "time_value",
    },
}
_INTEGER_FIELDS = {"schema_version", "bio_rep", "tech_rep"}
_SAMPLE_IDENTITY_FIELDS = ("candidate_id", "synthesis_batch")
_MEASUREMENT_IDENTITY_FIELDS = (
    "candidate_id", "round_id", "sample_id", "synthesis_batch", "assay_id", "endpoint",
    "condition_id", "bio_rep", "tech_rep",
)


@dataclass(frozen=True)
class ImportIssue:
    row_number: int
    field: str
    reason: str
    fix: str

    def as_dict(self) -> dict[str, Any]:
        return {"row_number": self.row_number, "field": self.field, "reason": self.reason, "fix": self.fix}


@dataclass(frozen=True)
class ImportResult:
    status: str
    source_sha256: str
    accepted_count: int
    unchanged_count: int
    rejected_count: int
    accepted_ids: tuple[str, ...]
    issues: tuple[ImportIssue, ...]
    store_path: str
    source_copy: str | None

    def as_dict(self) -> dict[str, Any]:
        return {
            "status": self.status,
            "source_sha256": self.source_sha256,
            "accepted_count": self.accepted_count,
            "unchanged_count": self.unchanged_count,
            "rejected_count": self.rejected_count,
            "accepted_ids": list(self.accepted_ids),
            "issues": [issue.as_dict() for issue in self.issues],
            "store_path": self.store_path,
            "source_copy": self.source_copy,
        }


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _fail(message: str, field: str, action: str) -> PeptideDataError:
    return PeptideDataError(
        "experiment.qc_failed", message, field_or_candidate=field, next_action=action
    )


def _required_columns(kind: str) -> tuple[str, ...]:
    fields = SAMPLE_FIELDS if kind == "sample" else MEASUREMENT_FIELDS
    return tuple(field.name for field in fields if field.required)


def _field_names(kind: str) -> set[str]:
    fields = SAMPLE_FIELDS if kind == "sample" else MEASUREMENT_FIELDS
    return {field.name for field in fields}


def _apply_column_mapping(
    headers: tuple[str, ...], mapping: Mapping[str, str] | None
) -> tuple[tuple[str, ...], dict[str, str]]:
    explicit = dict(mapping or {})
    unknown_mapping_keys = set(explicit) - set(headers)
    if unknown_mapping_keys:
        raise _fail(
            f"Column mapping references headers not present in the input: {sorted(unknown_mapping_keys)}.",
            "column_mapping",
            "Map only headers found in the source file.",
        )
    canonical = tuple(explicit.get(header, header) for header in headers)
    if len(set(canonical)) != len(canonical):
        raise _fail(
            "Multiple source columns map to the same assay field.",
            "column_mapping",
            "Map each source column to a distinct destination field.",
        )
    return canonical, explicit


def _read_csv(path: Path) -> tuple[tuple[str, ...], list[tuple[int, dict[str, Any]]]]:
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle)
            try:
                raw_headers = next(reader)
            except StopIteration:
                return (), []
            headers = tuple(str(value).strip() for value in raw_headers)
            rows: list[tuple[int, dict[str, Any]]] = []
            for line_number, values in enumerate(reader, start=2):
                if not any(value not in (None, "") for value in values):
                    continue
                record = {headers[index] if index < len(headers) else "": value for index, value in enumerate(values)}
                rows.append((line_number, record))
            return headers, rows
    except (OSError, UnicodeError, csv.Error) as exc:
        raise _fail(f"Cannot read CSV input: {exc}", "source_file", "Save a readable UTF-8/UTF-8-SIG CSV file and retry.") from exc


def _xlsx_sheet_rows(path: Path, sheet_name: str, aliases: tuple[str, ...]) -> tuple[tuple[str, ...], list[tuple[int, dict[str, Any]]]]:
    try:
        workbook = load_workbook(path, read_only=True, data_only=True)
    except Exception as exc:  # openpyxl raises several format-specific exceptions
        raise _fail(f"Cannot read XLSX input: {exc}", "source_file", "Use a valid, unencrypted .xlsx workbook.") from exc
    try:
        selected = next((name for name in aliases if name in workbook.sheetnames), None)
        if selected is None:
            raise _fail(
                f"XLSX workbook is missing the expected {sheet_name!r} sheet.",
                "sheet_name",
                f"Use the peptide assay template sheet named {sheet_name!r}.",
            )
        sheet = workbook[selected]
        all_rows = list(sheet.iter_rows(values_only=True))
        # The official template puts human-readable labels on row 1 and machine keys on row 2.
        known_fields = _field_names("sample" if sheet_name == "样品登记" else "measurement")
        first_row = tuple("" if value is None else str(value).strip() for value in all_rows[0]) if all_rows else ()
        header_index = 0 if len(set(first_row) & known_fields) >= 2 else 1 if len(all_rows) > 1 else 0
        headers = tuple("" if value is None else str(value).strip() for value in all_rows[header_index])
        rows: list[tuple[int, dict[str, Any]]] = []
        for row_index, values in enumerate(all_rows[header_index + 1 :], start=header_index + 2):
            if not any(value not in (None, "") for value in values):
                continue
            record = {headers[index] if index < len(headers) else "": value for index, value in enumerate(values)}
            rows.append((row_index, record))
        return headers, rows
    finally:
        workbook.close()


def _read_source(path: Path, kind: str) -> dict[str, tuple[tuple[str, ...], list[tuple[int, dict[str, Any]]]]]:
    suffix = path.suffix.casefold()
    if suffix == ".csv":
        if kind == "bundle":
            raise _fail("A CSV file can contain only one table.", "kind", "Import a sample or measurement CSV, or use the two-table XLSX template.")
        return {kind: _read_csv(path)}
    if suffix != ".xlsx":
        raise _fail("Assay imports support .csv and .xlsx files.", "source_file", "Choose a UTF-8 CSV or XLSX workbook.")
    tables: dict[str, tuple[tuple[str, ...], list[tuple[int, dict[str, Any]]]]] = {}
    if kind in {"sample", "bundle"}:
        tables["sample"] = _xlsx_sheet_rows(path, "样品登记", ("样品登记", "samples", "Samples"))
    if kind in {"measurement", "bundle"}:
        tables["measurement"] = _xlsx_sheet_rows(path, "实验记录", ("实验记录", "measurements", "Measurements"))
    return tables


def _preview_table(
    kind: str,
    headers: tuple[str, ...],
    rows: list[tuple[int, dict[str, Any]]],
    mapping: Mapping[str, str] | None,
) -> dict[str, Any]:
    canonical, explicit = _apply_column_mapping(headers, mapping)
    expected = _field_names(kind)
    missing = sorted(set(_required_columns(kind)) - set(canonical))
    unknown = sorted(set(canonical) - expected)
    canonical_rows = [
        {explicit.get(name, name): value for name, value in raw.items()}
        for _, raw in rows
    ]
    unit_values = sorted(
        {
            str(row.get("raw_unit")).strip()
            for row in canonical_rows
            if row.get("raw_unit") not in (None, "")
        }
    ) if kind == "measurement" else []
    dose_units = sorted(
        {
            str(row.get("dose_unit")).strip()
            for row in canonical_rows
            if row.get("dose_unit") not in (None, "")
        }
    ) if kind == "measurement" else []
    unit_mapping_preview = []
    if kind == "measurement":
        pairs = sorted(
            {
                (str(row.get("endpoint", "")), str(row.get("raw_unit", "")))
                for row in canonical_rows
                if row.get("raw_unit") not in (None, "")
            }
        )
        for endpoint, raw_unit in pairs:
            try:
                normalized_unit, factor = _unit_info(raw_unit, endpoint)
                unit_mapping_preview.append({
                    "endpoint": endpoint,
                    "raw_unit": raw_unit,
                    "normalized_unit": normalized_unit,
                    "factor_to_normalized": factor,
                    "compatible": True,
                })
            except PeptideDataError as exc:
                unit_mapping_preview.append({
                    "endpoint": endpoint,
                    "raw_unit": raw_unit,
                    "normalized_unit": None,
                    "factor_to_normalized": None,
                    "compatible": False,
                    "reason": exc.message,
                })
    return {
        "kind": kind,
        "headers": list(headers),
        "column_mapping": explicit,
        "missing_required_fields": missing,
        "unknown_fields": unknown,
        "row_count": len(rows),
        "raw_units": unit_values,
        "dose_units": dose_units,
        "unit_mapping_preview": unit_mapping_preview,
    }


def preview_assay_import(
    source_file: str | Path,
    kind: str,
    *,
    column_mappings: Mapping[str, Mapping[str, str]] | Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Inspect file hash, source columns, and observed units without changing the store."""
    if kind not in _KINDS:
        raise _fail("kind must be 'sample', 'measurement', or 'bundle'.", "kind", "Choose a supported assay table type.")
    path = Path(source_file).expanduser().resolve(strict=True)
    if not path.is_file():
        raise _fail("The assay source must be a regular file.", "source_file", "Choose a readable CSV or XLSX file.")
    tables = _read_source(path, kind)
    result: dict[str, Any] = {
        "source_file_name": path.name,
        "source_sha256": _sha256_file(path),
        "kind": kind,
        "tables": {},
    }
    for table_kind, (headers, rows) in tables.items():
        selected_mapping: Mapping[str, str] | None
        if column_mappings and table_kind in column_mappings and isinstance(column_mappings[table_kind], Mapping):
            selected_mapping = column_mappings[table_kind]  # type: ignore[index,assignment]
        elif table_kind == kind and column_mappings and all(isinstance(v, str) for v in column_mappings.values()):
            selected_mapping = column_mappings  # type: ignore[assignment]
        else:
            selected_mapping = None
        result["tables"][table_kind] = _preview_table(table_kind, headers, rows, selected_mapping)
    return result


def _parse_value(kind: str, row: Mapping[str, Any]) -> dict[str, Any]:
    fields = SAMPLE_FIELDS if kind == "sample" else MEASUREMENT_FIELDS
    parsed: dict[str, Any] = {}
    for field in fields:
        name = field.name
        value = row.get(name)
        if value is None or (isinstance(value, str) and not value.strip()):
            parsed[name] = None
            continue
        if name in _INTEGER_FIELDS:
            if isinstance(value, bool):
                raise _fail(f"{name} must be an integer, not a boolean.", name, "Enter a whole-number value or leave this optional field blank.")
            try:
                number = float(value)
                if not math.isfinite(number) or not number.is_integer():
                    raise ValueError
                parsed[name] = int(number)
            except (TypeError, ValueError, OverflowError) as exc:
                raise _fail(f"{name} must be an integer.", name, "Enter a whole-number value or leave this optional field blank.") from exc
        elif name in _NUMERIC_FIELDS[kind]:
            if isinstance(value, bool):
                raise _fail(f"{name} must be numeric, not a boolean.", name, "Enter a finite numeric value or leave this optional field blank.")
            try:
                parsed[name] = float(value)
            except (TypeError, ValueError, OverflowError) as exc:
                raise _fail(f"{name} must be numeric.", name, "Enter a finite number or leave this optional field blank.") from exc
        elif isinstance(value, str):
            parsed[name] = value.strip()
        else:
            parsed[name] = str(value).strip()
    extras = set(row) - {field.name for field in fields}
    for name in extras:
        parsed[name] = row[name]
    return parsed


def _map_columns(
    headers: tuple[str, ...], raw_row: Mapping[str, Any], mapping: Mapping[str, str] | None
) -> dict[str, Any]:
    _, explicit = _apply_column_mapping(headers, mapping)
    return {explicit.get(name, name): value for name, value in raw_row.items()}


def _table_rows(
    kind: str,
    table: tuple[tuple[str, ...], list[tuple[int, dict[str, Any]]]],
    mapping: Mapping[str, str] | None,
) -> list[tuple[int, dict[str, Any], dict[str, Any]]]:
    headers, rows = table
    result = []
    for row_number, raw in rows:
        mapped = _map_columns(headers, raw, mapping)
        result.append((row_number, raw, _parse_value(kind, mapped)))
    return result


def _validate_context(row: Mapping[str, Any], *, project_id: str, round_id: str, candidate_rounds: Mapping[str, str]) -> None:
    if row.get("project_id") != project_id:
        raise _fail("project_id does not match the destination project.", "project_id", f"Set project_id to {project_id!r} or choose the matching project store.")
    if row.get("round_id") != round_id:
        raise _fail("round_id does not match the destination round.", "round_id", f"Set round_id to {round_id!r} or choose the matching round store.")
    candidate_id = row.get("candidate_id")
    if candidate_id not in candidate_rounds:
        raise _fail(f"Unknown candidate_id: {candidate_id!r}.", "candidate_id", "Register the candidate before importing its sample or assay result.")
    if candidate_rounds[candidate_id] != round_id:
        raise _fail(
            f"Candidate {candidate_id!r} belongs to round {candidate_rounds[candidate_id]!r}, not {round_id!r}.",
            "round_id",
            "Correct the candidate-round mapping or import into the candidate's actual round.",
        )


def _normalized_value(value: float | None, raw_unit: str, endpoint: str) -> tuple[float | None, str]:
    normalized_unit, factor = _unit_info(raw_unit, endpoint)
    return (None if value is None else value * factor, normalized_unit)


def _unit_info(raw_unit: str, endpoint: str) -> tuple[str, float]:
    if endpoint == "kd":
        if raw_unit not in _KD_FACTORS:
            raise _fail(
                f"Unit {raw_unit!r} is incompatible with endpoint 'kd'.",
                "raw_unit",
                "Use M, mM, uM, µM, μM, nM, or pM for KD.",
            )
        return "M", _KD_FACTORS[raw_unit]
    if raw_unit in _KD_FACTORS:
        if endpoint != "other":
            raise _fail(
                f"Concentration unit {raw_unit!r} is incompatible with endpoint {endpoint!r}.",
                "raw_unit",
                "Use a unit that measures the selected assay endpoint; do not substitute the dose unit for the result unit.",
            )
        return "M", _KD_FACTORS[raw_unit]
    allowed = _ENDPOINT_UNITS.get(endpoint)
    if endpoint != "other" and allowed is not None and raw_unit not in allowed:
        raise _fail(
            f"Unit {raw_unit!r} is incompatible with endpoint {endpoint!r}.",
            "raw_unit",
            "Use a result unit compatible with the selected endpoint; dose_unit is recorded separately.",
        )
    normalized_unit = _UNIT_OUTPUTS.get(raw_unit)
    if normalized_unit is None:
        raise _fail(
            f"Unsupported or incompatible raw_unit {raw_unit!r}.",
            "raw_unit",
            "Use a documented unit (for example RU, ratio, %, h, min, s, Da, count, or concentration units); do not guess a conversion.",
        )
    return normalized_unit, 1.0


def _convert_measurement(row: Mapping[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    raw_value = row["raw_value"]
    raw_unit = row["raw_unit"]
    endpoint = row["endpoint"]
    allowed_endpoints = _ASSAY_ENDPOINTS.get(row["assay_type"])
    if row["assay_type"] != "other" and endpoint not in (allowed_endpoints or set()):
        raise _fail(
            f"Endpoint {endpoint!r} is incompatible with assay_type {row['assay_type']!r}.",
            "endpoint",
            "Choose a result endpoint supported by this assay type or set assay_type='other' and document the method.",
        )
    if endpoint == "kd" and raw_value is not None and raw_value <= 0:
        message = "A KD value cannot be negative." if raw_value < 0 else "A measured KD must be greater than zero; zero is not a valid 'no binding' value."
        raise _fail(message, "raw_value", "Use a documented detection limit with a censoring status when binding was not detected.")
    if row["result_status"] in _NON_MEASURED and raw_value is not None:
        raise _fail(
            f"result_status={row['result_status']!r} requires raw_value to be blank.",
            "raw_value",
            "Put the applicable bound in lower_limit or upper_limit and retain the censoring marker.",
        )
    if endpoint == "kd" and ((row["lower_limit"] is not None and row["lower_limit"] < 0) or (row["upper_limit"] is not None and row["upper_limit"] <= 0)):
        raise _fail("KD measurement limits must be positive.", "lower_limit", "Check the assay range and enter positive concentration bounds.")
    normalized_value, normalized_unit = _normalized_value(raw_value, raw_unit, endpoint)
    factor = _KD_FACTORS.get(raw_unit)
    normalized_lower = None if row["lower_limit"] is None else row["lower_limit"] * factor if factor is not None else row["lower_limit"]
    normalized_upper = None if row["upper_limit"] is None else row["upper_limit"] * factor if factor is not None else row["upper_limit"]
    if row["result_status"] in _NON_MEASURED:
        normalized_value = None
    record = {
        "schema_version": 1,
        "record_id": row["record_id"],
        "candidate_id": row["candidate_id"],
        "sample_id": row["sample_id"],
        "synthesis_batch": row["synthesis_batch"],
        "assay_id": row["assay_id"],
        "endpoint": endpoint,
        "raw_value": raw_value,
        "raw_unit": raw_unit,
        "normalized_value": normalized_value,
        "normalized_unit": normalized_unit,
        "censoring": row["censoring"],
        "condition_id": row["condition_id"],
        "bio_rep": row["bio_rep"],
        "tech_rep": row["tech_rep"],
        "raw_file": row["raw_file"],
        "qc_status": row["qc_status"],
    }
    if record["raw_file"] is not None:
        validate_relative_path(record["raw_file"])
    validate_record("measurement", record)
    details = dict(row)
    details["normalized_value"] = normalized_value
    details["normalized_unit"] = normalized_unit
    details["normalized_lower_limit"] = normalized_lower
    details["normalized_upper_limit"] = normalized_upper
    return record, details


def _base_store(project_id: str, round_id: str) -> dict[str, Any]:
    return {
        "schema_version": STORE_VERSION,
        "project_id": project_id,
        "round_id": round_id,
        "samples": {},
        "measurements": {},
        "imports": {},
        "audit": [],
    }


def _load_store(path: Path, project_id: str, round_id: str) -> dict[str, Any]:
    if not path.exists():
        return _base_store(project_id, round_id)
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise _fail(f"Experiment store is unreadable: {exc}", "store_path", "Preserve the damaged file and restore a valid store before importing.") from exc
    expected_keys = {"schema_version", "project_id", "round_id", "samples", "measurements", "imports", "audit"}
    if not isinstance(value, dict) or set(value) != expected_keys or value.get("schema_version") != STORE_VERSION:
        raise _fail("Experiment store has an unknown or invalid schema.", "store_path", "Restore a compatible T22 experiment store or select a new store directory.")
    if value["project_id"] != project_id or value["round_id"] != round_id:
        raise _fail("Experiment store belongs to a different project or round.", "store_path", "Use one store directory per project and design round.")
    for key in ("samples", "measurements", "imports"):
        if not isinstance(value[key], dict):
            raise _fail(f"Experiment store field {key!r} is invalid.", key, "Restore a valid experiment store before importing.")
    if not isinstance(value["audit"], list):
        raise _fail("Experiment store audit log is invalid.", "audit", "Restore a valid experiment store before importing.")
    return value


def _source_copy(source_file: Path, root: Path, sha256: str) -> str:
    directory = root / "raw_imports" / sha256
    directory.mkdir(parents=True, exist_ok=True)
    destination = directory / source_file.name
    if destination.exists():
        if _sha256_file(destination) != sha256:
            raise _fail("A file in the content-addressed source directory has the wrong hash.", "source_copy", "Preserve the conflicting file and choose a clean store directory.")
    else:
        shutil.copyfile(source_file, destination)
        if _sha256_file(destination) != sha256:
            destination.unlink(missing_ok=True)
            raise _fail("The preserved source copy failed its SHA256 check.", "source_copy", "Check storage and retry the import.")
    return destination.relative_to(root).as_posix()


def _issue_from_exception(row_number: int, exc: Exception) -> ImportIssue:
    if isinstance(exc, PeptideDataError):
        return ImportIssue(row_number, exc.field_or_candidate or "row", exc.message, exc.next_action)
    return ImportIssue(row_number, "row", str(exc), "Correct this row and retry the import.")


def _same_data(old: Mapping[str, Any], new: Mapping[str, Any]) -> bool:
    return json.dumps(old, ensure_ascii=False, sort_keys=True, allow_nan=False) == json.dumps(new, ensure_ascii=False, sort_keys=True, allow_nan=False)


def _record_source(entry: dict[str, Any], source: Mapping[str, Any]) -> None:
    sources = entry.setdefault("sources", [])
    marker = (source["sha256"], source["row_number"])
    if not any((item.get("sha256"), item.get("row_number")) == marker for item in sources):
        sources.append(dict(source))


def import_assay_file(
    source_file: str | Path,
    store_dir: str | Path,
    *,
    kind: str,
    project_id: str,
    round_id: str,
    candidate_rounds: Mapping[str, str],
    column_mappings: Mapping[str, Mapping[str, str]] | Mapping[str, str] | None = None,
) -> ImportResult:
    """Validate and persist sample/measurement rows while preserving provenance and corrections."""
    if kind not in _KINDS:
        raise _fail("kind must be 'sample', 'measurement', or 'bundle'.", "kind", "Choose a supported assay table type.")
    if not project_id or not round_id:
        raise _fail("project_id and round_id are required import context.", "project_id", "Pass the destination project's stable ID and design round ID.")
    if not isinstance(candidate_rounds, Mapping) or not candidate_rounds:
        raise _fail("candidate_rounds must map registered candidate IDs to their design round IDs.", "candidate_rounds", "Pass the candidate registry's IDs and round ownership; do not infer them from assay rows.")
    path = Path(source_file).expanduser().resolve(strict=True)
    if not path.is_file():
        raise _fail("The assay source must be a regular file.", "source_file", "Choose a readable CSV or XLSX file.")
    tables = _read_source(path, kind)
    sha256 = _sha256_file(path)
    root = Path(store_dir).expanduser().resolve(strict=False)
    root.mkdir(parents=True, exist_ok=True)
    store_path = root / STORE_FILENAME
    issues: list[ImportIssue] = []
    accepted: list[str] = []
    unchanged_count = 0
    rejected_count = 0
    source_rel: str | None = None

    mappings: dict[str, Mapping[str, str] | None] = {}
    for table_kind in tables:
        if column_mappings and table_kind in column_mappings and isinstance(column_mappings[table_kind], Mapping):
            mappings[table_kind] = column_mappings[table_kind]  # type: ignore[index,assignment]
        elif table_kind == kind and column_mappings and all(isinstance(v, str) for v in column_mappings.values()):
            mappings[table_kind] = column_mappings  # type: ignore[assignment]
        else:
            mappings[table_kind] = None
    parsed_tables: dict[str, list[tuple[int, dict[str, Any], dict[str, Any]]]] = {}
    for table_kind, table in tables.items():
        try:
            parsed_tables[table_kind] = _table_rows(table_kind, table, mappings[table_kind])
        except PeptideDataError as exc:
            header_row = 2 if path.suffix.casefold() == ".xlsx" else 1
            issues.append(_issue_from_exception(header_row, exc))
            parsed_tables[table_kind] = []
            rejected_count += len(table[1]) or 1

    if not any(parsed_tables.values()) and not issues:
        issues.append(ImportIssue(1, "rows", "No data rows found.", "Add at least one sample or measurement row before importing."))
        rejected_count = 1

    with RunDirectoryLock(root, timeout_seconds=0.0):
        store = _load_store(store_path, project_id, round_id)
        source_rel = _source_copy(path, root, sha256)
        current_samples = store["samples"]
        current_measurements = store["measurements"]
        sample_working = dict(current_samples)
        measurement_working = dict(current_measurements)
        local_sample_ids: set[str] = set()
        source_base = {"sha256": sha256, "path": source_rel, "file_name": path.name}

        # Samples are loaded first so an XLSX bundle can reference rows on its own sample sheet.
        for row_number, raw_row, row in parsed_tables.get("sample", []):
            try:
                validate_assay_row("sample", row)
                if row.get("mass_confirmation_file") is not None:
                    validate_relative_path(row["mass_confirmation_file"])
                _validate_context(row, project_id=project_id, round_id=round_id, candidate_rounds=candidate_rounds)
                sample_id = row["sample_id"]
                if sample_id in local_sample_ids:
                    raise _fail("sample_id occurs more than once in this input file.", "sample_id", "Keep one row per sample_id; assign a distinct sample_id to another lot or synthesis batch.")
                local_sample_ids.add(sample_id)
                previous = sample_working.get(sample_id)
                source = {**source_base, "row_number": row_number}
                if previous is not None:
                    old_sample = previous.get("sample", {})
                    changed_identity = [key for key in _SAMPLE_IDENTITY_FIELDS if old_sample.get(key) != row.get(key)]
                    if changed_identity:
                        raise _fail(f"sample_id identity fields cannot change: {changed_identity}.", "sample_id", "Create a new sample_id for a different candidate or synthesis batch.")
                    if _same_data(old_sample, row):
                        _record_source(previous, source)
                        unchanged_count += 1
                    else:
                        for measurement_entry in measurement_working.values():
                            if measurement_entry.get("measurement", {}).get("sample_id") == sample_id:
                                if any(measurement_entry.get("details", {}).get(key) != row.get(key) for key in _SAMPLE_IDENTITY_FIELDS):
                                    raise _fail("Changing this sample would invalidate linked measurements.", "sample_id", "Keep the sample identity unchanged or create a new sample and measurement record.")
                        store["audit"].append({
                            "entity_type": "sample", "entity_id": sample_id, "action": "updated",
                            "before": old_sample, "after": row, "source": source, "changed_at": _now(),
                        })
                        sample_working[sample_id] = {"sample": row, "sources": previous.get("sources", [])}
                        _record_source(sample_working[sample_id], source)
                        accepted.append(sample_id)
                else:
                    sample_working[sample_id] = {"sample": row, "sources": [source]}
                    accepted.append(sample_id)
            except Exception as exc:
                issues.append(_issue_from_exception(row_number, exc))
                rejected_count += 1

        # Measurement IDs are stable caller-supplied identities, never derived from row position.
        local_record_ids: set[str] = set()
        for row_number, raw_row, row in parsed_tables.get("measurement", []):
            try:
                validate_assay_row("measurement", row)
                _validate_context(row, project_id=project_id, round_id=round_id, candidate_rounds=candidate_rounds)
                sample_entry = sample_working.get(row["sample_id"])
                if sample_entry is None:
                    raise _fail(f"Unknown sample_id: {row['sample_id']!r}.", "sample_id", "Import a valid sample registration before importing this measurement.")
                sample = sample_entry["sample"]
                if sample["candidate_id"] != row["candidate_id"] or sample["synthesis_batch"] != row["synthesis_batch"]:
                    raise _fail("Measurement candidate or synthesis_batch does not match its registered sample.", "sample_id", "Use the exact candidate and batch recorded for this sample_id.")
                record_id = row["record_id"]
                if record_id in local_record_ids:
                    raise _fail("record_id occurs more than once in this input file.", "record_id", "Assign each independent measurement a unique stable record_id.")
                local_record_ids.add(record_id)
                record, details = _convert_measurement(row)
                previous = measurement_working.get(record_id)
                source = {**source_base, "row_number": row_number}
                if previous is not None:
                    old_details = previous.get("details", {})
                    changed_identity = [key for key in _MEASUREMENT_IDENTITY_FIELDS if old_details.get(key) != details.get(key)]
                    if changed_identity:
                        raise _fail(f"record_id identity fields cannot change: {changed_identity}.", "record_id", "Use a new record_id when candidate, sample, batch, assay, endpoint, condition, or replicate identity changes.")
                    if _same_data(previous.get("measurement", {}), record) and _same_data(old_details, details):
                        _record_source(previous, source)
                        unchanged_count += 1
                    else:
                        store["audit"].append({
                            "entity_type": "measurement", "entity_id": record_id, "action": "updated",
                            "before": {"measurement": previous.get("measurement"), "details": old_details},
                            "after": {"measurement": record, "details": details},
                            "source": source, "changed_at": _now(),
                        })
                        measurement_working[record_id] = {"measurement": record, "details": details, "sources": previous.get("sources", [])}
                        _record_source(measurement_working[record_id], source)
                        accepted.append(record_id)
                else:
                    measurement_working[record_id] = {"measurement": record, "details": details, "sources": [source]}
                    accepted.append(record_id)
            except Exception as exc:
                issues.append(_issue_from_exception(row_number, exc))
                rejected_count += 1

        if issues and accepted:
            status = "partial"
        elif issues:
            status = "failed"
        elif unchanged_count and not accepted:
            status = "unchanged"
        else:
            status = "complete"

        import_key = f"{kind}:{sha256}"
        prior_import = store["imports"].get(import_key)
        attempts = list(prior_import.get("attempts", [])) if isinstance(prior_import, dict) else []
        attempt = {
            "status": status,
            "source_file": source_rel,
            "row_count": sum(len(rows) for rows in parsed_tables.values()),
            "accepted_count": len(accepted),
            "unchanged_count": unchanged_count,
            "rejected_count": rejected_count,
            "issues": [issue.as_dict() for issue in issues],
            "imported_at": _now(),
        }
        attempts.append(attempt)
        store["imports"][import_key] = {
            "kind": kind,
            "source_sha256": sha256,
            "source_file": source_rel,
            "attempts": attempts,
        }
        store["samples"] = sample_working
        store["measurements"] = measurement_working
        atomic_write_json(store_path, store)

    return ImportResult(
        status=status,
        source_sha256=sha256,
        accepted_count=len(accepted),
        unchanged_count=unchanged_count,
        rejected_count=rejected_count,
        accepted_ids=tuple(accepted),
        issues=tuple(issues),
        store_path=str(store_path),
        source_copy=source_rel,
    )


__all__ = [
    "ImportIssue",
    "ImportResult",
    "STORE_FILENAME",
    "import_assay_file",
    "preview_assay_import",
]
