"""Descriptive, replicate-aware analysis of imported peptide assay records."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import statistics
import tempfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Mapping

from .experiments import STORE_FILENAME
from .schemas import PeptideDataError, validate_record
from .state import atomic_write_json


_BINDING_ENDPOINTS = {"kd"}
_FUNCTIONAL_ENDPOINTS = {"p_fak_ratio", "scratch_closure", "tube_formation", "cell_viability"}
_CONCENTRATION_TO_M = {"M": 1.0, "mM": 1e-3, "uM": 1e-6, "µM": 1e-6, "μM": 1e-6, "nM": 1e-9, "pM": 1e-12}
_TIME_TO_SECONDS = {"s": 1.0, "min": 60.0, "h": 3600.0}
_AGE_ACRONYM = re.compile(r"\bAGEs?\b")
_AGE_DESCRIPTION = re.compile(r"\badvanced\s+glycation(?:\s+end\s+products?)?\b|糖基化终产物|晚期糖基化", re.IGNORECASE)
_CSV_FIELDS = (
    "group_id", "candidate_id", "endpoint", "normalized_unit", "n_independent_biological",
    "n_technical_measurements", "n_measurements", "median_value", "q1_value", "q3_value",
    "uncertainty_status", "summary_basis", "condition_id", "condition_description",
    "synthesis_batch", "assay_id", "dose", "time", "control_type", "control_id", "age_related",
)


def _fail(message: str, field: str, action: str, *, code: str = "artifact.invalid") -> PeptideDataError:
    return PeptideDataError(code, message, field_or_candidate=field, next_action=action)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _reject_json_constant(value: str) -> None:
    raise ValueError(f"non-standard JSON numeric constant {value}")


def _resolve_store_path(path: str | Path) -> Path:
    candidate = Path(path).expanduser().resolve(strict=True)
    if candidate.is_dir():
        candidate = candidate / STORE_FILENAME
    if not candidate.is_file():
        raise _fail("Experiment store file was not found.", "store_path", f"Pass a T22 store file or a directory containing {STORE_FILENAME}.")
    return candidate


def _read_store(path: str | Path) -> tuple[Path, dict[str, Any], str]:
    store_path = _resolve_store_path(path)
    try:
        payload = store_path.read_bytes()
        store = json.loads(payload.decode("utf-8"), parse_constant=_reject_json_constant)
    except (OSError, UnicodeError, json.JSONDecodeError, ValueError) as exc:
        raise _fail(f"Experiment store is unreadable: {exc}", "store_path", "Preserve the original file and restore a valid T22 experiment store.") from exc
    required = {"schema_version", "project_id", "round_id", "samples", "measurements", "imports", "audit"}
    if not isinstance(store, dict) or set(store) != required or store.get("schema_version") != 1:
        raise _fail("Experiment store does not match T22 store schema version 1.", "store_path", "Use a valid T22 experiment store or migrate it explicitly.")
    if not isinstance(store["project_id"], str) or not isinstance(store["round_id"], str) or not isinstance(store["measurements"], dict):
        raise _fail("Experiment store context or measurements are invalid.", "store_path", "Restore a valid T22 store before analysis.")
    return store_path, store, hashlib.sha256(payload).hexdigest()


def _normalized_context_value(value: Any, unit: Any, conversion: Mapping[str, float], normalized_unit: str) -> dict[str, Any] | None:
    if value is None and unit in (None, ""):
        return None
    if value is None or unit in (None, ""):
        return {"value": value, "unit": unit}
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("non-finite context value")
    factor = conversion.get(str(unit))
    if factor is None:
        return {"value": number, "unit": str(unit)}
    return {"value": number * factor, "unit": normalized_unit}


def _context(details: Mapping[str, Any], record: Mapping[str, Any]) -> dict[str, Any]:
    dose = _normalized_context_value(details.get("dose_value"), details.get("dose_unit"), _CONCENTRATION_TO_M, "M")
    time = _normalized_context_value(details.get("time_value"), details.get("time_unit"), _TIME_TO_SECONDS, "s")
    return {
        "assay_type": details.get("assay_type"),
        "assay_id": record.get("assay_id"),
        "normalized_unit": record.get("normalized_unit"),
        "sample_id": record.get("sample_id"),
        "synthesis_batch": record.get("synthesis_batch"),
        "condition_id": record.get("condition_id"),
        "condition_description": details.get("condition_description"),
        "receptor_material_id": details.get("receptor_material_id"),
        "normalization_method": details.get("normalization_method"),
        "cell_model": details.get("cell_model"),
        "control_type": details.get("control_type"),
        "control_id": details.get("control_id"),
        "control_value": details.get("control_value"),
        "control_unit": details.get("control_unit"),
        "dose": dose,
        "time": time,
    }


def _json_key(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _age_related(details: Mapping[str, Any]) -> tuple[bool, list[str]]:
    fields = ("condition_description", "condition_id", "notes")
    hits = [
        name for name in fields
        if isinstance(details.get(name), str)
        and (_AGE_ACRONYM.search(details[name]) or _AGE_DESCRIPTION.search(details[name]))
    ]
    return bool(hits), hits


def _quantiles(values: list[float]) -> tuple[float | None, float | None]:
    if len(values) < 2:
        return None, None
    q1, _, q3 = statistics.quantiles(values, n=4, method="inclusive")
    return float(q1), float(q3)


def _record_source(entry: Mapping[str, Any]) -> dict[str, Any] | None:
    sources = entry.get("sources")
    if isinstance(sources, list) and sources and isinstance(sources[0], Mapping):
        source = sources[0]
        return {key: source.get(key) for key in ("sha256", "path", "file_name", "row_number")}
    return None


def _excluded(record_id: str, record: Mapping[str, Any], details: Mapping[str, Any], entry: Mapping[str, Any], reason: str) -> dict[str, Any]:
    age_related, age_marker_fields = _age_related(details)
    context = _context(details, record)
    return {
        "record_id": record_id,
        "candidate_id": record.get("candidate_id"),
        "endpoint": record.get("endpoint"),
        "result_status": details.get("result_status"),
        "qc_status": record.get("qc_status"),
        "raw_value": record.get("raw_value"),
        "raw_unit": record.get("raw_unit"),
        "normalized_value": record.get("normalized_value"),
        "normalized_unit": record.get("normalized_unit"),
        "censoring": record.get("censoring"),
        "reason": reason,
        "qc_note": details.get("qc_note"),
        "synthesis_batch": record.get("synthesis_batch"),
        "assay_id": record.get("assay_id"),
        "condition_id": record.get("condition_id"),
        "condition_description": details.get("condition_description"),
        "dose": context.get("dose"),
        "time": context.get("time"),
        "control_type": details.get("control_type"),
        "control_id": details.get("control_id"),
        "age_related": age_related,
        "age_marker_fields": age_marker_fields,
        "source": _record_source(entry),
    }


def _point(record_id: str, record: Mapping[str, Any], details: Mapping[str, Any], entry: Mapping[str, Any], group_id: str, age_fields: list[str]) -> dict[str, Any]:
    context = _context(details, record)
    return {
        "record_id": record_id,
        "group_id": group_id,
        "candidate_id": record["candidate_id"],
        "endpoint": record["endpoint"],
        "result_status": details.get("result_status"),
        "qc_status": record["qc_status"],
        "raw_value": record.get("raw_value"),
        "raw_unit": record.get("raw_unit"),
        "normalized_value": record["normalized_value"],
        "normalized_unit": record["normalized_unit"],
        "censoring": record["censoring"],
        "bio_rep": record.get("bio_rep"),
        "tech_rep": record.get("tech_rep"),
        "sample_id": record["sample_id"],
        "synthesis_batch": record.get("synthesis_batch"),
        "assay_id": record["assay_id"],
        "condition_id": record.get("condition_id"),
        "condition_description": details.get("condition_description"),
        "dose": context["dose"],
        "time": context["time"],
        "dose_source": {"value": details.get("dose_value"), "unit": details.get("dose_unit")},
        "time_source": {"value": details.get("time_value"), "unit": details.get("time_unit")},
        "control_type": details.get("control_type"),
        "control_id": details.get("control_id"),
        "age_related": bool(age_fields),
        "age_marker_fields": age_fields,
        "source": _record_source(entry),
    }


def _summarize_group(group_id: str, candidate_id: str, endpoint: str, context: Mapping[str, Any], points: list[dict[str, Any]]) -> dict[str, Any]:
    by_bio_rep: dict[int, list[float]] = defaultdict(list)
    for point in points:
        if point["bio_rep"] is not None:
            by_bio_rep[int(point["bio_rep"])].append(float(point["normalized_value"]))
    biological_values = [float(statistics.median(values)) for _, values in sorted(by_bio_rep.items())]
    independent_n = len(biological_values)
    median_value = float(statistics.median(biological_values)) if biological_values else float(statistics.median([float(point["normalized_value"]) for point in points]))
    q1, q3 = _quantiles(biological_values)
    age_related = any(point["age_related"] for point in points)
    technical_n = sum(point["tech_rep"] is not None for point in points)
    summary_basis = "biological_replicate_medians" if independent_n else "technical_measurements_only"
    dose_sources = {_json_key(point["dose_source"]): point["dose_source"] for point in points}
    time_sources = {_json_key(point["time_source"]): point["time_source"] for point in points}
    return {
        "group_id": group_id,
        "candidate_id": candidate_id,
        "endpoint": endpoint,
        "normalized_unit": context.get("normalized_unit"),
        "context": dict(context),
        "n_measurements": len(points),
        "n_independent_biological": independent_n,
        "n_technical_measurements": technical_n,
        "biological_replicate_medians": biological_values,
        "median_value": median_value,
        "q1_value": q1,
        "q3_value": q3,
        "uncertainty_status": "descriptive_iqr" if independent_n >= 2 else "not_estimable_from_independent_replicates",
        "summary_basis": summary_basis,
        "age_related": age_related,
        "age_marker_fields": sorted({field for point in points for field in point["age_marker_fields"]}),
        "dose_source_values": [dose_sources[key] for key in sorted(dose_sources)],
        "time_source_values": [time_sources[key] for key in sorted(time_sources)],
        "raw_points": points,
    }


def _comparison_warnings(groups: list[dict[str, Any]]) -> list[dict[str, Any]]:
    families: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for group in groups:
        context = group["context"]
        family = {
            "endpoint": group["endpoint"],
            "normalized_unit": group["normalized_unit"],
            "dose": context.get("dose"),
            "time": context.get("time"),
        }
        families[_json_key(family)].append(group)
    warnings = []
    compare_fields = (
        "assay_type", "assay_id", "synthesis_batch", "condition_id", "condition_description",
        "receptor_material_id", "normalization_method", "cell_model", "control_type", "control_id",
        "control_value", "control_unit",
    )
    for family_groups in families.values():
        if len(family_groups) < 2:
            continue
        signatures = [{key: group["context"].get(key) for key in compare_fields} for group in family_groups]
        differing = [key for key in compare_fields if len({_json_key(signature.get(key)) for signature in signatures}) > 1]
        if differing:
            warnings.append({
                "endpoint": family_groups[0]["endpoint"],
                "normalized_unit": family_groups[0]["normalized_unit"],
                "dose": family_groups[0]["context"].get("dose"),
                "time": family_groups[0]["context"].get("time"),
                "candidate_ids": sorted({group["candidate_id"] for group in family_groups}),
                "group_ids": sorted(group["group_id"] for group in family_groups),
                "differing_context_fields": differing,
                "warning": "These records remain in separate groups and should not be pooled as directly comparable.",
            })
    return warnings


def _candidate_evidence(
    candidate_id: str,
    records: list[tuple[str, Mapping[str, Any], Mapping[str, Any]]],
    *,
    predicted_good: bool,
) -> dict[str, Any]:
    binding = [
        record_id for record_id, record, details in records
        if record.get("qc_status") == "passed"
        and record.get("endpoint") in _BINDING_ENDPOINTS
        and details.get("result_status") == "measured"
        and isinstance(record.get("normalized_value"), (int, float))
        and float(record["normalized_value"]) > 0
        and record.get("censoring") == "none"
    ]
    negative = [
        record_id for record_id, record, details in records
        if record.get("qc_status") == "passed" and details.get("result_status") == "negative"
    ]
    functional_rows = [
        (record_id, record, details) for record_id, record, details in records
        if record.get("endpoint") in _FUNCTIONAL_ENDPOINTS
    ]
    usable_functional = [
        record_id for record_id, record, details in functional_rows
        if record.get("qc_status") == "passed"
        and details.get("result_status") in {"measured", "negative"}
        and isinstance(record.get("normalized_value"), (int, float))
        and math.isfinite(float(record["normalized_value"]))
    ]
    labels: list[str] = []
    if predicted_good and negative:
        labels.append("predicted_good_but_experiment_negative")
    if binding and not usable_functional:
        labels.append("binding_without_usable_functional_data")
    if not functional_rows:
        labels.append("missing_functional_data")
    elif not usable_functional:
        labels.append("functional_data_present_but_unusable")
    return {
        "candidate_id": candidate_id,
        "predicted_good_input": predicted_good,
        "prediction_threshold_inferred": False,
        "qc_passed_binding_record_ids": binding,
        "qc_passed_negative_record_ids": negative,
        "functional_record_ids": [record_id for record_id, _, _ in functional_rows],
        "usable_functional_record_ids": usable_functional,
        "labels": labels,
    }


def analyze_experiment_store(
    store_path: str | Path,
    *,
    candidate_ids: Iterable[str] | None = None,
    predicted_good_candidates: Iterable[str] = (),
) -> dict[str, Any]:
    """Summarize QC-passed results without treating technical repeats as independent n."""
    resolved_path, store, input_hash = _read_store(store_path)
    measurement_entries = store["measurements"]
    groups: dict[str, dict[str, Any]] = {}
    excluded: list[dict[str, Any]] = []
    all_points: list[dict[str, Any]] = []
    status_counts: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    candidate_records: dict[str, list[tuple[str, Mapping[str, Any], Mapping[str, Any]]]] = defaultdict(list)

    for record_id, entry in sorted(measurement_entries.items()):
        if not isinstance(record_id, str) or not isinstance(entry, Mapping):
            raise _fail("Experiment store contains an invalid measurement entry.", "measurements", "Repair or restore the T22 store before analysis.")
        record = entry.get("measurement")
        details = entry.get("details")
        if not isinstance(record, Mapping) or not isinstance(details, Mapping):
            raise _fail(f"Measurement {record_id!r} has no record/details pair.", record_id, "Repair or restore the T22 store before analysis.")
        try:
            validate_record("measurement", record)
        except PeptideDataError as exc:
            raise _fail(f"Measurement {record_id!r} fails schema validation: {exc.message}", record_id, "Do not analyze a corrupted or incompatible experiment store.") from exc
        if record.get("record_id") != record_id:
            raise _fail(f"Measurement map key does not match record_id {record.get('record_id')!r}.", record_id, "Restore the stable record ID mapping in the T22 store.")
        candidate_id = record.get("candidate_id")
        candidate_records[candidate_id].append((record_id, record, details))
        endpoint = str(record.get("endpoint"))
        result_status = str(details.get("result_status", "unknown"))
        status_counts[endpoint][f"result:{result_status}"] += 1
        status_counts[endpoint][f"qc:{record.get('qc_status')}"] += 1

        if record.get("qc_status") != "passed":
            excluded.append(_excluded(record_id, record, details, entry, f"qc_status={record.get('qc_status')!r}; only passed records are summarized."))
            continue
        value = record.get("normalized_value")
        if result_status not in {"measured", "negative"} or value is None:
            excluded.append(_excluded(record_id, record, details, entry, f"result_status={result_status!r}; no exact numeric observation is summarized."))
            continue
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
            excluded.append(_excluded(record_id, record, details, entry, "normalized_value is not a finite numeric observation."))
            continue

        context = _context(details, record)
        context_key = _json_key(context)
        group_key = _json_key({"candidate_id": candidate_id, "endpoint": endpoint, "context": context})
        group_id = hashlib.sha256(group_key.encode("utf-8")).hexdigest()[:16]
        age, age_fields = _age_related(details)
        point = _point(record_id, record, details, entry, group_id, age_fields)
        all_points.append(point)
        if group_key not in groups:
            groups[group_key] = {
                "group_id": group_id,
                "candidate_id": candidate_id,
                "endpoint": endpoint,
                "context": context,
                "points": [],
            }
        groups[group_key]["points"].append(point)

    summaries = [
        _summarize_group(group["group_id"], group["candidate_id"], group["endpoint"], group["context"], group["points"])
        for _, group in sorted(groups.items())
    ]
    supplied_values = list(candidate_ids or ())
    if any(not isinstance(value, str) or not value for value in supplied_values):
        raise _fail("candidate_ids must contain non-empty strings.", "candidate_ids", "Pass stable candidate IDs from the project registry.")
    supplied_candidates = set(supplied_values)
    predicted_values = list(predicted_good_candidates)
    if any(not isinstance(value, str) or not value for value in predicted_values):
        raise _fail("predicted_good_candidates must contain non-empty strings.", "predicted_good_candidates", "Pass only candidate IDs that meet an explicitly defined upstream prediction criterion.")
    predicted_set = set(predicted_values)
    candidate_universe = supplied_candidates | set(candidate_records) | predicted_set
    evidence = [
        _candidate_evidence(
            candidate_id,
            candidate_records.get(candidate_id, []),
            predicted_good=candidate_id in predicted_set,
        )
        for candidate_id in sorted(candidate_universe)
    ]
    age_conditions_by_key: dict[str, dict[str, Any]] = {}
    for group in summaries:
        if group["age_related"]:
            item = {
                "group_id": group["group_id"],
                "candidate_id": group["candidate_id"],
                "endpoint": group["endpoint"],
                "condition_id": group["context"].get("condition_id"),
                "condition_description": group["context"].get("condition_description"),
                "marker_fields": group["age_marker_fields"],
            }
            age_conditions_by_key[_json_key(item)] = item
    for record in excluded:
        if record["age_related"]:
            item = {
                "group_id": None,
                "candidate_id": record["candidate_id"],
                "endpoint": record["endpoint"],
                "condition_id": record["condition_id"],
                "condition_description": record["condition_description"],
                "marker_fields": record["age_marker_fields"],
            }
            age_conditions_by_key[_json_key(item)] = item
    age_conditions = [age_conditions_by_key[key] for key in sorted(age_conditions_by_key)]
    return {
        "schema_version": 1,
        "project_id": store["project_id"],
        "round_id": store["round_id"],
        "store_file_name": resolved_path.name,
        "store_sha256": input_hash,
        "generated_at": _now(),
        "analysis_method": "descriptive_only; median of technical repeats within each bio_rep, then median and inclusive IQR across independent bio_rep medians",
        "input_measurement_count": len(measurement_entries),
        "summarized_measurement_count": len(all_points),
        "excluded_measurements": excluded,
        "status_counts_by_endpoint": {endpoint: dict(counts) for endpoint, counts in sorted(status_counts.items())},
        "summary_groups": summaries,
        "raw_points": all_points,
        "candidate_evidence": evidence,
        "condition_comparison_warnings": _comparison_warnings(summaries),
        "age_related_conditions": age_conditions,
        "statistical_tests": [],
        "statistical_note": "No inferential test was run. Small or inconsistent groups remain descriptive; no technical replicate is counted as independent n.",
    }


def _write_csv(path: Path, fieldnames: tuple[str, ...], rows: list[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp_path: str | None = None
    try:
        with tempfile.NamedTemporaryFile("w", encoding="utf-8-sig", newline="", suffix=".tmp", dir=path.parent, delete=False) as handle:
            temp_path = handle.name
            writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
            writer.writeheader()
            for row in rows:
                safe_row = {}
                for key, value in row.items():
                    if isinstance(value, str) and value.lstrip(" \t\r\n").startswith(("=", "+", "-", "@")):
                        safe_row[key] = "'" + value
                    elif isinstance(value, (dict, list, tuple)):
                        safe_row[key] = json.dumps(value, ensure_ascii=False, sort_keys=True, allow_nan=False)
                    else:
                        safe_row[key] = value
                writer.writerow(safe_row)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temp_path, path)
    except OSError as exc:
        raise _fail(f"Cannot write analysis CSV {path}: {exc}", "output_dir", "Choose a writable output directory and retry.") from exc
    finally:
        if temp_path and os.path.exists(temp_path):
            os.unlink(temp_path)


def plot_experiment_analysis(analysis: Mapping[str, Any], output_file: str | Path) -> Path:
    """Plot QC-passed raw observations and biological-replicate median/IQR by endpoint/unit."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise _fail("matplotlib is required to render experiment charts.", "matplotlib", "Install the peptide core requirements or request JSON/CSV exports only.", code="environment.missing_dependency") from exc

    groups = list(analysis.get("summary_groups", []))
    output = Path(output_file).expanduser().resolve(strict=False)
    output.parent.mkdir(parents=True, exist_ok=True)
    if not groups:
        figure, axis = plt.subplots(figsize=(8, 3.5), constrained_layout=True)
        axis.text(0.5, 0.5, "No QC-passed numeric observations", ha="center", va="center")
        axis.set_axis_off()
        figure.savefig(output, dpi=160)
        plt.close(figure)
        return output

    panels: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for group in groups:
        panels[(str(group["endpoint"]), str(group["normalized_unit"]))].append(group)
    panel_items = sorted(panels.items())
    figure, axes = plt.subplots(
        nrows=len(panel_items), ncols=1, figsize=(max(8, min(18, 0.75 * max(len(rows) for rows in panels.values()) + 4)), max(3.4, 3.3 * len(panel_items))),
        squeeze=False, constrained_layout=True,
    )
    for axis, ((endpoint, unit), panel_groups) in zip(axes[:, 0], panel_items):
        tick_labels = []
        for x_index, group in enumerate(panel_groups):
            points = group["raw_points"]
            values = [float(point["normalized_value"]) for point in points]
            jitter = [x_index + (index - (len(values) - 1) / 2) * 0.045 for index in range(len(values))]
            axis.scatter(jitter, values, color="#277da1", alpha=0.7, s=28, zorder=2, label="QC-passed raw measurement" if x_index == 0 else None)
            median = float(group["median_value"])
            q1 = group["q1_value"]
            q3 = group["q3_value"]
            if q1 is not None and q3 is not None:
                axis.errorbar(x_index, median, yerr=[[median - float(q1)], [float(q3) - median]], fmt="D", color="#f3722c", capsize=4, markersize=6, zorder=4, label="Median and biological-replicate IQR" if x_index == 0 else None)
            else:
                axis.scatter([x_index], [median], marker="D", color="#f3722c", s=42, zorder=4, label="Median; IQR not estimable" if x_index == 0 else None)
            context = group["context"]
            label = f"{group['candidate_id']}\n{context.get('condition_id') or 'condition n/a'}"
            if context.get("synthesis_batch"):
                label += f"\n{context['synthesis_batch']}"
            tick_labels.append(label)
        if endpoint == "kd" and all(value > 0 for group in panel_groups for value in (point["normalized_value"] for point in group["raw_points"])):
            axis.set_yscale("log")
        axis.set_xticks(range(len(tick_labels)), tick_labels, rotation=35, ha="right")
        axis.set_ylabel(unit)
        axis.set_title(f"{endpoint} | QC-passed observations; no inferential test")
        axis.grid(axis="y", alpha=0.2)
        if any(group["age_related"] for group in panel_groups):
            axis.text(0.99, 0.98, "AGEs-related condition present", transform=axis.transAxes, ha="right", va="top", color="#9b2226", fontsize=9)
        axis.legend(loc="best", fontsize=8)
    figure.savefig(output, dpi=160)
    plt.close(figure)
    return output


def write_experiment_analysis(
    store_path: str | Path,
    output_dir: str | Path,
    *,
    candidate_ids: Iterable[str] | None = None,
    predicted_good_candidates: Iterable[str] = (),
) -> dict[str, str]:
    """Write traceable JSON/CSV summaries and a raw-point chart without altering the T22 store."""
    analysis = analyze_experiment_store(
        store_path,
        candidate_ids=candidate_ids,
        predicted_good_candidates=predicted_good_candidates,
    )
    output = Path(output_dir).expanduser().resolve(strict=False)
    output.mkdir(parents=True, exist_ok=True)
    json_path = output / "experiment_analysis.json"
    summary_path = output / "experiment_summary.csv"
    excluded_path = output / "excluded_measurements.csv"
    chart_path = output / "experiment_analysis.png"
    atomic_write_json(json_path, analysis)
    summary_rows = []
    for group in analysis["summary_groups"]:
        context = group["context"]
        summary_rows.append({
            "group_id": group["group_id"],
            "candidate_id": group["candidate_id"],
            "endpoint": group["endpoint"],
            "normalized_unit": group["normalized_unit"],
            "n_independent_biological": group["n_independent_biological"],
            "n_technical_measurements": group["n_technical_measurements"],
            "n_measurements": group["n_measurements"],
            "median_value": group["median_value"],
            "q1_value": group["q1_value"],
            "q3_value": group["q3_value"],
            "uncertainty_status": group["uncertainty_status"],
            "summary_basis": group["summary_basis"],
            "condition_id": context.get("condition_id"),
            "condition_description": context.get("condition_description"),
            "synthesis_batch": context.get("synthesis_batch"),
            "assay_id": context.get("assay_id"),
            "dose": _json_key(context.get("dose")),
            "time": _json_key(context.get("time")),
            "control_type": context.get("control_type"),
            "control_id": context.get("control_id"),
            "age_related": group["age_related"],
        })
    _write_csv(summary_path, _CSV_FIELDS, summary_rows)
    excluded_rows = list(analysis["excluded_measurements"])
    exclusion_fields = (
        "record_id", "candidate_id", "endpoint", "result_status", "qc_status", "raw_value", "raw_unit",
        "normalized_value", "normalized_unit", "censoring", "reason", "qc_note", "synthesis_batch",
        "assay_id", "condition_id", "condition_description", "dose", "time", "control_type", "control_id",
        "age_related", "age_marker_fields", "source",
    )
    _write_csv(excluded_path, exclusion_fields, excluded_rows)
    plot_experiment_analysis(analysis, chart_path)
    return {
        "analysis_json": str(json_path),
        "summary_csv": str(summary_path),
        "excluded_csv": str(excluded_path),
        "chart_png": str(chart_path),
        "store_sha256": analysis["store_sha256"],
    }


__all__ = ["analyze_experiment_store", "plot_experiment_analysis", "write_experiment_analysis"]
