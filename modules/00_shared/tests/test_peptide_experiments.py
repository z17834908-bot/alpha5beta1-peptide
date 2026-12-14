from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

from openpyxl import Workbook
import pytest

from peptide_design.assay_schema import (
    MEASUREMENT_COLUMNS,
    SAMPLE_COLUMNS,
    example_measurement_rows,
    example_sample_row,
)
from peptide_design.experiments import (
    STORE_FILENAME,
    import_assay_file,
    preview_assay_import,
)


PROJECT_ID = "demo_project"
ROUND_ID = "round_test"
CANDIDATE_ROUNDS = {"pep_test_001": ROUND_ID}


def _sample(sample_id: str = "sample_test_001", batch: str = "synth_test_001") -> dict:
    row = example_sample_row()
    row["sample_id"] = sample_id
    row["synthesis_batch"] = batch
    return row


def _measurement(record_id: str, *, raw_value: float | None = 5.0, raw_unit: str = "nM") -> dict:
    row = example_measurement_rows()[0]
    row["record_id"] = record_id
    row["raw_value"] = raw_value
    row["raw_unit"] = raw_unit
    return row


def _write_csv(path: Path, columns: tuple[str, ...], rows: list[dict]) -> Path:
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    return path


def _import(source: Path, store: Path, kind: str, **kwargs):
    return import_assay_file(
        source,
        store,
        kind=kind,
        project_id=PROJECT_ID,
        round_id=ROUND_ID,
        candidate_rounds=CANDIDATE_ROUNDS,
        **kwargs,
    )


def test_preview_and_import_convert_concentrations_preserve_raw_and_copy_source(tmp_path: Path) -> None:
    sample_file = _write_csv(tmp_path / "samples.csv", SAMPLE_COLUMNS, [_sample()])
    measurements = [
        _measurement("kd_nM", raw_value=4.0, raw_unit="nM"),
        _measurement("kd_micro", raw_value=0.02, raw_unit="µM"),
    ]
    measurements[1]["tech_rep"] = 2
    measurement_file = _write_csv(tmp_path / "measurements.csv", MEASUREMENT_COLUMNS, measurements)
    store = tmp_path / "store"

    preview = preview_assay_import(measurement_file, "measurement")
    assert preview["source_sha256"] == hashlib.sha256(measurement_file.read_bytes()).hexdigest()
    assert preview["tables"]["measurement"]["raw_units"] == ["nM", "µM"]
    assert preview["tables"]["measurement"]["missing_required_fields"] == []
    assert preview["tables"]["measurement"]["unit_mapping_preview"] == [
        {
            "endpoint": "kd",
            "raw_unit": "nM",
            "normalized_unit": "M",
            "factor_to_normalized": 1e-9,
            "compatible": True,
        },
        {
            "endpoint": "kd",
            "raw_unit": "µM",
            "normalized_unit": "M",
            "factor_to_normalized": 1e-6,
            "compatible": True,
        },
    ]

    sample_result = _import(sample_file, store, "sample")
    result = _import(measurement_file, store, "measurement")
    assert sample_result.status == result.status == "complete"
    saved = json.loads((store / STORE_FILENAME).read_text(encoding="utf-8"))
    assert saved["measurements"]["kd_nM"]["measurement"]["normalized_value"] == 4e-9
    assert saved["measurements"]["kd_micro"]["measurement"]["normalized_value"] == 2e-8
    assert saved["measurements"]["kd_micro"]["measurement"]["raw_unit"] == "µM"
    assert saved["measurements"]["kd_micro"]["details"]["raw_value"] == 0.02
    copied = store / result.source_copy
    assert copied.read_bytes() == measurement_file.read_bytes()


def test_duplicate_import_is_idempotent_and_changed_record_is_audited(tmp_path: Path) -> None:
    store = tmp_path / "store"
    sample_file = _write_csv(tmp_path / "samples.csv", SAMPLE_COLUMNS, [_sample()])
    _import(sample_file, store, "sample")
    row = _measurement("stable_record")
    first_file = _write_csv(tmp_path / "m1.csv", MEASUREMENT_COLUMNS, [row])
    first = _import(first_file, store, "measurement")
    again = _import(first_file, store, "measurement")
    assert first.status == "complete"
    assert again.status == "unchanged"
    assert again.unchanged_count == 1
    assert json.loads((store / STORE_FILENAME).read_text(encoding="utf-8"))["audit"] == []

    row["raw_value"] = 8.0
    revised_file = _write_csv(tmp_path / "m2.csv", MEASUREMENT_COLUMNS, [row])
    revised = _import(revised_file, store, "measurement")
    saved = json.loads((store / STORE_FILENAME).read_text(encoding="utf-8"))
    assert revised.status == "complete"
    assert len(saved["audit"]) == 1
    assert saved["audit"][0]["before"]["measurement"]["raw_value"] == 5.0
    assert saved["audit"][0]["after"]["measurement"]["raw_value"] == 8.0
    assert {path.name for path in (store / "raw_imports").glob("*/*.csv")} == {"samples.csv", "m1.csv", "m2.csv"}


def test_same_candidate_can_have_separate_samples_and_batches(tmp_path: Path) -> None:
    store = tmp_path / "store"
    samples = [
        _sample("sample_batch_1", "batch_1"),
        _sample("sample_batch_2", "batch_2"),
    ]
    sample_file = _write_csv(tmp_path / "samples.csv", SAMPLE_COLUMNS, samples)
    sample_result = _import(sample_file, store, "sample")
    measurements = []
    for index, (sample_id, batch) in enumerate((("sample_batch_1", "batch_1"), ("sample_batch_2", "batch_2")), start=1):
        row = _measurement(f"batch_record_{index}")
        row["sample_id"] = sample_id
        row["synthesis_batch"] = batch
        row["tech_rep"] = index
        measurements.append(row)
    measurement_file = _write_csv(tmp_path / "measurements.csv", MEASUREMENT_COLUMNS, measurements)
    result = _import(measurement_file, store, "measurement")
    saved = json.loads((store / STORE_FILENAME).read_text(encoding="utf-8"))
    assert sample_result.accepted_count == 2
    assert result.accepted_count == 2
    assert len(saved["samples"]) == len(saved["measurements"]) == 2
    assert {value["measurement"]["synthesis_batch"] for value in saved["measurements"].values()} == {"batch_1", "batch_2"}


def test_bad_unit_negative_kd_unknown_candidate_and_wrong_round_are_row_errors(tmp_path: Path) -> None:
    store = tmp_path / "store"
    sample_file = _write_csv(tmp_path / "samples.csv", SAMPLE_COLUMNS, [_sample()])
    _import(sample_file, store, "sample")

    bad_unit = _write_csv(tmp_path / "bad_unit.csv", MEASUREMENT_COLUMNS, [_measurement("bad_unit", raw_unit="fM")])
    unit_result = _import(bad_unit, store, "measurement")
    assert unit_result.status == "failed"
    assert unit_result.issues[0].field == "raw_unit"
    assert unit_result.issues[0].row_number == 2

    negative = _write_csv(tmp_path / "negative.csv", MEASUREMENT_COLUMNS, [_measurement("negative_kd", raw_value=-1.0)])
    negative_result = _import(negative, store, "measurement")
    assert negative_result.issues[0].field == "raw_value"
    assert "negative" in negative_result.issues[0].reason.lower()

    unknown = _measurement("unknown_candidate")
    unknown["candidate_id"] = "not_registered"
    unknown_file = _write_csv(tmp_path / "unknown.csv", MEASUREMENT_COLUMNS, [unknown])
    unknown_result = _import(unknown_file, store, "measurement")
    assert unknown_result.issues[0].field == "candidate_id"

    wrong_round = _measurement("wrong_round")
    wrong_round["round_id"] = "round_other"
    wrong_file = _write_csv(tmp_path / "wrong_round.csv", MEASUREMENT_COLUMNS, [wrong_round])
    wrong_result = _import(wrong_file, store, "measurement")
    assert wrong_result.issues[0].field == "round_id"

    incompatible = _measurement("incompatible_endpoint", raw_unit="nM")
    incompatible["endpoint"] = "p_fak_ratio"
    incompatible_file = _write_csv(tmp_path / "incompatible.csv", MEASUREMENT_COLUMNS, [incompatible])
    incompatible_result = _import(incompatible_file, store, "measurement")
    assert incompatible_result.issues[0].field == "endpoint"


def test_censoring_and_missing_values_never_become_zero_kd(tmp_path: Path) -> None:
    store = tmp_path / "store"
    sample_file = _write_csv(tmp_path / "samples.csv", SAMPLE_COLUMNS, [_sample()])
    _import(sample_file, store, "sample")

    not_detected = _measurement("not_detected", raw_value=None)
    not_detected.update(result_status="not_detected", censoring="not_detected", upper_limit=0.1)
    below = _measurement("below", raw_value=None)
    below.update(result_status="below_detection", censoring="less_than", upper_limit=0.2)
    missing = _measurement("missing", raw_value=None)
    missing.update(result_status="missing", censoring="none", qc_status="pending")
    negative_response = _measurement("negative_response", raw_value=-0.25, raw_unit="RU")
    negative_response.update(endpoint="spr_response", result_status="negative", lower_limit=-1.0, upper_limit=1.0)
    rows = [not_detected, below, missing, negative_response]
    for index, row in enumerate(rows, start=1):
        row["tech_rep"] = index
    measurement_file = _write_csv(tmp_path / "statuses.csv", MEASUREMENT_COLUMNS, rows)
    result = _import(measurement_file, store, "measurement")
    saved = json.loads((store / STORE_FILENAME).read_text(encoding="utf-8"))
    assert result.status == "complete"
    for record_id in ("not_detected", "below", "missing"):
        assert saved["measurements"][record_id]["measurement"]["raw_value"] is None
        assert saved["measurements"][record_id]["measurement"]["normalized_value"] is None
    assert saved["measurements"]["not_detected"]["details"]["normalized_upper_limit"] == pytest.approx(1e-10)
    assert saved["measurements"]["below"]["measurement"]["censoring"] == "less_than"
    assert saved["measurements"]["negative_response"]["measurement"]["raw_value"] == -0.25
    assert saved["measurements"]["negative_response"]["measurement"]["normalized_value"] == -0.25
    assert saved["measurements"]["negative_response"]["details"]["result_status"] == "negative"


def test_xlsx_bundle_reads_template_header_rows_and_partially_accepts_bad_rows(tmp_path: Path) -> None:
    source = tmp_path / "bundle.xlsx"
    workbook = Workbook()
    sample_sheet = workbook.active
    sample_sheet.title = "样品登记"
    sample_sheet.append([f"字段{i}" for i in range(len(SAMPLE_COLUMNS))])
    sample_sheet.append(list(SAMPLE_COLUMNS))
    sample_sheet.append([_sample()[column] for column in SAMPLE_COLUMNS])
    measurement_sheet = workbook.create_sheet("实验记录")
    measurement_sheet.append([f"字段{i}" for i in range(len(MEASUREMENT_COLUMNS))])
    measurement_sheet.append(list(MEASUREMENT_COLUMNS))
    valid = _measurement("bundle_good")
    invalid = _measurement("bundle_bad")
    invalid["raw_unit"] = "nMolar"
    measurement_sheet.append([valid.get(column) for column in MEASUREMENT_COLUMNS])
    measurement_sheet.append([invalid.get(column) for column in MEASUREMENT_COLUMNS])
    workbook.save(source)

    preview = preview_assay_import(source, "bundle")
    assert preview["tables"]["measurement"]["raw_units"] == ["nM", "nMolar"]
    result = _import(source, tmp_path / "store", "bundle")
    assert result.status == "partial"
    assert result.accepted_count == 2  # sample plus one measurement
    assert result.rejected_count == 1
    assert result.issues[0].row_number == 4
    saved = json.loads((tmp_path / "store" / STORE_FILENAME).read_text(encoding="utf-8"))
    assert "bundle_good" in saved["measurements"]
    assert "bundle_bad" not in saved["measurements"]
