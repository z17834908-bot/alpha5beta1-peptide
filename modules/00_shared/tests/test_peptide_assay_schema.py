from __future__ import annotations

import csv
from pathlib import Path

import pytest
from openpyxl import load_workbook

from peptide_design.assay_schema import (
    MEASUREMENT_COLUMNS,
    MEASUREMENT_FIELDS,
    SAMPLE_COLUMNS,
    SAMPLE_FIELDS,
    TEST_ONLY_MARKER,
    example_measurement_rows,
    example_sample_row,
    validate_assay_row,
)
from peptide_design.schemas import PeptideDataError


ROOT = Path(__file__).resolve().parents[1]
TEMPLATES = ROOT / "templates"


def test_field_contracts_have_unique_columns_and_valid_test_examples() -> None:
    assert len(SAMPLE_COLUMNS) == len(set(SAMPLE_COLUMNS))
    assert len(MEASUREMENT_COLUMNS) == len(set(MEASUREMENT_COLUMNS))
    assert all(field.name for field in SAMPLE_FIELDS + MEASUREMENT_FIELDS)
    validate_assay_row("sample", example_sample_row())
    rows = example_measurement_rows()
    assert len(rows) >= 3
    assert all(row["notes"] == TEST_ONLY_MARKER for row in rows)
    for row in rows:
        validate_assay_row("measurement", row)


def test_sample_mass_and_purity_are_checked() -> None:
    row = example_sample_row()
    row["purity_percent"] = 101
    with pytest.raises(PeptideDataError, match="between 0 and 100"):
        validate_assay_row("sample", row)

    row = example_sample_row()
    row["mass_observed_da"] = None
    with pytest.raises(PeptideDataError, match="both expected and observed masses"):
        validate_assay_row("sample", row)


def test_result_statuses_keep_negative_non_detection_and_missing_distinct() -> None:
    row = example_measurement_rows()[0]
    row["result_status"] = "negative"
    row["raw_value"] = 0.02
    assert validate_assay_row("measurement", row)["raw_value"] == 0.02

    row["result_status"] = "not_detected"
    row["raw_value"] = None
    row["censoring"] = "not_detected"
    row["upper_limit"] = 0.1
    assert validate_assay_row("measurement", row)["raw_value"] is None

    row["result_status"] = "missing"
    row["censoring"] = "none"
    row["upper_limit"] = 1000.0
    row["qc_status"] = "pending"
    assert validate_assay_row("measurement", row)["result_status"] == "missing"

    row["result_status"] = "not_detected"
    row["raw_value"] = 0
    with pytest.raises(PeptideDataError, match="Not-detected"):
        validate_assay_row("measurement", row)


def test_assay_specific_fields_and_replicate_identity_are_required() -> None:
    row = example_measurement_rows()[1]
    row["normalization_method"] = None
    with pytest.raises(PeptideDataError, match="p-FAK rows are missing"):
        validate_assay_row("measurement", row)

    row = example_measurement_rows()[0]
    row["receptor_material_id"] = None
    with pytest.raises(PeptideDataError, match="SPR rows require"):
        validate_assay_row("measurement", row)

    row = example_measurement_rows()[2]
    row["bio_rep"] = None
    row["tech_rep"] = None
    with pytest.raises(PeptideDataError, match="At least one"):
        validate_assay_row("measurement", row)


def test_invalid_status_units_numbers_and_columns_are_rejected() -> None:
    row = example_measurement_rows()[0]
    row["result_status"] = "negative-ish"
    with pytest.raises(PeptideDataError, match="Unknown result_status"):
        validate_assay_row("measurement", row)

    row = example_measurement_rows()[0]
    row["raw_value"] = float("nan")
    with pytest.raises(PeptideDataError, match="finite number"):
        validate_assay_row("measurement", row)

    row = example_measurement_rows()[0]
    row["unmapped_column"] = "x"
    with pytest.raises(PeptideDataError, match="Unknown measurement columns"):
        validate_assay_row("measurement", row)


def test_blank_csv_and_excel_templates_are_empty_and_readable() -> None:
    with (TEMPLATES / "peptide_assay_template_samples.csv").open(encoding="utf-8-sig", newline="") as handle:
        sample_rows = list(csv.reader(handle))
    with (TEMPLATES / "peptide_assay_template_measurements.csv").open(encoding="utf-8-sig", newline="") as handle:
        measurement_rows = list(csv.reader(handle))
    assert sample_rows == [list(SAMPLE_COLUMNS)]
    assert measurement_rows == [list(MEASUREMENT_COLUMNS)]

    workbook = load_workbook(TEMPLATES / "peptide_assay_template.xlsx", data_only=False)
    assert workbook.sheetnames == ["阅读说明", "样品登记", "实验记录", "字段指南", "状态说明"]
    samples = workbook["样品登记"]
    measurements = workbook["实验记录"]
    assert tuple(samples.cell(2, column).value for column in range(1, len(SAMPLE_COLUMNS) + 1)) == SAMPLE_COLUMNS
    assert tuple(measurements.cell(2, column).value for column in range(1, len(MEASUREMENT_COLUMNS) + 1)) == MEASUREMENT_COLUMNS
    assert all(samples.cell(3, column).value is None for column in range(1, len(SAMPLE_COLUMNS) + 1))
    assert all(measurements.cell(3, column).value is None for column in range(1, len(MEASUREMENT_COLUMNS) + 1))
    assert all(cell.data_type != "f" for sheet in workbook for row in sheet.iter_rows() for cell in row)
    assert any(rule.type == "list" for rule in measurements.data_validations.dataValidation)


def test_test_only_examples_are_labeled_in_every_record() -> None:
    with (TEMPLATES / "peptide_assay_example_TEST_ONLY_samples.csv").open(encoding="utf-8-sig", newline="") as handle:
        samples = list(csv.DictReader(handle))
    with (TEMPLATES / "peptide_assay_example_TEST_ONLY_measurements.csv").open(encoding="utf-8-sig", newline="") as handle:
        measurements = list(csv.DictReader(handle))
    assert samples and all(TEST_ONLY_MARKER in row["notes"] for row in samples)
    assert len(measurements) >= 3 and all(TEST_ONLY_MARKER in row["notes"] for row in measurements)

    workbook = load_workbook(TEMPLATES / "peptide_assay_example_TEST_ONLY.xlsx", data_only=False)
    assert workbook.properties.subject == TEST_ONLY_MARKER
    assert TEST_ONLY_MARKER in workbook["阅读说明"]["A1"].value
    assert TEST_ONLY_MARKER in workbook["样品登记"]["N3"].value
    notes_column = MEASUREMENT_COLUMNS.index("notes") + 1
    assert all(
        TEST_ONLY_MARKER in workbook["实验记录"].cell(row, notes_column).value
        for row in range(3, 6)
    )
