from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from peptide_design.assay_schema import MEASUREMENT_COLUMNS, SAMPLE_COLUMNS, example_measurement_rows, example_sample_row
from peptide_design.experiment_analysis import analyze_experiment_store, write_experiment_analysis
from peptide_design.experiments import import_assay_file


ROUND_ID = "round_analysis_test"
PROJECT_ID = "analysis_project"


def _write_csv(path: Path, columns: tuple[str, ...], rows: list[dict]) -> Path:
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    return path


def _sample(candidate_id: str, sample_id: str, batch: str) -> dict:
    row = example_sample_row()
    row.update(project_id=PROJECT_ID, round_id=ROUND_ID, candidate_id=candidate_id, sample_id=sample_id, synthesis_batch=batch)
    return row


def _kd(record_id: str, candidate_id: str, sample_id: str, batch: str, bio_rep: int, tech_rep: int, value: float) -> dict:
    row = example_measurement_rows()[0]
    row.update(
        project_id=PROJECT_ID,
        round_id=ROUND_ID,
        record_id=record_id,
        candidate_id=candidate_id,
        sample_id=sample_id,
        synthesis_batch=batch,
        assay_id="spr_run_shared",
        condition_id="spr_baseline",
        condition_description="same receptor and buffer condition",
        bio_rep=bio_rep,
        tech_rep=tech_rep,
        raw_value=value,
        raw_unit="nM",
        dose_value=10.0,
        dose_unit="nM",
        time_value=24.0,
        time_unit="h",
    )
    return row


def _make_store(tmp_path: Path) -> Path:
    candidate_rounds = {"pep_A": ROUND_ID, "pep_B": ROUND_ID}
    samples = [
        _sample("pep_A", "sample_A", "batch_A"),
        _sample("pep_B", "sample_B", "batch_B"),
    ]
    sample_file = _write_csv(tmp_path / "samples.csv", SAMPLE_COLUMNS, samples)
    store = tmp_path / "store"
    imported_samples = import_assay_file(
        sample_file, store, kind="sample", project_id=PROJECT_ID, round_id=ROUND_ID,
        candidate_rounds=candidate_rounds,
    )
    assert imported_samples.status == "complete"

    row_1 = _kd("kd_A_bio1_tech1", "pep_A", "sample_A", "batch_A", 1, 1, 4.0)
    row_2 = _kd("kd_A_bio1_tech2", "pep_A", "sample_A", "batch_A", 1, 2, 6.0)
    row_2.update(dose_value=0.01, dose_unit="uM", time_value=1440.0, time_unit="min")
    rows = [
        row_1,
        row_2,
        _kd("kd_A_bio2_tech1", "pep_A", "sample_A", "batch_A", 2, 1, 10.0),
        _kd("kd_B_bio1_tech1", "pep_B", "sample_B", "batch_B", 1, 1, 7.0),
    ]
    fak = example_measurement_rows()[1]
    fak.update(
        project_id=PROJECT_ID,
        round_id=ROUND_ID,
        record_id="fak_A_negative",
        candidate_id="pep_A",
        sample_id="sample_A",
        synthesis_batch="batch_A",
        assay_id="fak_run_AGEs",
        condition_id="fak_AGEs_condition",
        condition_description="AGEs with VEGF stimulation",
        result_status="negative",
        raw_value=0.4,
        raw_unit="ratio",
        bio_rep=1,
        tech_rep=1,
    )
    rows.append(fak)

    missing_fak = example_measurement_rows()[1]
    missing_fak.update(
        project_id=PROJECT_ID,
        round_id=ROUND_ID,
        record_id="fak_B_missing",
        candidate_id="pep_B",
        sample_id="sample_B",
        synthesis_batch="batch_B",
        assay_id="fak_run_AGEs",
        condition_id="fak_AGEs_condition",
        condition_description="AGEs with VEGF stimulation",
        result_status="missing",
        raw_value=None,
        raw_unit="ratio",
        censoring="none",
        qc_status="pending",
        qc_note="Functional assay not completed.",
        bio_rep=1,
        tech_rep=1,
    )
    rows.append(missing_fak)

    failed_fak = dict(missing_fak)
    failed_fak.update(
        record_id="fak_A_failed",
        candidate_id="pep_A",
        sample_id="sample_A",
        synthesis_batch="batch_A",
        result_status="failed",
        qc_status="failed",
        qc_note='=HYPERLINK("https://example.invalid","error")',
    )
    rows.append(failed_fak)

    measurement_file = _write_csv(tmp_path / "measurements.csv", MEASUREMENT_COLUMNS, rows)
    imported_measurements = import_assay_file(
        measurement_file, store, kind="measurement", project_id=PROJECT_ID, round_id=ROUND_ID,
        candidate_rounds=candidate_rounds,
    )
    assert imported_measurements.status == "complete"
    return store


def test_analysis_keeps_technical_repeats_nested_and_reports_exclusions_and_evidence(tmp_path: Path) -> None:
    store = _make_store(tmp_path)
    analysis = analyze_experiment_store(
        store,
        candidate_ids=["pep_A", "pep_B", "pep_C"],
        predicted_good_candidates=["pep_A"],
    )

    assert analysis["input_measurement_count"] == 7
    assert analysis["summarized_measurement_count"] == 5
    assert {row["record_id"] for row in analysis["excluded_measurements"]} == {"fak_B_missing", "fak_A_failed"}
    kd_a = next(group for group in analysis["summary_groups"] if group["candidate_id"] == "pep_A" and group["endpoint"] == "kd")
    assert kd_a["n_measurements"] == 3
    assert kd_a["n_technical_measurements"] == 3
    assert kd_a["n_independent_biological"] == 2
    assert kd_a["biological_replicate_medians"] == pytest.approx([5e-9, 1e-8])
    assert kd_a["median_value"] == pytest.approx(7.5e-9)
    assert kd_a["q1_value"] == pytest.approx(6.25e-9)
    assert kd_a["q3_value"] == pytest.approx(8.75e-9)
    assert kd_a["uncertainty_status"] == "descriptive_iqr"
    assert kd_a["context"]["dose"] == {"value": 1e-8, "unit": "M"}
    assert kd_a["context"]["time"] == {"value": 86400.0, "unit": "s"}
    assert len(kd_a["dose_source_values"]) == 2
    assert len(kd_a["time_source_values"]) == 2

    evidence = {row["candidate_id"]: row for row in analysis["candidate_evidence"]}
    assert "predicted_good_but_experiment_negative" in evidence["pep_A"]["labels"]
    assert "binding_without_usable_functional_data" in evidence["pep_B"]["labels"]
    assert "functional_data_present_but_unusable" in evidence["pep_B"]["labels"]
    assert "missing_functional_data" in evidence["pep_C"]["labels"]
    assert evidence["pep_A"]["prediction_threshold_inferred"] is False

    assert analysis["age_related_conditions"]
    assert any(warning["endpoint"] == "kd" and "synthesis_batch" in warning["differing_context_fields"] for warning in analysis["condition_comparison_warnings"])
    assert analysis["statistical_tests"] == []


def test_outputs_include_summary_exclusion_files_and_chart_with_source_hash(tmp_path: Path) -> None:
    store = _make_store(tmp_path)
    before = json.loads((store / "peptide_experiment_store.json").read_text(encoding="utf-8"))
    output = tmp_path / "analysis"
    artifacts = write_experiment_analysis(
        store,
        output,
        candidate_ids=["pep_A", "pep_B", "pep_C"],
        predicted_good_candidates=["pep_A"],
    )
    assert all(Path(value).is_file() for key, value in artifacts.items() if key != "store_sha256")
    assert Path(artifacts["chart_png"]).stat().st_size > 1000
    result = json.loads(Path(artifacts["analysis_json"]).read_text(encoding="utf-8"))
    after = json.loads((store / "peptide_experiment_store.json").read_text(encoding="utf-8"))
    assert result["store_sha256"] == artifacts["store_sha256"]
    assert before == after
    with Path(artifacts["summary_csv"]).open(encoding="utf-8-sig", newline="") as handle:
        summary = list(csv.DictReader(handle))
    assert summary
    assert any(row["n_independent_biological"] == "2" for row in summary)
    with Path(artifacts["excluded_csv"]).open(encoding="utf-8-sig", newline="") as handle:
        excluded = list(csv.DictReader(handle))
    assert {row["record_id"] for row in excluded} == {"fak_B_missing", "fak_A_failed"}
    assert next(row for row in excluded if row["record_id"] == "fak_A_failed")["qc_note"].startswith("'=")
