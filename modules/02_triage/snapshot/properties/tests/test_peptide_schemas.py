import math

import pytest

from peptide_design.schemas import (
    PeptideDataError,
    dump_json,
    migrate_record,
    validate_config,
    validate_record,
    validate_relative_path,
    validate_unique_ids,
)


def _candidate() -> dict:
    return {
        "schema_version": 1,
        "candidate_id": "pep_0123456789abcdef",
        "sequence": "ACDE",
        "canonical_smiles": None,
        "chemical_form": "linear_standard_l_aa",
        "length_aa": 4,
        "identity_hash": "a" * 64,
        "created_round": "round_001",
        "parent_ids": [],
    }


def _config() -> dict:
    return {
        "schema_version": 1,
        "project_mode": "method_demo",
        "target_file": "targets/reference/target.json",
        "seed": 42,
        "generation": {
            "backend": "pepmlm",
            "model_dir": "models/PepMLM-650M",
            "target_candidates": 300,
            "length_aa": [10, 20],
            "max_attempts": 3000,
            "batch_size": 1,
        },
        "optimization": {"backend": "peptune", "mode": "capability_checked"},
        "selection": {
            "property_evaluation_limit": 100,
            "structure_candidate_limit": 10,
            "reserve_candidate_limit": 5,
            "experiment_candidate_limit": 3,
        },
        "compute_budget": {
            "max_gpu_hours": None,
            "max_cpu_hours": None,
            "max_cost": None,
            "currency": "CNY",
        },
        "structure": {
            "backend": "colabfold",
            "model_type": "alphafold2_multimer_v3",
            "params_dir": "models/AlphaFold/params",
            "execution": "external",
        },
        "iteration": {
            "default_strategy": "rules",
            "enable_unvalidated_learning": False,
        },
        "output_dir": "peptide_runs/demo",
    }


def test_valid_candidate_and_config() -> None:
    assert validate_record("candidate", _candidate()) == _candidate()
    assert validate_config(_config()) == _config()


def test_valid_v1_records_cover_all_schema_definitions() -> None:
    source = {
        "schema_version": 1,
        "source_type": "fasta",
        "source_id": "P08648",
        "uri": "https://example.invalid/P08648.fasta",
        "file_sha256": "a" * 64,
        "accessed_at": "2026-09-27T10:00:00+08:00",
        "note": None,
    }
    records = {
        "project": {
            "schema_version": 1,
            "project_id": "project_demo",
            "project_mode": "method_demo",
            "title": "Public method example",
            "created_at": "2026-09-27T10:00:00+08:00",
            "target_version": "target_v1",
        },
        "target": {
            "schema_version": 1,
            "target_id": "target_a5b1",
            "target_version": "target_v1",
            "species": "Homo sapiens",
            "accessions": ["P08648", "P05556"],
            "constructs": [
                {
                    "schema_version": 1,
                    "construct_id": "alpha5_construct",
                    "accession": "P08648",
                    "sequence_sha256": "a" * 64,
                    "sequence_length": 100,
                    "species": "Homo sapiens",
                    "note": None,
                }
            ],
            "chain_roles": [
                {
                    "schema_version": 1,
                    "chain_id": "A",
                    "role": "alpha5",
                    "construct_id": "alpha5_construct",
                    "sequence_sha256": "a" * 64,
                    "note": None,
                }
            ],
            "sequence_hashes": {"P08648": "a" * 64},
            "structure_sources": [source],
            "residue_map_path": "targets/target_v1/residue_map.csv",
            "design_region": [
                {
                    "schema_version": 1,
                    "chain_id": "A",
                    "start_residue": 10,
                    "end_residue": 30,
                    "numbering_scheme": "construct_sequence",
                    "evidence_id": "evidence_001",
                }
            ],
            "input_status": "ready",
            "evidence": [
                {
                    "schema_version": 1,
                    "claim": "Reference sequence source",
                    "source": source,
                    "grade": "direct",
                    "note": None,
                }
            ],
        },
        "candidate_source": {
            "schema_version": 1,
            "source_id": "source_001",
            "candidate_id": "pep_0123456789abcdef",
            "source_type": "fasta",
            "source_uri": "https://example.invalid/candidates.fasta",
            "source_sha256": "c" * 64,
            "record_sha256": "d" * 64,
            "record_locator": "record:1;id:pep_001",
            "display_name": "display only",
            "original_sequence": "ACDE",
        },
        "generation_event": {
            "schema_version": 1,
            "event_id": "event_001",
            "candidate_id": "pep_0123456789abcdef",
            "generator": "pepmlm",
            "source_revision": "test-revision",
            "weights_sha256": "b" * 64,
            "target_version": "target_v1",
            "seed": 42,
            "parameters": {"length": 4},
            "parent_ids": [],
            "raw_output": {"sequence": "ACDE"},
            "native_score": -2.0,
            "native_score_name": "conditional_log_probability",
            "score_semantics": "generator_native",
        },
        "property_score": {
            "schema_version": 1,
            "candidate_id": "pep_0123456789abcdef",
            "metric": "molecular_weight",
            "value": 450.0,
            "unit": "Da",
            "direction": "informational",
            "method": "rdkit",
            "method_version": "2025.3.6",
            "evidence_type": "computed",
            "status": "ok",
            "reason": None,
        },
        "structure_result": {
            "schema_version": 1,
            "candidate_id": "pep_0123456789abcdef",
            "target_hash": "a" * 64,
            "chain_map": {"A": "alpha5", "B": "beta1", "C": "peptide"},
            "model_type": "alphafold2_multimer_v3",
            "model_version": "2.3.20",
            "seed": 42,
            "config_hash": "b" * 64,
            "structure_path": "structures/pep_0123456789abcdef/model.pdb",
            "score_path": "structures/pep_0123456789abcdef/scores.json",
            "status": "completed",
            "evidence_type": "predicted",
            "reason": None,
        },
        "iteration_decision": {
            "schema_version": 1,
            "source_round": "round_001",
            "destination_round": "round_002",
            "eligible_records": ["measurement_001"],
            "strategy": "rules",
            "reason": "Measured outcomes inform constrained variants.",
            "constraints_changed": {"max_hydrophobic_fraction": 0.4},
            "parent_selection": ["pep_0123456789abcdef"],
            "validation_status": "test_only",
        },
        "artifact": {
            "schema_version": 1,
            "artifact_id": "artifact_001",
            "relative_path": "rounds/round_001/candidates/candidates.jsonl",
            "sha256": "c" * 64,
            "size_bytes": 10,
            "kind": "candidate_table",
            "producing_task": "T10",
            "created_at": "2026-09-27T10:00:00+08:00",
        },
    }

    for record_type, record in records.items():
        assert validate_record(record_type, record) == record


def test_missing_required_candidate_field_has_structured_error() -> None:
    record = _candidate()
    del record["candidate_id"]

    with pytest.raises(PeptideDataError) as caught:
        validate_record("candidate", record)

    error = caught.value.to_record()
    assert error["error_code"] == "input.invalid"
    assert "candidate_id" in error["message"]
    assert error["retryable"] is False
    assert error["next_action"]
    assert validate_record("error", error) == error


def test_unknown_schema_version_requires_explicit_migration() -> None:
    record = _candidate()
    record["schema_version"] = 2

    with pytest.raises(PeptideDataError) as caught:
        validate_record("candidate", record)
    assert caught.value.error_code == "schema.unsupported_version"

    with pytest.raises(PeptideDataError) as caught:
        migrate_record(record, record_type="candidate", from_version=2)
    assert caught.value.error_code == "schema.unsupported_version"


def test_property_score_rejects_unknown_unit() -> None:
    score = {
        "schema_version": 1,
        "candidate_id": "pep_0123456789abcdef",
        "metric": "molecular_weight",
        "value": 450.0,
        "unit": "furlong",
        "direction": "informational",
        "method": "rdkit",
        "method_version": "2025.3.6",
        "evidence_type": "computed",
        "status": "ok",
        "reason": None,
    }

    with pytest.raises(PeptideDataError) as caught:
        validate_record("property_score", score)
    assert caught.value.error_code == "input.invalid"
    assert "unit" in caught.value.message


def test_kd_normalized_unit_is_molar() -> None:
    measurement = {
        "schema_version": 1,
        "record_id": "measurement_001",
        "candidate_id": "pep_0123456789abcdef",
        "sample_id": "sample_001",
        "synthesis_batch": "batch_001",
        "assay_id": "spr_001",
        "endpoint": "kd",
        "raw_value": 10.0,
        "raw_unit": "nM",
        "normalized_value": 1e-8,
        "normalized_unit": "M",
        "censoring": "none",
        "condition_id": "condition_001",
        "bio_rep": 1,
        "tech_rep": 1,
        "raw_file": "experiments/raw/import_001/spr.csv",
        "qc_status": "passed",
    }
    assert validate_record("measurement", measurement) == measurement

    measurement["normalized_unit"] = "nM"
    with pytest.raises(PeptideDataError) as caught:
        validate_record("measurement", measurement)
    assert caught.value.error_code == "input.invalid"
    assert "normalized_unit" in caught.value.message


def test_duplicate_identity_is_reported() -> None:
    record = _candidate()
    with pytest.raises(PeptideDataError) as caught:
        validate_unique_ids([record, dict(record)], id_field="candidate_id")
    assert caught.value.error_code == "input.invalid"
    assert caught.value.field_or_candidate == record["candidate_id"]


@pytest.mark.parametrize("value", [math.nan, math.inf, -math.inf])
def test_json_serialization_rejects_non_finite_values(value: float) -> None:
    with pytest.raises(PeptideDataError) as caught:
        dump_json({"value": value})
    assert caught.value.error_code == "input.invalid"


@pytest.mark.parametrize(
    "path",
    ["../outside.csv", "rounds/../outside.csv", "C:/outside.csv", "/outside.csv", "rounds\\file.csv"],
)
def test_artifact_paths_reject_escape_and_absolute_forms(path: str) -> None:
    with pytest.raises(PeptideDataError) as caught:
        validate_relative_path(path)
    assert caught.value.error_code == "artifact.invalid"


def test_artifact_path_accepts_safe_relative_posix_path() -> None:
    path = "rounds/round_001/experiments/measurements.csv"
    assert validate_relative_path(path) == path


@pytest.mark.parametrize("path", ["rounds/..", "./artifact.json", "rounds//artifact.json", "rounds/"])
def test_artifact_schema_rejects_noncanonical_relative_paths(path: str) -> None:
    record = {
        "schema_version": 1,
        "artifact_id": "artifact_001",
        "relative_path": path,
        "sha256": "c" * 64,
        "size_bytes": 10,
        "kind": "candidate_table",
        "producing_task": "T10",
        "created_at": "2026-09-27T10:00:00+08:00",
    }
    with pytest.raises(PeptideDataError) as caught:
        validate_record("artifact", record)
    assert caught.value.error_code == "input.invalid"
