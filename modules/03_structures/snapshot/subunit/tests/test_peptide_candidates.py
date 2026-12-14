import json
import csv
import io
from pathlib import Path

import pytest

from peptide_design.candidates import (
    CandidateRegistry,
    candidate_id_for_identity,
    export_csv,
    export_fasta,
    import_csv,
    import_fasta,
    normalize_candidate_identity,
)
from peptide_design.schemas import PeptideDataError, validate_record


def test_candidate_identity_is_canonical_and_excludes_round_and_display_name() -> None:
    first_id = candidate_id_for_identity(
        "ccdefc",
        n_terminus="N-acetyl",
        c_terminus="amidated",
        residue_modifications=[
            {"position": 3, "name": "oxidized"},
            {"position": 2, "name": "phospho"},
        ],
        stereochemistry={"2": "D"},
        cyclization={"kind": "disulfide", "residue_positions": [6, 1]},
    )
    second_id = candidate_id_for_identity(
        "CCDEFC",
        n_terminus="acetyl",
        c_terminus="amide",
        residue_modifications=[
            {"position": 2, "name": "phosphorylation"},
            {"position": 3, "name": "oxidation"},
        ],
        stereochemistry=[{"position": 2, "configuration": "d"}],
        cyclization={"residue_positions": [1, 6], "kind": "disulfide"},
    )
    assert first_id == second_id
    assert first_id.startswith("pep_")


def test_terminal_stereo_and_ring_changes_change_the_chemical_identity() -> None:
    base = candidate_id_for_identity("CCDEFC")
    changed = {
        candidate_id_for_identity("CCDEFC", n_terminus="acetyl"),
        candidate_id_for_identity("CCDEFC", c_terminus="amide"),
        candidate_id_for_identity("CCDEFC", stereochemistry={2: "D"}),
        candidate_id_for_identity("CCDEFC", cyclization={"kind": "disulfide", "residue_positions": [1, 6]}),
    }
    assert len(changed) == 4
    assert base not in changed


def test_chemical_changes_create_distinct_ids_and_unknown_modifications_are_preserved() -> None:
    registry = CandidateRegistry()
    plain = registry.add_candidate("ACDEFG", created_round="round_1", parent_ids=[])
    unknown = registry.add_candidate(
        "ACDEFG",
        created_round="round_2",
        residue_modifications=[{"position": 2, "name": "  PEG8 Linker  ", "vendor_label": "PEG8-LYS"}],
    )
    assert plain.candidate["candidate_id"] != unknown.candidate["candidate_id"]
    assert unknown.relationship == "same_sequence_different_chemistry"
    modification = unknown.candidate["chemical_identity"]["residue_modifications"][0]
    assert modification["name"] == "  PEG8 Linker  "
    assert modification["support_status"] == "unsupported"
    assert modification["details"]["vendor_label"] == "PEG8-LYS"


def test_repeated_chemical_identity_merges_candidate_and_keeps_generation_events(tmp_path: Path) -> None:
    registry = CandidateRegistry()
    parent_a = registry.add_candidate("AAAAA").candidate["candidate_id"]
    parent_b = registry.add_candidate("CCCCC").candidate["candidate_id"]
    first = registry.add_candidate("GGGGG", created_round="round_1", parent_ids=[parent_a, parent_b])
    second = registry.add_candidate("ggggg", created_round="round_2", parent_ids=[parent_b])
    assert first.candidate["candidate_id"] == second.candidate["candidate_id"]
    assert second.relationship == "exact_duplicate"
    assert len(registry.candidates) == 3

    for index, round_id in enumerate(("target_v1", "target_v2"), start=1):
        registry.add_generation_event(
            first.candidate["candidate_id"],
            generator="PepMLM",
            source_revision=f"weights-build-{index}",
            weights_sha256=f"{index:x}" * 64,
            target_version=round_id,
            seed=index * 10,
            parameters={"round": index, "temperature": 0.7},
            parent_ids=[parent_a, parent_b],
            raw_output={"token_log_probability": -1.25},
            native_score=-1.25,
            native_score_name="token_log_probability",
            event_id=f"event_{index}",
        )
    assert len(registry.generation_events) == 2
    assert registry.generation_events[0]["score_semantics"] == "generator_native"
    assert registry.generation_events[0]["parent_ids"] == sorted([parent_a, parent_b])
    assert registry.generation_events[1]["target_version"] == "target_v2"

    artifacts = registry.write_jsonl(tmp_path / "registry")
    assert artifacts.candidates_path.name == "candidates.jsonl"


def test_near_sequence_similarity_is_reported_without_merging() -> None:
    registry = CandidateRegistry(similarity_threshold=0.8)
    first = registry.add_candidate("ACDEF")
    near = registry.add_candidate("ACDEY")
    assert near.relationship == "similar_sequence"
    assert near.candidate["candidate_id"] != first.candidate["candidate_id"]
    assert near.similar_candidate_ids == (first.candidate["candidate_id"],)


def test_fasta_import_preserves_file_and_record_sources_and_deduplicates_names(tmp_path: Path) -> None:
    fasta = tmp_path / "candidates.fasta"
    fasta.write_text(">first display name\nACDEFG\n>second and different display\nACDEFG\n", encoding="utf-8")
    registry = CandidateRegistry()
    results = import_fasta(fasta, registry, created_round="round_3")
    assert [result.relationship for result in results] == ["new", "exact_duplicate"]
    assert len(registry.candidates) == 1
    assert len(registry.sources) == 2
    assert {item["display_name"] for item in registry.sources} == {"first display name", "second and different display"}
    assert {item["source_type"] for item in registry.sources} == {"fasta"}
    assert len({item["source_sha256"] for item in registry.sources}) == 1


def test_fasta_export_round_trip_preserves_plain_candidate_id(tmp_path: Path) -> None:
    fasta_in = tmp_path / "input.fasta"
    fasta_in.write_text(">pretty label\nACDEFG\n", encoding="utf-8")
    registry = CandidateRegistry()
    imported = import_fasta(fasta_in, registry)
    expected = imported[0].candidate["candidate_id"]
    fasta_out = export_fasta(registry, tmp_path / "output.fasta")
    restored = CandidateRegistry()
    roundtrip = import_fasta(fasta_out, restored)
    assert roundtrip[0].candidate["candidate_id"] == expected


def test_csv_round_trip_retains_modifications_chirality_and_cyclization(tmp_path: Path) -> None:
    registry = CandidateRegistry()
    original = registry.add_candidate(
        "ACDEFG",
        created_round="round_4",
        n_terminus="N-acetyl",
        c_terminus="amide",
        residue_modifications=[{"position": 3, "name": "novel sugar cap", "vendor_code": "S-42"}],
        stereochemistry={"2": "D"},
        cyclization={"kind": "sidechain", "residue_positions": [2, 5], "bond_label": "custom"},
    ).candidate
    output = export_csv(registry, tmp_path / "candidates.csv")
    restored_registry = CandidateRegistry()
    restored = import_csv(output, restored_registry)[0].candidate
    assert restored["candidate_id"] == original["candidate_id"]
    assert restored["identity_hash"] == original["identity_hash"]
    assert restored["chemical_identity"] == original["chemical_identity"]
    assert restored_registry.sources[0]["record_locator"] == "row:2"


def test_csv_import_changes_to_display_name_do_not_change_candidate_identity(tmp_path: Path) -> None:
    one = tmp_path / "one.csv"
    two = tmp_path / "two.csv"
    header = "sequence,display_name\n"
    one.write_text(header + "ACDEFG,first label\n", encoding="utf-8")
    two.write_text(header + "acdefg,renamed label\n", encoding="utf-8")
    registry = CandidateRegistry()
    first = import_csv(one, registry)[0]
    second = import_csv(two, registry, created_round="round_8")[0]
    assert first.candidate["candidate_id"] == second.candidate["candidate_id"]
    assert second.relationship == "exact_duplicate"
    assert {row["display_name"] for row in registry.sources} == {"first label", "renamed label"}


def test_reordering_csv_rows_does_not_change_candidate_ids(tmp_path: Path) -> None:
    one = tmp_path / "forward.csv"
    two = tmp_path / "reverse.csv"
    header = "sequence,display_name\n"
    rows = [("ACDEF", "first"), ("GHIKL", "second")]
    one.write_text(header + "".join(f"{sequence},{name}\n" for sequence, name in rows), encoding="utf-8")
    two.write_text(header + "".join(f"{sequence},{name}\n" for sequence, name in reversed(rows)), encoding="utf-8")
    forward = CandidateRegistry()
    reverse = CandidateRegistry()
    import_csv(one, forward)
    import_csv(two, reverse)
    forward_ids = {record["sequence"]: record["candidate_id"] for record in forward.candidates.values()}
    reverse_ids = {record["sequence"]: record["candidate_id"] for record in reverse.candidates.values()}
    assert forward_ids == reverse_ids


def test_unknown_modification_is_marked_unsupported_after_csv_import(tmp_path: Path) -> None:
    source = tmp_path / "modified.csv"
    chemistry = {
        "residue_modifications": [{"position": 2, "name": " MyLab-X modification "}],
        "n_terminus": {"name": "free"},
    }
    contents = io.StringIO(newline="")
    writer = csv.DictWriter(contents, fieldnames=["sequence", "chemical_identity_json"], lineterminator="\n")
    writer.writeheader()
    writer.writerow({"sequence": "ACDEFG", "chemical_identity_json": json.dumps(chemistry, separators=(",", ":"))})
    source.write_text(contents.getvalue(), encoding="utf-8")
    registry = CandidateRegistry()
    candidate = import_csv(source, registry)[0].candidate
    modification = candidate["chemical_identity"]["residue_modifications"][0]
    assert modification["name"] == " MyLab-X modification "
    assert modification["support_status"] == "unsupported"


def test_fasta_export_refuses_chemical_information_loss(tmp_path: Path) -> None:
    registry = CandidateRegistry()
    registry.add_candidate("ACDEFG", stereochemistry={2: "D"})
    with pytest.raises(PeptideDataError, match="cannot represent modifications"):
        export_fasta(registry, tmp_path / "lossy.fasta")
    assert not (tmp_path / "lossy.fasta").exists()


def test_glycine_is_recorded_as_achiral_and_can_round_trip_through_fasta(tmp_path: Path) -> None:
    registry = CandidateRegistry()
    candidate = registry.add_candidate("AGC").candidate
    assert candidate["chemical_identity"]["stereochemistry"][1] == {
        "position": 2,
        "configuration": "ACHIRAL",
        "support_status": "recognized",
    }
    export_fasta(registry, tmp_path / "glycine.fasta")
    with pytest.raises(PeptideDataError, match="Glycine has no L/D stereocenter"):
        normalize_candidate_identity("AGC", stereochemistry={2: "D"})


def test_disulfide_closure_requires_cysteine_positions() -> None:
    with pytest.raises(PeptideDataError, match="must refer to cysteine"):
        normalize_candidate_identity("ACDEFG", cyclization={"kind": "disulfide", "residue_positions": [1, 6]})


@pytest.mark.parametrize("sequence", ["ACD*", "ACDX", "ACD-", ""])
def test_candidate_import_rejects_unsupported_or_empty_sequence(sequence: str) -> None:
    with pytest.raises(PeptideDataError, match="Candidate sequence"):
        normalize_candidate_identity(sequence)


def test_csv_bad_header_or_candidate_id_is_rejected_without_partial_import(tmp_path: Path) -> None:
    bad_header = tmp_path / "bad_header.csv"
    bad_header.write_text("sequence,unexpected\nACDEFG,x\n", encoding="utf-8")
    registry = CandidateRegistry()
    with pytest.raises(PeptideDataError, match="header is invalid"):
        import_csv(bad_header, registry)
    assert not registry.candidates

    bad_id = tmp_path / "bad_id.csv"
    bad_id.write_text("candidate_id,sequence\npep_stale,ACDEFG\n", encoding="utf-8")
    with pytest.raises(PeptideDataError, match="does not match"):
        import_csv(bad_id, registry)
    assert not registry.candidates


def test_csv_import_rolls_back_all_rows_on_registry_conflict(tmp_path: Path) -> None:
    registry = CandidateRegistry()
    existing = registry.add_candidate("ACDEFG", canonical_smiles="C1CC1")
    source = tmp_path / "conflict.csv"
    source.write_text(
        "sequence,canonical_smiles\n"
        "KLMNP,CO\n"
        "ACDEFG,C1CCC1\n",
        encoding="utf-8",
    )
    with pytest.raises(PeptideDataError, match="conflicting canonical SMILES"):
        import_csv(source, registry)
    assert set(registry.candidates) == {existing.candidate["candidate_id"]}
    assert not registry.sources


def test_registry_exports_schema_validated_jsonl_without_overwriting(tmp_path: Path) -> None:
    registry = CandidateRegistry()
    registration = registry.add_candidate("ACDEFG")
    registry.add_generation_event(
        registration.candidate["candidate_id"],
        generator="method_demo",
        source_revision="fixture",
        target_version="target_v1",
    )
    artifacts = registry.write_jsonl(tmp_path / "registry")
    candidate = json.loads(artifacts.candidates_path.read_text(encoding="utf-8").splitlines()[0])
    event = json.loads(artifacts.generation_events_path.read_text(encoding="utf-8").splitlines()[0])
    validate_record("candidate", candidate)
    validate_record("generation_event", event)
    with pytest.raises(PeptideDataError, match="already exists"):
        registry.write_jsonl(tmp_path / "registry")
