import csv
import json
from pathlib import Path

import pytest
from Bio.SeqUtils import seq3

from peptide_design.schemas import PeptideDataError, validate_record
from peptide_design.target import build_target_package, inspect_structure, parse_fasta


SEQUENCE_ALPHA = "ACDEFGHIKLMNPQRSTVWYACDEF"
SEQUENCE_BETA = "YWVTSRQPNMLKIHGFEDCAYWVTS"


def _pdb_line(record: str, serial: int, atom: str, component: str, chain: str, resseq: int, *, element: str, icode: str = " ") -> str:
    line = list(" " * 80)
    line[0:6] = list(record.ljust(6))
    line[6:11] = list(f"{serial:5d}")
    line[12:16] = list(f" {atom:<3}"[:4])
    line[17:20] = list(component.upper().rjust(3))
    line[21] = chain
    line[22:26] = list(f"{resseq:4d}")
    line[26] = icode
    line[30:38] = list(f"{float(serial):8.3f}")
    line[38:46] = list(f"{0.0:8.3f}")
    line[46:54] = list(f"{0.0:8.3f}")
    line[54:60] = list(f"{1.0:6.2f}")
    line[60:66] = list(f"{20.0:6.2f}")
    line[76:78] = list(element.upper().rjust(2))
    return "".join(line).rstrip()


def _write_pdb(path: Path, sequences: dict[str, str], *, missing: set[tuple[str, int]] | None = None) -> None:
    missing = missing or set()
    lines = ["HEADER    SYNTHETIC TARGET PARSER FIXTURE"]
    atom_serial = 1
    for chain_id, sequence in sequences.items():
        residues = [seq3(letter).upper() for letter in sequence]
        for offset in range(0, len(residues), 13):
            seqres = list(" " * 80)
            seqres[0:6] = list("SEQRES")
            seqres[7:10] = list(f"{offset // 13 + 1:3d}")
            seqres[11] = chain_id
            seqres[13:17] = list(f"{len(residues):4d}")
            names = " ".join(residues[offset : offset + 13])
            seqres[19 : 19 + len(names)] = list(names)
            lines.append("".join(seqres).rstrip())
        for position, component in enumerate(residues, start=1):
            if (chain_id, position) in missing:
                continue
            insertion = "A" if position == 5 else " "
            lines.append(_pdb_line("ATOM", atom_serial, "CA", component, chain_id, position + 100, element="C", icode=insertion))
            atom_serial += 1
        lines.append(f"TER   {atom_serial:5d}")
        atom_serial += 1
    lines.extend(
        [
            _pdb_line("HETATM", atom_serial, "CA", "CA", "Z", 501, element="CA"),
            _pdb_line("HETATM", atom_serial + 1, "C1", "NAG", "Z", 502, element="C"),
            _pdb_line("HETATM", atom_serial + 2, "O", "HOH", "Z", 503, element="O"),
            "END",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def _write_fasta(path: Path, accession: str, sequence: str, species: str = "Homo sapiens") -> None:
    path.write_text(f">{accession} OS={species} OX=9606\n{sequence}\n", encoding="ascii")


def test_parse_fasta_preserves_species_sequence_and_source_hash(tmp_path: Path) -> None:
    fasta = tmp_path / "alpha5.fasta"
    _write_fasta(fasta, "PTEST", SEQUENCE_ALPHA + "X")

    record = parse_fasta(fasta, accession="PTEST")[0]
    assert record.species == "Homo sapiens"
    assert record.sequence.endswith("X")
    assert record.special_residues == ("X",)
    assert len(record.sequence_sha256) == len(record.source_sha256) == 64


def test_parse_fasta_rejects_stop_symbol_instead_of_silently_cleaning(tmp_path: Path) -> None:
    fasta = tmp_path / "invalid.fasta"
    _write_fasta(fasta, "PTEST", SEQUENCE_ALPHA + "*")
    with pytest.raises(PeptideDataError, match="unsupported sequence symbols"):
        parse_fasta(fasta, accession="PTEST")


def test_pdb_parser_preserves_missing_author_numbering_and_molecules(tmp_path: Path) -> None:
    pdb = tmp_path / "target.pdb"
    _write_pdb(pdb, {"A": SEQUENCE_ALPHA}, missing={("A", 9)})

    inspected = inspect_structure(pdb)
    alpha = next(chain for chain in inspected.chains if chain.chain_id == "A")
    assert alpha.sequence == SEQUENCE_ALPHA
    assert alpha.coordinates[9]["observed"] is False
    assert alpha.coordinates[5]["auth_residue_number"] == 105
    assert alpha.coordinates[5]["insertion_code"] == "A"
    assert {row["molecule_type"] for row in inspected.molecule_rows} >= {"protein", "ion", "glycan", "water"}


def test_build_package_maps_chains_and_stays_unconfirmed_by_default(tmp_path: Path) -> None:
    pdb = tmp_path / "target.pdb"
    alpha_fasta = tmp_path / "alpha.fasta"
    beta_fasta = tmp_path / "beta.fasta"
    _write_pdb(pdb, {"A": SEQUENCE_ALPHA, "B": SEQUENCE_BETA}, missing={("A", 9), ("B", 12)})
    _write_fasta(alpha_fasta, "PTESTA", SEQUENCE_ALPHA)
    _write_fasta(beta_fasta, "PTESTB", SEQUENCE_BETA)

    package = build_target_package(
        pdb,
        {"PTESTA": alpha_fasta, "PTESTB": beta_fasta},
        tmp_path / "target_package",
        reference_roles={"PTESTA": "alpha5", "PTESTB": "beta1"},
        fasta_uris={
            "PTESTA": "https://example.invalid/PTESTA.fasta",
            "PTESTB": "https://example.invalid/PTESTB.fasta",
        },
        structure_uri="https://example.invalid/target.pdb",
    )
    target = json.loads(package.target_path.read_text(encoding="utf-8"))
    validate_record("target", target)
    assert target["input_status"] == "unconfirmed"
    assert {role["role"] for role in target["chain_roles"]} >= {"alpha5", "beta1", "other"}
    assert target["structure_sources"][0]["uri"] == "https://example.invalid/target.pdb"
    assert target["structure_sources"][0]["source_type"] == "url"
    assert {item["source"]["uri"] for item in target["evidence"] if item["source"]["source_id"] in {"PTESTA", "PTESTB"}} == {
        "https://example.invalid/PTESTA.fasta",
        "https://example.invalid/PTESTB.fasta",
    }

    with package.chain_map_path.open(encoding="utf-8", newline="") as handle:
        chains = list(csv.DictReader(handle))
    assert next(row for row in chains if row["chain_id"] == "A")["role"] == "alpha5"
    with package.residue_map_path.open(encoding="utf-8", newline="") as handle:
        mappings = list(csv.DictReader(handle))
    assert any(row["mapping_status"] == "not_observed" and row["target_position"] == "9" for row in mappings)
    assert any(row["insertion_code"] == "A" for row in mappings)
    with package.constraints_path.open(encoding="utf-8", newline="") as handle:
        assert list(csv.DictReader(handle)) == []
    assert "No sequence was truncated" in package.report_path.read_text(encoding="utf-8")


def test_build_package_requires_species_agreement_and_explicit_ready_evidence(tmp_path: Path) -> None:
    pdb = tmp_path / "target.pdb"
    alpha_fasta = tmp_path / "alpha.fasta"
    beta_fasta = tmp_path / "beta.fasta"
    _write_pdb(pdb, {"A": SEQUENCE_ALPHA, "B": SEQUENCE_BETA})
    _write_fasta(alpha_fasta, "PTESTA", SEQUENCE_ALPHA)
    _write_fasta(beta_fasta, "PTESTB", SEQUENCE_BETA)
    references = {"PTESTA": alpha_fasta, "PTESTB": beta_fasta}
    roles = {"PTESTA": "alpha5", "PTESTB": "beta1"}

    with pytest.raises(PeptideDataError, match="conflicts with FASTA annotations"):
        build_target_package(pdb, references, tmp_path / "wrong_species", reference_roles=roles, species="Mus musculus")
    with pytest.raises(PeptideDataError, match="without an approval note"):
        build_target_package(pdb, references, tmp_path / "no_approval", reference_roles=roles, input_status="ready")


def test_design_region_requires_one_matched_subunit_and_selection_reason(tmp_path: Path) -> None:
    pdb = tmp_path / "target.pdb"
    alpha_fasta = tmp_path / "alpha.fasta"
    _write_pdb(pdb, {"A": SEQUENCE_ALPHA})
    _write_fasta(alpha_fasta, "PTESTA", SEQUENCE_ALPHA)
    region = [{
        "chain_id": "A",
        "start_residue": 2,
        "end_residue": 5,
        "numbering_scheme": "construct_sequence",
        "evidence_id": "evidence_design_region",
    }]
    with pytest.raises(PeptideDataError, match="selection reason"):
        build_target_package(pdb, {"PTESTA": alpha_fasta}, tmp_path / "no_reason", reference_roles={"PTESTA": "alpha5"}, design_regions=region)

    package = build_target_package(
        pdb,
        {"PTESTA": alpha_fasta},
        tmp_path / "explicit_region",
        reference_roles={"PTESTA": "alpha5"},
        design_regions=region,
        generator_reason="Method fixture selects one chain only.",
        max_generator_length=3,
    )
    selection = json.loads((package.output_dir / "generator_template_selection.json").read_text(encoding="utf-8"))
    assert selection["status"] == "selected"
    assert "exceeds limit" in package.report_path.read_text(encoding="utf-8")


def test_design_region_rejects_wrong_chain_numbering_and_missing_receptor_role(tmp_path: Path) -> None:
    pdb = tmp_path / "alpha_only.pdb"
    alpha_fasta = tmp_path / "alpha.fasta"
    _write_pdb(pdb, {"A": SEQUENCE_ALPHA})
    _write_fasta(alpha_fasta, "PTESTA", SEQUENCE_ALPHA)
    references = {"PTESTA": alpha_fasta}
    roles = {"PTESTA": "alpha5"}

    wrong_chain = [{
        "chain_id": "MISSING",
        "start_residue": 1,
        "end_residue": 4,
        "numbering_scheme": "construct_sequence",
        "evidence_id": "region_choice",
    }]
    with pytest.raises(PeptideDataError, match="sequence-matched alpha5 or beta1"):
        build_target_package(pdb, references, tmp_path / "wrong_chain", reference_roles=roles, design_regions=wrong_chain, generator_reason="Fixture selection.")

    invalid_numbering = [{**wrong_chain[0], "chain_id": "A", "numbering_scheme": "author_guess"}]
    with pytest.raises(PeptideDataError, match="Unsupported numbering scheme"):
        build_target_package(pdb, references, tmp_path / "wrong_numbering", reference_roles=roles, design_regions=invalid_numbering, generator_reason="Fixture selection.")

    alpha_region = [{**wrong_chain[0], "chain_id": "A"}]
    with pytest.raises(PeptideDataError, match="matched alpha5/beta1 chains"):
        build_target_package(
            pdb,
            references,
            tmp_path / "missing_beta1",
            reference_roles=roles,
            input_status="ready",
            approval_note="Fixture approval, not research approval.",
            design_regions=alpha_region,
            generator_reason="Fixture selection.",
        )


def test_interface_constraints_require_mapped_numbering_source_and_evidence(tmp_path: Path) -> None:
    pdb = tmp_path / "target.pdb"
    alpha_fasta = tmp_path / "alpha.fasta"
    _write_pdb(pdb, {"A": SEQUENCE_ALPHA})
    _write_fasta(alpha_fasta, "PTESTA", SEQUENCE_ALPHA)
    common = {
        "constraint_id": "contact_1",
        "chain_id": "A",
        "residue_number": 105,
        "numbering_scheme": "auth_residue_number",
        "constraint_type": "candidate_contact",
        "source_id": "fixture_paper",
        "source_uri": "https://example.invalid/paper",
        "source_sha256": "a" * 64,
        "evidence_grade": "exploratory",
        "note": "Fixture annotation only; no experimental claim.",
    }
    with pytest.raises(PeptideDataError, match="uses an insertion code"):
        build_target_package(
            pdb,
            {"PTESTA": alpha_fasta},
            tmp_path / "ambiguous_author_number",
            reference_roles={"PTESTA": "alpha5"},
            interface_constraints=[common],
        )

    package = build_target_package(
        pdb,
        {"PTESTA": alpha_fasta},
        tmp_path / "sourced_constraint",
        reference_roles={"PTESTA": "alpha5"},
        interface_constraints=[{**common, "insertion_code": "A"}],
    )
    with package.constraints_path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert rows[0]["insertion_code"] == "A"
    assert rows[0]["evidence_grade"] == "exploratory"
    report = package.report_path.read_text(encoding="utf-8")
    assert "105A" in report
    assert "fixture_paper" in report
    assert "exploratory" in report
    target = json.loads(package.target_path.read_text(encoding="utf-8"))
    assert any(item["source"]["file_sha256"] == "a" * 64 for item in target["evidence"])

    with pytest.raises(PeptideDataError, match="unsupported numbering scheme"):
        build_target_package(
            pdb,
            {"PTESTA": alpha_fasta},
            tmp_path / "invalid_constraint_numbering",
            reference_roles={"PTESTA": "alpha5"},
            interface_constraints=[{**common, "numbering_scheme": "authish", "residue_number": 102}],
        )
