"""Conservative FASTA/PDB/mmCIF target intake and residue mapping."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import tempfile
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Iterable, Mapping

from .schemas import PeptideDataError, dump_json, validate_record


STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_AA = STANDARD_AA | set("BXZJUO")
DEFAULT_REFERENCE_ROLES = {"P08648": "alpha5", "P05556": "beta1"}
ION_COMPONENTS = {
    "AG", "AL", "AU", "BA", "BR", "CA", "CD", "CL", "CO", "CR", "CS",
    "CU", "FE", "HG", "I", "K", "LI", "MG", "MN", "MO", "NA", "NI",
    "OS", "PB", "PD", "PT", "RB", "RU", "SE", "SR", "V", "W", "ZN",
}
WATER_COMPONENTS = {"HOH", "DOD", "WAT", "H2O"}
SUGAR_COMPONENTS = {
    "BMA", "FUC", "GAL", "GLC", "MAN", "NAG", "NDG", "SIA", "BGC", "XYS",
    "FUL", "GLA", "GCU", "NGA", "RAM", "RIB", "A2G", "A2M", "AGC", "G6D",
}

CHAIN_COLUMNS = (
    "chain_id", "label_asym_id", "auth_asym_id", "entity_id", "entity_type",
    "description", "polymer_type", "molecule_type", "role", "construct_id",
    "sequence_sha256", "sequence_length", "special_residues", "observed_residue_count", "component_ids",
    "match_identity", "match_coverage", "match_status",
)
RESIDUE_COLUMNS = (
    "target_id", "accession", "construct_id", "role", "chain_id", "label_asym_id",
    "auth_asym_id", "entity_id", "target_position", "construct_position",
    "auth_residue_number", "insertion_code", "target_aa", "construct_aa", "observed",
    "sequence_relation", "mapping_status",
)
MOLECULE_COLUMNS = (
    "chain_id", "label_asym_id", "auth_asym_id", "entity_id", "molecule_type",
    "description", "component_ids", "observed_residue_count",
)
CONSTRAINT_COLUMNS = (
    "constraint_id", "chain_id", "residue_number", "insertion_code", "numbering_scheme", "constraint_type",
    "source_id", "source_uri", "source_sha256", "evidence_grade", "note",
)


@dataclass(frozen=True)
class SequenceRecord:
    accession: str
    record_id: str
    description: str
    sequence: str
    sequence_sha256: str
    source_path: Path
    source_sha256: str
    source_uri: str
    species: str | None
    special_residues: tuple[str, ...]


@dataclass
class StructureChain:
    chain_id: str
    label_asym_id: str
    auth_asym_id: str
    entity_id: str
    entity_type: str
    description: str
    polymer_type: str
    molecule_type: str
    sequence: str
    sequence_sha256: str | None
    observed_residue_count: int
    component_ids: tuple[str, ...]
    coordinates: dict[int, dict[str, Any]] = field(default_factory=dict)
    match_accession: str | None = None
    match_role: str = "other"
    match_identity: float | None = None
    match_coverage: float | None = None
    match_status: str = "not_compared"


@dataclass
class StructureInspection:
    path: Path
    sha256: str
    format: str
    structure_id: str
    model_count: int
    experimental_method: str | None
    resolution_angstrom: float | None
    chains: list[StructureChain]
    molecule_rows: list[dict[str, Any]]


@dataclass(frozen=True)
class TargetPackage:
    output_dir: Path
    target_path: Path
    chain_map_path: Path
    residue_map_path: Path
    molecule_inventory_path: Path
    constraints_path: Path
    report_path: Path
    target_id: str
    input_status: str


def _input_error(message: str, field_name: str, action: str) -> PeptideDataError:
    return PeptideDataError(
        "input.invalid",
        message,
        field_or_candidate=field_name,
        next_action=action,
    )


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
    except OSError as exc:
        raise _input_error(f"Cannot read source file {path}: {exc}", "source_path", "Check the source file and read permissions.") from exc
    return digest.hexdigest()


def _require_file(path: str | Path, *, suffixes: set[str], label: str) -> Path:
    resolved = Path(path).expanduser().resolve(strict=False)
    if not resolved.is_file():
        raise _input_error(f"{label} file does not exist: {resolved}", label, "Provide an existing, readable file.")
    if resolved.suffix.lower() not in suffixes:
        raise _input_error(
            f"Unsupported {label} file extension: {resolved.suffix or '(none)' }",
            label,
            f"Use one of: {', '.join(sorted(suffixes))}.",
        )
    try:
        with resolved.open("rb") as handle:
            handle.read(1)
    except OSError as exc:
        raise _input_error(f"{label} file is not readable: {exc}", label, "Check the file read permissions.") from exc
    return resolved


def _species_from_description(description: str) -> str | None:
    match = re.search(r"(?:^|\s)OS=(.+?)(?=\s+(?:OX|GN|PE|SV)=|$)", description)
    return match.group(1).strip() if match else None


def _validate_sequence(sequence: str, *, label: str) -> tuple[str, ...]:
    invalid = sorted(set(sequence) - ALLOWED_AA)
    if invalid:
        raise _input_error(
            f"{label} contains non-protein or unsupported sequence symbols: {''.join(invalid)}",
            label,
            "Correct the FASTA sequence; do not strip symbols or silently convert them.",
        )
    return tuple(sorted(set(sequence) - STANDARD_AA))


def parse_fasta(path: str | Path, *, accession: str | None = None) -> list[SequenceRecord]:
    """Read protein FASTA records and retain both sequence and source hashes."""
    source = _require_file(path, suffixes={".fa", ".faa", ".fasta", ".fas", ".fna"}, label="fasta")
    try:
        from Bio import SeqIO

        with source.open("r", encoding="utf-8-sig") as handle:
            parsed = list(SeqIO.parse(handle, "fasta"))
    except (OSError, UnicodeError, ValueError) as exc:
        raise _input_error(f"Cannot parse FASTA {source}: {exc}", "fasta", "Check the FASTA header and sequence lines.") from exc
    if not parsed:
        raise _input_error(f"FASTA file has no records: {source}", "fasta", "Provide at least one protein sequence record.")
    file_hash = _sha256(source)
    records: list[SequenceRecord] = []
    seen: set[str] = set()
    for index, record in enumerate(parsed, start=1):
        record_id = str(record.id).strip()
        if not record_id or record_id in seen:
            raise _input_error(f"FASTA has an empty or duplicate record ID: {record_id!r}", "fasta.id", "Assign each sequence a unique non-empty FASTA identifier.")
        seen.add(record_id)
        sequence = str(record.seq).upper()
        if not sequence:
            raise _input_error(f"FASTA record {record_id} has an empty sequence.", f"fasta[{index}].sequence", "Provide a non-empty amino-acid sequence.")
        special = _validate_sequence(sequence, label=f"fasta[{record_id}]")
        chosen_accession = accession or record_id
        records.append(
            SequenceRecord(
                accession=chosen_accession,
                record_id=record_id,
                description=str(record.description),
                sequence=sequence,
                sequence_sha256=hashlib.sha256(sequence.encode("ascii")).hexdigest(),
                source_path=source,
                source_sha256=file_hash,
                source_uri=source.as_uri(),
                species=_species_from_description(str(record.description)),
                special_residues=special,
            )
        )
    return records


def _values(cif: Mapping[str, Any], key: str, default: str = "") -> list[str]:
    value = cif.get(key)
    if value is None:
        return [default]
    if isinstance(value, (list, tuple)):
        return [str(item) for item in value]
    return [str(value)]


def _first(cif: Mapping[str, Any], key: str) -> str | None:
    for value in _values(cif, key):
        cleaned = value.strip().strip("\"'")
        if cleaned not in {"", ".", "?"}:
            return cleaned
    return None


def _clean_polymer_sequence(sequence: str) -> str:
    normalized = re.sub(r"\([^)]*\)", "X", sequence.upper())
    normalized = "".join(normalized.split())
    invalid = sorted(set(normalized) - ALLOWED_AA)
    if invalid:
        raise _input_error(
            f"Structure polymer sequence contains unsupported symbols: {''.join(invalid)}",
            "structure_file.sequence",
            "Review the polymer sequence annotation; unsupported symbols are not converted or discarded.",
        )
    return normalized


def _component_class(entity_type: str, polymer_type: str, description: str, components: Iterable[str], length: int) -> str:
    entity_kind = entity_type.casefold()
    polymer_kind = polymer_type.casefold()
    description_lc = description.casefold()
    component_set = {item.upper() for item in components}
    if "polypeptide" in polymer_kind:
        if length <= 20 or "peptide" in description_lc:
            return "peptide"
        return "protein"
    if entity_kind == "polymer":
        return "nucleic_acid" if "polynucleotide" in polymer_kind else "other"
    if entity_kind == "branched" or component_set & SUGAR_COMPONENTS or any(token in description_lc for token in ("glucopyranose", "mannopyranose", "saccharide", "oligosaccharide")):
        return "glycan"
    if entity_kind in {"water", "solvent"} or component_set & WATER_COMPONENTS or "water" in description_lc:
        return "water"
    if "ion" in description_lc or component_set & ION_COMPONENTS:
        return "ion"
    if entity_kind in {"non-polymer", "nonpolymer"}:
        return "ligand"
    return "other"


def _chain_id(label_asym_id: str) -> str:
    if len(label_asym_id) <= 16:
        return label_asym_id or "_"
    short_hash = hashlib.sha256(label_asym_id.encode("utf-8")).hexdigest()[:12]
    return f"chain_{short_hash[:10]}"


def _parse_integer(value: str) -> int | None:
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _inspection_from_mmcif(path: Path, sha256: str) -> StructureInspection:
    try:
        from Bio.PDB import MMCIFParser
        from Bio.PDB.MMCIF2Dict import MMCIF2Dict

        cif = MMCIF2Dict(str(path))
        structure = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False).get_structure(path.stem, str(path))
    except Exception as exc:
        raise _input_error(f"Cannot parse mmCIF structure {path}: {exc}", "structure_file", "Check the mmCIF syntax and confirm that it contains atom-site and entity categories.") from exc

    entity_meta: dict[str, tuple[str, str]] = {}
    entity_ids = _values(cif, "_entity.id")
    entity_types = _values(cif, "_entity.type")
    descriptions = _values(cif, "_entity.pdbx_description")
    for entity_id, entity_type, description in zip(entity_ids, entity_types, descriptions):
        entity_meta[entity_id] = (entity_type, "" if description in {".", "?"} else description)
    polymer_meta: dict[str, tuple[str, str]] = {}
    for entity_id, polymer_type, sequence in zip(
        _values(cif, "_entity_poly.entity_id"),
        _values(cif, "_entity_poly.type"),
        _values(cif, "_entity_poly.pdbx_seq_one_letter_code_can"),
    ):
        polymer_meta[entity_id] = (polymer_type, _clean_polymer_sequence(sequence))

    atom_asym = _values(cif, "_atom_site.label_asym_id")
    atom_seq = _values(cif, "_atom_site.label_seq_id")
    atom_auth_asym = _values(cif, "_atom_site.auth_asym_id")
    atom_auth_seq = _values(cif, "_atom_site.auth_seq_id")
    atom_ins = _values(cif, "_atom_site.pdbx_PDB_ins_code")
    atom_comp = _values(cif, "_atom_site.label_comp_id")
    atom_group = _values(cif, "_atom_site.group_PDB")
    atom_model = _values(cif, "_atom_site.pdbx_PDB_model_num")
    has_model_column = "_atom_site.pdbx_PDB_model_num" in cif
    first_model_id = next((value for value in atom_model if value not in {".", "?"}), "1")
    auth_ids: dict[str, set[str]] = {}
    observed_positions: dict[str, set[int]] = {}
    components: dict[str, set[str]] = {}
    observed_molecules: set[tuple[str, str, str, str, str, str]] = set()
    for index, label_asym in enumerate(atom_asym):
        if has_model_column and index < len(atom_model) and atom_model[index] not in {".", "?", first_model_id}:
            continue
        auth_asym = atom_auth_asym[index] if index < len(atom_auth_asym) else label_asym
        auth_ids.setdefault(label_asym, set()).add(auth_asym if auth_asym not in {".", "?"} else label_asym)
        comp = atom_comp[index] if index < len(atom_comp) else ""
        if comp not in {"", ".", "?"}:
            components.setdefault(label_asym, set()).add(comp.upper())
        seq_position = _parse_integer(atom_seq[index]) if index < len(atom_seq) else None
        if seq_position is not None:
            observed_positions.setdefault(label_asym, set()).add(seq_position)
        auth_number = atom_auth_seq[index] if index < len(atom_auth_seq) else ""
        insertion = atom_ins[index] if index < len(atom_ins) else ""
        group = atom_group[index] if index < len(atom_group) else ""
        observed_molecules.add((label_asym, str(seq_position or ""), auth_number, insertion, comp.upper(), group))

    scheme: dict[str, dict[int, dict[str, Any]]] = {}
    scheme_columns = {
        key: _values(cif, key)
        for key in (
            "_pdbx_poly_seq_scheme.asym_id",
            "_pdbx_poly_seq_scheme.seq_id",
            "_pdbx_poly_seq_scheme.mon_id",
            "_pdbx_poly_seq_scheme.auth_seq_num",
            "_pdbx_poly_seq_scheme.pdb_ins_code",
            "_pdbx_poly_seq_scheme.pdb_strand_id",
        )
    }
    rows = scheme_columns.get("_pdbx_poly_seq_scheme.asym_id", [])
    for index, label_asym in enumerate(rows):
        position = _parse_integer(scheme_columns["_pdbx_poly_seq_scheme.seq_id"][index])
        if position is None:
            continue
        residue_name = scheme_columns["_pdbx_poly_seq_scheme.mon_id"][index]
        auth_number = scheme_columns["_pdbx_poly_seq_scheme.auth_seq_num"][index]
        insertion = scheme_columns["_pdbx_poly_seq_scheme.pdb_ins_code"][index]
        auth_chain = scheme_columns["_pdbx_poly_seq_scheme.pdb_strand_id"][index]
        scheme.setdefault(label_asym, {})[position] = {
            "auth_residue_number": None if auth_number in {".", "?"} else auth_number,
            "insertion_code": "" if insertion in {".", "?"} else insertion,
            "auth_asym_id": label_asym if auth_chain in {".", "?"} else auth_chain,
            "construct_aa": _component_to_aa(residue_name),
        }

    asym_ids = _values(cif, "_struct_asym.id")
    asym_entities = _values(cif, "_struct_asym.entity_id")
    chains: list[StructureChain] = []
    molecule_rows: list[dict[str, Any]] = []
    for label_asym, entity_id in zip(asym_ids, asym_entities):
        entity_type, description = entity_meta.get(entity_id, ("unknown", ""))
        polymer_type, sequence = polymer_meta.get(entity_id, ("", ""))
        component_ids = tuple(sorted(components.get(label_asym, set())))
        molecule_type = _component_class(entity_type, polymer_type, description, component_ids, len(sequence))
        auth_values = sorted(item for item in auth_ids.get(label_asym, set()) if item not in {".", "?"})
        auth_asym = ";".join(auth_values) or label_asym
        coordinates = {
            position: {
                **scheme.get(label_asym, {}).get(position, {}),
                "observed": position in observed_positions.get(label_asym, set()),
            }
            for position in range(1, len(sequence) + 1)
        }
        for position, row in scheme.get(label_asym, {}).items():
            coordinates.setdefault(position, {**row, "observed": position in observed_positions.get(label_asym, set())})
        if sequence:
            _validate_sequence(sequence, label=f"mmCIF entity {entity_id}")
        chain = StructureChain(
            chain_id=_chain_id(label_asym),
            label_asym_id=label_asym,
            auth_asym_id=auth_asym,
            entity_id=entity_id,
            entity_type=entity_type,
            description=description,
            polymer_type=polymer_type,
            molecule_type=molecule_type,
            sequence=sequence,
            sequence_sha256=hashlib.sha256(sequence.encode("ascii")).hexdigest() if sequence else None,
            observed_residue_count=len(observed_positions.get(label_asym, set())) or sum(1 for item in observed_molecules if item[0] == label_asym),
            component_ids=component_ids,
            coordinates=coordinates,
        )
        chains.append(chain)
        molecule_rows.append(
            {
                "chain_id": chain.chain_id,
                "label_asym_id": label_asym,
                "auth_asym_id": auth_asym,
                "entity_id": entity_id,
                "molecule_type": molecule_type,
                "description": description,
                "component_ids": ";".join(component_ids),
                "observed_residue_count": chain.observed_residue_count,
            }
        )

    method_values = [item for item in _values(cif, "_exptl.method") if item not in {".", "?"}]
    resolution_value = _first(cif, "_refine.ls_d_res_high") or _first(cif, "_em_3d_reconstruction.resolution")
    try:
        resolution = float(resolution_value) if resolution_value else None
    except ValueError:
        resolution = None
    return StructureInspection(
        path=path,
        sha256=sha256,
        format="mmCIF",
        structure_id=_first(cif, "_entry.id") or path.stem,
        model_count=len(structure),
        experimental_method="; ".join(method_values) if method_values else None,
        resolution_angstrom=resolution,
        chains=chains,
        molecule_rows=molecule_rows,
    )


def _component_to_aa(component: str) -> str:
    from Bio.SeqUtils import seq1
    from Bio.PDB.Polypeptide import protein_letters_3to1_extended

    comp = component.upper()
    return protein_letters_3to1_extended.get(comp, seq1(comp, custom_map={"UNK": "X"}) or "X").upper()


def _simple_alignment(sequence_a: str, sequence_b: str) -> Any:
    from Bio import Align
    from Bio.Align import substitution_matrices

    matrix = substitution_matrices.load("BLOSUM62")
    alphabet = set(str(matrix.alphabet))
    a = "".join(letter if letter in alphabet else "X" for letter in sequence_a)
    b = "".join(letter if letter in alphabet else "X" for letter in sequence_b)
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = matrix
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    for end in ("target", "query"):
        for side in ("left", "right"):
            setattr(aligner, f"{end}_{side}_open_gap_score", 0.0)
            setattr(aligner, f"{end}_{side}_extend_gap_score", 0.0)
    return aligner.align(a, b)[0]


def _parse_seqres(path: Path) -> dict[str, str]:
    from Bio.PDB.Polypeptide import protein_letters_3to1_extended

    result: dict[str, list[str]] = {}
    try:
        lines = path.read_text(encoding="ascii", errors="replace").splitlines()
    except OSError as exc:
        raise _input_error(f"Cannot read PDB SEQRES records: {exc}", "structure_file", "Check the PDB file read permissions.") from exc
    for line in lines:
        if line.startswith("SEQRES"):
            chain_id = line[11:12].strip() or "_"
            residues = line[19:70].split()
            for residue in residues:
                amino_acid = protein_letters_3to1_extended.get(residue.upper())
                if amino_acid is None and residue.upper() == "UNK":
                    amino_acid = "X"
                if amino_acid is None:
                    raise _input_error(
                        f"PDB SEQRES contains unrecognized residue code {residue!r} on chain {chain_id}.",
                        "structure_file.sequence",
                        "Review the residue code and record a supported three-letter amino-acid mapping explicitly.",
                    )
                result.setdefault(chain_id, []).append(amino_acid.upper())
    return {chain: "".join(sequence) for chain, sequence in result.items()}


def _inspection_from_pdb(path: Path, sha256: str) -> StructureInspection:
    try:
        from Bio.PDB import PDBParser, is_aa
        from Bio.PDB.Polypeptide import protein_letters_3to1_extended

        structure = PDBParser(QUIET=True).get_structure(path.stem, str(path))
    except Exception as exc:
        raise _input_error(f"Cannot parse PDB structure {path}: {exc}", "structure_file", "Check the PDB syntax and atom records.") from exc
    if not len(structure):
        raise _input_error(f"PDB has no coordinate models: {path}", "structure_file", "Provide a PDB with at least one model.")
    seqres = _parse_seqres(path)
    chains: list[StructureChain] = []
    molecule_rows: list[dict[str, Any]] = []
    model = structure[0]
    for chain in model:
        auth_id = chain.id.strip() or "_"
        residues = list(chain.get_residues())
        observed_protein: list[tuple[Any, str]] = []
        comps: set[str] = set()
        hetero: list[Any] = []
        for residue in residues:
            resname = residue.resname.upper()
            if is_aa(residue, standard=False):
                aa = protein_letters_3to1_extended.get(resname, "X").upper()
                observed_protein.append((residue, aa))
            else:
                hetero.append(residue)
                comps.add(resname)
        sequence = seqres.get(auth_id, "") or "".join(aa for _, aa in observed_protein)
        sequence = _clean_polymer_sequence(sequence)
        coordinates: dict[int, dict[str, Any]] = {}
        if seqres.get(auth_id):
            alignment = _simple_alignment(sequence, "".join(aa for _, aa in observed_protein))
            for seq_pos, observed_pos in zip(alignment.indices[0], alignment.indices[1]):
                if seq_pos < 0 or observed_pos < 0:
                    continue
                residue = observed_protein[int(observed_pos)][0]
                coordinates[int(seq_pos) + 1] = {
                    "auth_residue_number": int(residue.id[1]),
                    "insertion_code": "" if residue.id[2] == " " else str(residue.id[2]),
                    "auth_asym_id": auth_id,
                    "construct_aa": observed_protein[int(observed_pos)][1],
                    "observed": True,
                }
        else:
            for position, (residue, aa) in enumerate(observed_protein, start=1):
                coordinates[position] = {
                    "auth_residue_number": int(residue.id[1]),
                    "insertion_code": "" if residue.id[2] == " " else str(residue.id[2]),
                    "auth_asym_id": auth_id,
                    "construct_aa": aa,
                    "observed": True,
                }
        for position in range(1, len(sequence) + 1):
            coordinates.setdefault(
                position,
                {
                    "auth_residue_number": None,
                    "insertion_code": "",
                    "auth_asym_id": auth_id,
                    "construct_aa": sequence[position - 1],
                    "observed": False,
                },
            )
        if sequence:
            molecule_type = _component_class("polymer", "polypeptide(L)", "", (), len(sequence))
        else:
            hetero_types = {
                _component_class("non-polymer", "", resname, [resname], 1)
                for residue in hetero
                for resname in [residue.resname.upper()]
            }
            molecule_type = next(iter(hetero_types)) if len(hetero_types) == 1 else "mixed_nonpolymer"
        chain_id = _chain_id(auth_id)
        chain_obj = StructureChain(
            chain_id=chain_id,
            label_asym_id=auth_id,
            auth_asym_id=auth_id,
            entity_id=auth_id,
            entity_type="polymer" if sequence else "non-polymer",
            description="PDB chain; entity description unavailable in legacy PDB format",
            polymer_type="polypeptide(L)" if sequence else "",
            molecule_type=molecule_type,
            sequence=sequence,
            sequence_sha256=hashlib.sha256(sequence.encode("ascii")).hexdigest() if sequence else None,
            observed_residue_count=len(residues),
            component_ids=tuple(sorted(comps)),
            coordinates=coordinates,
        )
        chains.append(chain_obj)
        molecule_rows.append(
            {
                "chain_id": chain_id,
                "label_asym_id": auth_id,
                "auth_asym_id": auth_id,
                "entity_id": auth_id,
                "molecule_type": molecule_type,
                "description": chain_obj.description,
                "component_ids": ";".join(sorted(comps)),
                "observed_residue_count": len(residues),
            }
        )
        for residue in hetero:
            resname = residue.resname.upper()
            hetero_type = _component_class("non-polymer", "", resname, [resname], 1)
            molecule_rows.append(
                {
                    "chain_id": chain_id,
                    "label_asym_id": auth_id,
                    "auth_asym_id": auth_id,
                    "entity_id": auth_id,
                    "molecule_type": hetero_type,
                    "description": resname,
                    "component_ids": resname,
                    "observed_residue_count": 1,
                }
            )
    return StructureInspection(
        path=path,
        sha256=sha256,
        format="PDB",
        structure_id=path.stem,
        model_count=len(structure),
        experimental_method=None,
        resolution_angstrom=None,
        chains=chains,
        molecule_rows=molecule_rows,
    )


def inspect_structure(path: str | Path) -> StructureInspection:
    """Inspect coordinate chains, polymers, heterogens, and author numbering."""
    source = _require_file(path, suffixes={".cif", ".mmcif", ".pdb", ".ent"}, label="structure")
    digest = _sha256(source)
    if source.suffix.lower() in {".cif", ".mmcif"}:
        inspection = _inspection_from_mmcif(source, digest)
    else:
        inspection = _inspection_from_pdb(source, digest)
    if not inspection.chains:
        raise _input_error(f"Structure contains no chains: {source}", "structure_file", "Provide a PDB or mmCIF containing at least one chain.")
    return inspection


def _reference_match(chain: StructureChain, references: Mapping[str, SequenceRecord]) -> None:
    if len(chain.sequence) < 20:
        chain.match_status = "too_short_to_classify"
        return
    matches: list[tuple[float, float, float, str, Any]] = []
    for accession, record in references.items():
        alignment = _simple_alignment(record.sequence, chain.sequence)
        indexes = alignment.indices
        pairs = [(int(ref_pos), int(chain_pos)) for ref_pos, chain_pos in zip(indexes[0], indexes[1]) if ref_pos >= 0 and chain_pos >= 0]
        if not pairs:
            continue
        identical = sum(record.sequence[ref_pos] == chain.sequence[chain_pos] for ref_pos, chain_pos in pairs)
        identity = identical / len(pairs)
        coverage = len(pairs) / len(chain.sequence)
        matches.append((identity, coverage, float(alignment.score), accession, alignment))
    if not matches:
        chain.match_status = "no_reference_match"
        return
    matches.sort(reverse=True, key=lambda item: (item[0], item[1], item[2]))
    identity, coverage, _score, accession, _alignment = matches[0]
    chain.match_identity = identity
    chain.match_coverage = coverage
    if identity < 0.70 or coverage < 0.50:
        chain.match_status = "no_reference_match"
        return
    if len(matches) > 1 and matches[1][0] >= identity - 0.02 and matches[1][1] >= coverage - 0.05:
        chain.match_status = "ambiguous_reference_match"
        return
    chain.match_accession = accession
    chain.match_status = "matched"


def _role_for_chain(chain: StructureChain, roles: Mapping[str, str]) -> str:
    if chain.match_accession is not None:
        role = roles.get(chain.match_accession, "reference_protein")
        if role in {"alpha5", "beta1", "peptide", "reference_protein", "other"}:
            return role
    if chain.molecule_type == "peptide":
        return "peptide"
    if chain.molecule_type == "protein":
        return "reference_protein"
    return "other"


def _residue_rows(
    target_id: str,
    chain: StructureChain,
    reference: SequenceRecord,
    role: str,
) -> list[dict[str, Any]]:
    alignment = _simple_alignment(reference.sequence, chain.sequence)
    result: list[dict[str, Any]] = []
    for target_position, construct_position in zip(alignment.indices[0], alignment.indices[1]):
        target_position = int(target_position)
        construct_position = int(construct_position)
        target_index = target_position if target_position >= 0 else None
        construct_index = construct_position if construct_position >= 0 else None
        target_aa = reference.sequence[target_index] if target_index is not None else ""
        construct_aa = chain.sequence[construct_index] if construct_index is not None else ""
        coordinate = chain.coordinates.get(construct_index + 1, {}) if construct_index is not None else {}
        if target_index is None:
            relation, status = "insertion", "construct_insertion"
        elif construct_index is None:
            relation, status = "not_present", "target_not_in_construct"
        else:
            relation = "identical" if target_aa == construct_aa else "substitution"
            if not coordinate.get("observed", False):
                status = "not_observed"
            else:
                status = "mapped" if relation == "identical" else "sequence_mismatch"
        result.append(
            {
                "target_id": target_id,
                "accession": reference.accession,
                "construct_id": f"construct_{reference.accession}",
                "role": role,
                "chain_id": chain.chain_id,
                "label_asym_id": chain.label_asym_id,
                "auth_asym_id": coordinate.get("auth_asym_id", chain.auth_asym_id),
                "entity_id": chain.entity_id,
                "target_position": target_index + 1 if target_index is not None else "",
                "construct_position": construct_index + 1 if construct_index is not None else "",
                "auth_residue_number": coordinate.get("auth_residue_number", "") or "",
                "insertion_code": coordinate.get("insertion_code", ""),
                "target_aa": target_aa,
                "construct_aa": construct_aa,
                "observed": bool(coordinate.get("observed", False)) if construct_index is not None else False,
                "sequence_relation": relation,
                "mapping_status": status,
            }
        )
    return result


def _source_reference(path: Path, sha256: str, *, source_id: str, source_uri: str | None = None) -> dict[str, Any]:
    uri = source_uri or path.as_uri()
    source_type = "url" if uri.casefold().startswith(("https://", "http://")) else "local_file"
    return {
        "schema_version": 1,
        "source_type": source_type,
        "source_id": source_id,
        "uri": uri,
        "file_sha256": sha256,
        "accessed_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "note": None,
    }


def _write_csv(path: Path, fieldnames: tuple[str, ...], rows: Iterable[Mapping[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _case_context(structure_id: str) -> str | None:
    contexts = {
        "3VI3": "Reference notes identify an alpha5beta1 headpiece with an SG/19 inhibitory Fab background and no RGD peptide. The 'ligand-free' label does not mean that the structure has no other binding partner.",
        "3VI4": "Reference notes identify an alpha5beta1 headpiece with an RGD peptide and SG/19 inhibitory Fab background. The RGD pose is a structural method reference, not evidence for a Gal-3 binding or activation site.",
        "7NWL": "Reference notes identify an open alpha5beta1 state with fibronectin and a TS2/16 Fv-clasp background. Removing partners computationally would not establish a naturally unbound state.",
    }
    return contexts.get(structure_id.upper())


def _render_report(
    target: Mapping[str, Any],
    inspection: StructureInspection,
    chains: list[StructureChain],
    references: Mapping[str, SequenceRecord],
    design_regions: list[dict[str, Any]],
    interface_constraints: list[dict[str, Any]],
    max_generator_length: int | None,
    approval_note: str | None,
) -> str:
    lines = [
        f"# Target intake report: {target['target_id']}",
        "",
        f"**Input status: `{target['input_status']}`.** This inspection does not itself approve the target for research use.",
        "",
        "## Structure source",
        "",
        f"- File: `{inspection.path.name}` ({inspection.format}); source: `{target['structure_sources'][0]['uri']}`; SHA256: `{inspection.sha256}`.",
        f"- Models parsed: {inspection.model_count}.",
        "- Coordinate-observation mapping uses model 1 only.",
        f"- Experimental method: {inspection.experimental_method or 'not recorded'}.",
        f"- Resolution (Å): {inspection.resolution_angstrom if inspection.resolution_angstrom is not None else 'not recorded'}.",
        "",
        "## Sequence references",
        "",
        "| Accession | FASTA ID | Species annotation | Length | Sequence SHA256 | FASTA source | Special/ambiguous symbols |",
        "| --- | --- | --- | ---: | --- | --- | --- |",
    ]
    for accession, record in references.items():
        source_uri = next(
            (
                item["source"]["uri"]
                for item in target["evidence"]
                if item["source"]["source_id"] == accession
            ),
            record.source_uri,
        )
        lines.append(
            f"| {accession} | {record.record_id} | {record.species or 'not recorded'} | {len(record.sequence)} | `{record.sequence_sha256}` | `{source_uri}` | {', '.join(record.special_residues) or 'none'} |"
        )
    lines.extend(
        [
            "",
            "## Chain roles and observed molecules",
            "",
            "| Chain | Author chain | Entity | Molecule type | Role | Sequence length | Special symbols | Observed residues | Reference match | Description |",
            "| --- | --- | --- | --- | --- | ---: | --- | ---: | --- | --- |",
        ]
    )
    for chain in chains:
        match = "not compared"
        if chain.match_status == "matched":
            match = f"{chain.match_accession}; identity={chain.match_identity:.3f}; coverage={chain.match_coverage:.3f}"
        elif chain.match_status != "not_compared":
            match = chain.match_status
        description = " ".join((chain.description.replace("|", "/") or "not recorded").split())
        lines.append(
            f"| {chain.chain_id} | {chain.auth_asym_id} | {chain.entity_id} | {chain.molecule_type} | {chain.match_role} | {len(chain.sequence)} | {', '.join(sorted(set(chain.sequence) - STANDARD_AA)) or 'none'} | {chain.observed_residue_count} | {match} | {description} |"
        )
    lines.extend(["", "## Numbering, design region, and limits", ""])
    matched_count = sum(chain.match_status == "matched" for chain in chains)
    lines.append(f"- Reference-matched polymer chains: {matched_count}; residue correspondence is written to `residue_map.csv` with both reference and construct positions, author residue numbers, insertion codes, and coordinate-observation status.")
    if design_regions:
        for region in design_regions:
            lines.append(
                f"- Explicit design region: chain `{region['chain_id']}`, {region['start_residue']}–{region['end_residue']} `{region['numbering_scheme']}`; evidence key `{region['evidence_id']}`. No other chain is concatenated into this template."
            )
    else:
        lines.append("- No single-chain generator subunit or design region has been selected; the design-region table is empty. This is intentional until the responsible team records the choice and evidence.")
    if max_generator_length is None:
        lines.append("- Backend sequence-length limit: not checked because no verified backend-specific limit was supplied. No sequence was truncated.")
    elif design_regions:
        for region in design_regions:
            span = region["end_residue"] - region["start_residue"] + 1
            outcome = "within limit" if span <= max_generator_length else "exceeds limit; review required"
            lines.append(f"- Region span {span} aa versus configured limit {max_generator_length} aa: {outcome}. No automatic truncation was applied.")
            selected = next(chain for chain in chains if chain.chain_id == region["chain_id"])
            special = sorted(set(selected.sequence) - STANDARD_AA)
            if special:
                lines.append(f"- Selected chain contains ambiguous/nonstandard sequence symbols {', '.join(special)}; backend support must be checked before generation.")
    else:
        lines.append(f"- Backend limit {max_generator_length} aa was supplied, but no subunit/region is selected; length compatibility is not checked. No sequence was truncated.")
    if not any(chain.match_role == "alpha5" for chain in chains):
        lines.append("- WARNING: no structure chain was matched to the configured alpha5 reference sequence.")
    if not any(chain.match_role == "beta1" for chain in chains):
        lines.append("- WARNING: no structure chain was matched to the configured beta1 reference sequence.")
    lines.extend(["", "## Interface constraints", ""])
    if interface_constraints:
        lines.extend([
            "| ID | Chain | Residue | Numbering | Type | Source | Evidence grade | Interpretation |",
            "| --- | --- | ---: | --- | --- | --- | --- | --- |",
        ])
        for constraint in interface_constraints:
            note = " ".join(constraint["note"].replace("|", "/").split())
            displayed_residue = f"{constraint['residue_number']}{constraint['insertion_code']}"
            lines.append(
                f"| {constraint['constraint_id']} | {constraint['chain_id']} | {displayed_residue} | {constraint['numbering_scheme']} | {constraint['constraint_type']} | {constraint['source_id']} (`{constraint['source_uri']}`, SHA256 `{constraint['source_sha256']}`) | {constraint['evidence_grade']} | {note} |"
            )
    else:
        lines.append("`interface_constraints.csv` contains its schema header and zero rows. No unverified contact, RGD site, or mechanism hypothesis was promoted to a design constraint.")
    lines.append("")
    context = _case_context(inspection.structure_id)
    if context:
        lines.extend(["## Public reference case context", "", context, "", "The supplied reference notes state that these are not Gal-3/alpha5beta1 experimental complexes and have not been approved as formal project inputs.", ""])
    if approval_note:
        lines.extend(["## Research approval note", "", approval_note, ""])
    else:
        lines.extend(["## Research input boundary", "", "Public sequence and structure references remain unconfirmed. Species, construct, receptor chain assignment, design region, and assay plan require project-team confirmation before research mode.", ""])
    lines.extend(["## Reproducibility", "", f"- Target schema version: {target['schema_version']}.", f"- Structure source hash: `{inspection.sha256}`.", "- FASTA file hashes and sequence hashes are recorded in `target.json`.", "- All structure chains, including proteins, peptides, glycans, ions, and other ligands, are listed in `chain_map.csv` and `molecule_inventory.csv`.", ""])
    return "\n".join(lines)


def _validate_design_regions(
    regions: Iterable[Mapping[str, Any]] | None,
    chains_by_id: Mapping[str, StructureChain],
) -> list[dict[str, Any]]:
    result: list[dict[str, Any]] = []
    allowed_numbering = {"construct_sequence", "label_seq_id", "auth_residue_number"}
    for item in regions or ():
        region = dict(item)
        chain_id = str(region.get("chain_id", ""))
        chain = chains_by_id.get(chain_id)
        start, end = region.get("start_residue"), region.get("end_residue")
        scheme = str(region.get("numbering_scheme", ""))
        evidence_id = str(region.get("evidence_id", ""))
        if chain is None or chain.match_role not in {"alpha5", "beta1"}:
            raise _input_error("Design region must select a sequence-matched alpha5 or beta1 chain.", "design_region.chain_id", "Use one explicit receptor subunit chain ID from chain_map.csv.")
        if type(start) is not int or type(end) is not int or start < 1 or end < start:
            raise _input_error("Design region requires positive start/end positions with end >= start.", "design_region", "Correct the 1-based residue interval.")
        if scheme not in allowed_numbering:
            raise _input_error(f"Unsupported numbering scheme: {scheme!r}", "design_region.numbering_scheme", "Use construct_sequence, label_seq_id, or auth_residue_number and preserve that numbering in reports.")
        if not evidence_id:
            raise _input_error("Design region requires an evidence_id.", "design_region.evidence_id", "Record the source for the selected region.")
        if scheme in {"construct_sequence", "label_seq_id"} and end > len(chain.sequence):
            raise _input_error("Design region exceeds the selected construct sequence.", "design_region.end_residue", "Review the construct mapping; do not truncate the sequence automatically.")
        if scheme == "auth_residue_number":
            auth_numbers = [int(row["auth_residue_number"]) for row in chain.coordinates.values() if row.get("auth_residue_number") not in {None, ""} and str(row["auth_residue_number"]).lstrip("-").isdigit()]
            if start not in auth_numbers or end not in auth_numbers:
                raise _input_error("Design region endpoints are not present in author residue numbering.", "design_region", "Use exact author residue numbers or choose construct/label numbering.")
        normalized = {
            "schema_version": 1,
            "chain_id": chain_id,
            "start_residue": start,
            "end_residue": end,
            "numbering_scheme": scheme,
            "evidence_id": evidence_id,
        }
        validate_record("target", {
            "schema_version": 1,
            "target_id": "target_check",
            "target_version": "target_v1",
            "species": None,
            "accessions": [],
            "constructs": [],
            "chain_roles": [],
            "sequence_hashes": {},
            "structure_sources": [],
            "residue_map_path": None,
            "design_region": [normalized],
            "input_status": "unconfirmed",
            "evidence": [],
        })
        result.append(normalized)
    if len({region["chain_id"] for region in result}) > 1:
        raise _input_error("A single-chain generator cannot use design regions from multiple receptor chains.", "design_region.chain_id", "Select one subunit for this generator run and preserve the other chain as a separate target component.")
    return result


def _validate_interface_constraints(
    constraints: Iterable[Mapping[str, Any]] | None,
    chains_by_id: Mapping[str, StructureChain],
) -> list[dict[str, Any]]:
    normalized: list[dict[str, Any]] = []
    seen: set[str] = set()
    valid_grades = {"direct", "supporting", "exploratory", "unknown"}
    valid_numbering = {"construct_sequence", "label_seq_id", "auth_residue_number"}
    for index, item in enumerate(constraints or (), start=1):
        row = dict(item)
        constraint_id = str(row.get("constraint_id", ""))
        chain_id = str(row.get("chain_id", ""))
        source_id = str(row.get("source_id", ""))
        source_uri = str(row.get("source_uri", ""))
        evidence_grade = str(row.get("evidence_grade", ""))
        note = str(row.get("note", ""))
        residue_number = row.get("residue_number")
        source_sha256 = row.get("source_sha256")
        if not constraint_id or constraint_id in seen:
            raise _input_error(f"Interface constraint {index} has a missing or duplicate ID.", f"interface_constraints[{index}].constraint_id", "Assign a unique stable constraint ID.")
        if chain_id not in chains_by_id or chains_by_id[chain_id].match_role not in {"alpha5", "beta1"}:
            raise _input_error("Interface constraints must refer to a sequence-matched alpha5 or beta1 chain.", f"interface_constraints[{index}].chain_id", "Choose a receptor chain from chain_map.csv.")
        numbering_scheme = str(row.get("numbering_scheme", ""))
        if type(residue_number) is not int:
            raise _input_error("Interface constraint residue_number must be an integer.", f"interface_constraints[{index}].residue_number", "Use the integer position in the declared numbering scheme.")
        if numbering_scheme not in valid_numbering:
            raise _input_error("Interface constraint has an unsupported numbering scheme.", f"interface_constraints[{index}].numbering_scheme", "Use construct_sequence, label_seq_id, or auth_residue_number.")
        chain = chains_by_id[chain_id]
        insertion_code = str(row.get("insertion_code", "") or "")
        if numbering_scheme in {"construct_sequence", "label_seq_id"}:
            if residue_number < 1 or residue_number > len(chain.sequence):
                raise _input_error("Interface constraint position is outside the selected chain sequence.", f"interface_constraints[{index}].residue_number", "Use a position present in the selected chain's declared numbering scheme.")
            if insertion_code:
                raise _input_error("Insertion codes apply only to author residue numbering.", f"interface_constraints[{index}].insertion_code", "Clear insertion_code or use auth_residue_number numbering.")
        else:
            auth_matches = [
                coordinate
                for coordinate in chain.coordinates.values()
                if coordinate.get("auth_residue_number") not in {None, ""}
                and str(coordinate["auth_residue_number"]) == str(residue_number)
            ]
            if not auth_matches:
                raise _input_error("Interface constraint position is absent from author residue numbering.", f"interface_constraints[{index}].residue_number", "Use an author residue number recorded in residue_map.csv.")
            insertion_codes = {str(coordinate.get("insertion_code", "") or "") for coordinate in auth_matches}
            if insertion_code and insertion_code not in insertion_codes:
                raise _input_error("Interface constraint insertion code is absent from author residue numbering.", f"interface_constraints[{index}].insertion_code", "Use an insertion code recorded in residue_map.csv.")
            if not insertion_code and any(insertion_codes):
                raise _input_error("Interface constraint author number uses an insertion code.", f"interface_constraints[{index}].insertion_code", "Supply the insertion_code recorded in residue_map.csv.")
        if not row.get("constraint_type"):
            raise _input_error("Interface constraint requires numbering_scheme and constraint_type.", f"interface_constraints[{index}]", "Name the numbering system and the constraint being represented.")
        if evidence_grade not in valid_grades:
            raise _input_error("Interface constraint requires a declared evidence grade.", f"interface_constraints[{index}].evidence_grade", "Use direct, supporting, exploratory, or unknown.")
        if not source_id or not source_uri or not re.fullmatch(r"[a-f0-9]{64}", str(source_sha256 or "")):
            raise _input_error("Interface constraint requires a source ID, URI, and SHA256.", f"interface_constraints[{index}].source", "Record a traceable source and its SHA256 before adding a constraint.")
        if not note:
            raise _input_error("Interface constraint requires an interpretation note.", f"interface_constraints[{index}].note", "Explain what the source supports and what it does not support.")
        seen.add(constraint_id)
        normalized.append(
            {
                "constraint_id": constraint_id,
                "chain_id": chain_id,
                "residue_number": residue_number,
                "insertion_code": str(row.get("insertion_code", "") or ""),
                "numbering_scheme": numbering_scheme,
                "constraint_type": str(row["constraint_type"]),
                "source_id": source_id,
                "source_uri": source_uri,
                "source_sha256": str(source_sha256),
                "evidence_grade": evidence_grade,
                "note": note,
            }
        )
    return normalized


def _write_package(
    output_dir: Path,
    target: dict[str, Any],
    chains: list[StructureChain],
    residue_rows: list[dict[str, Any]],
    molecule_rows: list[dict[str, Any]],
    inspection: StructureInspection,
    references: Mapping[str, SequenceRecord],
    design_regions: list[dict[str, Any]],
    interface_constraints: list[dict[str, Any]],
    *,
    max_generator_length: int | None,
    approval_note: str | None,
    generator_reason: str | None,
) -> TargetPackage:
    final_dir = output_dir.expanduser().resolve(strict=False)
    if final_dir.exists():
        raise _input_error(f"Target package directory already exists: {final_dir}", "output_dir", "Choose a new directory; target package generation does not overwrite prior evidence.")
    parent = final_dir.parent
    try:
        parent.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(prefix=f".{final_dir.name}.target-", dir=parent)).resolve()
    except OSError as exc:
        raise _input_error(f"Cannot create target package directory: {exc}", "output_dir", "Choose a writable parent directory.") from exc
    moved = False
    try:
        chain_path = staging / "chain_map.csv"
        residue_path = staging / "residue_map.csv"
        molecule_path = staging / "molecule_inventory.csv"
        constraint_path = staging / "interface_constraints.csv"
        target_path = staging / "target.json"
        report_path = staging / "target_check_report.md"
        chain_rows: list[dict[str, Any]] = []
        for chain in chains:
            chain_rows.append(
                {
                    "chain_id": chain.chain_id,
                    "label_asym_id": chain.label_asym_id,
                    "auth_asym_id": chain.auth_asym_id,
                    "entity_id": chain.entity_id,
                    "entity_type": chain.entity_type,
                    "description": chain.description,
                    "polymer_type": chain.polymer_type,
                    "molecule_type": chain.molecule_type,
                    "role": chain.match_role,
                    "construct_id": f"construct_{chain.match_accession}" if chain.match_accession else "",
                    "sequence_sha256": chain.sequence_sha256 or "",
                    "sequence_length": len(chain.sequence),
                    "special_residues": ";".join(sorted(set(chain.sequence) - STANDARD_AA)),
                    "observed_residue_count": chain.observed_residue_count,
                    "component_ids": ";".join(chain.component_ids),
                    "match_identity": f"{chain.match_identity:.6f}" if chain.match_identity is not None else "",
                    "match_coverage": f"{chain.match_coverage:.6f}" if chain.match_coverage is not None else "",
                    "match_status": chain.match_status,
                }
            )
        _write_csv(chain_path, CHAIN_COLUMNS, chain_rows)
        _write_csv(residue_path, RESIDUE_COLUMNS, residue_rows)
        _write_csv(molecule_path, MOLECULE_COLUMNS, molecule_rows)
        _write_csv(constraint_path, CONSTRAINT_COLUMNS, interface_constraints)
        target_path.write_text(dump_json(target, pretty=True) + "\n", encoding="utf-8")
        generator_status = {
            "schema_version": 1,
            "target_id": target["target_id"],
            "input_status": target["input_status"],
            "status": "selected" if design_regions else "not_selected",
            "chain_id": design_regions[0]["chain_id"] if design_regions else None,
            "design_regions": design_regions,
            "selection_reason": generator_reason,
            "sequence_policy": "A single receptor subunit and explicit region are selected; alpha5 and beta1 are never concatenated.",
        }
        (staging / "generator_template_selection.json").write_text(dump_json(generator_status, pretty=True) + "\n", encoding="utf-8")
        report = _render_report(target, inspection, chains, references, design_regions, interface_constraints, max_generator_length, approval_note)
        report_path.write_text(report, encoding="utf-8")
        if final_dir.exists():
            raise _input_error(f"Target package directory appeared during generation: {final_dir}", "output_dir", "Choose a new output directory.")
        os.replace(staging, final_dir)
        moved = True
    except PeptideDataError:
        raise
    except (OSError, ValueError) as exc:
        raise _input_error(f"Could not write target package: {exc}", "output_dir", "Check write permissions and use a new output directory.") from exc
    finally:
        if not moved and staging.exists():
            if staging.parent.resolve() == parent.resolve() and staging.name.startswith(f".{final_dir.name}.target-"):
                shutil.rmtree(staging, ignore_errors=True)
    return TargetPackage(
        output_dir=final_dir,
        target_path=final_dir / "target.json",
        chain_map_path=final_dir / "chain_map.csv",
        residue_map_path=final_dir / "residue_map.csv",
        molecule_inventory_path=final_dir / "molecule_inventory.csv",
        constraints_path=final_dir / "interface_constraints.csv",
        report_path=final_dir / "target_check_report.md",
        target_id=target["target_id"],
        input_status=target["input_status"],
    )


def build_target_package(
    structure_path: str | Path,
    reference_fastas: Mapping[str, str | Path],
    output_dir: str | Path,
    *,
    reference_roles: Mapping[str, str] | None = None,
    species: str | None = None,
    target_id: str | None = None,
    target_version: str = "target_v1",
    input_status: str = "unconfirmed",
    design_regions: Iterable[Mapping[str, Any]] | None = None,
    max_generator_length: int | None = None,
    approval_note: str | None = None,
    generator_reason: str | None = None,
    fasta_uris: Mapping[str, str] | None = None,
    structure_uri: str | None = None,
    interface_constraints: Iterable[Mapping[str, Any]] | None = None,
) -> TargetPackage:
    """Create a provenance-rich target package without approving reference inputs implicitly."""
    if input_status not in {"unconfirmed", "ready"}:
        raise _input_error("Target package input_status must be unconfirmed or ready.", "input_status", "Use unconfirmed until the research team approves the target.")
    if max_generator_length is not None and (type(max_generator_length) is not int or max_generator_length < 1):
        raise _input_error("max_generator_length must be a positive integer.", "max_generator_length", "Supply a backend-verified positive sequence limit or leave it unset.")
    if input_status == "ready" and not approval_note:
        raise _input_error("A target cannot be marked ready without an approval note.", "approval_note", "Record the research team's explicit target approval and scope.")
    if fasta_uris and set(fasta_uris) - set(reference_fastas):
        raise _input_error("FASTA source URIs include an accession without a reference FASTA.", "fasta_uris", "Use one source URI for each supplied accession.")
    for accession, uri in {**(fasta_uris or {}), **({"structure": structure_uri} if structure_uri else {})}.items():
        if not isinstance(uri, str) or not uri or len(uri) > 2048:
            raise _input_error(f"Invalid source URI for {accession}.", "source_uri", "Use a non-empty source URI no longer than 2048 characters.")

    structure = inspect_structure(structure_path)
    roles = dict(DEFAULT_REFERENCE_ROLES if reference_roles is None else reference_roles)
    for accession, role in roles.items():
        if role not in {"alpha5", "beta1", "reference_protein", "other"}:
            raise _input_error(f"Unsupported role {role!r} for accession {accession}.", "reference_roles", "Use alpha5, beta1, reference_protein, or other.")
    references: dict[str, SequenceRecord] = {}
    for accession, fasta_path in reference_fastas.items():
        parsed = parse_fasta(fasta_path, accession=accession)
        if len(parsed) != 1:
            raise _input_error(f"Reference FASTA for {accession} must contain exactly one record.", f"reference_fastas.{accession}", "Split multi-record FASTA files or provide one accession per file.")
        references[accession] = parsed[0]
    if len(references) != len(reference_fastas):
        raise _input_error("Reference FASTA accessions must be unique.", "reference_fastas", "Provide one unique mapping entry per accession.")
    observed_species = {record.species for record in references.values() if record.species}
    if species is None:
        species_value = next(iter(observed_species)) if len(observed_species) == 1 else None
    else:
        species_value = species.strip()
        if not species_value:
            raise _input_error("Species cannot be empty.", "species", "Use the species name confirmed for this target.")
        mismatches = [accession for accession, record in references.items() if record.species and record.species.casefold() != species_value.casefold()]
        if mismatches:
            raise _input_error(
                f"Species {species_value!r} conflicts with FASTA annotations for: {', '.join(mismatches)}.",
                "species",
                "Use sequences from the selected species or explicitly handle ortholog references in a separate documented comparison.",
            )

    for chain in structure.chains:
        _reference_match(chain, references)
        chain.match_role = _role_for_chain(chain, roles)
    target_id = target_id or f"target_{re.sub(r'[^A-Za-z0-9]+', '_', structure.structure_id).strip('_').lower()}"
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9._:-]{0,127}", target_id):
        raise _input_error("Invalid target_id.", "target_id", "Use a stable identifier beginning with a letter.")
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9._:-]{0,127}", target_version):
        raise _input_error("Invalid target_version.", "target_version", "Use a version identifier beginning with a letter.")

    chains_by_id = {chain.chain_id: chain for chain in structure.chains}
    normalized_regions = _validate_design_regions(design_regions, chains_by_id)
    normalized_constraints = _validate_interface_constraints(interface_constraints, chains_by_id)
    if normalized_regions and not generator_reason:
        raise _input_error("An explicit generator region requires its selection reason.", "generator_reason", "Record why this single subunit and region were selected.")
    if input_status == "ready":
        present_roles = {chain.match_role for chain in structure.chains}
        if not {"alpha5", "beta1"}.issubset(present_roles) or not normalized_regions or not species_value:
            raise _input_error("Ready status requires confirmed species, matched alpha5/beta1 chains, and a documented design region.", "input_status", "Keep the profile unconfirmed until all required target inputs are explicitly set.")

    accession_to_reference = references
    constructs = [
        {
            "schema_version": 1,
            "construct_id": f"construct_{record.accession}",
            "accession": record.accession,
            "sequence_sha256": record.sequence_sha256,
            "sequence_length": len(record.sequence),
            "species": record.species,
            "note": "Reference FASTA sequence; not evidence that this exact construct was used in an experiment.",
        }
        for record in references.values()
    ]
    structure_source = _source_reference(
        structure.path,
        structure.sha256,
        source_id=structure.structure_id,
        source_uri=structure_uri,
    )
    evidence: list[dict[str, Any]] = []
    for accession, record in references.items():
        source = _source_reference(
            record.source_path,
            record.source_sha256,
            source_id=accession,
            source_uri=(fasta_uris or {}).get(accession, record.source_uri),
        )
        evidence.append(
            {
                "schema_version": 1,
                "claim": f"Reference sequence for {accession}; FASTA annotation species={record.species or 'not recorded'}.",
                "source": source,
                "grade": "direct",
                "note": "Reference sequence only; does not establish the project's experimental species or construct.",
            }
        )
    evidence.append(
        {
            "schema_version": 1,
            "claim": f"Coordinate structure parsed from {structure.structure_id} ({structure.format}).",
            "source": structure_source,
            "grade": "direct",
            "note": "Coordinate observation is not proof of a formal project target or a Gal-3/alpha5beta1 complex.",
        }
    )
    for region in normalized_regions:
        evidence.append(
            {
                "schema_version": 1,
                "claim": f"Generator subunit/region selection for chain {region['chain_id']} ({region['start_residue']}-{region['end_residue']} {region['numbering_scheme']}): {generator_reason}",
                "source": {
                    "schema_version": 1,
                    "source_type": "other",
                    "source_id": region["evidence_id"],
                    "uri": None,
                    "file_sha256": None,
                    "accessed_at": datetime.now().astimezone().isoformat(timespec="seconds"),
                    "note": "Explicit user/research-team decision supplied to target intake.",
                },
                "grade": "direct",
                "note": None,
            }
        )
    if approval_note:
        evidence.append(
            {
                "schema_version": 1,
                "claim": f"Research-team target approval: {approval_note}",
                "source": {
                    "schema_version": 1,
                    "source_type": "other",
                    "source_id": "research_team_approval",
                    "uri": None,
                    "file_sha256": None,
                    "accessed_at": datetime.now().astimezone().isoformat(timespec="seconds"),
                    "note": "Approval statement supplied by the caller; retain the approved source in project records.",
                },
                "grade": "direct",
                "note": None,
            }
        )
    for constraint in normalized_constraints:
        evidence.append(
            {
                "schema_version": 1,
                "claim": f"Interface constraint {constraint['constraint_id']}: {constraint['constraint_type']} at {constraint['chain_id']} {constraint['residue_number']} ({constraint['numbering_scheme']}).",
                "source": {
                    "schema_version": 1,
                    "source_type": "url" if constraint["source_uri"].casefold().startswith(("https://", "http://")) else "local_file",
                    "source_id": constraint["source_id"],
                    "uri": constraint["source_uri"],
                    "file_sha256": constraint["source_sha256"],
                    "accessed_at": datetime.now().astimezone().isoformat(timespec="seconds"),
                    "note": constraint["note"],
                },
                "grade": constraint["evidence_grade"],
                "note": constraint["note"],
            }
        )

    target = {
        "schema_version": 1,
        "target_id": target_id,
        "target_version": target_version,
        "species": species_value,
        "accessions": list(references),
        "constructs": constructs,
        "chain_roles": [
            {
                "schema_version": 1,
                "chain_id": chain.chain_id,
                "role": chain.match_role,
                "construct_id": f"construct_{chain.match_accession}" if chain.match_accession else None,
                "sequence_sha256": chain.sequence_sha256,
                "note": (
                    f"label_asym={chain.label_asym_id}; auth_asym={chain.auth_asym_id}; entity={chain.entity_id}; "
                    f"type={chain.molecule_type}; description={chain.description[:1200]}; match={chain.match_status}; "
                    f"identity={chain.match_identity:.4f}; coverage={chain.match_coverage:.4f}"
                    if chain.match_accession and chain.match_identity is not None and chain.match_coverage is not None
                    else f"label_asym={chain.label_asym_id}; auth_asym={chain.auth_asym_id}; entity={chain.entity_id}; type={chain.molecule_type}; description={chain.description[:1500]}"
                )[:2048],
            }
            for chain in structure.chains
        ],
        "sequence_hashes": {accession: record.sequence_sha256 for accession, record in references.items()},
        "structure_sources": [structure_source],
        "residue_map_path": "residue_map.csv",
        "design_region": normalized_regions,
        "input_status": input_status,
        "evidence": evidence,
    }
    validate_record("target", target)

    residue_rows: list[dict[str, Any]] = []
    for chain in structure.chains:
        if chain.match_accession is None:
            continue
        reference = accession_to_reference[chain.match_accession]
        role = roles.get(chain.match_accession, "reference_protein")
        residue_rows.extend(_residue_rows(target_id, chain, reference, role))
    return _write_package(
        Path(output_dir),
        target,
        structure.chains,
        residue_rows,
        structure.molecule_rows,
        structure,
        references,
        normalized_regions,
        normalized_constraints,
        max_generator_length=max_generator_length,
        approval_note=approval_note,
        generator_reason=generator_reason,
    )
