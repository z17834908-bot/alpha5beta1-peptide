"""Project initialization and validated peptide pipeline configuration."""

from __future__ import annotations

import copy
import json
import os
import re
import shutil
import tempfile
import uuid
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Mapping

from .schemas import PeptideDataError, dump_json, validate_config, validate_record


DEFAULT_CONFIG_PATH = Path(__file__).resolve().parents[2] / "config" / "peptide_pipeline_config.json"
CONFIG_FILENAME = "peptide_pipeline_config.json"
RESOLVED_CONFIG_FILENAME = "config.resolved.json"
RUN_SUBDIRECTORIES = (
    "logs",
    "candidates",
    "properties",
    "selection",
    "structures",
    "experiments/raw",
    "iteration",
    "reports",
    "exports",
)


@dataclass(frozen=True)
class ProjectLayout:
    """Paths created for one independent peptide project and its first run."""

    project_dir: Path
    config_path: Path
    target_path: Path
    run_dir: Path
    resolved_config_path: Path
    project_id: str
    project_mode: str


def _error(message: str, field: str, action: str) -> PeptideDataError:
    return PeptideDataError(
        "input.invalid",
        message,
        field_or_candidate=field,
        next_action=action,
    )


def _read_json_object(path: Path, *, label: str) -> dict[str, Any]:
    try:
        with path.open("r", encoding="utf-8") as handle:
            value = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        raise _error(
            f"Cannot read {label} at {path}: {exc}",
            label,
            "Check the path, encoding, JSON syntax, and read permissions.",
        ) from exc
    if not isinstance(value, dict):
        raise _error(f"{label} must contain a JSON object.", label, "Provide a JSON object.")
    return value


def _default_config() -> dict[str, Any]:
    return _read_json_object(DEFAULT_CONFIG_PATH, label="default_config")


def _deep_merge(base: Mapping[str, Any], overlay: Mapping[str, Any]) -> dict[str, Any]:
    merged = copy.deepcopy(dict(base))
    for key, value in overlay.items():
        if isinstance(value, Mapping) and isinstance(merged.get(key), Mapping):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = copy.deepcopy(value)
    return merged


def _probe_write(directory: Path) -> None:
    probe_name: str | None = None
    try:
        with tempfile.NamedTemporaryFile(prefix=".peptide-write-check-", dir=directory, delete=False) as probe:
            probe_name = probe.name
    except OSError as exc:
        raise _error(
            f"Directory is not writable: {directory}: {exc}",
            "output_dir",
            "Choose a writable run directory or grant write access.",
        ) from exc
    finally:
        if probe_name is not None:
            try:
                Path(probe_name).unlink()
            except OSError as exc:
                raise _error(
                    f"Could not remove the temporary write check in {directory}: {exc}",
                    "output_dir",
                    "Check directory permissions and remove the named write-check file.",
                ) from exc


def _resolve_path(value: str, *, config_dir: Path, field: str) -> Path:
    try:
        raw = Path(value).expanduser()
        return (raw if raw.is_absolute() else config_dir / raw).resolve(strict=False)
    except (OSError, RuntimeError, ValueError) as exc:
        raise _error(
            f"Cannot resolve {field} path {value!r}: {exc}",
            field,
            "Use a valid absolute path or a path relative to the configuration file.",
        ) from exc


def _check_readable_file(path: Path, *, field: str) -> None:
    try:
        with path.open("rb") as handle:
            handle.read(1)
    except OSError as exc:
        raise _error(
            f"File is not readable: {path}: {exc}",
            field,
            "Check the file path and read permissions.",
        ) from exc


def _check_readable_directory(path: Path, *, field: str) -> None:
    try:
        with os.scandir(path) as entries:
            next(entries, None)
    except OSError as exc:
        raise _error(
            f"Directory is not readable: {path}: {exc}",
            field,
            "Check the directory path and read permissions.",
        ) from exc


def _inside_project(path: Path, project_dir: Path) -> bool:
    try:
        path.relative_to(project_dir)
        return path != project_dir
    except ValueError:
        return False


def _find_project_root(config_dir: Path) -> Path:
    """Use project.json when resolving a frozen config stored below the project root."""
    current = config_dir.resolve(strict=False)
    for candidate in (current, *current.parents):
        if (candidate / "project.json").is_file():
            return candidate
    return current


def _validate_target(path: Path, *, project_mode: str) -> dict[str, Any]:
    if not path.is_file():
        raise _error(
            f"Target profile does not exist or is not a file: {path}",
            "target_file",
            "Provide a readable target JSON profile before resolving the run configuration.",
        )
    _check_readable_file(path, field="target_file")
    target = _read_json_object(path, label="target_file")
    validate_record("target", target)
    if project_mode == "research" and target["input_status"] != "ready":
        raise _error(
            f"Research mode requires target input_status='ready'; received {target['input_status']!r}.",
            "target_file/input_status",
            "Freeze and validate the formal target profile before creating a research project.",
        )
    return target


def _validate_domain(config: dict[str, Any]) -> None:
    min_length, max_length = config["generation"]["length_aa"]
    if min_length > max_length:
        raise _error(
            f"Invalid peptide length interval [{min_length}, {max_length}].",
            "generation.length_aa",
            "Set the minimum peptide length no greater than the maximum.",
        )

    limits = config["selection"]
    property_limit = limits["property_evaluation_limit"]
    structure_limit = limits["structure_candidate_limit"]
    experiment_limit = limits["experiment_candidate_limit"]
    reserve_limit = limits["reserve_candidate_limit"]
    if structure_limit > property_limit:
        raise _error(
            "The structure shortlist cannot exceed the property-evaluation limit.",
            "selection.structure_candidate_limit",
            "Increase the property-evaluation limit or reduce the structure shortlist.",
        )
    if experiment_limit + reserve_limit > structure_limit:
        raise _error(
            "Experiment and reserve candidates together exceed the structure shortlist.",
            "selection.experiment_candidate_limit",
            "Reduce the experiment/reserve counts or increase the structure shortlist.",
        )

    optimization = config["optimization"]
    if (optimization["backend"] == "none") != (optimization["mode"] == "disabled"):
        raise _error(
            "Optimization backend and mode conflict.",
            "optimization",
            "Use backend='none' with mode='disabled', or select an enabled backend mode.",
        )

    structure = config["structure"]
    valid_execution = {
        "colabfold": {"local_wsl", "external"},
        "import": {"import_results"},
        "none": {"disabled"},
    }
    if structure["execution"] not in valid_execution[structure["backend"]]:
        raise _error(
            "Structure backend and execution location conflict.",
            "structure.execution",
            "Choose local_wsl/external for ColabFold, import_results for imported results, or disabled for no structure run.",
        )


def load_config(
    config_path: str | Path,
    overrides: Mapping[str, Any] | None = None,
    *,
    save_resolved: bool = True,
    overwrite_resolved: bool = False,
) -> dict[str, Any]:
    """Merge defaults and user values, resolve paths, validate, and freeze the run config."""
    source = Path(config_path).expanduser().resolve(strict=False)
    if not source.is_file():
        raise _error(f"Configuration file does not exist: {source}", "config_path", "Provide a readable JSON configuration file.")
    user_config = _read_json_object(source, label="config_path")
    merged = _deep_merge(_default_config(), user_config)
    if overrides is not None:
        merged = _deep_merge(merged, overrides)
    dump_json(merged)
    validate_config(merged)
    _validate_domain(merged)

    config_dir = source.parent
    project_dir = _find_project_root(config_dir)
    resolved = copy.deepcopy(merged)
    target_path = _resolve_path(merged["target_file"], config_dir=config_dir, field="target_file")
    if not _inside_project(target_path, project_dir):
        raise _error(
            f"Target profile must be inside the project directory: {target_path}",
            "target_file",
            "Store the target profile under this project's directory.",
        )
    _validate_target(target_path, project_mode=merged["project_mode"])
    resolved["target_file"] = str(target_path)

    for section, key in (("generation", "model_dir"), ("structure", "params_dir")):
        value = merged[section].get(key)
        if value is None:
            continue
        path = _resolve_path(value, config_dir=config_dir, field=f"{section}.{key}")
        if not path.is_dir():
            raise _error(
                f"Configured resource directory does not exist: {path}",
                f"{section}.{key}",
                "Select an existing readable model/resource directory or leave this optional path unset until installation is verified.",
            )
        _check_readable_directory(path, field=f"{section}.{key}")
        resolved[section][key] = str(path)

    output_path = _resolve_path(merged["output_dir"], config_dir=config_dir, field="output_dir")
    if not _inside_project(output_path, project_dir):
        raise _error(
            f"Run output must be inside its project directory: {output_path}",
            "output_dir",
            "Choose a project-specific relative run directory below the project root.",
        )
    if output_path.exists():
        if not output_path.is_dir():
            raise _error("Run output path is not a directory.", "output_dir", "Choose a directory path for the run output.")
        writable_path = output_path
    else:
        writable_path = output_path.parent
        while not writable_path.exists() and writable_path != writable_path.parent:
            writable_path = writable_path.parent
        if not writable_path.is_dir():
            raise _error("No existing parent directory for run output.", "output_dir", "Create a writable project parent directory.")
    _probe_write(writable_path)
    resolved["output_dir"] = str(output_path)
    validate_config(resolved)

    if save_resolved:
        if not output_path.exists():
            try:
                output_path.mkdir(parents=True, exist_ok=False)
            except OSError as exc:
                raise _error(f"Could not create run directory {output_path}: {exc}", "output_dir", "Choose a new writable run directory.") from exc
        resolved_path = output_path / RESOLVED_CONFIG_FILENAME
        initialization_notice = Path("reports") / "PROJECT_MODE.md"
        existing_artifacts = (
            item
            for item in output_path.rglob("*")
            if item.is_file() and item.relative_to(output_path) != initialization_notice
        )
        if not resolved_path.exists() and next(existing_artifacts, None) is not None:
            raise _error(
                f"Run directory already contains artifacts but has no frozen configuration: {output_path}",
                "output_dir",
                "Choose a new run directory or restore its original resolved configuration before resuming.",
            )
        _write_json_atomic(resolved_path, resolved, overwrite=overwrite_resolved)
    return resolved


def _write_json_atomic(path: Path, value: Mapping[str, Any], *, overwrite: bool) -> None:
    payload = (dump_json(value, pretty=True) + "\n").encode("utf-8")
    if path.exists():
        try:
            current = path.read_bytes()
        except OSError as exc:
            raise _error(f"Cannot read existing resolved configuration: {exc}", "config.resolved", "Check the run directory permissions.") from exc
        if current == payload:
            return
        if not overwrite:
            raise _error(
                f"A different resolved configuration already exists: {path}",
                "config.resolved",
                "Start a new run directory or explicitly request an overwrite after reviewing the existing snapshot.",
            )

    temp_name: str | None = None
    try:
        with tempfile.NamedTemporaryFile(prefix=".config-resolved-", suffix=".tmp", dir=path.parent, delete=False) as temp:
            temp_name = temp.name
            temp.write(payload)
        os.replace(temp_name, path)
    except OSError as exc:
        raise _error(f"Cannot save resolved configuration {path}: {exc}", "config.resolved", "Check run-directory write permissions and available storage.") from exc
    finally:
        if temp_name is not None and os.path.exists(temp_name):
            try:
                os.unlink(temp_name)
            except OSError:
                pass


def _placeholder_target() -> dict[str, Any]:
    return {
        "schema_version": 1,
        "target_id": "target_unconfirmed",
        "target_version": "target_v1",
        "species": None,
        "accessions": [],
        "constructs": [],
        "chain_roles": [],
        "sequence_hashes": {},
        "structure_sources": [],
        "residue_map_path": None,
        "design_region": [],
        "input_status": "unconfirmed",
        "evidence": [],
    }


def _safe_project_id(value: str) -> bool:
    return re.fullmatch(r"[A-Za-z][A-Za-z0-9._:-]{0,127}", value) is not None


def init_project(
    project_dir: str | Path,
    *,
    mode: str = "method_demo",
    target_file: str | Path | None = None,
    project_id: str | None = None,
    title: str | None = None,
    config_overrides: Mapping[str, Any] | None = None,
) -> ProjectLayout:
    """Create a new project and initial run without reusing an existing directory."""
    if mode not in {"method_demo", "research"}:
        raise _error("Project mode must be 'method_demo' or 'research'.", "project_mode", "Choose one of the supported project modes.")
    if project_id is None:
        project_id = f"project_{uuid.uuid4().hex[:12]}"
    if not _safe_project_id(project_id):
        raise _error("Invalid project_id.", "project_id", "Use a stable identifier starting with a letter and containing only letters, digits, dot, underscore, colon, or hyphen.")
    if config_overrides and "project_mode" in config_overrides and config_overrides["project_mode"] != mode:
        raise _error("Config override project_mode conflicts with init mode.", "project_mode", "Use the same mode in init and configuration overrides.")
    if config_overrides and "target_file" in config_overrides:
        raise _error("init_project manages the project target_file path.", "target_file", "Pass a source target_file argument; the profile will be copied into the project.")

    final_dir = Path(project_dir).expanduser().resolve(strict=False)
    if final_dir.exists():
        raise _error(
            f"Project directory already exists: {final_dir}",
            "project_dir",
            "Choose a new project directory; initialization never overwrites an existing project or run.",
        )
    if mode == "research" and target_file is None:
        raise _error(
            "Research mode requires a target profile with input_status='ready'.",
            "target_file",
            "Supply the research team's approved target JSON profile.",
        )

    target_source: Path | None = None
    target_record: dict[str, Any]
    if target_file is None:
        target_record = _placeholder_target()
        validate_record("target", target_record)
    else:
        target_source = Path(target_file).expanduser().resolve(strict=False)
        if not target_source.is_file():
            raise _error(f"Target source does not exist: {target_source}", "target_file", "Provide a readable target JSON file.")
        _check_readable_file(target_source, field="target_file")
        target_record = _read_json_object(target_source, label="target_file")
        validate_record("target", target_record)
        if mode == "research" and target_record["input_status"] != "ready":
            raise _error(
                "Research mode requires target input_status='ready'.",
                "target_file/input_status",
                "Confirm the target species, construct, chain mapping, design region, and evidence before initializing a research project.",
            )

    parent = final_dir.parent
    try:
        parent.mkdir(parents=True, exist_ok=True)
        staging_dir = Path(tempfile.mkdtemp(prefix=f".{final_dir.name}.init-", dir=parent)).resolve()
    except OSError as exc:
        raise _error(f"Cannot create project parent or staging directory: {exc}", "project_dir", "Choose a writable parent directory.") from exc

    moved = False
    try:
        target_path = staging_dir / "targets" / "reference" / "target.json"
        target_path.parent.mkdir(parents=True, exist_ok=True)
        if target_source is None:
            target_path.write_text(dump_json(target_record, pretty=True) + "\n", encoding="utf-8")
        else:
            shutil.copyfile(target_source, target_path)

        template = _default_config()
        if config_overrides:
            template = _deep_merge(template, config_overrides)
        template["schema_version"] = 1
        template["project_mode"] = mode
        template["target_file"] = "targets/reference/target.json"
        config_path = staging_dir / CONFIG_FILENAME
        config_path.write_text(dump_json(template, pretty=True) + "\n", encoding="utf-8")

        target_version = target_record["target_version"]
        project_title = title or f"{'METHOD DEMO' if mode == 'method_demo' else 'RESEARCH'} | {final_dir.name}"
        now = datetime.now().astimezone().isoformat(timespec="seconds")
        project_record = {
            "schema_version": 1,
            "project_id": project_id,
            "project_mode": mode,
            "title": project_title,
            "created_at": now,
            "target_version": target_version,
        }
        validate_record("project", project_record)
        (staging_dir / "project.json").write_text(dump_json(project_record, pretty=True) + "\n", encoding="utf-8")

        notice = (
            "# METHOD DEMO — NOT RESEARCH RESULTS\n\n"
            "This project is a software/method demonstration. Its candidates and predictions are not validated research findings.\n"
            if mode == "method_demo"
            else "# RESEARCH MODE\n\n"
            "This project uses a target profile marked ready. Record approvals, provenance, and experimental evidence in the project artifacts.\n"
        )
        (staging_dir / "README.md").write_text(notice, encoding="utf-8")

        relative_output = template["output_dir"]
        run_path = _resolve_path(relative_output, config_dir=staging_dir, field="output_dir")
        if not _inside_project(run_path, staging_dir):
            raise _error("Run output must be a new directory inside the project.", "output_dir", "Choose a project-specific relative output path.")
        if run_path.exists():
            raise _error(f"Run directory already exists: {run_path}", "output_dir", "Choose a new run directory; initialization does not reuse existing runs.")
        for subdirectory in RUN_SUBDIRECTORIES:
            (run_path / subdirectory).mkdir(parents=True, exist_ok=True)
        report_notice = (
            "# METHOD DEMO — NOT RESEARCH RESULTS\n\n"
            "Every report from this run must retain this mode label and must not present method outputs as validated scientific findings.\n"
            if mode == "method_demo"
            else "# RESEARCH MODE\n\n"
            "Reports from this run must retain the research mode, target version, and evidence provenance.\n"
        )
        (run_path / "reports" / "PROJECT_MODE.md").write_text(report_notice, encoding="utf-8")

        # Validate against the staged project before exposing it at the final path.
        load_config(config_path, save_resolved=False)
        if final_dir.exists():
            raise _error(f"Project directory appeared during initialization: {final_dir}", "project_dir", "Choose a new project directory.")
        os.replace(staging_dir, final_dir)
        moved = True

        final_config_path = final_dir / CONFIG_FILENAME
        resolved = load_config(final_config_path, save_resolved=True)
        final_target = Path(resolved["target_file"])
        final_run = Path(resolved["output_dir"])
        return ProjectLayout(
            project_dir=final_dir,
            config_path=final_config_path,
            target_path=final_target,
            run_dir=final_run,
            resolved_config_path=final_run / RESOLVED_CONFIG_FILENAME,
            project_id=project_id,
            project_mode=mode,
        )
    except PeptideDataError:
        raise
    except (OSError, ValueError) as exc:
        raise _error(f"Project initialization failed: {exc}", "project_dir", "Check the parent directory permissions and configuration values, then use a new project directory.") from exc
    finally:
        if not moved and staging_dir.exists():
            safe_parent = staging_dir.parent.resolve()
            if safe_parent == parent.resolve() and staging_dir.name.startswith(f".{final_dir.name}.init-"):
                shutil.rmtree(staging_dir, ignore_errors=True)
