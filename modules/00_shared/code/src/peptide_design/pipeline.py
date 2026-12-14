"""Signature-checked peptide stage execution, cache validation, and recovery."""

from __future__ import annotations

import copy
import hashlib
import json
import os
import shutil
import tempfile
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence

from .schemas import PeptideDataError, dump_json, validate_relative_path
from .state import (
    WAITING_STATUSES,
    RunDirectoryLock,
    RunStateStore,
    StageStatus,
    atomic_write_json,
    can_transition,
    transition_status,
    utc_now,
)


OutputValidator = Callable[[Path], bool | None]
StageRunner = Callable[["StageContext"], "StageOutcome | None"]
_ID_CHARS = frozenset("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._:-")


def _error(
    message: str,
    field: str,
    action: str,
    *,
    code: str = "input.invalid",
    retryable: bool = False,
) -> PeptideDataError:
    return PeptideDataError(code, message, field_or_candidate=field, retryable=retryable, next_action=action)


def _canonical_bytes(value: Any, *, field: str) -> bytes:
    try:
        return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise _error(f"{field} is not finite JSON-compatible data: {exc}", field, "Use JSON-compatible values and finite numbers.") from exc


def _sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
    except OSError as exc:
        raise _error(f"Cannot hash stage input file {path}: {exc}", "input_files", "Check the file path and read permissions.") from exc
    return digest.hexdigest()


def _validate_stage_id(value: str, field_name: str = "stage_id") -> str:
    if not isinstance(value, str) or not value or len(value) > 96 or any(ch not in _ID_CHARS for ch in value):
        raise _error(f"Invalid {field_name}: {value!r}.", field_name, "Use letters, digits, dot, underscore, colon, or hyphen.")
    return value


@dataclass(frozen=True)
class StageSpec:
    """Serializable stage contract; callbacks remain in the calling process."""

    stage_id: str
    output_paths: tuple[str, ...]
    dependencies: tuple[str, ...] = ()
    input_keys: tuple[str, ...] = ()
    input_files: tuple[str, ...] = ()
    config_keys: tuple[str, ...] = ()
    uses_target: bool = False
    uses_model: bool = False
    per_candidate: bool = False
    definition_version: str = "1"
    output_validators: Mapping[str, OutputValidator] = field(default_factory=dict, compare=False, repr=False)

    def __post_init__(self) -> None:
        _validate_stage_id(self.stage_id)
        if not self.output_paths:
            raise _error(f"Stage {self.stage_id} must declare at least one output.", f"stages.{self.stage_id}.output_paths", "Declare each output that makes a completed stage valid.")
        if len(self.output_paths) != len(set(self.output_paths)):
            raise _error(f"Stage {self.stage_id} declares a duplicate output path.", f"stages.{self.stage_id}.output_paths", "List each output path once.")
        for path in self.output_paths:
            validate_relative_path(path)
        for name, collection in (
            ("dependencies", self.dependencies),
            ("input_keys", self.input_keys),
            ("input_files", self.input_files),
            ("config_keys", self.config_keys),
        ):
            if len(collection) != len(set(collection)):
                raise _error(f"Stage {self.stage_id} has duplicate {name}.", f"stages.{self.stage_id}.{name}", f"List each {name} value once.")
        for key in self.input_files:
            _validate_stage_id(key, f"stages.{self.stage_id}.input_files")
        for key in self.output_validators:
            validate_relative_path(key)
            if key not in self.output_paths:
                raise _error(f"Validator path {key} is not declared as a stage output.", f"stages.{self.stage_id}.output_validators", "Declare the output path before attaching its validator.")
        if not isinstance(self.definition_version, str) or not self.definition_version:
            raise _error("Stage definition_version cannot be empty.", f"stages.{self.stage_id}.definition_version", "Increment this version when stage semantics change.")


@dataclass(frozen=True)
class StageOutcome:
    status: str = StageStatus.COMPLETED.value
    reason: str | None = None
    checkpoint: Any = None

    def __post_init__(self) -> None:
        allowed = {
            StageStatus.COMPLETED.value,
            StageStatus.WAITING_INPUT.value,
            StageStatus.WAITING_EXTERNAL.value,
            StageStatus.WAITING_EXPERIMENT.value,
            StageStatus.SKIPPED.value,
            StageStatus.CANCELLED.value,
        }
        if self.status not in allowed:
            raise _error(f"Runner returned unsupported outcome status {self.status!r}.", "stage.outcome.status", f"Return one of: {', '.join(sorted(allowed))}.")


@dataclass(frozen=True)
class StageExecution:
    stage_id: str
    scope_id: str | None
    status: str
    signature: str | None
    cached: bool
    attempt: int
    outputs: tuple[Mapping[str, Any], ...] = ()
    message: str | None = None


class StageContext:
    """Private work directory and durable checkpoint API passed to one stage runner."""

    def __init__(
        self,
        *,
        stage: StageSpec,
        scope_id: str | None,
        attempt: int,
        signature: str,
        work_dir: Path,
        resume_dir: Path | None,
        checkpoint: Any,
        inputs: Mapping[str, Any],
        input_hashes: Mapping[str, str],
        input_files: Mapping[str, Path],
        config: Mapping[str, Any],
        target_version: str | None,
        target_hash: str | None,
        model_id: str | None,
        weights_sha256: str | None,
        code_revision: str,
        checkpoint_writer: Callable[[Any], None],
    ) -> None:
        self.stage = stage
        self.stage_id = stage.stage_id
        self.scope_id = scope_id
        self.attempt = attempt
        self.signature = signature
        self.work_dir = work_dir
        self.resume_dir = resume_dir
        self.checkpoint = checkpoint
        self.inputs = copy.deepcopy(dict(inputs))
        self.input_hashes = dict(input_hashes)
        self.input_files = dict(input_files)
        self.config = copy.deepcopy(dict(config))
        self.target_version = target_version
        self.target_hash = target_hash
        self.model_id = model_id
        self.weights_sha256 = weights_sha256
        self.code_revision = code_revision
        self._checkpoint_writer = checkpoint_writer

    def output(self, relative_path: str) -> Path:
        safe = validate_relative_path(relative_path)
        if safe not in self.stage.output_paths:
            raise _error(f"Undeclared stage output requested: {safe}.", "stage.output", "Add this path to the stage contract before writing it.")
        path = self.work_dir.joinpath(*safe.split("/"))
        path.parent.mkdir(parents=True, exist_ok=True)
        return path

    def resume_output(self, relative_path: str) -> Path | None:
        safe = validate_relative_path(relative_path)
        if safe not in self.stage.output_paths:
            raise _error(f"Undeclared resume output requested: {safe}.", "stage.output", "Add this path to the stage contract before reading it.")
        if self.resume_dir is None:
            return None
        path = self.resume_dir.joinpath(*safe.split("/"))
        if path.is_file() and not path.is_symlink() and path.stat().st_size > 0:
            return path
        return None

    def save_checkpoint(self, checkpoint: Any) -> None:
        """Persist restart data before returning to the stage runner."""
        _canonical_bytes(checkpoint, field="stage.checkpoint")
        self._checkpoint_writer(copy.deepcopy(checkpoint))
        self.checkpoint = copy.deepcopy(checkpoint)


def _stage_key(stage_id: str, scope_id: str | None) -> str:
    return stage_id if scope_id is None else f"{stage_id}::candidate::{scope_id}"


def _safe_slug(value: str) -> str:
    readable = "".join(ch if ch in _ID_CHARS else "_" for ch in value)[:64].strip("._:-")
    return readable or "stage"


def _config_slice(config: Mapping[str, Any], keys: Sequence[str]) -> dict[str, Any]:
    if "*" in keys:
        if len(keys) != 1:
            raise _error("Wildcard config key cannot be combined with named keys.", "config_keys", "Use only '*' or declare specific dotted paths.")
        return copy.deepcopy(dict(config))
    result: dict[str, Any] = {}
    for dotted in keys:
        parts = dotted.split(".")
        current: Any = config
        found = True
        for part in parts:
            if not isinstance(current, Mapping) or part not in current:
                found = False
                break
            current = current[part]
        result[dotted] = copy.deepcopy(current) if found else {"__missing_config_path__": dotted}
    return result


class Pipeline:
    """Execute contracted stages with content-addressed signatures and restart-safe cache checks."""

    def __init__(
        self,
        run_dir: str | Path,
        stages: Iterable[StageSpec],
        *,
        code_revision: str,
        lock_timeout_seconds: float = 0.0,
        lock_lease_seconds: float = 24 * 60 * 60,
    ) -> None:
        self.run_dir = Path(run_dir).expanduser().resolve(strict=False)
        if not self.run_dir.is_dir():
            raise _error(f"Pipeline run directory does not exist: {self.run_dir}.", "run_dir", "Initialize the project/run directory before starting stages.")
        if not isinstance(code_revision, str) or not code_revision.strip():
            raise _error("code_revision is required for reproducible stage signatures.", "code_revision", "Supply a Git commit or another stable source revision identifier.")
        stage_list = list(stages)
        self.stages: dict[str, StageSpec] = {}
        for spec in stage_list:
            if spec.stage_id in self.stages:
                raise _error(f"Duplicate stage ID: {spec.stage_id}.", "stages", "Use unique stage identifiers.")
            self.stages[spec.stage_id] = spec
        for spec in stage_list:
            missing = set(spec.dependencies) - set(self.stages)
            if missing:
                raise _error(f"Stage {spec.stage_id} references unknown dependencies: {sorted(missing)}.", f"stages.{spec.stage_id}.dependencies", "Register dependencies before constructing the pipeline.")
            if spec.stage_id in spec.dependencies:
                raise _error(f"Stage {spec.stage_id} cannot depend on itself.", f"stages.{spec.stage_id}.dependencies", "Remove the self-dependency.")
        self._topological_order()
        self.code_revision = code_revision
        self.store = RunStateStore(self.run_dir)
        self.lock_timeout_seconds = lock_timeout_seconds
        self.lock_lease_seconds = lock_lease_seconds

    def _topological_order(self) -> list[str]:
        order: list[str] = []
        temporary: set[str] = set()
        permanent: set[str] = set()

        def visit(stage_id: str) -> None:
            if stage_id in permanent:
                return
            if stage_id in temporary:
                raise _error("Stage dependency graph contains a cycle.", "stages.dependencies", "Remove the cycle and define a directed acyclic stage graph.")
            temporary.add(stage_id)
            for dependency in self.stages[stage_id].dependencies:
                visit(dependency)
            temporary.remove(stage_id)
            permanent.add(stage_id)
            order.append(stage_id)

        for stage_id in self.stages:
            visit(stage_id)
        return order

    def snapshot(self) -> dict[str, Any]:
        """Read the last atomically committed run state."""
        state = self.store.load()
        return state or self.store.initialize()

    def _save(self, state: dict[str, Any], lock: RunDirectoryLock) -> None:
        lock.assert_owned()
        self.store.save(state)

    def _archive(self, state: dict[str, Any], key: str, record: Mapping[str, Any]) -> None:
        state.setdefault("history", []).append({"stage_key": key, "archived_at": utc_now(), "record": copy.deepcopy(dict(record))})

    def _invalidate_descendants(self, state: dict[str, Any], stage_id: str, scope_id: str | None) -> None:
        descendants: set[str] = set()
        frontier = [stage_id]
        while frontier:
            parent = frontier.pop()
            for child, spec in self.stages.items():
                if child not in descendants and parent in spec.dependencies:
                    descendants.add(child)
                    frontier.append(child)
        for key, record in list(state["stages"].items()):
            if record.get("stage_id") not in descendants:
                continue
            child_spec = self.stages.get(record["stage_id"])
            if scope_id is not None and child_spec is not None and child_spec.per_candidate and record.get("scope_id") != scope_id:
                continue
            status = StageStatus(record["status"])
            if status in {StageStatus.COMPLETED, StageStatus.RUNNING, *WAITING_STATUSES}:
                self._archive(state, key, record)
                record["status"] = transition_status(status, StageStatus.STALE).value
                record["finished_at"] = utc_now()
                record["reason"] = f"Dependency stage {stage_id} changed or failed validation."

    def _mark_interrupted(self, state: dict[str, Any], lock: RunDirectoryLock) -> None:
        last_run = state.get("last_run", {})
        old_owner = last_run.get("owner")
        if last_run.get("status") != "running" and not any(row.get("status") == StageStatus.RUNNING.value for row in state["stages"].values()):
            return
        for key, record in list(state["stages"].items()):
            if record.get("status") == StageStatus.RUNNING.value:
                record["status"] = transition_status(StageStatus.RUNNING, StageStatus.FAILED).value
                record["finished_at"] = utc_now()
                record["error"] = {
                    "error_code": "external.execution_failed",
                    "message": "Process stopped before the stage committed outputs.",
                    "retryable": True,
                    "next_action": "Resume the stage; it will revalidate inputs and use only its durable checkpoint.",
                }
                self._archive(state, key, record)
        last_run.update({
            "status": "interrupted",
            "last_owner": old_owner,
            "owner": None,
            "finished_at": utc_now(),
            "exit_status": "interrupted",
            "message": "A prior process ended without writing a final exit state.",
        })
        self._save(state, lock)

    def _record_waiting(
        self,
        state: dict[str, Any],
        lock: RunDirectoryLock,
        spec: StageSpec,
        scope_id: str | None,
        status: StageStatus,
        reason: str,
    ) -> StageExecution:
        key = _stage_key(spec.stage_id, scope_id)
        previous = state["stages"].get(key)
        if previous:
            old_status = StageStatus(previous["status"])
            if can_transition(old_status, status):
                previous["status"] = transition_status(old_status, status).value
                previous["reason"] = reason
                previous["finished_at"] = utc_now()
                self._save(state, lock)
                return StageExecution(spec.stage_id, scope_id, status.value, previous.get("signature"), False, int(previous.get("attempt", 0)), tuple(previous.get("outputs", [])), reason)
            self._archive(state, key, previous)
        record = {
            "stage_id": spec.stage_id,
            "scope_id": scope_id,
            "status": status.value,
            "signature": None,
            "signature_components": {},
            "dependencies": [],
            "attempt": int(previous.get("attempt", 0)) if previous else 0,
            "started_at": None,
            "finished_at": utc_now(),
            "outputs": [],
            "checkpoint": previous.get("checkpoint") if previous else None,
            "reason": reason,
            "error": None,
            "owner": None,
        }
        state["stages"][key] = record
        self._save(state, lock)
        return StageExecution(spec.stage_id, scope_id, status.value, None, False, record["attempt"], (), reason)

    def _dependency_records(
        self,
        state: dict[str, Any],
        spec: StageSpec,
        scope_id: str | None,
        inputs: Mapping[str, Any],
        dependency_scopes: Mapping[str, Sequence[str]],
    ) -> tuple[list[dict[str, Any]], tuple[StageStatus, str] | None]:
        resolved: list[dict[str, Any]] = []
        for dependency in spec.dependencies:
            dependency_spec = self.stages[dependency]
            if dependency_spec.per_candidate:
                scopes = dependency_scopes.get(dependency)
                if scopes is None and scope_id is not None:
                    scopes = [scope_id]
                if scopes is None:
                    candidate_ids = inputs.get("candidate_ids")
                    scopes = candidate_ids if isinstance(candidate_ids, (list, tuple)) else None
                if scopes is None:
                    return [], (StageStatus.WAITING_INPUT, f"Candidate scopes for dependency {dependency} were not supplied.")
                if isinstance(scopes, str):
                    return [], (StageStatus.WAITING_INPUT, f"Candidate scopes for dependency {dependency} must be a list of IDs.")
                if any(not isinstance(item, str) or not item for item in scopes):
                    return [], (StageStatus.WAITING_INPUT, f"Dependency {dependency} contains an invalid candidate scope.")
                normalized_scopes = sorted(set(scopes))
            else:
                normalized_scopes = [None]
            for dependency_scope in normalized_scopes:
                key = _stage_key(dependency, dependency_scope)
                record = state["stages"].get(key)
                if record is None:
                    return [], (StageStatus.WAITING_INPUT, f"Dependency {dependency} has not run.")
                try:
                    dep_status = StageStatus(record["status"])
                except (KeyError, ValueError):
                    return [], (StageStatus.WAITING_INPUT, f"Dependency {dependency} has an invalid persisted status.")
                if dep_status != StageStatus.COMPLETED:
                    if dep_status in WAITING_STATUSES:
                        return [], (dep_status, f"Dependency {dependency} is {dep_status.value}.")
                    return [], (StageStatus.WAITING_INPUT, f"Dependency {dependency} is {dep_status.value}.")
                valid, reason = self._validate_record_outputs(record, dependency_spec)
                if not valid:
                    self._archive(state, key, record)
                    record["status"] = transition_status(StageStatus.COMPLETED, StageStatus.STALE).value
                    record["reason"] = reason
                    record["finished_at"] = utc_now()
                    self._invalidate_descendants(state, dependency, dependency_scope)
                    return [], (StageStatus.WAITING_INPUT, f"Dependency {dependency} output is invalid: {reason}")
                resolved.append({
                    "stage_key": key,
                    "signature": record["signature"],
                    "outputs": sorted((item["path"], item["sha256"]) for item in record["outputs"]),
                })
        return resolved, None

    def _validate_record_outputs(self, record: Mapping[str, Any], spec: StageSpec) -> tuple[bool, str | None]:
        outputs = record.get("outputs")
        if not isinstance(outputs, list) or not outputs:
            return False, "No committed output files are recorded."
        by_contract: dict[str, Mapping[str, Any]] = {}
        for item in outputs:
            if not isinstance(item, Mapping) or not isinstance(item.get("contract_path"), str):
                return False, "Output record is malformed."
            by_contract[item["contract_path"]] = item
        if record.get("status") == StageStatus.COMPLETED.value and set(by_contract) != set(spec.output_paths):
            return False, "The output set no longer matches the stage contract."
        for relative, item in by_contract.items():
            try:
                run_relative = validate_relative_path(item["path"])
                unresolved_path = self.run_dir.joinpath(*run_relative.split("/"))
                cursor = self.run_dir
                for segment in run_relative.split("/"):
                    cursor = cursor / segment
                    if cursor.is_symlink():
                        return False, f"Output path traverses a symbolic link: {relative}."
                path = unresolved_path.resolve(strict=True)
                path.relative_to(self.run_dir)
                if path.is_symlink() or not path.is_file() or path.stat().st_size <= 0:
                    return False, f"Output is missing, empty, or not a regular file: {relative}."
                if _file_sha256(path) != item.get("sha256"):
                    return False, f"Output hash changed: {relative}."
                validator = spec.output_validators.get(relative)
                if validator is not None and validator(path) is False:
                    return False, f"Output-specific validation failed: {relative}."
            except (KeyError, OSError, ValueError, PeptideDataError) as exc:
                return False, f"Output validation failed for {relative}: {exc}"
        return True, None

    def _output_files(self, work_dir: Path, spec: StageSpec, *, require_all: bool) -> list[dict[str, Any]]:
        if not work_dir.exists():
            raise _error("Stage work directory disappeared.", "stage.work_dir", "Retry the stage in a writable run directory.", code="artifact.invalid")
        found_files: set[str] = set()
        for path in work_dir.rglob("*"):
            if path.is_symlink():
                raise _error(f"Stage produced a symbolic link: {path.relative_to(work_dir)}.", "stage.output", "Write regular files inside the stage work directory.", code="artifact.invalid")
            if path.is_file():
                found_files.add(path.relative_to(work_dir).as_posix())
        declared = set(spec.output_paths)
        extra = found_files - declared
        if extra:
            raise _error(f"Stage produced undeclared files: {sorted(extra)}.", "stage.output", "Add each durable output to the stage contract or keep scratch data outside work_dir.", code="artifact.invalid")
        missing = declared - found_files
        if require_all and missing:
            raise _error(f"Completed stage is missing declared outputs: {sorted(missing)}.", "stage.output", "Produce every declared, non-empty output before returning completed.", code="artifact.invalid")
        outputs: list[dict[str, Any]] = []
        for relative in sorted(found_files):
            path = work_dir.joinpath(*relative.split("/"))
            if path.stat().st_size <= 0:
                raise _error(f"Stage output is empty: {relative}.", "stage.output", "Write a complete, non-empty artifact or return a waiting status.", code="artifact.invalid")
            validator = spec.output_validators.get(relative)
            if validator is not None:
                try:
                    valid = validator(path)
                except Exception as exc:
                    raise _error(f"Output validator failed for {relative}: {exc}", "stage.output", "Correct the artifact or its validator before marking the stage complete.", code="artifact.invalid") from exc
                if valid is False:
                    raise _error(f"Output-specific validation failed: {relative}.", "stage.output", "Correct this artifact before marking the stage complete.", code="artifact.invalid")
            outputs.append({"contract_path": relative, "sha256": _file_sha256(path), "size_bytes": path.stat().st_size})
        return outputs

    def _commit_outputs(
        self,
        work_dir: Path,
        output_records: list[dict[str, Any]],
        *,
        stage_id: str,
        scope_id: str | None,
        signature: str,
        attempt: int,
        lock: RunDirectoryLock,
    ) -> Path | None:
        if not output_records:
            return None
        lock.assert_owned()
        scope_slug = _safe_slug(scope_id or "all")
        stage_dir = self.store.state_dir / "artifacts" / _safe_slug(stage_id) / scope_slug / signature
        stage_dir.mkdir(parents=True, exist_ok=True)
        attempt_dir = stage_dir / f"attempt_{attempt:06d}_{uuid.uuid4().hex[:8]}"
        os.replace(work_dir, attempt_dir)
        for output in output_records:
            relative = output["contract_path"]
            artifact = attempt_dir.joinpath(*relative.split("/"))
            if not artifact.is_file() or artifact.stat().st_size != output["size_bytes"] or _file_sha256(artifact) != output["sha256"]:
                raise _error(f"Committed output changed during atomic move: {relative}.", "stage.output", "Discard the stage result and rerun it.", code="artifact.invalid")
            output["path"] = artifact.relative_to(self.run_dir).as_posix()
        return attempt_dir

    def _set_checkpoint(
        self,
        state: dict[str, Any],
        lock: RunDirectoryLock,
        key: str,
        checkpoint: Any,
    ) -> None:
        record = state["stages"][key]
        if record["status"] != StageStatus.RUNNING.value:
            raise _error("Checkpoint can only be written while its stage is running.", f"stages.{key}.checkpoint", "Save progress from the active stage runner.")
        record["checkpoint"] = {"value": copy.deepcopy(checkpoint), "updated_at": utc_now()}
        self._save(state, lock)

    def _set_run_exit(self, state: dict[str, Any], lock: RunDirectoryLock, status: str, message: str | None = None) -> None:
        last_run = state["last_run"]
        last_run.update({
            "status": status,
            "last_owner": lock.owner,
            "owner": None,
            "finished_at": utc_now(),
            "exit_status": status,
            "message": message,
        })
        self._save(state, lock)

    def execute(
        self,
        stage_id: str,
        runner: StageRunner,
        *,
        inputs: Mapping[str, Any] | None = None,
        input_files: Mapping[str, str | Path] | None = None,
        config: Mapping[str, Any] | None = None,
        target_version: str | None = None,
        target_hash: str | None = None,
        model_id: str | None = None,
        weights_sha256: str | None = None,
        scope_id: str | None = None,
        dependency_scopes: Mapping[str, Sequence[str]] | None = None,
    ) -> StageExecution:
        """Run or resume one stage, returning completed, cached, waiting, or failed state."""
        if stage_id not in self.stages:
            raise _error(f"Unknown stage: {stage_id}.", "stage_id", f"Choose one of: {', '.join(self.stages)}.")
        spec = self.stages[stage_id]
        if spec.per_candidate:
            if not isinstance(scope_id, str) or not scope_id or any(char not in _ID_CHARS for char in scope_id):
                raise _error(f"Stage {stage_id} requires a candidate scope_id.", "scope_id", "Use the stable candidate_id as the scope.")
        elif scope_id is not None:
            raise _error(f"Stage {stage_id} is not candidate-scoped.", "scope_id", "Remove scope_id or declare this stage per_candidate.")
        values = dict(inputs or {})
        files = dict(input_files or {})
        runtime_config = dict(config or {})
        dependency_scope_map = dict(dependency_scopes or {})
        unknown_values = set(values) - set(spec.input_keys)
        unknown_files = set(files) - set(spec.input_files)
        missing_values = set(spec.input_keys) - set(values)
        missing_files = set(spec.input_files) - set(files)
        if unknown_values or unknown_files or missing_values or missing_files:
            raise _error(
                f"Stage inputs do not match the contract: missing values={sorted(missing_values)}, extra values={sorted(unknown_values)}, missing files={sorted(missing_files)}, extra files={sorted(unknown_files)}.",
                f"stages.{stage_id}.inputs",
                "Supply exactly the declared value and file inputs.",
            )
        if spec.uses_target and (not target_version or not target_hash or not re_full_sha256(target_hash)):
            raise _error("Target-dependent stages require target_version and a lowercase target SHA256.", "target", "Load the frozen target profile and pass its actual version and file/identity hash.")
        if spec.uses_model and (not isinstance(model_id, str) or not model_id.strip()):
            raise _error("Model-dependent stages require model_id.", "model_id", "Supply the selected model/method identifier.")
        if weights_sha256 is not None and not re_full_sha256(weights_sha256):
            raise _error("weights_sha256 must be a lowercase SHA256 or null.", "weights_sha256", "Pass the actual weight hash or leave it null when unknown.")

        input_hashes: dict[str, str] = {}
        input_sources: dict[str, Path] = {}
        for name, raw_path in files.items():
            path = Path(raw_path).expanduser().resolve(strict=False)
            if not path.is_file():
                raise _error(f"Stage input file does not exist: {path}.", f"input_files.{name}", "Provide an existing input file before execution.")
            input_hashes[name] = _file_sha256(path)
            input_sources[name] = path
        config_values = _config_slice(runtime_config, spec.config_keys)

        lock = RunDirectoryLock(self.run_dir, timeout_seconds=self.lock_timeout_seconds, lease_seconds=self.lock_lease_seconds)
        with lock:
            state = self.store.initialize()
            self._mark_interrupted(state, lock)
            last_run = state["last_run"]
            last_run.update({
                "status": "running",
                "owner": lock.owner,
                "started_at": utc_now(),
                "finished_at": None,
                "exit_status": "running",
                "message": None,
            })
            state["history"] = state.get("history", [])[-1000:]
            dependency_records, dependency_wait = self._dependency_records(state, spec, scope_id, values, dependency_scope_map)
            key = _stage_key(stage_id, scope_id)
            if dependency_wait is not None:
                status, reason = dependency_wait
                result = self._record_waiting(state, lock, spec, scope_id, status, reason)
                self._set_run_exit(state, lock, status.value, reason)
                return result

            components = {
                "stage_definition": _sha256_bytes(_canonical_bytes({
                    "stage_id": spec.stage_id,
                    "definition_version": spec.definition_version,
                    "dependencies": list(spec.dependencies),
                    "input_keys": list(spec.input_keys),
                    "input_files": list(spec.input_files),
                    "output_paths": list(spec.output_paths),
                    "config_keys": list(spec.config_keys),
                    "uses_target": spec.uses_target,
                    "uses_model": spec.uses_model,
                    "per_candidate": spec.per_candidate,
                }, field="stage_definition")),
                "input_values": _sha256_bytes(_canonical_bytes(values, field="stage.inputs")),
                "input_files": _sha256_bytes(_canonical_bytes(input_hashes, field="stage.input_hashes")),
                "config": _sha256_bytes(_canonical_bytes(config_values, field="stage.config")),
                "dependencies": _sha256_bytes(_canonical_bytes(dependency_records, field="stage.dependencies")),
                "code_revision": _sha256_bytes(self.code_revision.encode("utf-8")),
                "scope_id": _sha256_bytes((scope_id or "").encode("utf-8")),
            }
            signature_payload: dict[str, Any] = {
                "schema_version": 1,
                "stage_id": stage_id,
                "definition_version": spec.definition_version,
                "scope_id": scope_id,
                "input_values": values,
                "input_hashes": input_hashes,
                "config": config_values,
                "dependencies": dependency_records,
                "code_revision": self.code_revision,
            }
            if spec.uses_target:
                signature_payload["target"] = {"version": target_version, "sha256": target_hash}
                components["target"] = _sha256_bytes(_canonical_bytes(signature_payload["target"], field="target"))
            if spec.uses_model:
                signature_payload["model"] = {"model_id": model_id, "weights_sha256": weights_sha256}
                components["model"] = _sha256_bytes(_canonical_bytes(signature_payload["model"], field="model"))
            signature = _sha256_bytes(_canonical_bytes(signature_payload, field="stage.signature"))
            previous = state["stages"].get(key)
            resume_dir: Path | None = None
            previous_checkpoint = None
            attempt = 1

            if previous is not None:
                same_signature = previous.get("signature") == signature
                prior_status = StageStatus(previous["status"])
                if same_signature:
                    attempt = int(previous.get("attempt", 0)) + 1
                    previous_checkpoint = previous.get("checkpoint")
                    resume_dir = self._resume_dir(previous)
                    previous_outputs = copy.deepcopy(previous.get("outputs", []))
                    if prior_status == StageStatus.COMPLETED:
                        valid, invalid_reason = self._validate_record_outputs(previous, spec)
                        if valid:
                            self._set_run_exit(state, lock, StageStatus.COMPLETED.value, "Stage outputs passed signature and artifact checks.")
                            return StageExecution(stage_id, scope_id, StageStatus.COMPLETED.value, signature, True, int(previous.get("attempt", 0)), tuple(previous.get("outputs", [])))
                        self._archive(state, key, previous)
                        previous["status"] = transition_status(prior_status, StageStatus.STALE).value
                        previous["finished_at"] = utc_now()
                        previous["reason"] = invalid_reason
                        self._invalidate_descendants(state, stage_id, scope_id)
                        previous_outputs = []
                    if previous.get("status") != StageStatus.PENDING.value:
                        current = StageStatus(previous["status"])
                        if can_transition(current, StageStatus.PENDING):
                            previous["status"] = transition_status(current, StageStatus.PENDING).value
                else:
                    if prior_status != StageStatus.STALE:
                        self._archive(state, key, previous)
                        if can_transition(prior_status, StageStatus.STALE):
                            previous["status"] = transition_status(prior_status, StageStatus.STALE).value
                            previous["finished_at"] = utc_now()
                    self._invalidate_descendants(state, stage_id, scope_id)
                    previous_checkpoint = None
                    resume_dir = None
                    previous_outputs = []
                    attempt = 1
            else:
                previous_outputs = []

            record = {
                "stage_id": stage_id,
                "scope_id": scope_id,
                "status": StageStatus.PENDING.value,
                "signature": signature,
                "signature_components": components,
                "dependencies": dependency_records,
                "attempt": attempt,
                "started_at": None,
                "finished_at": None,
                "outputs": previous_outputs,
                "checkpoint": previous_checkpoint,
                "reason": None,
                "error": None,
                "owner": None,
            }
            state["stages"][key] = record
            record["status"] = transition_status(StageStatus.PENDING, StageStatus.RUNNING).value
            record["started_at"] = utc_now()
            record["owner"] = lock.owner
            self._save(state, lock)

            staging_root = self.store.state_dir / "staging"
            staging_root.mkdir(parents=True, exist_ok=True)
            work_dir = Path(tempfile.mkdtemp(prefix=f"{_safe_slug(stage_id)}-", dir=staging_root))
            context = StageContext(
                stage=spec,
                scope_id=scope_id,
                attempt=attempt,
                signature=signature,
                work_dir=work_dir,
                resume_dir=resume_dir,
                checkpoint=previous_checkpoint.get("value") if isinstance(previous_checkpoint, Mapping) else previous_checkpoint,
                inputs=values,
                input_hashes=input_hashes,
                input_files=input_sources,
                config=config_values,
                target_version=target_version,
                target_hash=target_hash,
                model_id=model_id,
                weights_sha256=weights_sha256,
                code_revision=self.code_revision,
                checkpoint_writer=lambda value: self._set_checkpoint(state, lock, key, value),
            )
            try:
                outcome = runner(context) or StageOutcome()
                if not isinstance(outcome, StageOutcome):
                    raise _error("Stage runner must return StageOutcome or None.", "stage.runner", "Return StageOutcome(status='completed') or a declared waiting status.")
                lock.assert_owned()
                output_records = self._output_files(work_dir, spec, require_all=outcome.status == StageStatus.COMPLETED.value)
                artifact_dir = self._commit_outputs(
                    work_dir,
                    output_records,
                    stage_id=stage_id,
                    scope_id=scope_id,
                    signature=signature,
                    attempt=attempt,
                    lock=lock,
                )
                if outcome.checkpoint is not None:
                    _canonical_bytes(outcome.checkpoint, field="stage.checkpoint")
                    record["checkpoint"] = {"value": copy.deepcopy(outcome.checkpoint), "updated_at": utc_now()}
                output_manifest: list[dict[str, Any]] = []
                for output in output_records:
                    output_path = artifact_dir.joinpath(*output["contract_path"].split("/")) if artifact_dir is not None else None
                    if output_path is None:
                        continue
                    output_manifest.append({
                        **output,
                        "path": output_path.relative_to(self.run_dir).as_posix(),
                    })
                if not output_manifest and record["outputs"]:
                    output_manifest = copy.deepcopy(record["outputs"])
                final_status = StageStatus(outcome.status)
                record.update({
                    "status": transition_status(StageStatus.RUNNING, final_status).value,
                    "finished_at": utc_now(),
                    "outputs": output_manifest,
                    "reason": outcome.reason,
                    "owner": None,
                })
                self._save(state, lock)
                self._set_run_exit(state, lock, final_status.value, outcome.reason)
                return StageExecution(stage_id, scope_id, final_status.value, signature, False, attempt, tuple(output_manifest), outcome.reason)
            except Exception as exc:
                lock.assert_owned()
                status = StageStatus(record["status"])
                if status == StageStatus.RUNNING:
                    record["status"] = transition_status(status, StageStatus.FAILED).value
                record["finished_at"] = utc_now()
                record["owner"] = None
                record["error"] = {
                    "error_code": exc.error_code if isinstance(exc, PeptideDataError) else "external.execution_failed",
                    "message": str(exc),
                    "retryable": exc.retryable if isinstance(exc, PeptideDataError) else True,
                    "next_action": exc.next_action if isinstance(exc, PeptideDataError) else "Resume the stage after reviewing its input and output validation.",
                }
                self._save(state, lock)
                self._set_run_exit(state, lock, StageStatus.FAILED.value, str(exc))
                return StageExecution(stage_id, scope_id, StageStatus.FAILED.value, signature, False, attempt, (), str(exc))
            finally:
                if work_dir.exists():
                    try:
                        work_dir.relative_to(staging_root)
                        shutil.rmtree(work_dir, ignore_errors=True)
                    except ValueError:
                        pass

    def _resume_dir(self, record: Mapping[str, Any]) -> Path | None:
        outputs = record.get("outputs", [])
        if not outputs:
            return None
        path_value = outputs[0].get("path")
        if not isinstance(path_value, str):
            return None
        try:
            path = self.run_dir.joinpath(*validate_relative_path(path_value).split("/")).resolve(strict=True)
            path.relative_to(self.store.state_dir / "artifacts")
        except (OSError, ValueError, PeptideDataError):
            return None
        return path.parent

    def mark_waiting(
        self,
        stage_id: str,
        status: str | StageStatus,
        reason: str,
        *,
        scope_id: str | None = None,
    ) -> StageExecution:
        """Persist an explicit input/external/experiment wait without calling a runner."""
        target = StageStatus(status)
        if target not in WAITING_STATUSES:
            raise _error("mark_waiting accepts only a waiting status.", "status", "Use waiting_input, waiting_external, or waiting_experiment.")
        if stage_id not in self.stages:
            raise _error(f"Unknown stage: {stage_id}.", "stage_id", "Choose a declared stage.")
        spec = self.stages[stage_id]
        if spec.per_candidate != (scope_id is not None):
            raise _error("scope_id does not match the stage's candidate-scoped contract.", "scope_id", "Supply candidate ID only for per-candidate stages.")
        lock = RunDirectoryLock(self.run_dir, timeout_seconds=self.lock_timeout_seconds, lease_seconds=self.lock_lease_seconds)
        with lock:
            state = self.store.initialize()
            self._mark_interrupted(state, lock)
            result = self._record_waiting(state, lock, spec, scope_id, target, reason)
            self._set_run_exit(state, lock, target.value, reason)
            return result

    def run_until(
        self,
        stage_id: str,
        runners: Mapping[str, StageRunner],
        *,
        arguments: Mapping[str, Mapping[str, Any]] | None = None,
    ) -> list[StageExecution]:
        """Run dependencies in topological order and stop at the first wait or failure."""
        if stage_id not in self.stages:
            raise _error(f"Unknown stage: {stage_id}.", "stage_id", "Choose a declared stage.")
        needed: set[str] = set()

        def include(current: str) -> None:
            if current in needed:
                return
            needed.add(current)
            for dependency in self.stages[current].dependencies:
                include(dependency)

        include(stage_id)
        ordered = [name for name in self._topological_order() if name in needed]
        result: list[StageExecution] = []
        per_stage_arguments = arguments or {}
        for current in ordered:
            runner = runners.get(current)
            if runner is None:
                execution = self.mark_waiting(current, StageStatus.WAITING_INPUT, "No stage runner was supplied.")
            else:
                kwargs = dict(per_stage_arguments.get(current, {}))
                execution = self.execute(current, runner, **kwargs)
            result.append(execution)
            if execution.status != StageStatus.COMPLETED.value:
                break
        return result


def re_full_sha256(value: Any) -> bool:
    return isinstance(value, str) and len(value) == 64 and all(char in "0123456789abcdef" for char in value)


DEFAULT_STAGE_SPECS = (
    StageSpec(
        "target_intake",
        ("targets/target.json",),
        input_files=("target_file",),
        definition_version="1",
    ),
    StageSpec(
        "generation",
        ("candidates/generated.jsonl",),
        dependencies=("target_intake",),
        config_keys=("generation",),
        uses_target=True,
        uses_model=True,
    ),
    StageSpec(
        "property_evaluation",
        ("properties/scores.json",),
        input_keys=("candidate_identity_hash",),
        config_keys=("property_evaluation",),
        uses_model=True,
        per_candidate=True,
    ),
    StageSpec(
        "structure_prediction",
        ("structures/result.json",),
        dependencies=("target_intake",),
        input_keys=("candidate_identity_hash",),
        config_keys=("structure",),
        uses_target=True,
        uses_model=True,
        per_candidate=True,
    ),
    StageSpec(
        "selection",
        ("selection/shortlist.json",),
        dependencies=("generation", "property_evaluation", "structure_prediction"),
        input_keys=("candidate_ids",),
        config_keys=("selection",),
    ),
    StageSpec(
        "experiment_import",
        ("experiments/imported_measurements.json",),
        input_files=("measurements_file",),
        config_keys=("assay",),
    ),
    StageSpec(
        "feedback",
        ("iteration/decision.json",),
        dependencies=("selection", "experiment_import"),
        config_keys=("iteration",),
    ),
    StageSpec(
        "report",
        ("reports/summary.md",),
        dependencies=(
            "target_intake", "generation", "property_evaluation", "structure_prediction",
            "selection", "experiment_import", "feedback",
        ),
        input_keys=("candidate_ids",),
        config_keys=("report",),
    ),
)
