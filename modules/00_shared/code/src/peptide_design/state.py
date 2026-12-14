"""Persistent work states and an exclusive lease for one peptide run directory."""

from __future__ import annotations

import json
import os
import socket
import tempfile
import time
import uuid
from datetime import datetime, timezone
from enum import StrEnum
from pathlib import Path
from typing import Any, Mapping

from .schemas import PeptideDataError, dump_json


class StageStatus(StrEnum):
    PENDING = "pending"
    RUNNING = "running"
    COMPLETED = "completed"
    FAILED = "failed"
    SKIPPED = "skipped"
    WAITING_INPUT = "waiting_input"
    WAITING_EXTERNAL = "waiting_external"
    WAITING_EXPERIMENT = "waiting_experiment"
    CANCELLED = "cancelled"
    STALE = "stale"


WAITING_STATUSES = frozenset(
    {StageStatus.WAITING_INPUT, StageStatus.WAITING_EXTERNAL, StageStatus.WAITING_EXPERIMENT}
)

_TRANSITIONS = {
    StageStatus.PENDING: {
        StageStatus.RUNNING, StageStatus.SKIPPED, StageStatus.CANCELLED,
        StageStatus.WAITING_INPUT, StageStatus.WAITING_EXTERNAL,
        StageStatus.WAITING_EXPERIMENT, StageStatus.STALE,
    },
    StageStatus.RUNNING: {
        StageStatus.COMPLETED, StageStatus.FAILED, StageStatus.CANCELLED,
        StageStatus.WAITING_INPUT, StageStatus.WAITING_EXTERNAL,
        StageStatus.WAITING_EXPERIMENT, StageStatus.STALE,
    },
    StageStatus.COMPLETED: {StageStatus.STALE},
    StageStatus.FAILED: {StageStatus.PENDING, StageStatus.RUNNING, StageStatus.STALE, StageStatus.CANCELLED},
    StageStatus.SKIPPED: {StageStatus.PENDING, StageStatus.STALE, StageStatus.CANCELLED},
    StageStatus.WAITING_INPUT: {StageStatus.PENDING, StageStatus.RUNNING, StageStatus.STALE, StageStatus.CANCELLED},
    StageStatus.WAITING_EXTERNAL: {StageStatus.PENDING, StageStatus.RUNNING, StageStatus.STALE, StageStatus.CANCELLED},
    StageStatus.WAITING_EXPERIMENT: {StageStatus.PENDING, StageStatus.RUNNING, StageStatus.STALE, StageStatus.CANCELLED},
    StageStatus.CANCELLED: {StageStatus.PENDING, StageStatus.RUNNING, StageStatus.STALE},
    StageStatus.STALE: {
        StageStatus.PENDING, StageStatus.RUNNING, StageStatus.CANCELLED,
        StageStatus.WAITING_INPUT, StageStatus.WAITING_EXTERNAL,
        StageStatus.WAITING_EXPERIMENT,
    },
}


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def transition_status(current: str | StageStatus, target: str | StageStatus) -> StageStatus:
    """Validate one persisted stage-state transition."""
    source = StageStatus(current)
    destination = StageStatus(target)
    if not can_transition(source, destination):
        raise PeptideDataError(
            "input.invalid",
            f"Illegal stage transition: {source.value} -> {destination.value}.",
            field_or_candidate="stage.status",
            next_action="Use a declared state transition or mark changed inputs stale before rerunning.",
        )
    return destination


def can_transition(current: str | StageStatus, target: str | StageStatus) -> bool:
    """Return whether a stage status may move to another declared status."""
    source = StageStatus(current)
    destination = StageStatus(target)
    return source == destination or destination in _TRANSITIONS[source]


def _state_error(message: str, field: str, action: str) -> PeptideDataError:
    return PeptideDataError("artifact.invalid", message, field_or_candidate=field, next_action=action)


def _json_without_constants(text: str) -> Any:
    def reject(value: str) -> None:
        raise ValueError(f"non-standard JSON numeric constant {value}")

    return json.loads(text, parse_constant=reject)


def atomic_write_json(path: str | Path, value: Mapping[str, Any]) -> Path:
    """Write finite JSON to a sibling temporary file and atomically replace the destination."""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    payload = (dump_json(value, pretty=True) + "\n").encode("utf-8")
    temp_name: str | None = None
    try:
        with tempfile.NamedTemporaryFile(prefix=f".{destination.name}-", suffix=".tmp", dir=destination.parent, delete=False) as handle:
            temp_name = handle.name
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temp_name, destination)
    except (OSError, ValueError) as exc:
        raise _state_error(f"Cannot atomically write state file {destination}: {exc}", "state_file", "Check run-directory permissions and disk space.") from exc
    finally:
        if temp_name is not None and os.path.exists(temp_name):
            try:
                os.unlink(temp_name)
            except OSError:
                pass
    return destination


class RunStateStore:
    """Run-scoped, versioned state document with atomic persistence."""

    def __init__(self, run_dir: str | Path) -> None:
        self.run_dir = Path(run_dir).expanduser().resolve(strict=False)
        self.state_dir = self.run_dir / ".peptide_pipeline"
        self.state_path = self.state_dir / "state.json"

    def load(self) -> dict[str, Any] | None:
        if not self.state_path.exists():
            return None
        try:
            value = _json_without_constants(self.state_path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError, ValueError) as exc:
            raise _state_error(f"Pipeline state is missing or corrupted: {exc}", "state_file", "Preserve the damaged file for inspection; do not reuse old results without restoring a valid state.") from exc
        if not isinstance(value, dict) or value.get("schema_version") != 1 or not isinstance(value.get("run_id"), str) or not isinstance(value.get("stages"), dict):
            raise _state_error("Pipeline state does not match schema version 1.", "state_file", "Restore a compatible state file or start a new run directory.")
        for key, row in value["stages"].items():
            if not isinstance(key, str) or not isinstance(row, dict):
                raise _state_error("Pipeline state contains an invalid stage entry.", "stages", "Restore a valid state file or start a new run directory.")
            try:
                StageStatus(row["status"])
            except (KeyError, ValueError) as exc:
                raise _state_error(f"Pipeline state has an unknown stage status for {key}.", f"stages.{key}.status", "Restore a supported stage state.") from exc
        return value

    def initialize(self) -> dict[str, Any]:
        existing = self.load()
        if existing is not None:
            return existing
        return {
            "schema_version": 1,
            "run_id": f"run_{uuid.uuid4().hex}",
            "created_at": utc_now(),
            "updated_at": utc_now(),
            "stages": {},
            "last_run": {
                "status": "idle",
                "owner": None,
                "last_owner": None,
                "started_at": None,
                "finished_at": None,
                "exit_status": "not_started",
                "message": None,
            },
            "history": [],
        }

    def save(self, state: Mapping[str, Any]) -> Path:
        mutable = dict(state)
        mutable["updated_at"] = utc_now()
        return atomic_write_json(self.state_path, mutable)


class RunDirectoryLock:
    """Exclusive owner-token lock; stale locks are archived before a new owner takes over."""

    def __init__(
        self,
        run_dir: str | Path,
        *,
        timeout_seconds: float = 0.0,
        lease_seconds: float = 24 * 60 * 60,
        poll_seconds: float = 0.05,
    ) -> None:
        if timeout_seconds < 0 or lease_seconds <= 0 or poll_seconds <= 0:
            raise PeptideDataError("input.invalid", "Lock timeout/poll must be non-negative and lease must be positive.", field_or_candidate="lock", next_action="Use timeout >= 0, lease > 0, and poll > 0.")
        self.run_dir = Path(run_dir).expanduser().resolve(strict=False)
        self.state_dir = self.run_dir / ".peptide_pipeline"
        self.path = self.state_dir / "run.lock"
        self.timeout_seconds = float(timeout_seconds)
        self.lease_seconds = float(lease_seconds)
        self.poll_seconds = float(poll_seconds)
        self.host = socket.gethostname()
        self.owner_token = uuid.uuid4().hex
        self.acquired = False
        self.owner = {
            "schema_version": 1,
            "owner_token": self.owner_token,
            "host": self.host,
            "pid": os.getpid(),
            "acquired_at": utc_now(),
            "lease_expires_epoch": time.time() + self.lease_seconds,
        }

    def _owner_process_alive(self, owner: Mapping[str, Any]) -> bool:
        if str(owner.get("host", "")).casefold() != self.host.casefold():
            return False
        pid = owner.get("pid")
        if type(pid) is not int or pid < 1:
            return False
        if os.name == "nt":
            # Windows' os.kill(pid, 0) can deliver a console interrupt instead
            # of acting as a harmless existence check. OpenProcess is read-only.
            import ctypes
            from ctypes import wintypes

            kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
            kernel32.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
            kernel32.OpenProcess.restype = wintypes.HANDLE
            kernel32.CloseHandle.argtypes = (wintypes.HANDLE,)
            kernel32.CloseHandle.restype = wintypes.BOOL
            handle = kernel32.OpenProcess(0x1000, False, pid)  # PROCESS_QUERY_LIMITED_INFORMATION
            if handle:
                kernel32.CloseHandle(handle)
                return True
            # ERROR_INVALID_PARAMETER means the PID does not identify a live process.
            # Treat other failures conservatively as alive to avoid stealing its lock.
            return ctypes.get_last_error() != 87
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return False
        except PermissionError:
            return True
        except OSError:
            return False
        return True

    def _is_stale(self, owner: Mapping[str, Any]) -> bool:
        if str(owner.get("host", "")).casefold() == self.host.casefold() and type(owner.get("pid")) is int:
            return not self._owner_process_alive(owner)
        if self._owner_process_alive(owner):
            return False
        expiry = owner.get("lease_expires_epoch")
        return isinstance(expiry, (int, float)) and not isinstance(expiry, bool) and expiry <= time.time()

    def _read_owner(self) -> dict[str, Any]:
        try:
            value = _json_without_constants(self.path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError, ValueError) as exc:
            raise _state_error(f"Run lock is unreadable or corrupted: {exc}", "run.lock", "Do not remove an active lock by guess; inspect the file and confirm the owner is no longer running.") from exc
        if not isinstance(value, dict) or value.get("schema_version") != 1 or not isinstance(value.get("owner_token"), str):
            raise _state_error("Run lock has an invalid owner record.", "run.lock", "Inspect the lock record and recover the run directory safely.")
        return value

    def acquire(self) -> "RunDirectoryLock":
        self.state_dir.mkdir(parents=True, exist_ok=True)
        deadline = time.monotonic() + self.timeout_seconds
        while True:
            try:
                descriptor = os.open(self.path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
            except FileExistsError:
                owner = self._read_owner()
                if self._is_stale(owner):
                    archive = self.state_dir / f"run.lock.stale-{owner.get('owner_token', uuid.uuid4().hex)}"
                    try:
                        self.path.rename(archive)
                    except FileNotFoundError:
                        continue
                    except OSError:
                        if time.monotonic() >= deadline:
                            raise PeptideDataError(
                                "resource.unavailable",
                                "A stale run lock could not be archived safely.",
                                field_or_candidate=str(self.path),
                                retryable=True,
                                next_action="Check run-directory permissions and inspect the existing lock owner.",
                            )
                    continue
                if time.monotonic() >= deadline:
                    raise PeptideDataError(
                        "resource.unavailable",
                        f"Run directory is locked by pid {owner.get('pid')} on {owner.get('host')}.",
                        field_or_candidate=str(self.path),
                        retryable=True,
                        next_action="Wait for the active run to finish or confirm that the lock lease has expired.",
                    )
                time.sleep(min(self.poll_seconds, max(0.0, deadline - time.monotonic())))
                continue
            try:
                payload = (dump_json(self.owner, pretty=True) + "\n").encode("utf-8")
                with os.fdopen(descriptor, "wb") as handle:
                    handle.write(payload)
                    handle.flush()
                    os.fsync(handle.fileno())
                self.acquired = True
                return self
            except OSError:
                try:
                    self.path.unlink(missing_ok=True)
                except OSError:
                    pass
                raise

    def assert_owned(self) -> None:
        if not self.acquired:
            raise PeptideDataError("resource.unavailable", "Run lock is not held.", field_or_candidate=str(self.path), retryable=True, next_action="Acquire the run-directory lock before updating state.")
        try:
            owner = self._read_owner()
        except PeptideDataError:
            raise
        if owner.get("owner_token") != self.owner_token:
            self.acquired = False
            raise PeptideDataError("resource.unavailable", "Run-directory lock ownership was lost.", field_or_candidate=str(self.path), retryable=True, next_action="Do not commit stage outputs; reopen the run after resolving the competing owner.")

    def release(self) -> None:
        if not self.acquired:
            return
        try:
            self.assert_owned()
            self.path.unlink()
        finally:
            self.acquired = False

    def __enter__(self) -> "RunDirectoryLock":
        return self.acquire()

    def __exit__(self, exc_type: Any, exc: Any, traceback: Any) -> None:
        self.release()
