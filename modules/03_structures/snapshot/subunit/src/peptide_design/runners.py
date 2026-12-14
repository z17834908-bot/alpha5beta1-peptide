"""Owned local/WSL subprocesses and identity-checked external task packages.

Each job has a separate supervisor which retains timeout/cancellation and GPU
ownership even if the submitting UI exits. Commands are always argument arrays.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path, PureWindowsPath
import shutil
import signal
import subprocess
import sys
import time
import uuid
import zipfile

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from peptide_design.schemas import PeptideDataError, validate_relative_path
from peptide_design.state import atomic_write_json, utc_now


def _error(message, code="input.invalid"):
    return PeptideDataError(code, message, next_action="Inspect the job logs and correct the execution configuration.")


class ProcessTreeTerminationError(RuntimeError):
    pass


def windows_to_wsl(path: str | Path) -> str:
    value = PureWindowsPath(str(path))
    if not value.is_absolute() or len(value.drive) != 2 or value.drive[1] != ":":
        raise _error("WSL paths must originate from an absolute Windows drive path.")
    return "/mnt/" + value.drive[0].lower() + "/" + "/".join(value.parts[1:])


def _inside(root: Path, name: str) -> Path:
    validate_relative_path(name)
    if any(":" in part or part.endswith((".", " ")) for part in name.split("/")):
        raise _error("Artifact names cannot contain Windows alternate streams or ambiguous suffixes.")
    dest = (root / name).resolve()
    if not dest.is_relative_to(root.resolve()):
        raise _error("Artifact resolves outside the package directory.")
    return dest


def _hash(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


class CommandRunner:
    def __init__(self, jobs_dir: str | Path, *, gpu_lock_dir: str | Path):
        self.jobs_dir = Path(jobs_dir).resolve()
        self.gpu_lock_dir = Path(gpu_lock_dir).resolve()
        self.jobs_dir.mkdir(parents=True, exist_ok=True)
        self.gpu_lock_dir.mkdir(parents=True, exist_ok=True)
        self._launchers = {}

    def _job(self, job_id):
        if not isinstance(job_id, str) or len(job_id) != 32 or any(c not in "0123456789abcdef" for c in job_id):
            raise _error("Invalid job ID.")
        path = self.jobs_dir / job_id
        if not path.is_dir():
            raise _error("Unknown job ID.")
        return path

    def submit(self, argv, *, cwd, timeout_seconds=3600, gpu=True, env=None,
               backend="local", distro="Ubuntu", wsl_python=None):
        if not isinstance(argv, (list, tuple)) or not argv or any(not isinstance(a, str) or "\0" in a for a in argv):
            raise _error("Command must be a nonempty list of strings without NUL bytes.")
        if not isinstance(timeout_seconds, (int, float)) or not 0 < timeout_seconds <= 604800:
            raise _error("Timeout must be finite, positive and at most seven days.")
        cwd = Path(cwd).resolve()
        if not cwd.is_dir():
            raise _error("Working directory does not exist.")
        if backend not in ("local", "wsl"):
            raise _error("Unsupported execution backend.")
        if env is not None and (not isinstance(env, dict) or any(not isinstance(k, str) or not isinstance(v, str) or "=" in k or "\0" in k+v for k,v in env.items())):
            raise _error("Environment overrides must be string key/value pairs.")
        command = list(argv)
        if backend == "local":
            executable = shutil.which(command[0])
            if executable is None or not Path(executable).is_file():
                raise _error("Executable not found.", "environment.missing_dependency")
            command[0] = executable
        elif not isinstance(wsl_python, str) or not wsl_python.startswith("/") or not distro or distro.startswith("-"):
            raise _error("WSL requires an explicit Linux Python path and distribution.")
        job_id = uuid.uuid4().hex
        job = self.jobs_dir / job_id
        job.mkdir()
        convert = windows_to_wsl if backend == "wsl" else str
        spec = {"argv": command, "cwd": convert(cwd), "timeout_seconds": timeout_seconds,
                "gpu_lock": convert(self.gpu_lock_dir / "gpu.lock") if gpu else None,
                "env": env or {}, "backend": backend, "host_cwd": str(cwd), "max_retries": 0}
        atomic_write_json(job / "spec.json", spec)
        atomic_write_json(job / "status.json", {"status": "pending", "submitted_at": utc_now()})
        worker = [sys.executable, str(Path(__file__).resolve()), "--worker", str(job)]
        if backend == "wsl":
            worker = ["wsl.exe", "-d", distro, "--", wsl_python, convert(Path(__file__).resolve()), "--worker", convert(job)]
        try:
            with (job / "supervisor.log").open("wb") as log:
                launcher = subprocess.Popen(worker, stdout=log, stderr=subprocess.STDOUT,
                                 creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0,
                                 start_new_session=os.name != "nt")
                self._launchers[job_id] = launcher
        except OSError as exc:
            atomic_write_json(job / "status.json", {"status": "failed", "error": str(exc)})
            raise _error(str(exc), "external.execution_failed") from exc
        return job_id

    def poll(self, job_id):
        job = self._job(job_id)
        value = json.loads((job / "status.json").read_text(encoding="utf-8"))
        launcher = self._launchers.get(job_id)
        if launcher and launcher.poll() is not None and value["status"] in ("pending", "running"):
            value.update(status="failed", error="Supervisor exited without a terminal record; inspect supervisor.log.", returncode=launcher.returncode)
            atomic_write_json(job / "status.json", value)
        return value

    def cancel(self, job_id):
        job = self._job(job_id)
        if self.poll(job_id)["status"] in ("pending", "running"):
            (job / "cancel").touch()

    def collect(self, job_id, relative_paths):
        job = self._job(job_id)
        if self.poll(job_id)["status"] != "completed":
            raise _error("Only completed jobs can yield verified artifacts.", "artifact.invalid")
        cwd = Path(json.loads((job / "spec.json").read_text(encoding="utf-8"))["host_cwd"])
        if not cwd.is_dir():
            raise _error("Use shared Windows artifact paths to collect WSL outputs.")
        result = []
        for name in relative_paths:
            path = _inside(cwd, name)
            if not path.is_file():
                raise _error("Expected artifact missing.", "artifact.invalid")
            result.append({"relative_path": name, "size_bytes": path.stat().st_size, "sha256": _hash(path)})
        return result


def _terminate(process):
    if process.poll() is not None:
        return
    if os.name == "nt":
        try:
            result = subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"], capture_output=True, timeout=5)
        except subprocess.TimeoutExpired as exc:
            process.kill()
            process.wait(timeout=5)
            raise ProcessTreeTerminationError("Windows process-tree termination timed out; descendants require inspection.") from exc
        if result.returncode and process.poll() is None:
            process.kill()
            process.wait(timeout=5)
            raise ProcessTreeTerminationError("Windows denied process-tree termination; root stopped but descendant termination is unverified: " + result.stderr.decode(errors="replace"))
    else:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    process.wait()


def _worker(job: Path):
    spec = json.loads((job / "spec.json").read_text(encoding="utf-8"))
    lock = Path(spec["gpu_lock"]) if spec["gpu_lock"] else None
    acquired = False
    process = None
    start = time.monotonic()
    status = {"status": "pending", "started_at": utc_now(), "cwd": spec["cwd"],
              "supervisor_pid": os.getpid(), "returncode": None, "peak_gpu_memory_bytes": None}
    try:
        if lock:
            while True:
                try:
                    descriptor = os.open(lock, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
                    acquired = True
                    with os.fdopen(descriptor, "w") as f:
                        json.dump({"pid": os.getpid(), "job": str(job), "platform": sys.platform}, f)
                    break
                except FileExistsError:
                    if (job / "cancel").exists() or time.monotonic()-start > spec["timeout_seconds"]:
                        status["status"] = "cancelled" if (job / "cancel").exists() else "timed_out"
                        return
                    time.sleep(0.1)
        if (job / "cancel").exists():
            status["status"] = "cancelled"
            return
        with (job / "stdout.log").open("wb") as out, (job / "stderr.log").open("wb") as err:
            process = subprocess.Popen(spec["argv"], cwd=spec["cwd"], env={**os.environ, **spec["env"]},
                                       stdout=out, stderr=err, start_new_session=os.name != "nt",
                                       creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0)
            status.update(status="running", pid=process.pid)
            atomic_write_json(job / "status.json", status)
            while process.poll() is None:
                cancel = (job / "cancel").exists()
                if cancel or time.monotonic() - start >= spec["timeout_seconds"]:
                    _terminate(process)
                    status["status"] = "cancelled" if cancel else "timed_out"
                    break
                time.sleep(0.05)
            else:
                status["status"] = "completed" if process.returncode == 0 else "failed"
            status["returncode"] = process.returncode
    except Exception as exc:
        status.update(status="failed", error=str(exc))
        if isinstance(exc, ProcessTreeTerminationError):
            status["requires_manual_cleanup"] = True
    finally:
        if process and process.poll() is None:
            _terminate(process)
        status.update(ended_at=utc_now(), wall_seconds=time.monotonic() - start)
        if os.name != "nt":
            import resource
            usage = resource.getrusage(resource.RUSAGE_CHILDREN)
            status.update(cpu_user_seconds=usage.ru_utime, cpu_system_seconds=usage.ru_stime,
                          peak_rss_bytes=usage.ru_maxrss * 1024)
        if acquired and not status.get("requires_manual_cleanup"):
            lock.unlink()
        atomic_write_json(job / "status.json", status)


def export_package(destination, *, identity, source_dir, relative_paths):
    """Export files with a run/candidate/target identity and content hashes."""
    _identity(identity)
    root = Path(source_dir).resolve()
    files = []
    seen = set()
    for name in relative_paths:
        if name == "manifest.json":
            raise _error("manifest.json is reserved.")
        path = _inside(root, name)
        key = str(path).casefold()
        if key in seen:
            raise _error("Duplicate package paths.")
        seen.add(key)
        if not path.is_file():
            raise _error("Package input missing.")
        files.append({"path": name, "sha256": _hash(path), "size_bytes": path.stat().st_size})
    with zipfile.ZipFile(destination, "x", compression=zipfile.ZIP_DEFLATED) as package:
        package.writestr("manifest.json", json.dumps({"identity": identity, "files": files}))
        for item in files:
            package.write(_inside(root, item["path"]), item["path"])


def _identity(identity):
    if not isinstance(identity, dict) or set(identity) != {"run_id", "target_sha256", "candidate_ids"}:
        raise _error("Package requires run_id, target_sha256 and candidate_ids.")
    if not isinstance(identity["run_id"], str) or not identity["run_id"] or not isinstance(identity["target_sha256"], str) or len(identity["target_sha256"]) != 64 or any(c not in "0123456789abcdef" for c in identity["target_sha256"]):
        raise _error("Invalid run/target identity.")
    ids = identity["candidate_ids"]
    if not isinstance(ids, list) or not ids or any(not isinstance(x,str) or not x for x in ids) or len(set(ids)) != len(ids):
        raise _error("Candidate IDs must be nonempty and unique.")


def import_package(source, *, destination, expected_identity, validators, max_bytes=2**30):
    """Validate every byte/path/format before creating an output directory."""
    _identity(expected_identity)
    destination = Path(destination)
    if destination.exists():
        raise _error("Import destination already exists.")
    with zipfile.ZipFile(source) as package:
        infos = package.infolist()
        names = [i.filename for i in infos]
        if len(names) != len(set(names)) or sum(i.file_size for i in infos) > max_bytes:
            raise _error("Duplicate entries or excessive uncompressed package size.")
        manifest = json.loads(package.read("manifest.json"))
        if manifest["identity"] != expected_identity:
            raise _error("External package belongs to a different run, target or candidate set.")
        files = manifest["files"]
        if set(names) != {"manifest.json", *(x["path"] for x in files)} or len(files) != len(names)-1:
            raise _error("Manifest entries do not match package contents.")
        content = {}
        resolved_names = set()
        for item in files:
            name = item["path"]
            resolved = str(_inside(destination, name)).casefold()
            if resolved in resolved_names:
                raise _error("Artifact paths collide on a case-insensitive filesystem.")
            resolved_names.add(resolved)
            blob = package.read(name)
            if len(blob) != item["size_bytes"] or hashlib.sha256(blob).hexdigest() != item["sha256"]:
                raise _error("External artifact checksum/size mismatch.", "artifact.invalid")
            suffix = Path(name).suffix.lower()
            if suffix not in validators or validators[suffix](blob) is False:
                raise _error("Artifact format is unrecognized or invalid.", "artifact.invalid")
            content[name] = blob
    destination.mkdir(parents=True)
    try:
        for name, blob in content.items():
            path = _inside(destination, name)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(blob)
        atomic_write_json(destination / "manifest.json", manifest)
    except BaseException:
        shutil.rmtree(destination)
        raise
    return manifest


if __name__ == "__main__" and len(sys.argv) == 3 and sys.argv[1] == "--worker":
    _worker(Path(sys.argv[2]))
