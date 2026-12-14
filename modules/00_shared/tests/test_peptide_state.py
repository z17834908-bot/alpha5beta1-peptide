import json
import socket
import time
from pathlib import Path

import pytest

from peptide_design.pipeline import Pipeline, StageOutcome, StageSpec
from peptide_design.schemas import PeptideDataError
from peptide_design.state import RunDirectoryLock, StageStatus, transition_status


def _pipeline(tmp_path: Path, specs: list[StageSpec], *, code: str = "test-code-1") -> Pipeline:
    run_dir = tmp_path / "run"
    run_dir.mkdir(exist_ok=True)
    return Pipeline(run_dir, specs, code_revision=code)


def _write_output(context, relative: str, content: str = "ok") -> None:
    context.output(relative).write_text(content, encoding="utf-8")


def test_stage_state_transitions_keep_waiting_distinct_from_completion() -> None:
    status = transition_status(StageStatus.PENDING, StageStatus.RUNNING)
    status = transition_status(status, StageStatus.WAITING_EXTERNAL)
    assert status == StageStatus.WAITING_EXTERNAL
    assert transition_status(status, StageStatus.RUNNING) == StageStatus.RUNNING
    with pytest.raises(PeptideDataError, match="Illegal stage transition"):
        transition_status(StageStatus.PENDING, StageStatus.COMPLETED)


def test_cache_survives_process_recreation_and_recomputes_missing_artifact(tmp_path: Path) -> None:
    spec = StageSpec("convert", ("out/result.txt",), input_keys=("value",), config_keys=("parameters.scale",))
    calls = 0

    def runner(context):
        nonlocal calls
        calls += 1
        _write_output(context, "out/result.txt", f"{context.inputs['value']}:{context.config['parameters.scale']}")

    first = _pipeline(tmp_path, [spec])
    result = first.execute("convert", runner, inputs={"value": "ACDE"}, config={"parameters": {"scale": 2}})
    assert result.status == "completed"
    assert not result.cached
    assert calls == 1

    restarted = _pipeline(tmp_path, [spec])
    cached = restarted.execute("convert", runner, inputs={"value": "ACDE"}, config={"parameters": {"scale": 2}})
    assert cached.cached
    assert calls == 1

    artifact = restarted.run_dir / result.outputs[0]["path"]
    artifact.unlink()
    resumed = _pipeline(tmp_path, [spec])
    repaired = resumed.execute("convert", runner, inputs={"value": "ACDE"}, config={"parameters": {"scale": 2}})
    assert repaired.status == "completed"
    assert not repaired.cached
    assert calls == 2


def test_signature_changes_invalidate_only_the_stage_and_its_descendants(tmp_path: Path) -> None:
    specs = [
        StageSpec("input", ("input/result.json",), config_keys=("input",)),
        StageSpec("properties", ("properties/result.json",), dependencies=("input",), config_keys=("property",)),
        StageSpec("rank", ("selection/result.json",), dependencies=("properties",), config_keys=("selection",)),
        StageSpec("report", ("reports/result.md",), dependencies=("rank",), config_keys=("report",)),
        StageSpec("unrelated", ("unrelated/result.txt",), config_keys=("other",)),
    ]
    pipeline = _pipeline(tmp_path, specs)
    calls = {name: 0 for name in ("input", "properties", "rank", "report", "unrelated")}

    def runner(name, content):
        def call(context):
            calls[name] += 1
            _write_output(context, context.stage.output_paths[0], content)
        return call

    stage_args = {
        "input": {"config": {"input": {"source": 1}}},
        "properties": {"config": {"property": {"method": "v1"}}},
        "rank": {"config": {"selection": {"weights": "A"}}},
        "report": {"config": {"report": {"theme": "plain"}}},
        "unrelated": {"config": {"other": 1}},
    }
    callbacks = {name: runner(name, name) for name in calls}
    for name in ("input", "properties", "rank", "report", "unrelated"):
        assert pipeline.execute(name, callbacks[name], **stage_args[name]).status == "completed"

    changed = _pipeline(tmp_path, specs)
    changed.execute("rank", callbacks["rank"], config={"selection": {"weights": "B"}})
    snapshot = changed.snapshot()
    assert snapshot["stages"]["input"]["status"] == "completed"
    assert snapshot["stages"]["properties"]["status"] == "completed"
    assert snapshot["stages"]["unrelated"]["status"] == "completed"
    assert snapshot["stages"]["rank"]["status"] == "completed"
    assert snapshot["stages"]["report"]["status"] == "stale"
    assert calls == {"input": 1, "properties": 1, "rank": 2, "report": 1, "unrelated": 1}


def test_target_ranking_and_experiment_changes_have_separate_invalidation_ranges(tmp_path: Path) -> None:
    target_spec = StageSpec("target_intake", ("target/target.json",), input_files=("target_file",))
    generation_spec = StageSpec("generation", ("generation/candidates.json",), dependencies=("target_intake",), config_keys=("generation",), uses_target=True, uses_model=True)
    properties_spec = StageSpec("property_evaluation", ("properties/score.json",), input_keys=("candidate_identity_hash",), uses_model=True, per_candidate=True)
    structure_spec = StageSpec("structure_prediction", ("structures/result.json",), dependencies=("target_intake",), input_keys=("candidate_identity_hash",), config_keys=("structure",), uses_target=True, uses_model=True, per_candidate=True)
    selection_spec = StageSpec("selection", ("selection/shortlist.json",), dependencies=("generation", "property_evaluation", "structure_prediction"), input_keys=("candidate_ids",), config_keys=("selection",))
    experiments_spec = StageSpec("experiment_import", ("experiments/measurements.json",), input_files=("measurements_file",))
    feedback_spec = StageSpec("feedback", ("feedback/decision.json",), dependencies=("selection", "experiment_import"), config_keys=("iteration",))
    report_spec = StageSpec("report", ("report/summary.md",), dependencies=("target_intake", "generation", "property_evaluation", "structure_prediction", "selection", "experiment_import", "feedback"), input_keys=("candidate_ids",), config_keys=("report",))
    specs = [target_spec, generation_spec, properties_spec, structure_spec, selection_spec, experiments_spec, feedback_spec, report_spec]
    pipeline = _pipeline(tmp_path, specs)
    calls: dict[str, int] = {}

    def writer(key: str):
        def call(context):
            calls[key] = calls.get(key, 0) + 1
            content = f"{key}:{calls[key]}"
            _write_output(context, context.stage.output_paths[0], content)
        return call

    target = tmp_path / "target.json"
    target.write_text('{"target_version":"target_v1"}', encoding="utf-8")
    measurements = tmp_path / "batch.csv"
    measurements.write_text("candidate_id,kd\\npep_a,1e-6\\n", encoding="utf-8")
    base_target = {"target_version": "target_v1", "target_hash": "a" * 64}
    candidate_id = "pep_a"
    identity_hash = "b" * 64
    stage_call = lambda name, **kwargs: pipeline.execute(name, writer(name), **kwargs)

    stage_call("target_intake", input_files={"target_file": target})
    stage_call("generation", config={"generation": {"temperature": 0.7}}, model_id="pepmlm", **base_target)
    stage_call("property_evaluation", scope_id=candidate_id, inputs={"candidate_identity_hash": identity_hash}, model_id="properties-v1")
    stage_call("structure_prediction", scope_id=candidate_id, inputs={"candidate_identity_hash": identity_hash}, config={"structure": {"chain_order": ["alpha5", "beta1", "peptide"]}}, model_id="colabfold", **base_target)
    dependency_scopes = {"property_evaluation": [candidate_id], "structure_prediction": [candidate_id]}
    selection_args = {"inputs": {"candidate_ids": [candidate_id]}, "dependency_scopes": dependency_scopes, "config": {"selection": {"ranking_weight": 1.0}}}
    stage_call("selection", **selection_args)
    stage_call("experiment_import", input_files={"measurements_file": measurements})
    stage_call("feedback", config={"iteration": {"strategy": "rules"}})
    report_args = {"inputs": {"candidate_ids": [candidate_id]}, "dependency_scopes": dependency_scopes, "config": {"report": {"style": "plain"}}}
    stage_call("report", **report_args)

    selection_pipeline = _pipeline(tmp_path, specs)
    selection_args["config"] = {"selection": {"ranking_weight": 0.9}}
    selection_pipeline.execute("selection", writer("selection"), **selection_args)
    snapshot = selection_pipeline.snapshot()["stages"]
    assert snapshot["property_evaluation::candidate::pep_a"]["status"] == "completed"
    assert snapshot["structure_prediction::candidate::pep_a"]["status"] == "completed"
    assert snapshot["experiment_import"]["status"] == "completed"
    assert snapshot["feedback"]["status"] == "stale"
    assert snapshot["report"]["status"] == "stale"

    measurements.write_text("candidate_id,kd\\npep_a,2e-6\\n", encoding="utf-8")
    experiment_pipeline = _pipeline(tmp_path, specs)
    experiment_pipeline.execute("experiment_import", writer("experiment_import"), input_files={"measurements_file": measurements})
    snapshot = experiment_pipeline.snapshot()["stages"]
    assert snapshot["selection"]["status"] == "completed"
    assert snapshot["property_evaluation::candidate::pep_a"]["status"] == "completed"
    assert snapshot["experiment_import"]["status"] == "completed"
    assert snapshot["feedback"]["status"] == "stale"
    assert snapshot["report"]["status"] == "stale"

    target.write_text('{"target_version":"target_v2"}', encoding="utf-8")
    target_pipeline = _pipeline(tmp_path, specs)
    target_pipeline.execute("target_intake", writer("target_intake"), input_files={"target_file": target})
    snapshot = target_pipeline.snapshot()["stages"]
    assert snapshot["generation"]["status"] == "stale"
    assert snapshot["structure_prediction::candidate::pep_a"]["status"] == "stale"
    assert snapshot["selection"]["status"] == "stale"
    assert snapshot["property_evaluation::candidate::pep_a"]["status"] == "completed"
    assert snapshot["experiment_import"]["status"] == "completed"


def test_waiting_external_stage_resumes_checkpoint_and_partial_artifact(tmp_path: Path) -> None:
    spec = StageSpec("structure", ("task.json", "result.json"), uses_target=True, uses_model=True)
    pipeline = _pipeline(tmp_path, [spec])
    kwargs = {"target_version": "target_v1", "target_hash": "a" * 64, "model_id": "colabfold"}

    def submit(context):
        _write_output(context, "task.json", '{"external_job":"job-7"}')
        context.save_checkpoint({"external_job": "job-7", "submitted": True})
        return StageOutcome(status="waiting_external", reason="Awaiting a remote structure run.")

    waiting = pipeline.execute("structure", submit, **kwargs)
    assert waiting.status == "waiting_external"
    assert pipeline.snapshot()["stages"]["structure"]["status"] == "waiting_external"

    refreshed_wait = pipeline.mark_waiting("structure", StageStatus.WAITING_EXTERNAL, "Still awaiting the remote result.")
    waiting_record = pipeline.snapshot()["stages"]["structure"]
    assert refreshed_wait.signature == waiting.signature
    assert waiting_record["outputs"] == list(waiting.outputs)
    assert waiting_record["checkpoint"]["value"] == {"external_job": "job-7", "submitted": True}

    restarted = _pipeline(tmp_path, [spec])

    def collect(context):
        assert context.checkpoint == {"external_job": "job-7", "submitted": True}
        old_task = context.resume_output("task.json")
        assert old_task is not None
        context.output("task.json").write_bytes(old_task.read_bytes())
        _write_output(context, "result.json", '{"status":"imported"}')

    completed = restarted.execute("structure", collect, **kwargs)
    assert completed.status == "completed"
    assert completed.attempt == 2
    assert restarted.execute("structure", lambda _: pytest.fail("must use validated cache"), **kwargs).cached


def test_failed_stage_keeps_checkpoint_for_candidate_level_retry(tmp_path: Path) -> None:
    spec = StageSpec("properties", ("scores.json",), input_keys=("candidate_identity_hash",), per_candidate=True)
    pipeline = _pipeline(tmp_path, [spec])
    kwargs = {"scope_id": "pep_one", "inputs": {"candidate_identity_hash": "c" * 64}}

    def interrupted(context):
        context.save_checkpoint({"completed_candidates": ["pep_one"], "current_candidate": "pep_two"})
        raise RuntimeError("simulated interruption after checkpoint")

    failed = pipeline.execute("properties", interrupted, **kwargs)
    assert failed.status == "failed"

    restarted = _pipeline(tmp_path, [spec])

    def resume(context):
        assert context.checkpoint == {"completed_candidates": ["pep_one"], "current_candidate": "pep_two"}
        _write_output(context, "scores.json", '{"candidate_id":"pep_one"}')

    result = restarted.execute("properties", resume, **kwargs)
    assert result.status == "completed"
    assert result.attempt == 2


def test_restart_recovers_interrupted_owner_and_stage_checkpoint(tmp_path: Path) -> None:
    spec = StageSpec("properties", ("scores.json",), input_keys=("candidate_identity_hash",), per_candidate=True)
    pipeline = _pipeline(tmp_path, [spec])
    kwargs = {"scope_id": "pep_one", "inputs": {"candidate_identity_hash": "d" * 64}}

    class AbruptExit(BaseException):
        pass

    def interrupted(context):
        context.save_checkpoint({"completed_candidates": ["pep_one"], "current_candidate": "pep_two"})
        raise AbruptExit()

    with pytest.raises(AbruptExit):
        pipeline.execute("properties", interrupted, **kwargs)
    assert pipeline.snapshot()["stages"]["properties::candidate::pep_one"]["status"] == "running"

    # Model a process that died without releasing its OS lock.
    lock_path = pipeline.store.state_dir / "run.lock"
    lock_path.write_text(
        json.dumps({
            "schema_version": 1,
            "owner_token": "interrupted-owner",
            "host": socket.gethostname(),
            "pid": 999_999_999,
            "acquired_at": "2000-01-01T00:00:00+00:00",
            "lease_expires_epoch": time.time() - 1,
        }),
        encoding="utf-8",
    )

    restarted = _pipeline(tmp_path, [spec])

    def resume(context):
        assert context.checkpoint == {"completed_candidates": ["pep_one"], "current_candidate": "pep_two"}
        _write_output(context, "scores.json", '{"candidate_id":"pep_one"}')

    result = restarted.execute("properties", resume, **kwargs)
    assert result.status == "completed"
    assert result.attempt == 2
    snapshot = restarted.snapshot()
    assert snapshot["last_run"]["status"] == "completed"
    assert snapshot["stages"]["properties::candidate::pep_one"]["status"] == "completed"


def test_candidate_scope_isolated_from_other_candidate_cache(tmp_path: Path) -> None:
    spec = StageSpec("property_evaluation", ("score.json",), input_keys=("candidate_identity_hash",), per_candidate=True)
    pipeline = _pipeline(tmp_path, [spec])
    calls: dict[str, int] = {}

    def run(context):
        calls[context.scope_id] = calls.get(context.scope_id, 0) + 1
        _write_output(context, "score.json", f"{context.inputs['candidate_identity_hash']}:{calls[context.scope_id]}")

    for candidate, digest in (("pep_a", "a" * 64), ("pep_b", "b" * 64)):
        pipeline.execute("property_evaluation", run, scope_id=candidate, inputs={"candidate_identity_hash": digest})
    restarted = _pipeline(tmp_path, [spec])
    changed = restarted.execute("property_evaluation", run, scope_id="pep_a", inputs={"candidate_identity_hash": "c" * 64})
    unchanged = restarted.execute("property_evaluation", run, scope_id="pep_b", inputs={"candidate_identity_hash": "b" * 64})
    assert not changed.cached
    assert unchanged.cached
    assert calls == {"pep_a": 2, "pep_b": 1}


def test_run_directory_lock_blocks_parallel_owner_and_archives_expired_owner(tmp_path: Path) -> None:
    run_dir = tmp_path / "locked_run"
    run_dir.mkdir()
    first = RunDirectoryLock(run_dir)
    first.acquire()
    try:
        with pytest.raises(PeptideDataError, match="locked by pid"):
            RunDirectoryLock(run_dir, timeout_seconds=0).acquire()
    finally:
        first.release()

    lock_path = run_dir / ".peptide_pipeline" / "run.lock"
    lock_path.write_text(
        json.dumps({
            "schema_version": 1,
            "owner_token": "expired-owner",
            "host": socket.gethostname(),
            "pid": 999_999_999,
            "acquired_at": "2000-01-01T00:00:00+00:00",
            "lease_expires_epoch": time.time() + 3600,
        }),
        encoding="utf-8",
    )
    recovered = RunDirectoryLock(run_dir)
    recovered.acquire()
    try:
        assert list(lock_path.parent.glob("run.lock.stale-expired-owner"))
        recovered.assert_owned()
    finally:
        recovered.release()


def test_default_stage_graph_encodes_documented_dependency_boundaries() -> None:
    from peptide_design.pipeline import DEFAULT_STAGE_SPECS

    stages = {stage.stage_id: stage for stage in DEFAULT_STAGE_SPECS}
    assert stages["generation"].dependencies == ("target_intake",)
    assert stages["generation"].uses_target
    assert stages["structure_prediction"].uses_target
    assert stages["property_evaluation"].per_candidate
    assert stages["structure_prediction"].per_candidate
    assert stages["selection"].dependencies == ("generation", "property_evaluation", "structure_prediction")
    assert "experiment_import" not in stages["selection"].dependencies
    assert stages["feedback"].dependencies == ("selection", "experiment_import")
    assert "experiment_import" in stages["report"].dependencies
