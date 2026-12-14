import json
from pathlib import Path

import pytest

from peptide_design.config import init_project, load_config
from peptide_design.schemas import PeptideDataError


def _target(status: str = "unconfirmed") -> dict:
    return {
        "schema_version": 1,
        "target_id": "target_demo",
        "target_version": "target_v1",
        "species": "Homo sapiens",
        "accessions": [],
        "constructs": [],
        "chain_roles": [],
        "sequence_hashes": {},
        "structure_sources": [],
        "residue_map_path": None,
        "design_region": [],
        "input_status": status,
        "evidence": [],
    }


def test_init_creates_isolated_demo_project_and_resolved_run_config(tmp_path: Path) -> None:
    first = init_project(tmp_path / "demo_one", project_id="project_demo_one")
    second = init_project(tmp_path / "demo_two", project_id="project_demo_two")

    assert first.project_mode == second.project_mode == "method_demo"
    assert first.project_id != second.project_id
    assert first.run_dir != second.run_dir
    assert first.resolved_config_path.is_file()
    assert "METHOD DEMO" in (first.project_dir / "README.md").read_text(encoding="utf-8")
    assert "METHOD DEMO" in (first.run_dir / "reports" / "PROJECT_MODE.md").read_text(encoding="utf-8")
    assert json.loads((first.project_dir / "project.json").read_text(encoding="utf-8"))["project_mode"] == "method_demo"
    assert json.loads(first.target_path.read_text(encoding="utf-8"))["input_status"] == "unconfirmed"

    resolved = json.loads(first.resolved_config_path.read_text(encoding="utf-8"))
    assert Path(resolved["target_file"]) == first.target_path
    assert Path(resolved["output_dir"]) == first.run_dir
    assert resolved["generation"]["target_candidates"] == 300
    assert resolved["selection"]["property_evaluation_limit"] == 100
    assert resolved["selection"]["structure_candidate_limit"] == 10
    assert resolved["selection"]["experiment_candidate_limit"] == 3
    assert load_config(first.resolved_config_path, save_resolved=False) == resolved


def test_init_rejects_existing_project_and_run_directory(tmp_path: Path) -> None:
    project = init_project(tmp_path / "project")
    with pytest.raises(PeptideDataError, match="already exists"):
        init_project(project.project_dir)


def test_research_requires_ready_target_before_creating_project(tmp_path: Path) -> None:
    unconfirmed_target = tmp_path / "target.json"
    unconfirmed_target.write_text(json.dumps(_target()), encoding="utf-8")
    destination = tmp_path / "research_project"

    with pytest.raises(PeptideDataError, match="requires target input_status='ready'"):
        init_project(destination, mode="research", target_file=unconfirmed_target)
    assert not destination.exists()

    ready_target = tmp_path / "ready_target.json"
    ready_target.write_text(json.dumps(_target("ready")), encoding="utf-8")
    project = init_project(destination, mode="research", target_file=ready_target)
    assert json.loads(project.target_path.read_text(encoding="utf-8"))["input_status"] == "ready"
    assert json.loads((project.project_dir / "project.json").read_text(encoding="utf-8"))["project_mode"] == "research"


@pytest.mark.parametrize(
    "overrides, message",
    [
        ({"generation": {"length_aa": [20, 10]}}, "length interval"),
        ({"compute_budget": {"max_gpu_hours": -1}}, "max_gpu_hours"),
        ({"selection": {"experiment_candidate_limit": 6}}, "structure shortlist"),
        ({"optimization": {"backend": "none"}}, "Optimization backend and mode conflict"),
    ],
)
def test_load_config_rejects_invalid_lengths_budgets_and_conflicts(
    tmp_path: Path, overrides: dict, message: str
) -> None:
    project = init_project(tmp_path / "project")
    with pytest.raises(PeptideDataError, match=message):
        load_config(project.config_path, overrides, save_resolved=False)


def test_relative_resource_paths_resolve_from_config_file(tmp_path: Path) -> None:
    project = init_project(tmp_path / "project")
    model_dir = project.project_dir / "resources" / "pepmlm"
    model_dir.mkdir(parents=True)
    resolved = load_config(
        project.config_path,
        {"generation": {"model_dir": "resources/pepmlm"}},
        save_resolved=False,
    )
    assert Path(resolved["generation"]["model_dir"]) == model_dir.resolve()


def test_run_output_cannot_escape_or_be_shared_outside_project(tmp_path: Path) -> None:
    project = init_project(tmp_path / "project")
    with pytest.raises(PeptideDataError, match="Run output must be inside its project directory"):
        load_config(project.config_path, {"output_dir": "../shared_run"}, save_resolved=False)


def test_init_supports_unicode_and_space_paths(tmp_path: Path) -> None:
    project = init_project(tmp_path / "中文 project dir" / "Project A")
    assert project.resolved_config_path.is_file()
    assert load_config(project.config_path, save_resolved=False)["project_mode"] == "method_demo"


def test_changed_effective_config_does_not_overwrite_run_snapshot(tmp_path: Path) -> None:
    project = init_project(tmp_path / "project")
    with pytest.raises(PeptideDataError, match="different resolved configuration"):
        load_config(project.config_path, {"seed": 43})


def test_existing_run_artifacts_without_snapshot_are_not_reused(tmp_path: Path) -> None:
    project = init_project(tmp_path / "project")
    project.resolved_config_path.unlink()
    (project.run_dir / "candidates.jsonl").write_text("{}\n", encoding="utf-8")
    with pytest.raises(PeptideDataError, match="already contains artifacts"):
        load_config(project.config_path)
