"""Avoid live-file rename races and preserve failed-job intermediate evidence."""
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
import analyze_a5b1_calibration as analysis


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    stage = tmp_path/'peptide_runs/a5b1-stage3-20261112'
    target = stage/'quality_control/target_RGDNP_headpiece'
    target.mkdir(parents=True)
    chains = [{'chain_id': 'A', 'role': 'a5_head', 'sequence': 'A'},
              {'chain_id': 'B', 'role': 'b1_head', 'sequence': 'G'},
              {'chain_id': 'C', 'role': 'peptide', 'sequence': 'D'}]
    (stage/'manifest.json').write_text(json.dumps({'jobs': [{'job_label': 'a5_head_s2', 'chains': chains}]}))
    (target/'control.json').write_text(json.dumps({'chains': chains}))
    archive = tmp_path/'peptide_runs/a5b1-memory-rerun-20261112'
    archive.mkdir()
    (archive/'full_structure_review.json').write_text('{"models": []}')
    root = tmp_path/'peptide_runs/test_calibration'
    pilot = root/'original-target'
    (pilot/'trace').mkdir(parents=True)
    (pilot/'output').mkdir()
    (pilot/'job.json').write_text(json.dumps({'kind': 'target', 'seed': 17, 'input_sha256': 'TEST_ONLY'}))
    monkeypatch.setattr(analysis, 'native_context', lambda path: {'TEST_ONLY': True})
    monkeypatch.setattr(sys, 'argv', ['analysis', '--workspace', str(tmp_path), '--root', str(root)])
    return root, pilot


def test_live_trace_files_are_not_scored_during_colabfold_renames(workspace):
    root, pilot = workspace
    (pilot/'trace/call001_seed17_r0_scores.json').write_text('INCOMPLETE LIVE DATA')
    analysis.main()
    report = json.loads((root/'calibration_analysis.json').read_text())
    assert len(report['pilots']) == 1 and report['pilots'][0]['supervision'] is None
    assert report['models'] == []


def test_failed_job_retains_intermediate_and_does_not_become_a_hit(workspace, monkeypatch):
    root, pilot = workspace
    (pilot/'supervision.json').write_text('{"exit_code": 124, "validation": {"passed": false}}')
    (pilot/'trace/call001_seed17_r0_scores.json').write_text('{"plddt": [20, 21, 22]}')
    (pilot/'output/fixture_unrelaxed_model_1_seed_17.r0.pdb').write_text('TEST_ONLY')
    monkeypatch.setattr(analysis, 'evaluate_prediction', lambda *args: {'structural_binding_validated': False})
    monkeypatch.setattr(analysis, 'native_control_review', lambda *args: {'binding_or_activation_validated': False})
    analysis.main()
    report = json.loads((root/'calibration_analysis.json').read_text())
    assert len(report['models']) == 1 and report['models'][0]['is_final'] is False
    assert report['pilots'][0]['supervision']['exit_code'] == 124
    assert report['binding_activation_or_Gal3_mimicry_validated'] is False
    assert report['candidate_biological_rejection_allowed'] is False


def test_other_software_jobs_do_not_enter_af2_candidate_counts(workspace):
    root, pilot = workspace
    other = root/'other_software_test'
    other.mkdir()
    (other/'job.json').write_text('{"purpose": "TEST_ONLY_OTHER_SOFTWARE"}')
    analysis.main()
    report = json.loads((root/'calibration_analysis.json').read_text())
    assert len(report['pilots']) == 1
    assert len(report['non_af2_jobs']) == 1
    assert report['models'] == []
