"""Diagnostic only: feed every previously verified 4WK2 near-native start to unrestrained refinement."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import shutil

import numpy as np

from evaluate_a5b1_pose_recovery_gate import crystal_reference, measure, rmsd
from run_a5b1_pose_recovery_gate import ROOT, RECEPTORS, RULE, pilot, dump, sha
from audit_a5b1_haddock_native import atoms


def main():
    archive = ROOT.parent / "a5b1-coverage-repair-20261115"
    folder = ROOT / "near_native_diagnostic"
    folder.mkdir(exist_ok=True)
    read = pilot.ex.read
    starts = {r["file"]: r for r in read(archive / "poses.json")}
    previously_passing = [r for r in read(archive / "postselection_start_coverage.json") if r["joint_passed"]]
    assert len(previously_passing) == 14
    pilot.ROOT = folder
    pilot.PSF = RECEPTORS["4WK2"][1]
    pilot.SCRATCH = Path("/tmp")
    assert sha(pilot.PSF) == sha(archive / "common/0_topoaa/receptor_haddock.psf")
    psf = archive / "common/0_topoaa/peptide_ensemble_1_haddock.psf"
    shutil.copyfile(ROOT / "4WK2/refine.inp", folder / "refine.inp")
    poses = []
    for reference in previously_passing:
        p = starts[reference["file"]]
        poses.append(dict(job=Path(p["file"]).stem, seq=RULE["sequence"], seed=0, shape=p["conformer_id"],
                          path=p["path"], sha256=p["sha256"], psf=str(psf), psf_sha256=sha(psf)))
    with ProcessPoolExecutor(7) as pool:
        rows = list(pool.map(pilot.refine, poses))
    native, _, contacts = crystal_reference()
    keys = [("B", i, n) for i in [2, 3, 4] for n in pilot.BACKBONE]
    ref = np.array([native[k] for k in keys])
    results = []
    for row, prior in zip(rows, previously_passing, strict=True):
        result = measure(row, folder, set())
        final = atoms(Path(row["output"]))
        initial = atoms(Path(row["path"]))
        initial_core = float(rmsd(np.array([initial[k].coord for k in keys]), ref))
        assert abs(initial_core - prior["core_RMSD_A"]) < .005
        core = float(rmsd(np.array([final[k].coord for k in keys]), ref))
        gap = min(float(np.linalg.norm(final["A", 3006, "MG+2"].coord - final["B", 4, n].coord)) for n in ("OD1", "OD2"))
        recall = len(contacts & set(map(tuple, result["protein_pairs"]))) / len(contacts)
        results.append(dict(job=row["job"], input_core_rmsd_A=initial_core, output_core_rmsd_A=core,
                            contact_recall=recall, asp_mg_A=gap, score=result["score"], qualified=result["qualified"],
                            retained=bool(result["qualified"] and core <= 2.5 and recall >= .5 and 1.6 <= gap <= 3)))
    dump(pilot.ex.REPO / "docs/a5b1_positive_pose_retention_20261121.json", results)


if __name__ == "__main__":
    main()
