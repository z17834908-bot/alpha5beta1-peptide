"""Matched cognate redocking / receptor transfer test using the candidate search budget."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import shutil

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import a5b1_7nxd_backbone_coverage as ensemble
import a5b1_7nxd_control_pilot as pilot
from audit_a5b1_restraint_metal import dump, moved_line, sha

RUNS = pilot.ex.BASE / "peptide_runs"
ROOT = RUNS / "a5b1-pose-recovery-gate-20261121"
CONFIG = pilot.ex.REPO / "config/a5b1_pose_recovery_gate_20261121.json"
RULE = pilot.ex.read(CONFIG)
COMMON = RUNS / "a5b1-candidate-diagnostics-20261121/native/common"
RECEPTORS = {"7NXD": (pilot.RECEPTOR, pilot.PSF, 268, 3007),
             "4WK2": (COMMON / "receptor_haddock.pdb", COMMON / "receptor_haddock.psf", 227, 3006)}
SHAPES = pilot.ex.read(ensemble.ROOT / "ensemble_selection.json")["shapes"][RULE["sequence"]]


def generate(args):
    receptor, seed, shape_id = args
    folder = ROOT / receptor
    shape = ensemble.shape_data(SHAPES[shape_id-1])
    xyz, lines = shape["xyz"], shape["lines"]
    ids = [(int(l[22:26]), l[12:16].strip()) for l in lines]
    bb = [i for i, (_, name) in enumerate(ids) if name in pilot.BACKBONE]
    core = [ids.index((i, a)) for i in [2, 3, 4] for a in pilot.BACKBONE]
    assert len(bb) == 24
    heavy = xyz[[not name.startswith(("H", "D")) for _, name in ids]]
    pdb, _, acid, ion = RECEPTORS[receptor]
    rec_lines = [pilot.with_segment(l, "A") for l in pilot.atom_lines(pdb)]
    rec = {(int(l[22:26]), l[12:16].strip()): x for l, x in zip(rec_lines, pilot.coordinates(rec_lines))}
    center = (rec[ion, "MG+2"] + np.mean([rec[acid, n] for n in ("OD1", "OD2")], axis=0)) / 2
    rec_heavy = {k: x for k, x in rec.items() if not k[1].startswith(("H", "D"))}
    tree = cKDTree(list(rec_heavy.values()))
    mask = None
    if receptor == "7NXD":
        excluded = set(pilot.ex.read(pilot.BUNDLE / "site_exclusions.json")["excluded_cns_residues"])
        mask = cKDTree([x for (n, _), x in rec_heavy.items() if n in excluded])
    rng = np.random.default_rng([seed, shape_id, 0])
    n = 4096
    rotations = Rotation.random(n, random_state=rng).as_matrix()
    shifts = rng.normal(size=(n, 3))
    shifts /= np.linalg.norm(shifts, axis=1, keepdims=True)
    shifts = center + shifts * 20 * np.cbrt(rng.random((n, 1)))
    scores = np.full(n, np.inf)
    for start in range(0, n, 128):
        batch = slice(start, start+128)
        cloud = heavy @ rotations[batch] + shifts[batch, None]
        d = tree.query(cloud, distance_upper_bound=5.001)[0]
        ix = np.flatnonzero((d.min(axis=1) >= 1.8) & (d.min(axis=1) <= 4.5))
        if len(ix) and mask is not None:
            ix = ix[mask.query(cloud[ix], distance_upper_bound=5.001)[0].min(axis=1) > 5]
        scores[start + ix] = 20 * np.square(np.maximum(2.6 - d[ix], 0)).sum(axis=1) - (d[ix] < 4.5).sum(axis=1)
    eligible = np.flatnonzero(np.isfinite(scores))
    prefix = f"s{shape_id}_{seed}"
    np.savez_compressed(folder / "starts" / (prefix + ".npz"), draw=eligible, score=scores[eligible],
                        core=xyz[core] @ rotations[eligible] + shifts[eligible, None])
    kept, poses = [], []
    for i in eligible[np.argsort(scores[eligible], kind="stable")]:
        coords = xyz @ rotations[i] + shifts[i]
        if any(np.square(coords[bb] - other).sum(axis=1).mean() < 16 for other in kept):
            continue
        kept.append(coords[bb])
        job = f"{prefix}_p{len(kept)}"
        path = folder / "starts" / (job + ".pdb")
        ligand = [moved_line(pilot.with_segment(l, "B"), x) for l, x in zip(lines, coords, strict=True)]
        path.write_text("\n".join(rec_lines + ligand + ["END", ""]))
        poses.append(dict(job=job, seq=RULE["sequence"], seed=seed, shape=shape_id, draw=int(i),
                          path=str(path), sha256=sha(path), psf=shape["psf"], psf_sha256=shape["psf_sha256"]))
        if len(kept) == 2:
            break
    assert len(poses) == 2
    return poses


def refine(item):
    receptor, pose = item
    pilot.ROOT = ROOT / receptor
    pilot.PSF = RECEPTORS[receptor][1]
    pilot.SCRATCH = Path("/tmp")
    return pilot.refine(pose)


def main():
    pilot.verify_bundle()
    for receptor in RULE["receptors"]:
        folder = ROOT / receptor
        (folder / "starts").mkdir(parents=True, exist_ok=True)
        freeze = folder / "freeze.json"
        if not freeze.is_file():
            recipe = (COMMON / "candidate.inp").read_text()
            for field in ("seg_end_2_1", "fle_end_1"):
                token = f"eval (${field}=15)"
                assert recipe.count(token) == 1
                recipe = recipe.replace(token, token.replace("=15", "=6"))
            (folder / "refine.inp").write_text(recipe)
            with ProcessPoolExecutor(6) as pool:
                groups = pool.map(generate, product([receptor], RULE["seeds"], RULE["shape_ids"]))
                poses = [p for g in groups for p in g]
            assert len(poses) == len({p["job"] for p in poses}) == 24
            dump(folder / "starts.json", poses)
            files = [CONFIG, Path(__file__), *RECEPTORS[receptor][:2], folder / "starts.json",
                     folder / "refine.inp", *sorted((folder / "starts").glob("*.npz"))]
            dump(freeze, {str(p): sha(p) for p in files})
        assert all(sha(Path(p)) == digest for p, digest in pilot.ex.read(freeze).items())
    work = [(r, p) for r in RULE["receptors"] for p in pilot.ex.read(ROOT / r / "starts.json")]
    with ProcessPoolExecutor(10) as pool:
        rows = list(pool.map(refine, work))
    for receptor in RULE["receptors"]:
        dump(ROOT / receptor / "endpoints.json", [r for (name, _), r in zip(work, rows) if name == receptor])


if __name__ == "__main__":
    main()
