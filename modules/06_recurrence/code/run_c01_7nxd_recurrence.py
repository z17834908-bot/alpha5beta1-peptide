"""Independent regional searches for original peptide 1 on the reviewed 7NXD receptor."""

import shutil
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import a5b1_7nxd_control_pilot as pilot
from audit_a5b1_haddock_native import fit
from audit_a5b1_restraint_metal import dump, moved_line, sha

RUNS = pilot.ex.BASE / "peptide_runs"
ROOT = RUNS / "a5b1-c01-7nxd-recurrence-20261121"
NATIVE = RUNS / "a5b1-candidate-diagnostics-20261121/native"
CONFIG = pilot.ex.REPO / "config/a5b1_c01_7nxd_recurrence_20261121.json"
RULE = pilot.ex.read(CONFIG)


def head_mapping():
    source = pilot.ex.read(RUNS / "a5b1-receptor-coverage-audit-20261118/current_head_mapping.json")
    target = {(r["source_chain"], r["canonical"]): r["cns_number"]
              for r in pilot.ex.read(pilot.BUNDLE / "residue_mapping.json") if r["polymer"]}
    mapping = {}
    for r in source["mapping"]:
        key = ({"a5": "A", "b1": "B"}[r["role"]], r["canonical"])
        if key in target:
            mapping[r["cns_number"]] = target[key]
    return mapping


def local_frames():
    number_map = head_mapping()
    def ca_dict(path):
        return {int(l[22:26]): pilot.coordinates([l])[0] for l in pilot.atom_lines(path)
                if l[12:16].strip() == "CA"}
    head = ca_dict(NATIVE / "common/receptor_haddock.pdb")
    ecto = ca_dict(pilot.RECEPTOR)
    frames = {}
    for region in pilot.ex.read(RUNS / "a5b1-candidate-robustness-20261117/regions.json"):
        ids = [r["new_number"] for r in region["nearby_residues"] if r["new_number"] in number_map]
        assert len(ids) >= 12 and len(ids) == len(set(ids))
        rot, offset, rmsd = fit([head[i] for i in ids], [ecto[number_map[i]] for i in ids])
        frames[region["name"]] = dict(rotation=rot.tolist(), offset=offset.tolist(), rmsd=rmsd,
                                       ca_count=len(ids), head_numbers=ids,
                                       center=(region["center"] @ rot + offset).tolist())
    return frames


def generate(item):
    seed, shape, region = item
    center = np.array(pilot.ex.read(ROOT / "frames.json")[region]["center"])
    ref = [pilot.with_segment(l, "A") for l in pilot.atom_lines(pilot.RECEPTOR)]
    excluded = set(pilot.ex.read(pilot.BUNDLE / "site_exclusions.json")["excluded_cns_residues"])
    heavy_ref = [l for l in ref if not l[12:16].strip().startswith(("H", "D"))]
    tree = cKDTree(pilot.coordinates(heavy_ref))
    masked = cKDTree(pilot.coordinates([l for l in heavy_ref if int(l[22:26]) in excluded]))
    folder = NATIVE / "shapes/native01" / str(shape)
    assert pilot.ex.read(folder / "audit.json")["sequence"] == RULE["sequence"]
    lines = pilot.atom_lines(folder / "relaxed.pdb")
    xyz = pilot.coordinates(lines)
    names = np.array([l[12:16].strip() for l in lines])
    backbone = np.isin(names, pilot.BACKBONE)
    assert backbone.sum() == 60
    xyz -= xyz[backbone].mean(axis=0)
    heavy = xyz[[not n.startswith(("H", "D")) for n in names]]
    rng = np.random.default_rng([seed, shape, RULE["regions"].index(region)])
    n = RULE["draws"]
    matrices = Rotation.random(n, random_state=rng).as_matrix()
    shifts = rng.normal(size=(n, 3))
    shifts /= np.linalg.norm(shifts, axis=1, keepdims=True)
    shifts = center + shifts * RULE["radius_A"] * np.cbrt(rng.random((n, 1)))
    scores = np.full(n, np.inf)
    for start in range(0, n, 128):
        batch = slice(start, start + 128)
        cloud = heavy @ matrices[batch] + shifts[batch, None]
        d = tree.query(cloud, distance_upper_bound=5.001)[0]
        valid = (d.min(axis=1) >= 1.8) & (d.min(axis=1) <= 4.5)
        ix = np.flatnonzero(valid)
        if len(ix):
            ix = ix[masked.query(cloud[ix], distance_upper_bound=5.001)[0].min(axis=1) > 5]
            scores[start + ix] = 20 * np.maximum(2.6 - d[ix], 0).__pow__(2).sum(axis=1) - (d[ix] < 4.5).sum(axis=1)
    kept, poses = [], []
    for idx in np.argsort(scores, kind="stable"):
        if not np.isfinite(scores[idx]):
            break
        coords = xyz @ matrices[idx] + shifts[idx]
        if any(np.square(coords[backbone] - bb).sum(axis=1).mean() < 16 for bb in kept):
            continue
        kept.append(coords[backbone])
        job = f"{region}_s{shape}_{seed}_p{len(kept)}"
        path = ROOT / "starts" / (job + ".pdb")
        ligand = [moved_line(pilot.with_segment(l, "B"), x) for l, x in zip(lines, coords, strict=True)]
        path.write_text("\n".join(ref + ligand + ["END", ""]))
        psf = folder / "chainB.psf"
        poses.append(dict(job=job, sequence=RULE["sequence"], shape=shape, region=region, seed=seed,
                          draw=int(idx), usable_draws=int(np.isfinite(scores).sum()),
                          path=str(path), sha256=sha(path), psf=str(psf), psf_sha256=sha(psf)))
        if len(poses) == RULE["keep_per_shape_region_seed"]:
            break
    if len(poses) != RULE["keep_per_shape_region_seed"]:
        raise ValueError(f"Insufficient distinct starting poses for {item}: {len(poses)}")
    return poses


def main():
    pilot.verify_bundle()
    pilot.ROOT = ROOT
    ROOT.mkdir(exist_ok=True)
    (ROOT / "starts").mkdir(exist_ok=True)
    pilot.SCRATCH = Path("/tmp")
    manifest = ROOT / "starts.json"
    if not manifest.exists():
        dump(ROOT / "frames.json", local_frames())
        shutil.copyfile(NATIVE / "common/candidate.inp", ROOT / "refine.inp")
        with ProcessPoolExecutor(8) as pool:
            groups = pool.map(generate, product(RULE["seeds"], range(1, 5), RULE["regions"]))
            poses = [p for group in groups for p in group]
        assert len(poses) == len({p["job"] for p in poses}) == 72
        dump(manifest, poses)
        dump(ROOT / "freeze.json", {str(p): sha(p) for p in (CONFIG, Path(__file__), manifest,
             ROOT / "frames.json", ROOT / "refine.inp", pilot.RECEPTOR, pilot.PSF)})
    assert all(sha(Path(p)) == h for p, h in pilot.ex.read(ROOT / "freeze.json").items())
    with ProcessPoolExecutor(10) as pool:
        rows = list(pool.map(pilot.refine, pilot.ex.read(manifest)))
    dump(ROOT / "results.json", rows)


if __name__ == "__main__":
    main()
