"""Freeze seed winners before comparing them with the 4WK2 experimental peptide."""

from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import evaluate_7nxd_control_pilot as transfer
from audit_a5b1_haddock_native import atoms, fit
from run_a5b1_pose_recovery_gate import CONFIG, RECEPTORS, ROOT, RULE, SHAPES, dump, ensemble, pilot, sha
from run_c01_7nxd_recurrence import head_mapping


def rmsd(points, reference):
    return np.sqrt(np.square(points - reference).sum(axis=-1).mean(axis=-1))


def measure(row, folder, excluded):
    read = pilot.ex.read
    for k, h in (("path", "sha256"), ("psf", "psf_sha256"),
                 ("output", "output_sha256"), ("raw_output", "raw_output_sha256")):
        assert sha(Path(row[k])) == row[h]
    supervision = read(folder / "jobs" / row["job"] / "supervision.json")
    assert supervision["returncode"] == 0 and not supervision["timed_out"]
    c = row["components"]
    assert abs(row["score"] - c["vdw"] - 0.2 * c["elec"] - c["desolv"]) < .02
    data = atoms(Path(row["output"]))
    protein_keys = [k for k, a in data.items() if k[0] == "A" and a.element not in ("H", "D")]
    ligand_keys = [k for k, a in data.items() if k[0] == "B" and a.element not in ("H", "D")]
    tree = cKDTree([data[k].coord for k in protein_keys])
    xyz = [data[k].coord for k in ligand_keys]
    hits = tree.query_ball_point(xyz, 5)
    all_pairs = {(protein_keys[i][1], lk[1]) for lk, near in zip(ligand_keys, hits) for i in near}
    protein_pairs = {(i, j) for i, j in all_pairs if i < 3000}
    geometry = pilot.ex.geometry([data["B", i, "CA"].parent for i in range(1, 7)], RULE["sequence"], True)
    initial = atoms(Path(row["path"]))
    shift = max(float(np.linalg.norm(data[k].coord - a.coord)) for k, a in initial.items() if k[0] == "A")
    good = (geometry["passed"] and shift <= .003 and tree.query(xyz)[0].min() >= 1.6 and
            len(protein_pairs) >= 3 and not any(i in excluded for i, _ in all_pairs))
    return dict(job=row["job"], seed=row["seed"], shape=row["shape"], score=row["score"], qualified=bool(good),
                geometry_passed=geometry["passed"], protein_pairs=sorted(protein_pairs), receptor_shift_A=shift)


def crystal_reference():
    # Measured protein contacts use the crystallographic heavy atoms rather than
    # the hydrogen-completed/minimized receptor used for docking.
    native = {k: a.coord for k, a in atoms(pilot.ex.REF / "evaluation_only/native_full.pdb").items()
              if a.element not in ("H", "D")}
    residues = pilot.ex.read(pilot.ex.REF / "inputs/input_manifest.json")["receptor_residues"]
    rec = {(r["new_number"], n): np.asarray(x) for r in residues if r["polymer"] for n, x in r["atoms"].items()}
    keys = list(rec)
    tree = cKDTree(list(rec.values()))
    core = {k: v for k, v in native.items() if k[1] in (2, 3, 4)}
    native_pairs = {(keys[i][0], k[1]) for k, near in zip(core, tree.query_ball_point(list(core.values()), 5))
                    for i in near}
    assert len(native_pairs) == 22
    return native, rec, native_pairs


def assess(receptor):
    folder = ROOT / receptor
    read = pilot.ex.read
    assert all(sha(Path(p)) == digest for p, digest in read(folder / "freeze.json").items())
    inputs = read(folder / "starts.json")
    paths = {r["job"]: r for r in read(folder / "endpoints.json")}
    assert len(inputs) == len(paths) == 24 and all(all(paths[p["job"]][k] == v for k, v in p.items()) for p in inputs)
    mask = set(read(pilot.BUNDLE / "site_exclusions.json")["excluded_cns_residues"]) if receptor == "7NXD" else set()
    rows = [measure(paths[p["job"]], folder, mask) for p in inputs]
    leaders = []
    for seed in RULE["seeds"]:
        eligible = [r for r in rows if r["seed"] == seed and r["qualified"]]
        best = min(eligible, key=lambda r: (r["score"], r["job"]), default=None)
        leaders.append(best["job"] if best else None)
    dump(folder / "score_winners.json", dict(seeds=RULE["seeds"], jobs=leaders, endpoint_sha256=sha(folder / "endpoints.json")))
    native, crystal_rec, native_pairs = crystal_reference()
    if receptor == "7NXD":
        aligned_core, audit = transfer.reference_geometry()
        rotation, translation = np.array(audit["rotation"]), np.array(audit["translation"])
        mapper = head_mapping()
        native_pairs = {(mapper[i], j) for i, j in native_pairs}
    else:
        ca = [(i, n) for (i, n), v in crystal_rec.items() if n == "CA" and
              min(np.linalg.norm(v - x) for x in native.values()) <= 12]
        pdb = atoms(RECEPTORS[receptor][0])
        rotation, translation, error = fit([crystal_rec[k] for k in ca], [pdb["A", *k].coord for k in ca])
        audit = dict(fit_count=len(ca), fit_rmsd_A=error)
    keys = [("B", i, n) for i in range(1, 7) for n in pilot.BACKBONE]
    ref = np.array([native[k] for k in keys]) @ rotation + translation
    core = ref[4:16]
    if receptor == "7NXD":
        assert np.max(abs(aligned_core - core)) < .005
    for row in rows:
        p = paths[row["job"]]
        result = atoms(Path(p["output"]))
        xyz = np.array([result[k].coord for k in keys])
        start = atoms(Path(p["path"]))
        recall = len(native_pairs & set(map(tuple, row["protein_pairs"]))) / len(native_pairs)
        mg = result["A", RECEPTORS[receptor][3], "MG+2"].coord
        gap = min(float(np.linalg.norm(result["B", 4, n].coord - mg)) for n in ("OD1", "OD2"))
        rms = float(rmsd(xyz[4:16], core))
        row.update(core_rmsd_A=rms, full_rmsd_A=float(rmsd(xyz, ref)), native_contact_recall=recall, asp_mg_A=gap,
                   start_core_rmsd_A=float(rmsd(np.array([start[k].coord for k in keys[4:16]]), core)),
                   recovered=bool(row["qualified"] and rms <= 2.5 and recall >= .5 and 1.6 <= gap <= 3))
    # Post-hoc coverage diagnosis. Reconstruct *all* pre-filter trials and verify
    # that retained coordinates reproduce the frozen archive before interpreting counts.
    rec_lines = pilot.atom_lines(RECEPTORS[receptor][0])
    rec = {(int(l[22:26]), l[12:16].strip()): x for l, x in zip(rec_lines, pilot.coordinates(rec_lines))}
    acid, ion = RECEPTORS[receptor][2:]
    center = (rec[ion, "MG+2"] + np.mean([rec[acid, n] for n in ("OD1", "OD2")], axis=0)) / 2
    pools = []
    for file in sorted((folder / "starts").glob("*.npz")):
        with np.load(file) as z:
            distances = rmsd(z["core"], core)
            s, seed = file.stem.split("_")
            shape_id = int(s[1:])
            shape = ensemble.shape_data(SHAPES[shape_id-1])
            isolated = shape["xyz"][shape["core"]]
            rng = np.random.default_rng([int(seed), shape_id, 0])
            rotations = Rotation.random(4096, random_state=rng).as_matrix()
            directions = rng.normal(size=(4096, 3))
            directions /= np.linalg.norm(directions, axis=1, keepdims=True)
            shifts = center + directions * 20 * np.cbrt(rng.random((4096, 1)))
            raw = isolated @ rotations + shifts[:, None]
            assert np.allclose(raw[z["draw"]], z["core"], rtol=0, atol=1e-8)
            raw_dist = rmsd(raw, core)
            pools.append(dict(group=file.stem, raw_count=len(raw), raw_core_within_2_5=int((raw_dist <= 2.5).sum()),
                              raw_minimum_core_rmsd_A=float(raw_dist.min()), best_possible_core_fit_A=fit(isolated, core)[2],
                              eligible=len(distances), core_within_2_5=int((distances <= 2.5).sum()),
                              minimum_core_rmsd_A=float(distances.min())))
    lookup = {r["job"]: r for r in rows}
    hits = sum(lookup[name]["recovered"] for name in leaders if name)
    return dict(fit=audit, winners=leaders, seed_recoveries=hits, passed=hits >= 2,
                poses=rows, coverage=pools, reference_contacts=sorted(native_pairs))


if __name__ == "__main__":
    results = {receptor: assess(receptor) for receptor in RULE["receptors"]}
    dump(pilot.ex.REPO / "docs/a5b1_pose_recovery_gate_20261121.json",
         dict(config_sha256=sha(CONFIG), passed=all(r["passed"] for r in results.values()), receptors=results))
