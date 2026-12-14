"""Recheck fixed-receptor Mg refinement and the independent GRGDSP recovery gate."""

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from itertools import product
from pathlib import Path
import re

import numpy as np
from scipy.spatial import cKDTree

import a5b1_7nxd_joint_sampling as joint
import evaluate_a5b1_pose_recovery_gate as gate
from run_a5b1_pose_recovery_gate import RECEPTORS, ROOT as PREVIOUS, RUNS, dump, ensemble, pilot, sha

ROOT = RUNS / "a5b1-recovery-repair-20261122"
CONFIG = pilot.ex.REPO / "config/a5b1_recovery_repair_20261122.json"
PROFILE = RUNS / "a5b1-7nxd-rerank-metal-check-20261119/carbonyl_scan/profile.json"
read = pilot.ex.read
RULE = read(CONFIG)


def freeze(path, content):
    if path.exists():
        if path.read_text() != content:
            raise ValueError(f"Frozen file differs: {path}")
    else:
        path.write_text(content)


def recipe(folder, steps):
    folder.mkdir(parents=True, exist_ok=True)
    text = (PREVIOUS / "4WK2/refine.inp").read_text()
    anchor = "@MODULE:read_param.cns\n"
    assert text.count(anchor) == 1 and text.count("fix sele=(segid A) end") == 2
    text = text.replace(anchor, anchor + read(PROFILE)["override"])
    text, n = re.subn(r"eval \(\$nemsteps=500\)", f"eval ($nemsteps={steps})", text)
    assert n == 1
    assert all(re.search(rf"eval \(\$mdsteps_{stage}=0\)", text)
               for stage in ("rigid", "cool1", "cool2", "cool3"))
    freeze(folder / "refine.inp", text)


def refine(folder, receptor, inputs):
    pilot.ROOT = folder
    pilot.PSF = RECEPTORS[receptor][1]
    pilot.SCRATCH = Path("/tmp")
    with ThreadPoolExecutor(max_workers=8) as pool:
        rows = list(pool.map(pilot.refine, inputs))
    assert all(all(r[k] == v for k, v in p.items()) for r, p in zip(rows, inputs, strict=True))
    dump(folder / "endpoints.json", rows)
    return rows


def reference(receptor):
    native, rec, contacts = gate.crystal_reference()
    if receptor == "7NXD":
        _, audit = gate.transfer.reference_geometry()
        rotation, translation = np.array(audit["rotation"]), np.array(audit["translation"])
        mapper = gate.head_mapping()
        contacts = {(mapper[i], j) for i, j in contacts}
    else:
        ca = [k for k, v in rec.items() if k[1] == "CA" and
              min(np.linalg.norm(v - x) for x in native.values()) <= 12]
        pdb = gate.atoms(RECEPTORS[receptor][0])
        rotation, translation, error = gate.fit([rec[k] for k in ca], [pdb["A", *k].coord for k in ca])
        audit = dict(fit_count=len(ca), fit_rmsd_A=error)
    keys = [("B", i, n) for i in range(1, 7) for n in pilot.BACKBONE]
    xyz = np.array([native[k] for k in keys]) @ rotation + translation
    return keys, xyz, contacts, audit


def annotate(rows, measured, receptor, ref):
    keys, xyz, contacts, _ = ref
    metal = "A", RECEPTORS[receptor][3], "MG+2"
    for raw, result in zip(rows, measured, strict=True):
        start = gate.atoms(Path(raw["path"]))
        final = gate.atoms(Path(raw["output"]))
        coords = np.array([final[k].coord for k in keys])
        core = float(gate.rmsd(coords[4:16], xyz[4:16]))
        recall = len(contacts & set(map(tuple, result["protein_pairs"]))) / len(contacts)
        gap = min(float(np.linalg.norm(final["B", 4, n].coord - final[metal].coord)) for n in ("OD1", "OD2"))
        oxygens = [(float(np.linalg.norm(a.coord - final[metal].coord)), k)
                   for k, a in final.items() if k[0] == "B" and a.element == "O"]
        result.update(start_core_rmsd_A=float(gate.rmsd(np.array([start[k].coord for k in keys[4:16]]), xyz[4:16])),
                      core_rmsd_A=core, full_rmsd_A=float(gate.rmsd(coords, xyz)), asp_mg_A=gap,
                      native_contact_recall=recall, nearest_peptide_oxygen=min(oxygens),
                      peptide_oxygens_within_2p6=sum(d < 2.6 for d, _ in oxygens),
                      recovered=bool(result["qualified"] and core <= 2.5 and recall >= .5 and 1.6 <= gap <= 3))


def diagnostic():
    previous = PREVIOUS / "near_native_diagnostic/jobs"
    inputs = []
    prior = read(pilot.ex.REPO / "docs/a5b1_positive_pose_retention_20261121.json")
    assert len(prior) == 14
    for row in prior:
        old = read(previous / row["job"] / "result.json")
        inputs.append({k: old[k] for k in ("job", "seq", "seed", "shape", "path", "sha256", "psf", "psf_sha256")})
    ref = reference("4WK2")
    results = {}
    for steps in (500, 100):
        folder = ROOT / f"retention_{steps}"
        recipe(folder, steps)
        rows = refine(folder, "4WK2", inputs)
        measured = [gate.measure(r, folder, set()) for r in rows]
        annotate(rows, measured, "4WK2", ref)
        for row, previous_row in zip(measured, prior, strict=True):
            assert abs(row["start_core_rmsd_A"] - previous_row["input_core_rmsd_A"]) < .005
        results[steps] = measured
    dump(ROOT / "retention.json", results)
    print({steps: sum(r["recovered"] for r in rows) for steps, rows in results.items()}, flush=True)


def receptor_atoms(receptor):
    pdb = RECEPTORS[receptor][0]
    lines = [pilot.with_segment(l, "A") for l in pilot.atom_lines(pdb)]
    keyed = {(int(l[22:26]), l[12:16].strip()): x for l, x in zip(lines, pilot.coordinates(lines), strict=True)}
    return lines, {k: x for k, x in keyed.items() if not k[1].startswith(("H", "D"))}


def exclude(receptor):
    if receptor == "7NXD":
        return set(read(pilot.BUNDLE / "site_exclusions.json")["excluded_cns_residues"])
    return set()


def generate(task):
    receptor, seed, sid = task
    _, atoms = receptor_atoms(receptor)
    res, ion = RECEPTORS[receptor][2:]
    mg = atoms[ion, "MG+2"]
    asp = np.array([atoms[res, n] for n in ("OD1", "OD2")])
    tree = cKDTree(list(atoms.values()))
    protein_keys = [k for k in atoms if k[0] < 3000]
    protein = cKDTree([atoms[k] for k in protein_keys])
    masked = [x for (n, _), x in atoms.items() if n in exclude(receptor)]
    mask = cKDTree(masked) if masked else None
    shape = joint.prepare_shape(ensemble.ensembles()["GRGDSP"][sid - 1], "GRGDSP")
    own_oxygen = [shape["oxy"].index(i) for i in shape["acid"]]
    traces, selected_xyz, labels, ranks, counts = [], [], [], [], np.zeros(5, dtype=int)
    for variant in range(RULE["torsion_variants_per_parent"]):
        coords = joint.flexible_shape(shape, variant, np.random.default_rng([seed, sid, variant, 11]))
        if coords is None:
            continue
        n = RULE["draws_per_variant"]
        draw, mat, trans, acid_choice = joint.transforms(
            coords, shape, mg, asp, n, np.random.default_rng([seed, sid, variant, 12]))
        counts[:3] += [1, n, len(draw)]
        oxygen = coords[shape["oxy"]] @ mat + trans[:, None]
        gaps = np.linalg.norm(oxygen - mg, axis=2)
        chosen_oxygen = gaps[np.arange(len(draw)), np.array(own_oxygen)[acid_choice]]
        gaps[np.arange(len(draw)), np.array(own_oxygen)[acid_choice]] = np.inf
        subset = np.flatnonzero(gaps.min(axis=1) >= 2.8)
        if not len(subset):
            continue
        counts[3] += len(subset)
        heavy = coords[shape["heavy"]] @ mat[subset] + trans[subset, None]
        d = tree.query(heavy, distance_upper_bound=5.001)[0]
        valid = d.min(axis=1) >= 1.8
        if mask is not None:
            valid &= mask.query(heavy, distance_upper_bound=5.001)[0].min(axis=1) > 5
        for j in np.flatnonzero(valid):
            k = subset[j]
            hits = protein.query_ball_point(heavy[j], 5)
            contacts = {(shape["keys"][a][0], protein_keys[b][0])
                        for a, near in zip(shape["heavy"], hits, strict=True) for b in near}
            if len(contacts) < 3:
                continue
            xyz = coords @ mat[k] + trans[k]
            delta = np.square(np.linalg.norm(xyz[shape["arg"], None] - asp, axis=2) - 2.9)
            paired = min(delta[0, 0] + delta[1, 1], delta[1, 0] + delta[0, 1])
            dual = np.sqrt(((chosen_oxygen[k] - 2.08) ** 2 + paired) / 3)
            coarse = 20 * np.square(np.maximum(2.6 - d[j], 0)).sum() - (d[j] < 4.5).sum()
            selected_xyz.append(xyz)
            labels.append((variant, draw[k]))
            ranks.append((dual, coarse))
            traces.append(chosen_oxygen[k])
    counts[4] = len(labels)
    path = ROOT / receptor / "pools" / f"{seed}_{sid}.npz"
    np.savez_compressed(path, xyz=np.asarray(selected_xyz, dtype=np.float32).reshape(-1, len(shape["keys"]), 3),
                        labels=np.array(labels, dtype=int).reshape(-1, 2), scores=np.array(ranks).reshape(-1, 2),
                        asp_mg=np.array(traces), counts=counts)
    return str(path)


def select(receptor, seed):
    folder = ROOT / receptor
    rec, _ = receptor_atoms(receptor)
    shapes = ensemble.ensembles()["GRGDSP"][:RULE["parent_count"]]
    data = []
    for sid in range(1, len(shapes) + 1):
        with np.load(folder / "pools" / f"{seed}_{sid}.npz") as pool:
            data.append((pool["xyz"], pool["labels"], pool["scores"]))
    xyz = np.concatenate([a[0] for a in data])
    met = np.concatenate([a[1] for a in data])
    scores = np.concatenate([a[2] for a in data])
    parents = np.repeat(np.arange(len(shapes)), [len(a[0]) for a in data])
    assert all([l[12:26] for l in s["lines"]] == [l[12:26] for l in shapes[0]["lines"]] for s in shapes)
    orders = [iter(np.argsort(scores[:, i], kind="stable")) for i in range(2)]
    keep, poses = [], []
    core = xyz[:, shapes[0]["core"]]
    for order in orders * RULE["shortlist_per_seed"]:
        for ix in order:
            if not keep or np.all(gate.rmsd(core[keep], core[ix]) >= RULE["minimum_core_diversity_A"]):
                keep.append(ix)
                break
        if len(keep) == RULE["shortlist_per_seed"]:
            break
    for rank, ix in enumerate(keep, 1):
        parent = int(parents[ix])
        shape = shapes[parent]
        job = f"s{seed}_p{rank:02d}"
        path = folder / "starts" / f"{job}.pdb"
        lig = [joint.moved_line(pilot.with_segment(l, "B"), x) for l, x in zip(shape["lines"], xyz[ix], strict=True)]
        path.write_text("\n".join(rec + lig + ["END", ""]))
        poses.append(dict(job=job, seq="GRGDSP", seed=seed, shape=parent + 1, variant=int(met[ix, 0]),
                          draw=int(met[ix, 1]), pool_index=int(ix), coarse=scores[ix].tolist(), path=str(path),
                          sha256=sha(path), psf=shape["psf"], psf_sha256=shape["psf_sha256"]))
    return poses


def prepare():
    pilot.verify_bundle()
    ROOT.mkdir(exist_ok=True)
    freeze(ROOT / "protocol.json", CONFIG.read_text())
    pending = []
    for receptor in RECEPTORS:
        folder = ROOT / receptor
        if (folder / "freeze.json").exists():
            verify(folder)
            continue
        recipe(folder, 100)
        for name in ("pools", "starts"):
            (folder / name).mkdir(exist_ok=True)
        pending.append(receptor)
    tasks = product(pending, RULE["seeds"], range(1, RULE["parent_count"] + 1))
    with ProcessPoolExecutor(max_workers=8) as pool:
        for path in pool.map(generate, tasks):
            print(path, flush=True)
    for receptor in pending:
        folder = ROOT / receptor
        starts = [p for seed in RULE["seeds"] for p in select(receptor, seed)]
        dump(folder / "starts.json", starts)
        files = [ROOT / "protocol.json", Path(__file__), Path(joint.__file__), Path(gate.__file__),
                 Path(pilot.__file__), gate.CONFIG, PROFILE, *RECEPTORS[receptor][:2],
                 ensemble.ROOT / "ensemble_selection.json", folder / "refine.inp", folder / "starts.json",
                 *sorted((folder / "pools").glob("*.npz")), *[Path(p["path"]) for p in starts]]
        dump(folder / "freeze.json", {str(p): sha(p) for p in files})


def verify(folder):
    assert all(sha(Path(p)) == h for p, h in read(folder / "freeze.json").items())


def run():
    for receptor in RECEPTORS:
        folder = ROOT / receptor
        verify(folder)
        rows = refine(folder, receptor, read(folder / "starts.json"))
        measured = [gate.measure(r, folder, exclude(receptor)) for r in rows]
        winners = {}
        for seed in RULE["seeds"]:
            eligible = [r for r in measured if r["seed"] == seed and r["qualified"]]
            first = min(eligible, key=lambda r: (r["score"], r["job"]), default=None)
            winners[str(seed)] = None if first is None else first["job"]
        dump(folder / "score_winners.json", dict(winners=winners, endpoints_sha256=sha(folder / "endpoints.json")))


def evaluate():
    results = {}
    shape = ensemble.ensembles()["GRGDSP"][0]
    for receptor in RECEPTORS:
        folder = ROOT / receptor
        verify(folder)
        ranking = read(folder / "score_winners.json")
        assert sha(folder / "endpoints.json") == ranking["endpoints_sha256"]
        rows = read(folder / "endpoints.json")
        measured = [gate.measure(r, folder, exclude(receptor)) for r in rows]
        for seed, job in ranking["winners"].items():
            eligible = [r for r in measured if r["seed"] == int(seed) and r["qualified"]]
            first = min(eligible, key=lambda r: (r["score"], r["job"]), default={"job": None})
            assert first["job"] == job
        ref = reference(receptor)
        annotate(rows, measured, receptor, ref)
        coverage = {}
        for seed in RULE["seeds"]:
            counts = np.zeros(5, dtype=int)
            near = 0
            minimum = np.inf
            for path in sorted((folder / "pools").glob(f"{seed}_*.npz")):
                with np.load(path) as pool:
                    rmsd = gate.rmsd(pool["xyz"][:, shape["core"]], ref[1][4:16])
                    near += int((rmsd <= 2.5).sum())
                    minimum = min(minimum, rmsd.min(initial=np.inf))
                    counts += pool["counts"]
            group = [r for r in measured if r["seed"] == seed]
            coverage[str(seed)] = dict(counts=counts.tolist(), pool_near=near,
                                       closest_pool_A=float(minimum) if np.isfinite(minimum) else None,
                                       selected=len(group), selected_near=sum(r["start_core_rmsd_A"] <= 2.5 for r in group),
                                       qualified=sum(r["qualified"] for r in group),
                                       recovered=sum(r["recovered"] for r in group))
        lookup = {r["job"]: r for r in measured}
        hits = sum(lookup[j]["recovered"] for j in ranking["winners"].values() if j)
        results[receptor] = dict(seed_recoveries=hits, fit=ref[3], coverage=coverage, winners=ranking["winners"],
                                 poses=measured)
    dump(ROOT / "gate_results.json", dict(passed=all(r["seed_recoveries"] >= 2 for r in results.values()),
                                         receptors=results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["diagnostic", "prepare", "run", "evaluate"])
    globals()[parser.parse_args().action]()
