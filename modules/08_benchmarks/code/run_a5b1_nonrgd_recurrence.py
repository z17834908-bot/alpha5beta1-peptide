"""Matched, motif-agnostic regional searches for the locked non-RGD queue."""

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from itertools import combinations, product
import os
from pathlib import Path
import shutil
import tempfile

from Bio.PDB import PDBIO
from Bio.PDB.PICIO import read_PIC_seq
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import a5b1_candidate_robustness as previous
import repair_a5b1_pose_recovery as m
from audit_a5b1_restraint_metal import Engine, psf_atoms
from run_c01_7nxd_recurrence import local_frames

ROOT = m.ROOT / "nonrgd_recurrence"
CONFIG = m.pilot.ex.REPO / "config/a5b1_nonrgd_recurrence_20261122.json"
RULE = m.read(CONFIG)
GATE = m.ROOT / "template_search/gate_results.json"
ISOLATED = previous.ROOT / "new_shapes/candidate_01/shape3/staged_relax.inp"
TEMPLATE = m.RUNS / "a5b1-candidate-diagnostics-20261121/native/common/candidate.inp"


def sequences():
    queue = m.read(m.ROOT / "queue_audit.json")["queued"]
    names = {f"original_{r['original_number']}" if r["original_number"] else f"reserve_{r['diversity_order']}": r["sequence"]
             for r in queue}
    return names | RULE["vi_controls"]


def chemistry(pdb, psf, seq):
    residues = m.pilot.ex.residues(pdb)
    geometry = m.pilot.ex.geometry(residues, seq, True)
    rows = psf_atoms(psf)
    ids = {r["id"]: r for r in rows}
    table = MMCIF2Dict(psf)
    pairs = [(ids[a], ids[b]) for a, b in zip(table["_cns_mtf_bond.id[1]"], table["_cns_mtf_bond.id[2]"], strict=True)
             if a in ids and b in ids]
    charge = sum(float(r["charge"]) for r in rows)
    expected = sum(seq.count(r) for r in "KR") - sum(seq.count(r) for r in "DE")
    assert abs(charge - expected) < .01 and geometry["passed"], (seq, geometry, charge)
    assert sum(a["residue_id"] != b["residue_id"] and {a["atom_name"], b["atom_name"]} == {"C", "N"}
               for a, b in pairs) == len(seq) - 1
    assert not any(a["atom_name"] == b["atom_name"] == "SG" for a, b in pairs)
    assert all(n in residues[0] for n in ("HT1", "HT2", "HT3"))
    assert all("HG" in r for r in residues if r.resname == "CYS")
    assert all("HE2" in r and "HD1" not in r for r in residues if r.resname == "HIS")
    return dict(sequence=seq, charge=charge, geometry=geometry, pdb_sha256=m.sha(pdb), psf_sha256=m.sha(psf))


def build(item):
    label, seq = item
    out = ROOT / "shapes" / label
    receipt = out / "receipt.json"
    out.mkdir(parents=True, exist_ok=True)
    if receipt.exists():
        for i, row in enumerate(m.read(receipt), 1):
            assert row["sequence"] == seq
            assert m.sha(out / str(i) / "relaxed.pdb") == row["pdb_sha256"]
            assert m.sha(out / str(i) / "peptide.psf") == row["psf_sha256"]
        return
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        models = []
        for i, angles in enumerate(RULE["shape_phi_psi"], 1):
            structure = read_PIC_seq(SeqRecord(Seq(seq), id=label), chain="B")
            chain = structure[0]["B"]
            for pos, residue in enumerate(chain):
                phi, psi = angles
                turn_pos = pos - (len(seq) // 2 - 1)
                if i == 4 and turn_pos in (0, 1):
                    phi, psi = RULE["shape4_center_turn"][turn_pos]
                ic = residue.internal_coord
                if pos:
                    ic.set_angle("phi", -60 if residue.resname == "PRO" else phi)
                    ic.set_angle("omg", 180)
                if pos + 1 < len(seq):
                    ic.set_angle("psi", psi)
            chain.internal_to_atom_coordinates()
            path = out / f"initial_{i}.pdb"
            writer = PDBIO()
            writer.set_structure(structure)
            writer.save(str(path))
            models.extend([f"MODEL     {i:4d}", *m.pilot.atom_lines(path), "ENDMDL"])
        (work / "peptide.pdb").write_text("\n".join(models + ["END", ""]))
        cfg = ('run_dir="run"\nmode="local"\nncores=1\npostprocess=false\nclean=false\n'
               'molecules=["peptide.pdb"]\n[topoaa]\nautohis=false\ndisulphide_dist=0.0\n'
               '[topoaa.mol1]\ncharged_nter=true\ncharged_cter=true\n')
        his = [i for i, aa in enumerate(seq, 1) if aa == "H"]
        cfg += f"nhise={len(his)}\n" + "".join(f"hise_{i}={pos}\n" for i, pos in enumerate(his, 1))
        (work / "workflow.cfg").write_text(cfg)
        (out / "workflow.cfg").write_text(cfg)
        tool = m.pilot.ex.BASE / "peptide_envs/haddock3-py311/bin/haddock3"
        env = dict(os.environ, PATH=str(tool.parent) + os.pathsep + os.environ["PATH"])
        m.pilot.ex.supervise([str(tool), "workflow.cfg"], work, out, 300, env=env)
        audit = []
        for i in range(1, 5):
            src = work / f"run/0_topoaa/peptide_{i}_haddock.pdb"
            case = out / str(i)
            case.mkdir(exist_ok=True)
            pdb, psf = case / "peptide.pdb", case / "peptide.psf"
            shutil.copyfile(src, pdb)
            shutil.copyfile(src.with_suffix(".psf"), psf)
            Engine(case, case).run("staged_relax", ISOLATED.read_text().rsplit("stop", 1)[0])
            audit.append(chemistry(case / "relaxed.pdb", psf, seq))
        m.dump(receipt, audit)
    print(f"Prepared {label} {seq}", flush=True)


def select(task):
    receptor, label, seq, sid, region = task
    folder = ROOT / receptor
    frames = m.read(ROOT / "frames.json")
    data = m.read(ROOT / "regions.json")
    region_id = RULE["regions"].index(region)
    center = np.array(data[region]["center"] if receptor == "4WK2" else frames[region]["center"])
    rec_lines, rec = m.receptor_atoms(receptor)
    tree = cKDTree(list(rec.values()))
    masked = [x for (n, _), x in rec.items() if n in m.exclude(receptor)]
    mask = cKDTree(masked) if masked else None
    case = ROOT / "shapes" / label / str(sid)
    psf = case / "peptide.psf"
    lines = m.pilot.atom_lines(case / "relaxed.pdb")
    xyz = m.pilot.coordinates(lines)
    names = np.array([l[12:16].strip() for l in lines])
    bb = np.isin(names, m.pilot.BACKBONE)
    xyz -= xyz[bb].mean(axis=0)
    heavy = xyz[[not n.startswith(("H", "D")) for n in names]]
    all_starts = []
    for seed in RULE["seeds"]:
        rng = np.random.default_rng([seed, sid, region_id])
        n = 4096
        rotation = Rotation.random(n, random_state=rng).as_matrix()
        direction = rng.normal(size=(n, 3))
        direction /= np.linalg.norm(direction, axis=1, keepdims=True)
        shifts = center + direction * 20 * np.cbrt(rng.random((n, 1)))
        scores = np.full(n, np.inf)
        for start in range(0, n, 128):
            batch = slice(start, start + 128)
            cloud = heavy @ rotation[batch] + shifts[batch, None]
            d = tree.query(cloud, distance_upper_bound=5.001)[0]
            ix = np.flatnonzero((d.min(axis=1) >= 1.8) & (d.min(axis=1) <= 4.5))
            if len(ix) and mask is not None:
                ix = ix[mask.query(cloud[ix], distance_upper_bound=5.001)[0].min(axis=1) > 5]
            scores[start + ix] = 20 * np.square(np.maximum(2.6 - d[ix], 0)).sum(axis=1) - (d[ix] < 4.5).sum(axis=1)
        idx = int(scores.argmin())
        assert np.isfinite(scores[idx]), (task, seed)
        job = f"{label}_s{sid}_{seed}_{region}"
        path = folder / "starts" / f"{job}.pdb"
        pose = xyz @ rotation[idx] + shifts[idx]
        lig = [m.joint.moved_line(m.pilot.with_segment(l, "B"), x) for l, x in zip(lines, pose, strict=True)]
        m.freeze(path, "\n".join(rec_lines + lig + ["END", ""]))
        all_starts.append(dict(job=job, label=label, sequence=seq, seed=seed, shape=sid, region=region, draw=idx,
                               usable_draws=int(np.isfinite(scores).sum()), path=str(path), sha256=m.sha(path),
                               psf=str(psf), psf_sha256=m.sha(psf)))
    return all_starts


def prepare():
    assert m.read(GATE)["passed"]
    ROOT.mkdir(exist_ok=True)
    m.freeze(ROOT / "protocol.json", CONFIG.read_text())
    m.dump(ROOT / "frames.json", local_frames())
    m.dump(ROOT / "regions.json", {r["name"]: r for r in m.read(previous.ROOT / "regions.json")})
    seq = sequences()
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(build, seq.items()))
    for receptor in m.RECEPTORS:
        folder = ROOT / receptor
        if (folder / "freeze.json").exists():
            m.verify(folder)
            continue
        (folder / "starts").mkdir(parents=True, exist_ok=True)
        tasks = [(receptor, label, sequence, shape, region)
                 for (label, sequence), shape, region in product(seq.items(), range(1, 5), RULE["regions"])]
        with ProcessPoolExecutor(max_workers=12) as pool:
            starts = [p for group in pool.map(select, tasks) for p in group]
        assert len(starts) == len({r["job"] for r in starts}) == len(seq) * 36
        m.dump(folder / "starts.json", starts)
        files = [CONFIG, Path(__file__), GATE, TEMPLATE, ISOLATED, ROOT / "frames.json", ROOT / "regions.json",
                 *m.RECEPTORS[receptor][:2], folder / "starts.json", *sorted((ROOT / "shapes").glob("*/receipt.json"))]
        m.dump(folder / "freeze.json", {str(f): m.sha(f) for f in files})


def refine_group(task):
    receptor, length = task
    parent = ROOT / receptor
    m.verify(parent)
    folder = parent / str(length)
    folder.mkdir(exist_ok=True)
    text = TEMPLATE.read_text()
    for before, after in (("$nemsteps=500)", "$nemsteps=100)"),
                          ("$seg_end_2_1=15)", f"$seg_end_2_1={length})"),
                          ("$fle_end_1=15)", f"$fle_end_1={length})")):
        assert text.count(before) == 1
        text = text.replace(before, after)
    m.freeze(folder / "refine.inp", text)
    starts = [p for p in m.read(parent / "starts.json") if len(p["sequence"]) == length]
    m.refine(folder, receptor, starts)


def measure(task):
    receptor, row = task
    folder = ROOT / receptor / str(len(row["sequence"]))
    for k, h in (("path", "sha256"), ("output", "output_sha256"), ("raw_output", "raw_output_sha256"),
                 ("psf", "psf_sha256")):
        assert m.sha(Path(row[k])) == row[h]
    process = m.read(folder / "jobs" / row["job"] / "supervision.json")
    assert process["returncode"] == 0 and not process["timed_out"]
    data = m.gate.atoms(Path(row["output"]))
    initial = m.gate.atoms(Path(row["path"]))
    rec = [(k, a.coord) for k, a in data.items() if k[0] == "A" and a.element not in ("H", "D")]
    ligand = [(k, a.coord) for k, a in data.items() if k[0] == "B" and a.element not in ("H", "D")]
    tree = cKDTree([a for _, a in rec])
    xyz = [a for _, a in ligand]
    neighbors = tree.query_ball_point(xyz, 5)
    contacts = {(rec[j][0][1], k[1]) for (k, _), ids in zip(ligand, neighbors, strict=True) for j in ids}
    protein = sorted(p for p in contacts if p[0] < 3000)
    geometry = m.pilot.ex.geometry([data["B", i, "CA"].parent for i in range(1, len(row["sequence"]) + 1)],
                                   row["sequence"], True)
    clearance = float(tree.query(xyz)[0].min())
    shift = max(float(np.linalg.norm(data[k].coord - a.coord)) for k, a in initial.items() if k[0] == "A")
    masked = sorted({a for a, _ in contacts} & m.exclude(receptor))
    bb = [data["B", i, n].coord.tolist() for i in range(1, len(row["sequence"]) + 1) for n in m.pilot.BACKBONE]
    return dict(job=row["job"], label=row["label"], sequence=row["sequence"], region=row["region"], seed=row["seed"],
                shape=row["shape"], score=row["score"], receptor=receptor, output=row["output"], contacts=protein,
                passed=bool(geometry["passed"] and clearance >= 1.6 and shift <= .003 and not masked and len(protein) >= 3),
                geometry=geometry["passed"], min_heavy_A=clearance, receptor_shift_A=shift, mask_hits=masked, bb=bb)


def compare(left, right, xyz, contacts):
    a, b = (left["receptor"], left["job"]), (right["receptor"], right["job"])
    p, q = contacts[a], contacts[b]
    rmsd = float(m.gate.rmsd(xyz[a], xyz[b]))
    jaccard = len(p & q) / len(p | q)
    return dict(a=left["job"], b=right["job"], rmsd_A=rmsd, jaccard=jaccard, match=rmsd <= 4 and jaccard >= .30,
                distinct_seed_and_shape=left["seed"] != right["seed"] and left["shape"] != right["shape"])


def report(label, parts, frames, mapper):
    subset = {r: [p for p in part if p["label"] == label] for r, part in parts.items()}
    xyz, contacts = {}, {}
    for receptor, rows in subset.items():
        for row in rows:
            key = receptor, row["job"]
            frame = frames[row["region"]]
            x = np.array(row["bb"])
            xyz[key] = x @ frame["rotation"] + frame["offset"] if receptor == "4WK2" else x
            contacts[key] = {(mapper.get(i, -i), j) if receptor == "4WK2" else (i, j) for i, j in row["contacts"]}
    regions = {}
    for region in RULE["regions"]:
        sub = {r: [p for p in rows if p["region"] == region and p["passed"]] for r, rows in subset.items()}
        blocks, recurring = {}, {}
        for receptor, group in sub.items():
            pairs = [compare(a, b, xyz, contacts) for a, b in combinations(group, 2)]
            matches = {frozenset((p["a"], p["b"])) for p in pairs if p["match"]}
            triples = []
            for triple in combinations(group, 3):
                if len({p["shape"] for p in triple}) != 3 or len({p["seed"] for p in triple}) < 2:
                    continue
                names = [p["job"] for p in triple]
                if all(frozenset(pair) in matches for pair in combinations(names, 2)):
                    triples.append(names)
            recurring[receptor] = {job for triple in triples for job in triple}
            blocks[receptor] = dict(qualified=len(group), tested=len(pairs), matches=len(matches), triples=triples,
                                    closest=min(pairs, key=lambda p: p["rmsd_A"], default=None))
        cross = [compare(a, b, xyz, contacts) for a, b in product(sub["4WK2"], sub["7NXD"])]
        matched = [p for p in cross if p["match"]]
        regions[region] = dict(within=blocks, cross_tested=len(cross), cross_matches=matched,
                               cross_independent=sum(p["distinct_seed_and_shape"] for p in matched),
                               cross_connecting_triples=sum(p["a"] in recurring["4WK2"] and p["b"] in recurring["7NXD"]
                                                            for p in matched),
                               closest_cross=min(cross, key=lambda p: p["rmsd_A"], default=None))
    return regions


def evaluate():
    parts = {}
    for receptor in m.RECEPTORS:
        folder = ROOT / receptor
        m.verify(folder)
        rows = sum([m.read(folder / str(length) / "endpoints.json") for length in (7, 15)], [])
        starts = {p["job"]: p for p in m.read(folder / "starts.json")}
        assert len(starts) == len(rows) == len({r["job"] for r in rows})
        assert all(all(r[k] == v for k, v in starts[r["job"]].items()) for r in rows)
        with ProcessPoolExecutor(max_workers=10) as pool:
            parts[receptor] = list(pool.map(measure, ((receptor, r) for r in rows)))
    m.dump(ROOT / "poses.json", parts)
    directions = {}
    for receptor, rows in parts.items():
        directions[receptor] = {}
        for seed in RULE["seeds"]:
            scores = {}
            for label in RULE["vi_controls"]:
                per_shape = [min((p["score"] for p in rows if p["label"] == label and p["seed"] == seed and
                                  p["shape"] == i and p["passed"]), default=None) for i in range(1, 5)]
                scores[label] = None if None in per_shape else float(np.median(per_shape))
            outcomes = {label: None if None in (scores[label], scores["Vi_WT"]) else scores["Vi_WT"] < scores[label]
                        for label in ("Vi_H46A", "Vi_R48A")}
            directions[receptor][str(seed)] = dict(scores=scores, correct=outcomes)
    frames = m.read(ROOT / "frames.json")
    mapper = m.gate.head_mapping()
    reports = {label: report(label, parts, frames, mapper) for label in sequences()}
    m.dump(ROOT / "recurrence.json", dict(sequences=sequences(), viability_controls=directions, regions=reports))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["prepare", "refine", "evaluate"])
    parser.add_argument("--receptor", choices=list(m.RECEPTORS))
    parser.add_argument("--length", type=int, choices=(7, 15))
    args = parser.parse_args()
    if args.action == "refine":
        refine_group((args.receptor, args.length))
    else:
        globals()[args.action]()
