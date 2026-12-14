"""Test 7NWL-guided shortlisting on independently sampled, frozen GRGDSP pools."""

import argparse
from pathlib import Path

from Bio.PDB import MMCIFParser
import numpy as np

import repair_a5b1_pose_recovery as m
import rerank_7nxd_frozen_pools as archived

CONFIG = m.pilot.ex.REPO / "config/a5b1_recovery_template_prescreen_20261122.json"
ROOT = m.ROOT / "template_prescreen"
RULE = m.read(CONFIG)


def motif_template(receptor, rec):
    if receptor == "7NXD":
        return archived.fibronectin(rec)
    _, nxd = m.receptor_atoms("7NXD")
    motif, audit = archived.fibronectin(nxd)
    mapper = {v: k for k, v in m.gate.head_mapping().items()}
    pdb = MMCIFParser(QUIET=True).get_structure("7NWL", archived.SOURCE)[0]
    homologs = [(ch, author, mapper[num]) for ch, author, num in audit["fit_residues"]
                if num in mapper and (mapper[num], "CA") in rec]
    source = [pdb[ch][author]["CA"].coord for ch, author, _ in homologs]
    dest = [rec[num, "CA"] for _, _, num in homologs]
    rotation, offset, rmsd = m.gate.fit(source, dest)
    old_rot, old_offset = np.array(audit["rotation"]), np.array(audit["translation"])
    coords = {k: (v - old_offset) @ old_rot.T @ rotation + offset for k, v in motif.items()}
    return coords, dict(fit_count=len(homologs), fit_rmsd_A=rmsd, homologs=homologs,
                        rotation=rotation.tolist(), translation=offset.tolist())


def prepare():
    for receptor in m.RECEPTORS:
        parent = m.ROOT / receptor
        m.verify(parent)
        folder = ROOT / receptor
        if (folder / "freeze.json").exists():
            m.verify(folder)
            continue
        m.recipe(folder, 100)
        (folder / "starts").mkdir(exist_ok=True)
        rec_lines, rec = m.receptor_atoms(receptor)
        ref, audit = motif_template(receptor, rec)
        m.dump(folder / "alignment.json", audit)
        shapes = m.ensemble.ensembles()["GRGDSP"]
        keys = [(int(l[22:26]), l[12:16].strip()) for l in shapes[0]["lines"]]
        asp, ion = m.RECEPTORS[receptor][2:]
        anchors = {(268, n): rec[asp, n] for n in ("OD1", "OD2")} | {(3007, "MG+2"): rec[ion, "MG+2"]}
        poses = []
        for seed in m.RULE["seeds"]:
            xyz, labels, coarse, parents = [], [], [], []
            for sid in range(len(shapes)):
                with np.load(parent / "pools" / f"{seed}_{sid + 1}.npz") as z:
                    xyz.append(z["xyz"])
                    labels.extend(z["labels"])
                    coarse.extend(z["scores"][:, 1])
                    parents.extend([sid] * len(z["xyz"]))
            xyz = np.concatenate(xyz)
            ranks = archived.score(xyz, keys, "GRGDSP", ref, anchors)["fibronectin"]
            core = xyz[:, shapes[0]["core"]]
            selected = []
            for ix in np.lexsort((np.arange(len(xyz)), coarse, ranks)):
                if selected and np.any(m.gate.rmsd(core[selected], core[ix]) < RULE["minimum_core_diversity_A"]):
                    continue
                selected.append(int(ix))
                if len(selected) == RULE["shortlist_per_seed"]:
                    break
            assert len(selected) == RULE["shortlist_per_seed"]
            for rank, ix in enumerate(selected, 1):
                sid = parents[ix]
                shape = shapes[sid]
                job = f"s{seed}_t{rank:02d}"
                path = folder / "starts" / f"{job}.pdb"
                ligand = [m.joint.moved_line(m.pilot.with_segment(l, "B"), x)
                          for l, x in zip(shape["lines"], xyz[ix], strict=True)]
                m.freeze(path, "\n".join(rec_lines + ligand + ["END", ""]))
                poses.append(dict(job=job, seq="GRGDSP", seed=seed, shape=sid + 1, variant=int(labels[ix][0]),
                                  draw=int(labels[ix][1]), pool_index=ix, template_score=float(ranks[ix]),
                                  path=str(path), sha256=m.sha(path), psf=shape["psf"], psf_sha256=shape["psf_sha256"]))
        m.dump(folder / "starts.json", poses)
        files = [parent / "freeze.json", CONFIG, Path(__file__), Path(m.__file__), Path(archived.__file__),
                 archived.SOURCE, folder / "alignment.json", folder / "starts.json", folder / "refine.inp",
                 *[Path(p["path"]) for p in poses]]
        m.dump(folder / "freeze.json", {str(f): m.sha(f) for f in files})


def measure(folder, receptor, rows):
    return [m.gate.measure(r, folder, m.exclude(receptor)) for r in rows]


def leaders(rows):
    result = {}
    for seed in m.RULE["seeds"]:
        eligible = [r for r in rows if r["seed"] == seed and r["qualified"]]
        first = min(eligible, key=lambda r: (r["score"], r["job"]), default={"job": None})
        result[str(seed)] = first["job"]
    return result


def run():
    for receptor in m.RECEPTORS:
        folder = ROOT / receptor
        m.verify(m.ROOT / receptor)
        m.verify(folder)
        rows = m.refine(folder, receptor, m.read(folder / "starts.json"))
        winners = leaders(measure(folder, receptor, rows))
        m.dump(folder / "score_winners.json", dict(winners=winners,
                                                   endpoints_sha256=m.sha(folder / "endpoints.json")))


def evaluate():
    result = {}
    for receptor in m.RECEPTORS:
        folder = ROOT / receptor
        m.verify(m.ROOT / receptor)
        m.verify(folder)
        frozen_ranks = m.read(folder / "score_winners.json")
        assert frozen_ranks["endpoints_sha256"] == m.sha(folder / "endpoints.json")
        rows = m.read(folder / "endpoints.json")
        report = measure(folder, receptor, rows)
        winners = frozen_ranks["winners"]
        assert winners == leaders(report)
        m.annotate(rows, report, receptor, m.reference(receptor))
        source = m.read(m.ROOT / "start_coverage.json")[receptor]
        stats = {}
        for seed in winners:
            group = [r for r in report if str(r["seed"]) == seed]
            shortlist = {r["pool_index"] for r in rows if str(r["seed"]) == seed}
            start_hits = [r for r in source[seed]["near_rows"]
                          if r["pool_index"] in shortlist and r["contact_recall"] >= .5 and 1.6 <= r["asp_mg_A"] <= 3]
            stats[seed] = dict(selected=len(group), selected_joint=len(start_hits),
                               qualified=sum(r["qualified"] for r in group),
                               recovered=sum(r["recovered"] for r in group))
        lookup = {r["job"]: r for r in report}
        hits = sum(lookup[j]["recovered"] for j in winners.values() if j)
        result[receptor] = dict(seed_recoveries=hits, seed_summary=stats, winners=winners, poses=report)
    m.dump(ROOT / "gate_results.json", dict(passed=all(r["seed_recoveries"] >= 2 for r in result.values()),
                                           receptors=result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["prepare", "run", "evaluate"])
    globals()[parser.parse_args().action]()
