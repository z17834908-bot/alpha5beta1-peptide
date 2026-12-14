"""Run independent-seed conformational search with a heterologous RGD template."""

import argparse
from itertools import product
from pathlib import Path

from Bio.PDB import MMCIFParser
import numpy as np
from scipy.spatial import cKDTree

import dock_7nxd_linear_motif as sampler
import repair_a5b1_pose_recovery as m
from retest_a5b1_recovery_prescreen import archived, motif_template

CONFIG = m.pilot.ex.REPO / "config/a5b1_recovery_template_search_20261122.json"
ROOT = m.ROOT / "template_search"
RULE = m.read(CONFIG)
SEQUENCE = "GRGDSP"
TOPOLOGY = sampler.RUN / "topologies" / SEQUENCE


def prepare():
    model = MMCIFParser(QUIET=True).get_structure("7NWL", archived.SOURCE)[0]["C"]
    _, audit = archived.fibronectin(m.receptor_atoms("7NXD")[1])
    first = audit["motif_author_resids"][0]
    source = {(r.id[1] - first, a.name): a.coord.astype(float) for r in model if r.id[0] == " " for a in r}
    for name, digest in m.read(TOPOLOGY / "receipt.json").items():
        assert m.sha(TOPOLOGY / name) == digest
    lines = m.pilot.atom_lines(TOPOLOGY / "peptide.pdb")
    psf = TOPOLOGY / "peptide.psf"
    for receptor in m.RECEPTORS:
        folder = ROOT / receptor
        if (folder / "freeze.json").exists():
            m.verify(folder)
            continue
        m.recipe(folder, 100)
        (folder / "starts").mkdir(exist_ok=True)
        rec_lines, rec = m.receptor_atoms(receptor)
        template, fit_audit = motif_template(receptor, rec)
        m.dump(folder / "alignment.json", fit_audit)
        asp, ion = m.RECEPTORS[receptor][2:]
        anchors = {(268, n): rec[asp, n] for n in ("OD1", "OD2")} | {(3007, "MG+2"): rec[ion, "MG+2"]}
        tree = cKDTree(list(rec.values()))
        excluded = [x for (n, _), x in rec.items() if n in m.exclude(receptor)]
        mask = cKDTree(excluded) if excluded else None
        poses = []
        for seed in RULE["seeds"]:
            proposals, heavy = sampler.proposal_pool(
                SEQUENCE, seed, lines, psf, (anchors, tree, template, source, ()), RULE["draws_per_seed"])
            valid = [(score, draw, xyz) for score, draw, xyz in proposals
                     if tree.query(xyz[heavy])[0].min() >= 1.8 and
                     (mask is None or mask.query(xyz[heavy])[0].min() > 5)]
            chosen = sampler.distinct_proposals(valid, heavy, RULE["shortlist_per_seed"])
            assert len(chosen) == RULE["shortlist_per_seed"]
            np.savez_compressed(folder / f"pool_{seed}.npz",
                                coords=np.stack([xyz for _, _, xyz in proposals]),
                                eligible=np.array([draw for _, draw, _ in valid]),
                                selected=np.array([draw for _, draw, _ in chosen]))
            for rank, (score, draw, xyz) in enumerate(chosen, 1):
                job = f"s{seed}_g{rank:02d}"
                path = folder / "starts" / f"{job}.pdb"
                ligand = [m.joint.moved_line(m.pilot.with_segment(l, "B"), x) for l, x in zip(lines, xyz, strict=True)]
                m.freeze(path, "\n".join(rec_lines + ligand + ["END", ""]))
                poses.append(dict(job=job, seq=SEQUENCE, seed=seed, shape=rank, draw=draw, prescore=score,
                                  path=str(path), sha256=m.sha(path), psf=str(psf), psf_sha256=m.sha(psf)))
            print(receptor, seed, len(valid), len(chosen), flush=True)
        m.dump(folder / "starts.json", poses)
        files = [CONFIG, Path(__file__), Path(sampler.__file__), Path(m.__file__), archived.SOURCE,
                 TOPOLOGY / "peptide.pdb", psf, *m.RECEPTORS[receptor][:2], folder / "alignment.json",
                 folder / "starts.json", folder / "refine.inp",
                 *sorted((folder / "starts").glob("*.pdb")), *sorted(folder.glob("pool_*.npz"))]
        m.dump(folder / "freeze.json", {str(f): m.sha(f) for f in files})


def leaders(measured):
    eligible = [r for r in measured if r["qualified"]]
    return {str(seed): min((r for r in eligible if r["seed"] == seed),
                          key=lambda r: (r["score"], r["job"]), default={"job": None})["job"]
            for seed in RULE["seeds"]}


def run():
    for receptor in m.RECEPTORS:
        folder = ROOT / receptor
        m.verify(folder)
        rows = m.refine(folder, receptor, m.read(folder / "starts.json"))
        scores = [m.gate.measure(r, folder, m.exclude(receptor)) for r in rows]
        m.dump(folder / "score_winners.json", dict(winners=leaders(scores),
                                                   endpoints_sha256=m.sha(folder / "endpoints.json")))


def evaluate():
    lines = m.pilot.atom_lines(TOPOLOGY / "peptide.pdb")
    mapping = [(int(l[22:26]), l[12:16].strip()) for l in lines]
    core = [mapping.index((i, n)) for i, n in product((2, 3, 4), m.pilot.BACKBONE)]
    result = {}
    for receptor in m.RECEPTORS:
        folder = ROOT / receptor
        m.verify(folder)
        frozen = m.read(folder / "score_winners.json")
        assert frozen["endpoints_sha256"] == m.sha(folder / "endpoints.json")
        rows = m.read(folder / "endpoints.json")
        measured = [m.gate.measure(r, folder, m.exclude(receptor)) for r in rows]
        assert frozen["winners"] == leaders(measured)
        ref = m.reference(receptor)
        m.annotate(rows, measured, receptor, ref)
        stats = {}
        for seed in RULE["seeds"]:
            with np.load(folder / f"pool_{seed}.npz") as z:
                rmsd = m.gate.rmsd(z["coords"][:, core], ref[1][4:16])
                group = [r for r in measured if r["seed"] == seed]
                stats[str(seed)] = dict(attempted=len(rmsd), eligible=len(z["eligible"]), selected=len(group),
                                        eligible_near=int((rmsd[z["eligible"]] <= 2.5).sum()),
                                        selected_near=int((rmsd[z["selected"]] <= 2.5).sum()),
                                        qualified=sum(r["qualified"] for r in group),
                                        recovered=sum(r["recovered"] for r in group))
        lookup = {r["job"]: r for r in measured}
        winners = frozen["winners"]
        hits = sum(lookup[j]["recovered"] for j in winners.values() if j)
        result[receptor] = dict(seed_recoveries=hits, seed_summary=stats, winners=winners, poses=measured)
    m.dump(ROOT / "gate_results.json", dict(passed=all(r["seed_recoveries"] >= 2 for r in result.values()),
                                           receptors=result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["prepare", "run", "evaluate"])
    globals()[parser.parse_args().action]()
