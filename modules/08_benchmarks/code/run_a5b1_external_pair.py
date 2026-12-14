"""Score the soluble uPAR competition pair with the frozen November 22 workflow."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from pathlib import Path
from statistics import median

import run_a5b1_nonrgd_recurrence as screen


archive = screen.m
WORK = archive.RUNS / "a5b1-external-pair-20261125"
REPO = archive.pilot.ex.REPO
INPUTS = {"pair_A": "CALGQDLC", "pair_B": "GCATASMCQ"}
SEEDS = screen.RULE["seeds"]


def prepare():
    WORK.mkdir(exist_ok=True)
    original = REPO / "config/a5b1_nonrgd_recurrence_20261122.json"
    registration = REPO / "config/a5b1_external_pair_20261125.md"
    dependencies = [registration, original, Path(__file__), Path(screen.__file__),
                    Path(archive.__file__), Path(archive.pilot.__file__)]
    run_inputs = {
        "source": "10.1074/jbc.M512311200, Fig. 1D",
        "sequences": INPUTS,
        "chemical_assumption": "free termini, reduced linear all-L monomers",
        "dependencies": {str(f): archive.sha(f) for f in dependencies},
        "settings": {k: screen.RULE[k] for k in (
            "seeds", "regions", "shape_phi_psi", "shape4_center_turn", "search", "refinement")},
    }
    # Bind the archived batch driver to the external inputs in this process only.
    # Its own freeze manifest also covers both receptor files and every selected start list.
    screen.CONFIG = WORK / "registered_inputs.json"
    archive.freeze(screen.CONFIG, json.dumps(run_inputs, indent=2) + "\n")
    screen.sequences = INPUTS.copy
    screen.prepare()


def score():
    result = {}
    for receptor in archive.RECEPTORS:
        folder = WORK / receptor
        archive.verify(folder)
        starts = archive.read(folder / "starts.json")
        rows = []
        for length in sorted({len(seq) for seq in INPUTS.values()}):
            rows.extend(archive.read(folder / str(length) / "endpoints.json"))
        expected = set(product(INPUTS, SEEDS, range(1, 5), screen.RULE["regions"]))
        observed = {(r["label"], r["seed"], r["shape"], r["region"]) for r in rows}
        assert len(rows) == len(starts) == len(expected) and observed == expected
        by_job = {r["job"]: r for r in starts}
        for row in rows:
            assert row["sequence"] == INPUTS[row["label"]]
            assert all(row[k] == v for k, v in by_job[row["job"]].items())
        with ProcessPoolExecutor(max_workers=6) as pool:
            poses = list(pool.map(screen.measure, [(receptor, r) for r in rows]))
        archive.dump(folder / "measured.json", poses)
        seeds = {}
        for seed in SEEDS:
            scores = {}
            for label in INPUTS:
                group = [p for p in poses if p["seed"] == seed and p["label"] == label and p["passed"]]
                minima = [min((p["score"] for p in group if p["shape"] == s), default=None)
                          for s in range(1, 5)]
                scores[label] = {"qualified": len(group), "best_by_shape": minima,
                                 "median": None if None in minima else median(minima)}
            a, b = (scores[label]["median"] for label in INPUTS)
            winner = None if None in (a, b) or a == b else ("pair_A" if a < b else "pair_B")
            seeds[str(seed)] = {"scores": scores, "predicted_stronger": winner}
        result[receptor] = {"endpoints": len(poses), "qualified": sum(p["passed"] for p in poses),
                            "measured_sha256": archive.sha(folder / "measured.json"), "seeds": seeds}
    archive.dump(WORK / "predictions.json", result)


if __name__ == "__main__":
    screen.ROOT = WORK
    prepare()
    # The historical CNS runner stores a process-local receptor PSF; groups must run serially.
    for receptor, length in product(archive.RECEPTORS, sorted({len(s) for s in INPUTS.values()})):
        screen.refine_group((receptor, length))
    score()
