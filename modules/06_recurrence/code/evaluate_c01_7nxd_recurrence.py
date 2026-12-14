"""Test within-7NXD and cross-structure peptide 1 recurrence against frozen thresholds."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
from pathlib import Path

import numpy as np

import a5b1_candidate_robustness as previous
from audit_a5b1_haddock_native import atoms
from run_c01_7nxd_recurrence import CONFIG, NATIVE, ROOT, RULE, RUNS, dump, head_mapping, pilot, sha


read = pilot.ex.read
BACKBONE = [("B", i, name) for i in range(1, 16) for name in ("N", "CA", "C", "O")]


def backbone(row):
    data = atoms(Path(row["output"]))
    return np.array([data[k].coord for k in BACKBONE], dtype=float)


def verify(row):
    p = ROOT / "jobs" / row["job"]
    for path, digest in (("path", "sha256"), ("psf", "psf_sha256"),
                         ("output", "output_sha256"), ("raw_output", "raw_output_sha256")):
        assert sha(Path(row[path])) == row[digest]
    process = read(p / "supervision.json")
    assert process["returncode"] == 0 and not process["timed_out"]
    reference = {k: v for k, v in atoms(Path(row["path"])).items() if k[0] == "A"}
    mapping = {r["cns_number"]: dict(native_chain=r["source_chain"], native_number=r["source_author_number"],
                                     new_name=r["cns_name"], polymer=r["polymer"])
               for r in read(pilot.BUNDLE / "residue_mapping.json")}
    measured = previous.measure(row, reference, mapping)
    excluded = set(read(pilot.BUNDLE / "site_exclusions.json")["excluded_cns_residues"])
    masked = sorted({c["receptor_residue"] for c in measured["contacts"]} & excluded)
    return dict(job=row["job"], region=row["region"], shape=row["shape"], seed=row["seed"], score=row["score"],
                output=row["output"], geometry_passed=measured["geometry_passed"], mask_hits=masked,
                protein_pairs=measured["protein_pairs"], eligible=measured["protein_qualified"] and not masked,
                contacts=[c for c in measured["contacts"] if c["protein"]])


def compare(a, b, coords, pairs):
    left, right = pairs[a["job"]], pairs[b["job"]]
    similarity = len(left & right) / len(left | right)
    rmsd = np.sqrt(np.square(coords[a["job"]] - coords[b["job"]]).sum(axis=1).mean())
    return dict(a=a["job"], b=b["job"], RMSD_A=float(rmsd), Jaccard=similarity,
                match=bool(rmsd <= 4 and similarity >= 0.30))


def pair_report(comparisons):
    return dict(tested=len(comparisons), matches=[c for c in comparisons if c["match"]],
                closest=min(comparisons, key=lambda c: c["RMSD_A"], default=None))


def within(group, coords, pairs):
    comparisons = {(a["job"], b["job"]): compare(a, b, coords, pairs) for a, b in combinations(group, 2)}
    matching = {frozenset(k) for k, c in comparisons.items() if c["match"]}
    multi_seed = []
    max_shapes = int(bool(group))
    for size in range(2, 5):
        for subset in combinations(group, size):
            if len({r["shape"] for r in subset}) != size:
                continue
            names = [r["job"] for r in subset]
            if all(frozenset(k) in matching for k in combinations(names, 2)):
                max_shapes = max(max_shapes, size)
                if size >= 3 and len({r["seed"] for r in subset}) >= 2:
                    multi_seed.append(names)
    independent = [comparisons[a["job"], b["job"]] for a, b in combinations(group, 2)
                   if a["shape"] != b["shape"] and a["seed"] != b["seed"]]
    clusters = previous.cluster_region([dict(r, contact_qualified=True) for r in group], coords)
    return dict(qualified=len(group), all_pairs=pair_report(list(comparisons.values())),
                distinct_shape_and_seed=pair_report(independent), exhaustive_max_shapes=max_shapes,
                multi_seed_three_shape_sets=multi_seed, score_window_clusters=clusters)


def sensitivity(group, coords, pairs):
    """Secondary check without a starting-region restriction, retaining the same contact rule."""
    comparisons = [compare(a, b, coords, pairs) for a, b in combinations(group, 2)]
    result = {}
    for cutoff in (4, 5, 6):
        edges = {frozenset((c["a"], c["b"])) for c in comparisons
                 if c["RMSD_A"] <= cutoff and c["Jaccard"] >= 0.30}
        triples = []
        for trio in combinations(group, 3):
            if len({r["shape"] for r in trio}) < 3 or len({r["seed"] for r in trio}) < 2:
                continue
            names = [r["job"] for r in trio]
            if all(frozenset(pair) in edges for pair in combinations(names, 2)):
                triples.append(names)
        result[str(cutoff)] = dict(tested=len(comparisons), matching_pairs=len(edges), three_shape_sets=triples)
    return result


def main():
    assert all(sha(Path(path)) == digest for path, digest in read(ROOT / "freeze.json").items())
    rows = read(ROOT / "results.json")
    starts = {p["job"]: p for p in read(ROOT / "starts.json")}
    assert len(rows) == len({r["job"] for r in rows}) == len(starts) == 72
    assert all(r[k] == v for r in rows for k, v in starts[r["job"]].items())
    expected = {k: RULE["keep_per_shape_region_seed"]
                for k in product(RULE["seeds"], range(1, 5), RULE["regions"])}
    assert Counter((r["seed"], r["shape"], r["region"]) for r in rows) == expected
    with ProcessPoolExecutor(5) as pool:
        measured = list(pool.map(verify, rows))
    passing = [r for r in measured if r["eligible"]]
    coords = {r["job"]: backbone(r) for r in passing}
    pairs = {r["job"]: {(c["receptor_residue"], c["peptide_residue"]) for c in r["contacts"]} for r in passing}
    frames = read(ROOT / "frames.json")
    local = {reg: within([r for r in passing if r["region"] == reg], coords, pairs) for reg in RULE["regions"]}
    old = [r for r in read(previous.ROOT / "all_metrics.json") if r["index"] == 1]
    recent = [read(p) for p in sorted((NATIVE / "jobs").glob("native01_*/metrics.json"))]
    assert len(old) == 48 and len(recent) == 24
    mapping = head_mapping()
    cross = {}
    for label, batch in (("archive", old), ("recent", recent)):
        qualified = [r for r in batch if r["protein_qualified"]]
        for r in qualified:
            assert r["sequence"] == RULE["sequence"] and sha(Path(r["output"])) == r["output_sha256"]
            frame = frames[r["region"]]
            coords[r["job"]] = backbone(r) @ frame["rotation"] + frame["offset"]
            # An unmapped residue can contribute to the union, never to an intersection.
            pairs[r["job"]] = {(mapping.get(c["receptor_residue"], -c["receptor_residue"]), c["peptide_residue"])
                               for c in r["contacts"] if c["protein"]}
        cross[label] = pair_report([compare(a, b, coords, pairs) for a, b in product(qualified, passing)
                                    if a["region"] == b["region"]])
    for r in measured:
        r["contacts"] = [(c["receptor_residue"], c["peptide_residue"]) for c in r["contacts"]]
    output = dict(config_sha256=sha(CONFIG), frames=frames, poses=measured, regions=local, cross_structure=cross,
                  posthoc_region_unrestricted=sensitivity(passing, coords, pairs))
    dump(pilot.ex.REPO / "docs/a5b1_c01_7nxd_recurrence_20261121.json", output)


if __name__ == "__main__":
    main()
