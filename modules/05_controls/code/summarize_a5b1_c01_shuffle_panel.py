"""Verify the archived inputs/results and compare the frozen panel by starting shape."""

from pathlib import Path
from statistics import median

from inspect_a5b1_candidate_forms import verified_backbones, winners
from run_a5b1_c01_shuffle_panel import CONFIG, REFERENCE, ROOT, forms


def summarize_label(folder, label, sequence):
    read = forms.ex.read
    protocol = folder / "protocol.json"
    poses = [p for p in read(folder / "poses.json") if p["label"] == label]
    expected = {(s, region, f"r{r}") for s in range(1, 5) for region in forms.old.REGIONS for r in (0, 1)}
    assert {(p["shape"], p["region"], p["job"].split("_")[-1]) for p in poses} == expected
    assert len(poses) == 24
    for s in range(1, 5):
        audit = read(folder / "shapes" / label / str(s) / "audit.json")
        assert audit["sequence"] == sequence and audit["geometry"]["passed"] and all(audit["checks"].values())
        assert abs(audit["charge"] - 4) < 0.01
    rows = []
    protocol_hash = forms.sha(protocol)
    for p in poses:
        job = folder / "jobs" / p["job"]
        r = read(job / "metrics.json")
        for key, value in p.items():
            assert r[key] == value
        assert r["sequence"] == sequence and read(job / "started.json")["protocol_sha256"] == protocol_hash
        assert read(job / "started.json")["input_sha256"] == read(protocol)["common"]["candidate.inp"]
        assert forms.sha(Path(p["path"])) == p["sha256"] and forms.sha(Path(p["psf"])) == p["psf_sha256"]
        process = read(job / "supervision.json")
        assert process["returncode"] == 0 and not process["timed_out"]
        rows.append(r)
    # Shared verifier checks raw and receptor-aligned hashes, score decomposition,
    # geometry and eligibility flags, and coordinates of all 60 backbone atoms.
    verified_backbones(rows, "shuffle", {})
    result = dict(sequence=sequence, jobs=len(rows), geometry_pass=sum(r["geometry_passed"] for r in rows))
    for flag in ("protein_qualified", "contact_qualified"):
        best = winners(rows, flag)
        scores = [r["score"] if r else None for r in best]
        result[flag] = dict(qualified=sum(r[flag] for r in rows), scores=scores,
                            jobs=[r["job"] if r else None for r in best],
                            median=median(scores) if None not in scores else None)
    by_start = {(r["shape"], r["region"], r["job"].split("_")[-1]): r for r in rows}
    return result, by_start


def main():
    rule = forms.ex.read(CONFIG)
    frozen = forms.ex.read(ROOT / "protocol.json")
    assert all(frozen[k] == v for k, v in rule.items())
    labels = [(REFERENCE, "native01", rule["candidate"]),
              (REFERENCE.parent / "shuffle", "shuffle01", rule["previous_control"])]
    labels.extend((ROOT, label, seq) for label, seq in rule["new_controls"].items())
    results = {}
    for folder, label, seq in labels:
        assert forms.ex.read(folder / "protocol.json")["common"] == frozen["common"]
        result, by_start = summarize_label(folder, label, seq)
        results[label] = result
        if label == "native01":
            native_starts = by_start
            continue
        for flag in ("protein_qualified", "contact_qualified"):
            native = results["native01"][flag]["scores"]
            paired = [(a, b) for a, b in zip(native, result[flag]["scores"]) if a is not None and b is not None]
            result[flag]["matched_shapes"] = len(paired)
            result[flag]["native_lower"] = sum(a < b for a, b in paired)
            result[flag]["tied"] = sum(a == b for a, b in paired)
        paired_starts = [(native_starts[k]["score"], row["score"]) for k, row in by_start.items()
                         if native_starts[k]["protein_qualified"] and row["protein_qualified"]]
        result["same_start_protein_check"] = dict(comparable=len(paired_starts),
                                                  native_lower=sum(a < b for a, b in paired_starts),
                                                  tied=sum(a == b for a, b in paired_starts))
    forms.dump(forms.ex.REPO / "docs/a5b1_c01_shuffle_panel_20261121.json", results)


if __name__ == "__main__":
    main()
