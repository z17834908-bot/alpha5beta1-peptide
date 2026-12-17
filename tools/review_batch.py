"""Review local PepMLM runs with the archived property and diversity rules."""
import argparse
import csv
import hashlib
import json
import math
import sys
from collections import Counter
from dataclasses import fields
from pathlib import Path

MODULES = Path(__file__).resolve().parents[1] / "modules"
# The snapshot supplies the original registry, filters and schemas. Module 02
# supplies the later properties module. Leave both archived trees untouched.
sys.path.insert(0, str(MODULES / "01_pepmlm/snapshot/generation/shared/code/src"))
import peptide_design
peptide_design.__path__.append(str(MODULES / "02_triage/code/src/peptide_design"))
from peptide_design.properties import (
    ReviewRules, chemistry_notes, choose_representatives, review_flags, sequence_properties,
)

SCOPES = {
    "primary": "primary", "reserve": "reserve", "hold": "hold",
    "extracellular": "primary", "whole_subunit_site_unresolved": "reserve",
    "intracellular_delivery_unresolved": "hold",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique_keys(pairs):
    data = {}
    for key, value in pairs:
        require(key not in data, f"Duplicate JSON key: {key}")
        data[key] = value
    return data


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"), object_pairs_hook=unique_keys)


def checked(path, key):
    obj = load(path)
    saved = obj.pop(key)
    require(hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest() == saved,
            f"Changed input: {path}")
    return obj, saved


def read_run(folder, arm, expected):
    cfg, sig = checked(folder / "generation_config.json", "signature")
    require(cfg["project_mode"] == "research" and cfg["input_status"] == "ready",
            f"{arm}: expected a confirmed research run, not demo output")
    require(cfg["length_aa"] == expected, f"{arm}: length differs from protocol")
    count = cfg["count"]
    require(type(count) is int and 1 <= count <= 500, f"{arm}: invalid count")
    require(len(list(folder.glob("sample_*.json"))) == count, f"{arm}: sample count mismatch")
    reg = folder / "candidates/candidates.jsonl"
    entries = [json.loads(line) for line in reg.read_text(encoding="utf-8").splitlines() if line]
    records = {c["sequence"]: c for c in entries}
    require(len(records) == len(entries), f"{arm}: duplicate or ambiguous registry sequence")
    passed = {r["candidate_id"] for r in load(folder / "filters.json")["records"]
              if r["status"] == "retained"}
    require(passed == {c["candidate_id"] for c in entries}, f"{arm}: registry/filter mismatch")
    good, invalid, seen = [], [], set()
    for ix in range(count):
        sample, _ = checked(folder / f"sample_{ix:05d}.json", "content_sha256")
        require(sample["index"] == ix and sample["seed"] == cfg["seed"] + ix
                and sample["signature"] == sig, f"{arm}/{ix}: origin mismatch")
        seq = sample["sequence"]
        row = dict(arm_id=arm, sample_index=ix, seed=sample["seed"], sequence=seq)
        if sample["status"] == "invalid_output":
            invalid.append(row)
            continue
        require(sample["status"] == "generated" and seq in records and len(seq) == expected,
                f"{arm}/{ix}: missing or invalid candidate")
        ppl = float(sample["pseudo_perplexity"])
        require(math.isfinite(ppl) and ppl > 0, f"{arm}/{ix}: bad PPL")
        seen.add(seq)
        candidate = records[seq]
        props = sequence_properties(candidate)
        row.update(candidate_id=candidate["candidate_id"], pseudo_perplexity=ppl,
                   chemistry_notes=chemistry_notes(props), **props)
        good.append(row)
    require(seen == set(records), f"{arm}: extra candidate records")
    return sig, good, invalid


def assess(rows, scopes, settings, rules):
    require(set(rules) == {f.name for f in fields(ReviewRules)}, "Specify all six rules")
    thresholds = ReviewRules(**rules)
    reviewed = []
    for row in rows:
        group = SCOPES[scopes[row["arm_id"]]]
        flags = review_flags(row, thresholds)
        disposition = "hold" if group == "hold" else ("flagged" if flags else group)
        reviewed.append(dict(row, scope=group, flags=flags, disposition=disposition))
    # Keep repeated draws in the ledger, but count one chemical identity per arm.
    previous = set()
    for row in reviewed:
        key = (row["arm_id"], row["candidate_id"])
        row["repeated_in_arm"] = key in previous
        previous.add(key)
        row["selected"] = False
    unique = [r for r in reviewed if not r["repeated_in_arm"]]
    selected = choose_representatives(
        [r for r in unique if r["disposition"] == "primary"],
        max_per_arm=settings["max_representatives_per_arm"],
        identity_threshold=settings["position_identity_threshold"])
    for row in selected:
        row["selected"] = True
    counts = Counter(r["disposition"] for r in unique)
    summary = {k: counts[k] for k in ("primary", "reserve", "flagged", "hold")}
    summary.update(representatives=len(selected),
                   unique_representatives=len({r["candidate_id"] for r in selected}))
    return reviewed, selected, summary


def export(path, rows, columns):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v, ensure_ascii=False) if isinstance(v, list)
                             else ("NA" if v is None else v) for k, v in row.items()})


def review(config, out):
    require(not out.exists(), f"Use a new output directory: {out}")
    spec = load(config)
    require(set(spec) == {"protocol", "runs"}, "Expected protocol and runs")
    settings = load(config.parent / spec["protocol"])
    runs, scopes = spec["runs"], settings["arm_scopes"]
    require(runs and runs.keys() == scopes.keys() and all(s in SCOPES for s in scopes.values()),
            "Check branch names and scopes")
    length = settings["expected_peptide_length"]
    require(type(length) is int and 1 <= length <= 100, "Invalid length")
    threshold = settings["position_identity_threshold"]
    require(type(threshold) in (int, float) and 0 < threshold <= 1, "Invalid identity threshold")
    signatures, samples, invalid = {}, [], []
    for arm, relative in runs.items():
        sig, good, bad = read_run(config.parent / relative, arm, length)
        require(sig not in signatures.values(), f"{arm}: run already counted")
        signatures[arm] = sig
        samples.extend(good)
        invalid.extend(bad)
    variants = settings.get("sensitivity_rules", {})
    require("base" not in variants, "Reserved scenario name: base")
    rows, selected, stats = assess(samples, scopes, settings, settings["rules"])
    scenarios = [dict(scenario="base", **stats)]
    for name, rules in variants.items():
        scenarios.append(dict(scenario=name, **assess(samples, scopes, settings, rules)[2]))
    summary = dict(attempts=len(invalid) + len(samples), valid=len(samples),
                   unique_identities=len({r["candidate_id"] for r in samples}),
                   invalid=len(invalid), scenarios=scenarios,
                   run_signatures=signatures, protocol=settings)
    out.mkdir(parents=True, exist_ok=False)
    columns = list(rows[0]) if rows else ["arm_id", "candidate_id", "sequence", "selected"]
    export(out / "review.csv", rows, columns)
    export(out / "representatives.csv", selected, columns)
    export(out / "invalid.csv", invalid, ["arm_id", "sample_index", "seed", "sequence"])
    export(out / "sensitivity.csv", scenarios, list(scenarios[0]))
    (out / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                                      encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        result = review(args.config, args.out)
    except (OSError, KeyError, ValueError, TypeError, ImportError) as exc:
        sys.exit(f"Review failed: {exc}")
    print("attempts", result["attempts"], "valid", result["valid"], "invalid", result["invalid"])
    for item in result["scenarios"]:
        print(item)
