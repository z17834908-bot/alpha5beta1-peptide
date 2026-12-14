"""Generate frozen-sequence, matched HADDOCK endpoints for the new comparison (WSL)."""
import hashlib
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parents[3] / "Script/scripts"))
import run_a5b1_nonrgd_recurrence as screen

SEQUENCES = {"X01": "RYYRITY", "X02": "YYRITYGETGGN", "X03": "RYYRATY",
             "L08": "IRTPKISKPIKFELSG", "L09": "GVCTDGR"}
LOCK = "63a29c98b32cd8c4253bf1e7830add5b86779c8df19928307ed85af2600c2237"
ROOT = HERE / "external_run"


def run():
    assert hashlib.sha256((HERE / "scoring_lock.md").read_bytes()).hexdigest() == LOCK
    registration = {"sequences": SEQUENCES, "status": "unlabeled inputs", "scoring_lock_sha256": LOCK,
                    "chemistry": "all-L, free termini, reduced single-chain assumption. CCN2 terminal caps and Cys oxidation unconfirmed; provisional chemical surrogate.",
                    "contrasts": [["X01", "X02"], ["X01", "X03"], ["L08", "L09"]],
                    "code_sha256": screen.m.sha(Path(__file__)),
                    "baseline_settings": screen.RULE,
                    "driver_sha256": screen.m.sha(Path(screen.__file__))}
    ROOT.mkdir(exist_ok=True)
    screen.ROOT = ROOT
    screen.CONFIG = ROOT / "registered_inputs.json"
    screen.m.freeze(screen.CONFIG, json.dumps(registration, ensure_ascii=False, indent=2) + "\n")
    screen.sequences = SEQUENCES.copy
    screen.prepare()
    for receptor in screen.m.RECEPTORS:
        folder = ROOT / receptor
        rows = []
        for length in sorted({len(s) for s in SEQUENCES.values()}):
            screen.refine_group((receptor, length))
            rows.extend(screen.m.read(folder / str(length) / "endpoints.json"))
        expected = set(product(SEQUENCES, screen.RULE["seeds"], range(1, 5), screen.RULE["regions"]))
        assert {(p["label"], p["seed"], p["shape"], p["region"]) for p in rows} == expected
        assert len(rows) == len(expected)
        with ProcessPoolExecutor(max_workers=8) as pool:
            measured = list(pool.map(screen.measure, ((receptor, p) for p in rows)))
        screen.m.dump(folder / "measured.json", measured)
        print(f"{receptor}: {len(measured)} endpoints", flush=True)


if __name__ == "__main__":
    run()
