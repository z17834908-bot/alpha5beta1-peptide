"""Run the additional composition-matched controls with the archived 4WK2 workflow."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import random
import shutil

import probe_a5b1_candidate_forms as forms


REFERENCE = forms.ROOT / "native"
PANEL = REFERENCE.parents[1] / "a5b1-c01-shuffle-panel-20261121"
ROOT = PANEL / "linear"
CONFIG = forms.ex.REPO / "config/a5b1_c01_shuffle_panel_20261121.json"


def main():
    rule = forms.ex.read(CONFIG)
    native = rule["candidate"]
    controls = rule["new_controls"]
    generated = []
    rng = random.Random(11212026)
    while len(generated) < len(controls):
        middle = list(native[2:-2])
        rng.shuffle(middle)
        seq = native[:2] + "".join(middle) + native[-2:]
        if seq not in generated and seq not in (native, rule["previous_control"]) and "RGD" not in seq:
            generated.append(seq)
    assert generated == list(controls.values()) and all(Counter(s) == Counter(native) for s in generated)
    previous = forms.ex.read(REFERENCE / "protocol.json")
    assert previous["sequences"]["native01"] == native
    assert previous["rotations"] == [list(pair) for pair in forms.REGION_ROTATIONS]
    assert previous["source_sha256"] == forms.sha(Path(forms.__file__))
    forms.ROOT = PANEL
    forms.base.ROOT = ROOT
    forms.base.RULE = dict(forms.base.RULE, sequences=controls, rotation_yaw_roll=previous["rotations"])
    common = ROOT / "common"
    common.mkdir(parents=True, exist_ok=True)
    for name, digest in previous["common"].items():
        src, dst = REFERENCE / "common" / name, common / name
        assert forms.sha(src) == digest
        if not dst.exists():
            shutil.copyfile(src, dst)
        assert forms.sha(dst) == digest
    protocol = dict(rule, reference_sha256=forms.sha(REFERENCE / "protocol.json"),
                    form_source=previous["source_sha256"], common=previous["common"])
    frozen = ROOT / "protocol.json"
    if frozen.exists():
        assert protocol == forms.ex.read(frozen)
    else:
        forms.dump(frozen, protocol)
    if not (ROOT / "poses.json").exists():
        with ProcessPoolExecutor(4) as pool:
            list(pool.map(forms.prepare_label, [("linear", label, seq) for label, seq in controls.items()]))
        forms.base.place()
    poses = forms.ex.read(ROOT / "poses.json")
    assert len(poses) == len({p["job"] for p in poses}) == 24 * len(controls)
    pending = [p for p in poses if not (ROOT / "jobs" / p["job"] / "metrics.json").exists()]
    with ProcessPoolExecutor(12) as pool:
        for index, job in enumerate(pool.map(forms.base.dock, pending), 1):
            if index % 24 == 0:
                print(index, len(pending), job, flush=True)


if __name__ == "__main__":
    main()
