"""Explicit terminal chemistry under the same 4-shape/3-region sampling protocol (WSL)."""
import json
import os
import shutil
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from run_external import HERE, LOCK, SEQUENCES, screen
import challenge_a5b1_vi_caps as caps
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
import numpy as np
from Bio.PDB import PDBIO
from Bio.PDB.PICIO import read_PIC_seq
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

m = screen.m
DOUBLE = {"L08", "L09"}


def chemistry(residues, seq, double):
    if double:
        return caps.check_geometry(residues, seq)
    ac, aa = residues[0], residues[1:]
    result = caps.UNPATCHED_GEOMETRY(aa, seq, True)
    heavy = lambda r: [a.coord for a in r if a.element not in {"H", "D"}]
    cn = float(ac["C"] - aa[0]["N"])
    checks = {"ace": ac.resname == "ACE" and {a.name for a in ac if a.element != "H"} == {"CA", "C", "O"},
              "n_is_amide": not any(n in aa[0] for n in ("HT1", "HT2", "HT3")),
              "c_is_acid": "OXT" in aa[-1], "cap_CN": 1.15 < cn < 1.55,
              "cap_clash_free": all(cdist(heavy(ac), heavy(r)).min() >= 1.6 for r in aa[1:])}
    return result | {"cap_checks": checks, "cap_CN_A": [cn], "passed": result["passed"] and all(checks.values())}


def backbone(label, seq, out, double):
    primary = "G" + seq + ("G" if double else "")
    ensemble = []
    for shape, angles in enumerate(screen.RULE["shape_phi_psi"], 1):
        structure = read_PIC_seq(SeqRecord(Seq(primary), id=label), chain="B")
        chain = structure[0]["B"]
        for index, residue in enumerate(chain):
            phi, psi = angles
            turn = index - 1 - (len(seq) // 2 - 1)
            if shape == 4 and turn in (0, 1):
                phi, psi = screen.RULE["shape4_center_turn"][turn]
            if index:
                residue.internal_coord.set_angle("phi", -60 if residue.resname == "PRO" else phi)
                residue.internal_coord.set_angle("omg", 180.)
            if index < len(primary) - 1:
                residue.internal_coord.set_angle("psi", psi)
        chain.internal_to_atom_coordinates()
        writer = PDBIO()
        writer.set_structure(structure)
        path = out / f"seed{shape}.pdb"
        writer.save(str(path))
        ensemble.append(f"MODEL     {shape:4d}")
        for line in m.pilot.atom_lines(path):
            number = int(line[22:26])
            if number == 1 or (double and number == len(primary)):
                name, keep = ("ACE", {"CA", "C", "O"}) if number == 1 else ("CTN", {"N"})
                if line[12:16].strip() not in keep:
                    continue
                line = line[:17] + name + line[20:]
            ensemble.append(line)
        ensemble.append("ENDMDL")
    return "\n".join(ensemble + ["END", ""])


def build(item):
    label, seq = item
    double = label in DOUBLE
    out = screen.ROOT / "shapes" / label
    out.mkdir(parents=True, exist_ok=True)
    receipt = out / "receipt.json"
    if receipt.exists():
        for i, r in enumerate(m.read(receipt), 1):
            assert r["sequence"] == seq and m.sha(out / str(i) / "peptide.psf") == r["psf_sha256"]
            assert m.sha(out / str(i) / "relaxed.pdb") == r["pdb_sha256"]
        return
    ensemble = backbone(label, seq, out, double)
    cter = "false" if double else "true"
    assert "H" not in seq
    cfg = ('run_dir="run"\nmode="local"\nncores=1\npostprocess=false\nclean=false\nmolecules=["peptide.pdb"]\n'
           '[topoaa]\nautohis=false\ndisulphide_dist=0.0\n[topoaa.mol1]\ncharged_nter=false\n'
           f'charged_cter={cter}\nnhise=0\n')
    (out / "workflow.cfg").write_text(cfg)
    (out / "ensemble.pdb").write_text(ensemble)
    exe = m.pilot.ex.BASE / "peptide_envs/haddock3-py311/bin/haddock3"
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        (work / "peptide.pdb").write_text(ensemble)
        (work / "workflow.cfg").write_text(cfg)
        m.pilot.ex.supervise([str(exe), "workflow.cfg"], work, out, 300,
                            env=dict(os.environ, PATH=str(exe.parent) + os.pathsep + os.environ["PATH"]))
        audits = []
        for shape in range(1, 5):
            dest = out / str(shape)
            dest.mkdir(exist_ok=True)
            source = work / "run/0_topoaa" / f"peptide_{shape}_haddock.pdb"
            psf = dest / "peptide.psf"
            shutil.copyfile(source, dest / "peptide.pdb")
            shutil.copyfile(source.with_suffix(".psf"), psf)
            screen.Engine(dest, dest).run("staged_relax", screen.ISOLATED.read_text().rsplit("stop", 1)[0])
            pdb = dest / "relaxed.pdb"
            residues = caps.UNFILTERED_RESIDUES(pdb)
            geo = chemistry(residues, seq, double)
            rows = screen.psf_atoms(psf)
            atoms = {r["id"]: r for r in rows}
            bonds = screen.MMCIF2Dict(psf)
            links = set()
            for i, j in zip(bonds["_cns_mtf_bond.id[1]"], bonds["_cns_mtf_bond.id[2]"], strict=True):
                if i in atoms and j in atoms:
                    a, b = sorted((atoms[i], atoms[j]), key=lambda r: int(r["residue_id"]))
                    if a["residue_id"] != b["residue_id"]:
                        links.add((int(a["residue_id"]), a["atom_name"], int(b["residue_id"]), b["atom_name"]))
            charge = sum(float(a["charge"]) for a in rows)
            expected_charge = sum(seq.count(k) for k in "RK") - sum(seq.count(k) for k in "DE") - int(not double)
            checks = {"geometry": geo["passed"], "links": links == {(i, "C", i + 1, "N") for i in range(1, len(residues))},
                      "charge": abs(charge - expected_charge) < .01,
                      "thiols": all("HG" in r for r in residues if r.resname == "CYS"),
                      "methyl": [a["chemical_type"] for a in rows if a["residue_name"] == "ACE" and a["atom_name"] == "CA"] == ["CH3E"]}
            record = dict(sequence=seq, geometry=geo, charge=charge, expected_charge=expected_charge, links=sorted(links),
                          checks=checks, pdb_sha256=m.sha(pdb), psf_sha256=m.sha(psf))
            m.dump(dest / "audit.json", record)
            assert all(checks.values()), (label, shape, checks, geo)
            audits.append(record)
        m.dump(receipt, audits)
    print("Audited", label, flush=True)


def measure(task):
    receptor, row = task
    output = Path(row["output"])
    for k, h in (("path", "sha256"), ("output", "output_sha256"), ("raw_output", "raw_output_sha256"), ("psf", "psf_sha256")):
        assert m.sha(Path(row[k])) == row[h]
    process = m.read(output.parent / "supervision.json")
    assert process["returncode"] == 0 and not process["timed_out"]
    data, initial = m.gate.atoms(output), m.gate.atoms(Path(row["path"]))
    rec = [(k, a.coord) for k, a in data.items() if k[0] == "A" and a.element not in {"H", "D"}]
    lig = [(k, a.coord) for k, a in data.items() if k[0] == "B" and a.element not in {"H", "D"}]
    tree = cKDTree([a for _, a in rec])
    xyz = [a for _, a in lig]
    contacts = {(rec[j][0][1], k[1]) for (k, _), ids in zip(lig, tree.query_ball_point(xyz, 5), strict=True) for j in ids}
    protein = sorted(c for c in contacts if c[0] < 3000)
    residues = sorted({a.parent for k, a in data.items() if k[0] == "B"}, key=lambda r: r.id[1])
    geo = chemistry(residues, row["sequence"], row["label"] in DOUBLE)
    clearance = float(tree.query(xyz)[0].min())
    shift = max(float(np.linalg.norm(data[k].coord - a.coord)) for k, a in initial.items() if k[0] == "A")
    masked = sorted({a for a, _ in contacts} & m.exclude(receptor))
    return {k: row[k] for k in ("job", "label", "sequence", "region", "seed", "shape", "score", "output")} | {
        "receptor": receptor, "contacts": protein, "geometry": geo["passed"], "cap_checks": geo["cap_checks"],
        "min_heavy_A": clearance, "receptor_shift_A": shift, "mask_hits": masked,
        "passed": bool(geo["passed"] and clearance >= 1.6 and shift <= .003 and not masked and len(protein) >= 3)}


def run(family):
    assert m.sha(HERE / "scoring_lock.md") == LOCK
    assert family in {"av", "ccn"}
    labels = ("X01", "X03") if family == "av" else ("L08", "L09")
    seqs = {l: SEQUENCES[l] for l in labels}
    root = HERE / f"caps_{family}"
    root.mkdir(exist_ok=True)
    register = {"inputs": seqs, "scoring_lock_sha256": LOCK, "code_sha256": m.sha(Path(__file__)),
                "scoring": "unchanged. Compare X01-acid and X03-acid both N-acetylated; for X02 reuse free-end run (unknown lot). CCN2 both N-acetyl/C-amide, L09 reduced. Count only native peptide residues for BindCraft, all ligand heavy atoms including caps for HADDOCK selection and cutoff.",
                "shapes": "Gly placeholder replaced by explicit ACE and optionally CTN; numbering shifted. Verify terminal chemistry, all peptide links, charges and geometry. Reject failed endpoints."}
    screen.ROOT = root
    screen.CONFIG = root / "registered_inputs.json"
    m.freeze(screen.CONFIG, json.dumps(register, indent=2) + "\n")
    screen.sequences, screen.build = seqs.copy, build
    screen.prepare()
    for receptor in m.RECEPTORS:
        folder = root / receptor
        m.verify(folder)
        results = []
        for n in sorted(set(map(len, seqs.values()))):
            group = folder / str(n)
            group.mkdir(exist_ok=True)
            chain_len = n + (1 if family == "av" else 2)
            recipe = screen.TEMPLATE.read_text()
            for old, new in (("$nemsteps=500)", "$nemsteps=100)"), ("$seg_end_2_1=15)", f"$seg_end_2_1={chain_len})"),
                             ("$fle_end_1=15)", f"$fle_end_1={chain_len})")):
                assert recipe.count(old) == 1
                recipe = recipe.replace(old, new)
            m.freeze(group / "refine.inp", recipe)
            starts = [p for p in m.read(folder / "starts.json") if len(p["sequence"]) == n]
            results.extend(m.refine(group, receptor, starts))
        with ProcessPoolExecutor(max_workers=6) as pool:
            measured = list(pool.map(measure, ((receptor, p) for p in results)))
        assert len(measured) == 36 * len(labels)
        m.dump(folder / "measured.json", measured)
        print(receptor, len(measured), flush=True)


if __name__ == "__main__":
    run(sys.argv[1])
