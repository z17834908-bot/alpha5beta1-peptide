"""Count exact sequence overlap in the project's local PepMLM training table."""
import csv
import hashlib
from pathlib import Path


HERE = Path(__file__).resolve().parent
TRAIN = HERE.parents[2] / "小肽设计资源包/sources/unpacked/PepMLM/scripts/data/train.csv"
SEQS = {
    "X01": "RYYRITY", "X02": "YYRITYGETGGN", "X03": "RYYRATY",
    "L08": "IRTPKISKPIKFELSG", "L09": "GVCTDGR",
    "candidate_01": "RCRRDLKRGLQAACT", "candidate_scramble": "RCAQKARLRLGDRCT",
}


def main():
    digest = hashlib.sha256(TRAIN.read_bytes()).hexdigest()
    with TRAIN.open(encoding="utf-8-sig", newline="") as src:
        pairs = list(csv.DictReader(src))
    with (HERE / "training_overlap.tsv").open("w", encoding="utf-8", newline="") as dest:
        out = csv.writer(dest, delimiter="\t")
        out.writerow(["id", "sequence", "training_rows", "exact_binder_rows",
                      "binder_contains_rows", "receptor_contains_rows", "source_sha256"])
        for name, seq in SEQS.items():
            out.writerow([name, seq, len(pairs),
                          sum(seq == p["Binder"] for p in pairs),
                          sum(seq in p["Binder"] for p in pairs),
                          sum(seq in p["Receptor Sequence"] for p in pairs), digest])


if __name__ == "__main__":
    main()
