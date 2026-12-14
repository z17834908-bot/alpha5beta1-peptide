"""Reproduce the BindingDB target search from an archived return or a fresh fetch.

Dependencies: requests, beautifulsoup4, rdkit. Use --fetch to replace the snapshot.
With the split environments in this workspace run --parse then --scan separately.
"""
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path
from urllib.parse import parse_qs, urlparse

ROOT = Path(__file__).resolve().parent
URL = ("https://www.bindingdb.org/rwd/jsp/dbsearch/PrimarySearch_ki.jsp?"
       "target=Integrin+alpha-5%2Fbeta-1&tag=tg&kiunit=nM&icunit=nM&submit=Search&"
       "energyterm=kJ%2Fmole&column=ki&startPg=0&Increment=1000")
RAW = ROOT / "target_response.html.gz"
TABLE = ROOT / "target_rows.tsv"
SUMMARY = ROOT / "capture.json"
TARGET = "Integrin alpha-5/beta-1"


def flatten(text):
    return " ".join(text.split())


def clipboard(node, label):
    for button in node.select("button"):
        if flatten(button.get_text(" ", strip=True)) == label:
            return button["onclick"].removeprefix("setClipboard('").removesuffix("')")
    return ""


def qvalue(url, key):
    return parse_qs(urlparse(url).query).get(key, [""])[0]


def parse():
    from bs4 import BeautifulSoup
    html = gzip.decompress(RAW.read_bytes())
    soup = BeautifulSoup(html, "html.parser")
    declared = int(soup.select_one("#content span.red").get_text().replace(",", ""))
    rows = []
    for row in soup.select(".index_table > div"):
        target, ligand, activity, _, ligand_ids, meta = row.find_all("div", recursive=False)
        rxn = clipboard(meta, "Copy reaction URL")
        assay = activity.select_one(".ay")
        pmid = meta.select_one('a[href*="dbName=PubMed"]')
        chembl = ligand_ids.select_one('a[href*="CHEMBL"]')
        caption = flatten(target.get_text(" ", strip=True))
        rows.append(dict(reactant_set_id=qvalue(rxn, "reactant_set_id"), target=target.select_one(".big").text,
                         target_label=caption, ligand_id=ligand.select_one(".big").text,
                         entry_link_type="PubMed" if pmid else ("US patent" if meta.find("a", string=lambda s: s and "Patent" in s) else "Other"),
                         chembl_molecule=chembl["href"].split("/")[-1] if chembl else "",
                         pmid=qvalue(pmid["href"],"ids") if pmid else "", bdb_doi=clipboard(meta, "Copy BDB DOI"),
                         measured=flatten(activity.select_one(".big").text),
                         assay_excerpt=flatten(assay.find_next_sibling("span").text) if assay else "",
                         smiles=clipboard(ligand, "Copy SMILES"), url=rxn))
    if declared != len(rows) or len({r["reactant_set_id"] for r in rows}) != declared:
        raise ValueError("Incomplete target snapshot. Inspect pagination or duplicate reactant_set_id.")
    with TABLE.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return dict(target_query_url=URL, html_uncompressed_sha256=hashlib.sha256(html).hexdigest(),
                displayed_count=declared, target_labels=Counter(r["target"] for r in rows),
                distinct_ligands=len({r["ligand_id"] for r in rows}))


def scan():
    import rdkit
    from rdkit import Chem
    from rdkit.Chem.Descriptors import MolWt
    query = Chem.MolFromSmarts("[N]-[C;X4]-[C;X3](=[O;X1])")
    rows = list(csv.DictReader(TABLE.open(encoding="utf-8"), delimiter="\t"))
    with (ROOT.parent.parent / "ChEMBL近15肽候查记录.csv").open(encoding="utf-8-sig") as old:
        legacy = list(csv.DictReader(old))
    for item in legacy:
        item["inchikey"] = Chem.MolToInchiKey(Chem.MolFromSmiles(item["canonical_smiles"]))
    overlap = []
    with (ROOT / "structure_screen.tsv").open("w", newline="", encoding="utf-8") as out:
        fields = ["ligand_id","backbone_proxy","molecular_weight","potential_wildtype","record_count","entry_link_types","pmids","chembl_molecules"]
        writer = csv.DictWriter(out, fields, delimiter="\t")
        writer.writeheader()
        counts = Counter()
        for ligand in sorted({r["ligand_id"] for r in rows}):
            matched = [r for r in rows if r["ligand_id"] == ligand]
            smiles = {r["smiles"] for r in matched}
            if len(smiles) != 1:
                raise ValueError(f"Inconsistent SMILES for {ligand}")
            text = smiles.pop()
            mol = Chem.MolFromSmiles(text.split(" |")[0]) if text else None
            n = len(mol.GetSubstructMatches(query)) if mol else None
            counts[str(n)] += 1
            if n is not None and 12 <= n <= 18:
                key = Chem.MolToInchiKey(mol)
                for row in matched:
                    for other in legacy:
                        overlap.append(dict(ligand_id=ligand, reactant_set_id=row["reactant_set_id"], backbone_proxy=n,
                                            old_activity_id=other["activity_id"], old_molecule=other["molecule_chembl_id"],
                                            bdb_inchikey=key, old_inchikey=other["inchikey"],
                                            same_standard_inchikey=(key == other["inchikey"]),
                                            same_assay_text=(row["assay_excerpt"] == other["assay_description"]),
                                            bdb_result=row["measured"], old_result_nM=other["standard_value"]))
            writer.writerow(dict(ligand_id=ligand, backbone_proxy=n, molecular_weight=round(MolWt(mol),2) if mol else None,
                                 potential_wildtype=any(r["target"] == TARGET for r in matched),record_count=len(matched),
                                 entry_link_types="|".join(sorted({r["entry_link_type"] for r in matched})),
                                 pmids="|".join(sorted({r["pmid"] for r in matched if r["pmid"]})),
                                 chembl_molecules="|".join(sorted({r["chembl_molecule"] for r in matched if r["chembl_molecule"]}))))
    if overlap:
        with (ROOT / "crosscheck.tsv").open("w", newline="", encoding="utf-8") as out:
            writer = csv.DictWriter(out, list(overlap[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(overlap)
    return dict(rdkit_version=rdkit.__version__, backbone_proxy_counts=counts,
                exact_target_rows_by_entry_link=Counter(r["entry_link_type"] for r in rows if r["target"] == TARGET))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("fetch", "parse", "scan"):
        parser.add_argument("--"+flag, action="store_true")
    args = parser.parse_args()
    if not any(vars(args).values()):
        parser.error("Use --parse and/or --scan, optionally with --fetch")
    if args.fetch:
        import requests
        response = requests.get(URL, timeout=120)
        response.raise_for_status()
        RAW.write_bytes(gzip.compress(response.content, mtime=0))
    summary = json.loads(SUMMARY.read_text()) if SUMMARY.exists() and not args.parse else {}
    if args.parse:
        summary.update(parse())
    if args.scan:
        summary.update(scan())
    SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
