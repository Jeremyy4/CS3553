import argparse
import csv
import sys
import time
from pathlib import Path

import requests

from fetch_papers import fetch_abstract, fetch_full_text, pdf_to_text, save_sentences
from run_pipeline import HERE, read, run, write_results

CORPUS_HEADER = ["document_id", "pmid", "uniprot_id", "wt_residue", "position", "m_residue",
                 "property_id", "direction", "text", "uniprot_sequence"]


IDCONV = "https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/"


PMCID = {}


def to_pmid(ident):
    ident = ident.strip()
    try:
        r = requests.get(IDCONV, params={"ids": ident, "format": "json"}, timeout=30)
        recs = r.json().get("records", []) if r.status_code == 200 else []
    except (requests.RequestException, ValueError):
        recs = []
    rec = recs[0] if recs else {}
    pmid = str(rec.get("pmid") or (ident if ident.isdigit() else ""))
    if not pmid:
        sys.exit(f"Could not find a PMID for {ident}")
    if rec.get("pmcid"):
        PMCID[pmid] = rec["pmcid"]
    if not ident.isdigit():
        print(f"{ident} -> PMID {pmid}")
    return pmid


def fetch(pmid, papers, pdfs):
    out = papers / f"{pmid}.txt"
    pdf = pdfs / f"{pmid}.pdf"
    if pdf.exists():
        return "pdf", save_sentences(pdf_to_text(pdf), out)
    try:
        text = fetch_full_text(pmid)
        time.sleep(0.4)
        if not text and pmid in PMCID:
            text = fetch_full_text(PMCID[pmid])
            time.sleep(0.4)
        source = "full text (PubMed Central)"
        if not text:
            text = fetch_abstract(pmid)
            source = "abstract only"
    except requests.RequestException as e:
        return f"error: {e.__class__.__name__}", 0
    if not text:
        return "not found", 0
    return source, save_sentences(text, out)


def main():
    ap = argparse.ArgumentParser(description="Run MutaMine on any paper: python3 mutamine.py 12345678 (PMID or PMCID)")
    ap.add_argument("pmids", nargs="+")
    ap.add_argument("--out", default="")
    ap.add_argument("--top", type=int, default=3, help="how many proteins to show in 3D")
    args = ap.parse_args()
    args.pmids = [to_pmid(p) for p in args.pmids]

    folder = Path(args.out or ("runs/" + "_".join(args.pmids))).resolve()
    papers, pdfs = folder / "papers", HERE / "pdfs"
    papers.mkdir(parents=True, exist_ok=True)
    corpus = folder / "no_answers.tsv"
    corpus.write_text("\t".join(CORPUS_HEADER) + "\n", encoding="utf-8")

    for pmid in args.pmids:
        source, n = fetch(pmid, papers, pdfs)
        print(f"{pmid}: {source} ({n} sentences)")
    if not any(papers.glob("*.txt")):
        sys.exit("No text found. Put the PDF in pdfs/<PMID>.pdf and run again.")

    c = str(corpus)
    run("extract_mutations_mf.py", "--mode", "mf", "--corpus", c, cwd=folder)
    if not read(folder / "mutations.csv"):
        sys.exit("MutationFinder found no mutations in this paper.")
    run("find_proteins.py", *args.pmids, "--corpus", c, cwd=folder)
    run("ground_mutations.py", "--corpus", c, "--candidates", "candidates.tsv", cwd=folder)
    run("fetch_go.py", "--corpus", c, "--grounded", "grounded_mutations.csv", cwd=folder)
    run("impact_direction.py", "--corpus", c, cwd=folder)
    run("link_go.py", "--corpus", c, "--go", HERE / "go_mf.tsv", cwd=folder)
    run("link_go.py", "--corpus", c, "--go", HERE / "go_mf.tsv", "--sentence-only", cwd=folder)
    run("map_structures.py", "--top", args.top, cwd=folder)
    out, rows = write_results(folder)

    print(f"\n===== Results for PMID {', '.join(args.pmids)}")
    for r in rows:
        if r["status"] != "grounded":
            continue
        print(f"  {r['mutation']:>8}  {r['uniprot_id']:<8} pos {r['uniprot_position']:<5} effect {r['effect']:<2} "
              f"{r['go_name'][:40]:<40} | {r['sentence'][:90]}")
    left = sum(r["status"] != "grounded" for r in rows)
    print(f"\n{len(rows) - left} mutations matched to a protein, {left} not matched.")
    print(f"Everything is in {folder}: mutamine_results.csv, structures/icn3d_links.txt")


if __name__ == "__main__":
    main()
