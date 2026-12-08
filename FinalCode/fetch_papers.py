import argparse
import csv
import json
import re
import time
from pathlib import Path

import requests

BIOC_URL = ("https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/"
            "pmcoa.cgi/BioC_json/{pmid}/unicode")
EFETCH_URL = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
              "?db=pubmed&id={pmid}&rettype=abstract&retmode=text")
PAUSE = 0.4

SKIP_SECTIONS = {"REF", "ACK_FUND", "COMP_INT", "AUTH_CONT", "SUPPL"}


def read_pmids(corpus_path):
    pmids = set()
    with open(corpus_path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pmid = (row.get("pmid") or "").strip()
            if pmid.isdigit():
                pmids.add(pmid)
    return sorted(pmids, key=int)


def bioc_passages(data):
    collections = data if isinstance(data, list) else [data]
    out = []
    for col in collections:
        for doc in col.get("documents", []):
            for p in doc.get("passages", []):
                text = (p.get("text") or "").strip()
                section = p.get("infons", {}).get("section_type", "")
                if text and section not in SKIP_SECTIONS:
                    out.append((section, text))
    return out


def fetch_full_text(pmid):
    r = requests.get(BIOC_URL.format(pmid=pmid), timeout=30)
    if r.status_code != 200:
        return None
    try:
        data = r.json()
    except json.JSONDecodeError:
        return None
    passages = bioc_passages(data)
    return "\n".join(t for _, t in passages) if passages else None


def fetch_abstract(pmid):
    r = requests.get(EFETCH_URL.format(pmid=pmid), timeout=30)
    return r.text.strip() if r.status_code == 200 and r.text.strip() else None


def pdf_to_text(pdf_path):
    try:
        import pymupdf
    except ImportError:
        import fitz as pymupdf
    parts = []
    with pymupdf.open(pdf_path) as doc:
        for page in doc:
            mid = page.rect.width / 2
            blocks = page.get_text("blocks")
            blocks.sort(key=lambda b: (0 if b[0] < mid else 1, b[1]))
            parts.extend(b[4] for b in blocks if b[4].strip())
    text = "\n".join(parts)
    m = re.search(r"\n\s*(References|REFERENCES|Literature Cited)\s*\n", text)
    return text[:m.start()] if m else text


def clean_text(text):
    text = re.sub(r"(\w)-\n(\w)", r"\1\2", text)
    text = text.replace("→", "->")
    text = re.sub(r"[ \t]+", " ", text)
    return text


def split_sentences(text):
    text = re.sub(r"\s*\n\s*", " ", text)
    protect = ["e.g.", "i.e.", "et al.", "Fig.", "Figs.", "approx.", "vs.", "ca.", "no."]
    for i, p in enumerate(protect):
        text = text.replace(p, f"<P{i}>")
    sents = re.split(r"(?<=[.!?])\s+(?=[A-Z(\[])", text)
    out = []
    for s in sents:
        for i, p in enumerate(protect):
            s = s.replace(f"<P{i}>", p)
        s = s.strip()
        if len(s) > 3:
            out.append(s)
    return out


def save_sentences(text, out_path):
    sents = split_sentences(clean_text(text))
    out_path.write_text("\n".join(sents) + "\n", encoding="utf-8")
    return len(sents)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", default="enzyminer-corpus-demo.csv")
    ap.add_argument("--out", default="papers")
    ap.add_argument("--pdfs", default="pdfs")
    ap.add_argument("--offline", action="store_true",
                    help="skip downloading, only convert PDFs in pdfs/")
    args = ap.parse_args()

    out_dir, pdf_dir = Path(args.out), Path(args.pdfs)
    out_dir.mkdir(exist_ok=True)
    pdf_dir.mkdir(exist_ok=True)

    pmids = read_pmids(args.corpus)
    print(f"{len(pmids)} PMIDs found in the corpus")

    report = []
    for i, pmid in enumerate(pmids, 1):
        out_path = out_dir / f"{pmid}.txt"
        pdf_path = pdf_dir / f"{pmid}.pdf"
        source, n = "missing", 0

        if pdf_path.exists():
            n = save_sentences(pdf_to_text(pdf_path), out_path)
            source = "pdf"
        elif not args.offline:
            try:
                text = fetch_full_text(pmid)
                time.sleep(PAUSE)
                if text:
                    source = "full_text_bioc"
                else:
                    text = fetch_abstract(pmid)
                    time.sleep(PAUSE)
                    source = "abstract_only" if text else "missing"
                if text:
                    n = save_sentences(text, out_path)
            except requests.RequestException as e:
                source = f"error: {e.__class__.__name__}"

        report.append({"pmid": pmid, "source": source, "sentences": n,
                       "needs_pdf": source in ("abstract_only", "missing")
                                    or source.startswith("error")})
        print(f"[{i:2}/{len(pmids)}] {pmid}: {source} ({n} sentences)")

    with open("fetch_report.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["pmid", "source", "sentences", "needs_pdf"])
        w.writeheader()
        w.writerows(report)

    need = [r["pmid"] for r in report if r["needs_pdf"]]
    print(f"\nDone. {len(pmids) - len(need)} papers have full text.")
    if need:
        print(f"{len(need)} papers need a PDF from the library "
              f"(save as {pdf_dir}/<PMID>.pdf and run again):")
        print("  " + ", ".join(need))


if __name__ == "__main__":
    main()
