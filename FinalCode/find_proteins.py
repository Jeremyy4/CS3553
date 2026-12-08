import argparse
import csv
import hashlib
import json
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

import requests

PUBTATOR = "https://www.ncbi.nlm.nih.gov/research/pubtator3-api/publications/export/biocjson"
UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
FIELDS = "accession,reviewed,organism_id,organism_name,gene_primary,protein_name,length,sequence"
CACHE = Path("cache")


def cached_get(url, params, folder, timeout=60):
    key = hashlib.md5((url + json.dumps(params, sort_keys=True)).encode()).hexdigest()
    path = CACHE / folder / f"{key}.txt"
    if path.exists():
        return path.read_text(encoding="utf-8")
    r = requests.get(url, params=params, timeout=timeout)
    time.sleep(0.4)
    if r.status_code != 200:
        return None
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(r.text, encoding="utf-8")
    return r.text


def parse_pubtator(text):
    text = (text or "").strip()
    if not text:
        return []
    try:
        data = json.loads(text)
        if isinstance(data, dict):
            data = data.get("PubTator3", data.get("documents", [data]))
        return data if isinstance(data, list) else [data]
    except json.JSONDecodeError:
        docs = []
        for line in text.splitlines():
            try:
                docs.append(json.loads(line))
            except json.JSONDecodeError:
                pass
        return docs


def pubtator_docs(pmids):
    docs = {}
    for i in range(0, len(pmids), 50):
        chunk = pmids[i:i + 50]
        text = cached_get(PUBTATOR, {"pmids": ",".join(chunk)}, "pubtator")
        for d in parse_pubtator(text):
            pmid = str(d.get("pmid") or d.get("id") or "")
            if pmid:
                docs[pmid] = d
    return docs


def mentions(doc):
    genes, species, names, first = Counter(), Counter(), defaultdict(Counter), {}
    abstract = []
    for p in doc.get("passages", []):
        ptype = (p.get("infons", {}).get("type") or "").lower()
        if ptype not in ("title", "abstract", "front", ""):
            continue
        abstract.append(p.get("text", ""))
        for a in p.get("annotations", []):
            info = a.get("infons", {})
            kind = (info.get("type") or "").lower()
            ident = str(info.get("identifier") or info.get("normalized_id") or "")
            if kind == "gene" and (not ident or ident in ("-", "None", "none")):
                ident = "name:" + (a.get("text") or "").strip().lower()
            for one in filter(None, re.split(r"[;,]", ident)):
                one = one.strip()
                if not one or one == "-" or one.lower() == "none":
                    continue
                if kind == "gene":
                    genes[one] += 1
                    names[one][a.get("text", "")] += 1
                    first.setdefault(one, len(first))
                elif kind == "species":
                    species[one] += 1
    return genes, species, names, first, " ".join(abstract)


def parse_uniprot(text):
    lines = (text or "").strip().splitlines()
    if len(lines) < 2:
        return []
    head = lines[0].split("\t")
    out = []
    for line in lines[1:]:
        r = dict(zip(head, line.split("\t")))
        out.append({"uniprot_id": r.get("Entry", ""), "reviewed": r.get("Reviewed", "") == "reviewed",
                    "taxid": r.get("Organism (ID)", ""), "organism": r.get("Organism", ""),
                    "gene": r.get("Gene Names (primary)", ""), "protein": r.get("Protein names", ""),
                    "sequence": r.get("Sequence", "")})
    return out


def uniprot_search(query, size=5):
    text = cached_get(UNIPROT, {"query": query, "fields": FIELDS, "format": "tsv", "size": size}, "uniprot")
    hits = parse_uniprot(text)
    return sorted(hits, key=lambda h: (not h["reviewed"], h["uniprot_id"]))


def clean_name(name):
    return re.sub(r'["()\[\]:]', " ", name).strip()


def name_search(name, taxid):
    n = clean_name(name)
    if len(n) < 2:
        return []
    q = f'(gene:"{n}" OR protein_name:"{n}")'
    hits = uniprot_search(f"{q} AND organism_id:{taxid}") if taxid.isdigit() else []
    return hits or uniprot_search(f"{q} AND reviewed:true")


def keep_best(hits, per_gene):
    reviewed = [h for h in hits if h["reviewed"]]
    return (reviewed or hits)[:per_gene]


def proteins_for_gene(gene_id, name, taxid, per_gene):
    out = []
    if gene_id.isdigit():
        hits = keep_best(uniprot_search(f"xref:geneid-{gene_id}"), per_gene)
        out += [(h, "gene id") for h in hits]
        if taxid.isdigit() and hits and all(h["taxid"] != taxid for h in hits):
            out += [(h, "same name, abstract species") for h in keep_best(name_search(name, taxid), per_gene)]
    if not out and name:
        out += [(h, "name search") for h in keep_best(name_search(name, taxid), per_gene)]
    return out


def cited_by_uniprot(pmid, per_gene):
    return keep_best(uniprot_search(f"lit_pubmed:{pmid}", size=10), per_gene)


NOT_ENZYMES = {"increase", "decrease", "release", "base", "phase", "case", "disease", "database", "purchase",
               "please", "cease", "lease", "ease", "erase", "phrase", "chase", "vase", "crease", "showcase",
               "databases", "diseases", "increases", "decreases", "releases", "phases", "cases", "bases"}
GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta"}
SPECIES = re.compile(r"\b([A-Z][a-z]{3,})\s+([a-z]{4,})\b")
GENUS_WORDS = {"Escherichia", "Bacillus", "Pseudomonas", "Streptomyces", "Saccharomyces", "Aspergillus",
               "Mycobacterium", "Lactobacillus", "Thermus", "Staphylococcus", "Streptococcus", "Salmonella",
               "Klebsiella", "Clostridium", "Corynebacterium", "Arabidopsis", "Homo", "Mus", "Rattus",
               "Pichia", "Komagataella", "Trichoderma", "Penicillium", "Thermotoga", "Geobacillus", "Vibrio",
               "Enterococcus", "Lactococcus", "Bifidobacterium", "Acinetobacter", "Burkholderia", "Serratia",
               "Oenococcus", "Paenibacillus", "Thermococcus", "Pyrococcus", "Sulfolobus", "Candida", "Danio",
               "Drosophila", "Caenorhabditis", "Xenopus", "Gallus", "Bos", "Sus", "Rhizopus", "Fusarium"}


def plain(text):
    for g, w in GREEK.items():
        text = text.replace(g, w)
    return text


def enzyme_names(text):
    words = re.findall(r"[A-Za-z0-9αβγδ][\w\-αβγδ]*ase\b", text)
    counts = Counter(w.lower() for w in words if w.lower() not in NOT_ENZYMES and len(w) > 5)
    return [w for w, _ in counts.most_common(3)]


def species_name(text):
    for genus, sp in SPECIES.findall(text):
        if genus in GENUS_WORDS:
            return f"{genus} {sp}"
    return ""


def text_fallback(text, taxid, per_gene):
    out = []
    org = species_name(text)
    for name in enzyme_names(text):
        n = clean_name(plain(name))
        q = f'protein_name:"{n}"'
        hits = []
        if taxid.isdigit():
            hits = uniprot_search(f"{q} AND organism_id:{taxid}", size=10)
        if not hits and org:
            hits = uniprot_search(f'{q} AND organism_name:"{org}"', size=10)
        out += [(name, h) for h in keep_best(hits, per_gene)]
    return out, org


def load_corpus_pmids(corpus):
    pmids = set()
    with open(corpus, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("pmid", "").isdigit():
                pmids.add(r["pmid"])
    return sorted(pmids, key=int)


def load_gold_proteins(corpus):
    gold, seqs = defaultdict(set), {}
    if not Path(corpus).exists():
        return gold, seqs
    with open(corpus, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if not r.get("pmid", "").isdigit():
                continue
            for u in filter(None, (x.strip() for x in r.get("uniprot_id", "").split(","))):
                gold[r["pmid"]].add(u)
                if r.get("uniprot_sequence"):
                    seqs.setdefault(u, r["uniprot_sequence"].strip())
    return gold, seqs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pmids", nargs="*")
    ap.add_argument("--corpus", default="enzyminer-corpus-demo.csv")
    ap.add_argument("--top-genes", type=int, default=5)
    ap.add_argument("--use-citations", action="store_true",
                    help="also add UniProt entries that cite this paper (only works for papers UniProt has read)")
    ap.add_argument("--per-gene", type=int, default=3)
    ap.add_argument("--out", default="candidates.tsv")
    args = ap.parse_args()

    pmids = args.pmids or load_corpus_pmids(args.corpus)
    docs = pubtator_docs(pmids)
    print(f"PubTator3 returned {len(docs)}/{len(pmids)} abstracts with annotations\n")

    rows = []
    for pmid in pmids:
        doc = docs.get(pmid)
        if not doc:
            print(f"{pmid}: not in PubTator3")
            continue
        genes, species, names, first, abstract = mentions(doc)
        top_species = species.most_common(1)[0][0] if species else ""
        ranked = sorted(genes, key=lambda g: (-genes[g], first[g]))[:args.top_genes]
        seen = set()
        if not ranked:
            try:
                found, org = text_fallback(abstract, top_species, args.per_gene)
            except requests.RequestException:
                found, org = [], ""
            for name, h in found:
                if h["uniprot_id"] not in seen:
                    seen.add(h["uniprot_id"])
                    rows.append({"pmid": pmid, "rank": 1, "mention": name, "mentions": abstract.lower().count(name),
                                 "gene_id": "", "species_in_abstract": top_species or org,
                                 "how": "enzyme name in abstract", **h})
            if not found:
                print(f"{pmid}: PubTator3 found no protein names, and no enzyme name matched UniProt"
                      + (f" (species: {org})" if org else ""))
        for rank, gid in enumerate(ranked, 1):
            name = names[gid].most_common(1)[0][0]
            try:
                found = proteins_for_gene(gid, name, top_species, args.per_gene)
            except requests.RequestException as e:
                print(f"{pmid}: UniProt error ({e.__class__.__name__})")
                found = []
            for h, how in found:
                if h["uniprot_id"] in seen:
                    continue
                seen.add(h["uniprot_id"])
                rows.append({"pmid": pmid, "rank": rank, "mention": name, "mentions": genes[gid],
                             "gene_id": gid, "species_in_abstract": top_species, "how": how, **h})
        if args.use_citations:
            try:
                for h in cited_by_uniprot(pmid, 5):
                    if h["uniprot_id"] not in seen:
                        seen.add(h["uniprot_id"])
                        rows.append({"pmid": pmid, "rank": len(ranked) + 1, "mention": "(UniProt cites this paper)",
                                     "mentions": 0, "gene_id": "", "species_in_abstract": top_species,
                                     "how": "UniProt citation", **h})
            except requests.RequestException:
                pass
        if not any(r["pmid"] == pmid for r in rows):
            print(f"{pmid}: no UniProt entry found")
            continue
        best = next((r for r in rows if r["pmid"] == pmid), None)
        print(f"{pmid}: most mentioned '{best['mention']}' ({best['mentions']}x) -> {best['uniprot_id']} {best['organism']}")

    with open(args.out, "w", newline="", encoding="utf-8") as f:
        cols = ["pmid", "rank", "mention", "mentions", "gene_id", "species_in_abstract", "how",
                "uniprot_id", "reviewed", "taxid", "organism", "gene", "protein", "sequence"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    gold, gold_seqs = load_gold_proteins(args.corpus)
    scored = [p for p in pmids if p in gold]
    if scored:
        def right(pmid, r):
            return r["uniprot_id"] in gold[pmid] or r["sequence"] in {gold_seqs.get(u) for u in gold[pmid]}
        top1 = sum(any(right(p, r) for r in rows if r["pmid"] == p and r["rank"] == 1) for p in scored)
        anyc = sum(any(right(p, r) for r in rows if r["pmid"] == p) for p in scored)
        print(f"\nPapers checked against the answer list: {len(scored)}")
        print(f"  right protein from the most mentioned name : {top1}/{len(scored)} = {top1 / len(scored):.2f}")
        print(f"  right protein anywhere in our candidates   : {anyc}/{len(scored)} = {anyc / len(scored):.2f}")
    print(f"\nSaved: {args.out} ({len(rows)} candidate proteins)")


if __name__ == "__main__":
    main()
