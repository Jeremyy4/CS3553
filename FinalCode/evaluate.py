import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from extract_mutations import load_gold
from impact_direction import split_papers
from link_go import GO


def read(path):
    if not Path(path).exists():
        return []
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t" if path.endswith(".tsv") else ","))


def prf(tp, fp, fn):
    p = tp / (tp + fp) if tp + fp else 0
    r = tp / (tp + fn) if tp + fn else 0
    return p, r, 2 * p * r / (p + r) if p + r else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", default="enzyminer-corpus-demo.csv")
    ap.add_argument("--go", default="go_mf.tsv")
    ap.add_argument("--test-size", type=int, default=13)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    with open(args.corpus, newline="", encoding="utf-8") as f:
        corpus = [r for r in csv.DictReader(f, delimiter="\t") if r.get("pmid", "").isdigit()]
    gold_muts, _ = load_gold(args.corpus)
    gold_prot, gold_seq, gold_dir, gold_go = defaultdict(set), {}, defaultdict(set), defaultdict(set)
    for r in corpus:
        key = (r["pmid"], f'{r["wt_residue"]}{r["position"]}{r["m_residue"]}')
        for u in filter(None, (x.strip() for x in r["uniprot_id"].split(","))):
            gold_prot[key].add(u)
            if r.get("uniprot_sequence"):
                gold_seq.setdefault(u, r["uniprot_sequence"].strip())
        d = r.get("direction", "").strip("[]")
        if d in ("+", "-", "O"):
            gold_dir[key].add(d)
        if r.get("property_id", "").strip():
            gold_go[key].add(r["property_id"].strip())
    dev, test = split_papers({r["pmid"] for r in corpus}, args.test_size, args.seed)
    go = GO(args.go)

    found = defaultdict(set)
    for r in read("mutations.csv"):
        found[r["pmid"]].add(r["mutation"])
    cand_seq = {r["uniprot_id"]: r["sequence"] for p in ("candidates.tsv", "candidates_cited.tsv") for r in read(p)}
    cands = read("candidates.tsv")
    impacts = {(r["pmid"], r["mutation"]): r["direction"] for r in read("impacts.csv")}

    rows = []

    def add(step, part, n, value, extra=""):
        rows.append({"step": step, "papers": part, "n": n, "score": value, "note": extra})

    for part, papers in (("test (13 papers)", test), ("all 38 papers", dev | test)):
        tp = sum(len(gold_muts[p] & found[p]) for p in papers)
        fp = sum(len(found[p] - gold_muts[p]) for p in papers)
        fn = sum(len(gold_muts[p] - found[p]) for p in papers)
        p, r, f1 = prf(tp, fp, fn)
        add("1 mutations (MutationFinder)", part, tp + fn,
            f"P {p:.2f} R {r:.2f} F1 {f1:.2f}", f"{tp}/{tp + fn} answer-list mutations found")

        gold_keys = [k for k in gold_prot if k[0] in papers and k[1] in found[k[0]]]
        for name, path in (("corpus protein list", "grounded_mutations_corpus.csv"),
                           ("abstract -> UniProt", "grounded_mutations.csv"),
                           ("abstract + UniProt citations", "grounded_mutations_cited.csv")):
            g = {(r["pmid"], r["mutation"]): r for r in read(path) if r["status"] == "grounded"}
            if not g:
                continue
            seqs = dict(gold_seq)
            seqs.update(cand_seq)
            right = sum(k in g and (g[k]["uniprot_id"] in gold_prot[k] or
                                    seqs.get(g[k]["uniprot_id"]) in {gold_seq.get(u) for u in gold_prot[k]})
                        for k in gold_keys)
            add(f"2 protein ({name})", part, len(gold_keys), f"{right / max(len(gold_keys), 1):.2f}",
                f"{right}/{len(gold_keys)} found mutations matched to the right protein")

        if cands:
            pp = [p for p in papers if any(k[0] == p for k in gold_prot)]
            top = 0
            for p in pp:
                golds = set().union(*[gold_prot[k] for k in gold_prot if k[0] == p])
                gs = {gold_seq.get(u) for u in golds}
                top += any(c["pmid"] == p and c["rank"] == "1" and
                           (c["uniprot_id"] in golds or c["sequence"] in gs) for c in cands)
            add("2b most-mentioned protein in abstract", part, len(pp), f"{top / max(len(pp), 1):.2f}",
                f"{top}/{len(pp)} papers: top name gives the right UniProt entry")

        keys = [k for k in gold_dir if k[0] in papers and k in impacts]
        right = sum(impacts[k] in gold_dir[k] for k in keys)
        base = sum("-" in gold_dir[k] for k in keys)
        add("3 effect direction", part, len(keys), f"{right / max(len(keys), 1):.2f}",
            f"accuracy; always guessing '-' gives {base / max(len(keys), 1):.2f}")

        for name, path in (("sentence + UniProt list", "go_links.csv"),
                           ("sentence only", "go_links_sentence_only.csv")):
            links = {(r["pmid"], r["mutation"]): r["go_id"] for r in read(path)}
            if not links:
                continue
            preds = [k for k in links if k[0] in papers and k in gold_go]
            pairs = [(k, g) for k, gs in gold_go.items() if k[0] in papers for g in gs]
            ex_p = sum(any(go.canon(links[k]) == go.canon(g) for g in gold_go[k]) for k in preds)
            cl_p = sum(any(go.close(links[k], g) for g in gold_go[k]) for k in preds)
            ex_r = sum(k in links and go.canon(links[k]) == go.canon(g) for k, g in pairs)
            cl_r = sum(k in links and go.close(links[k], g) for k, g in pairs)
            n = max(len(preds), 1)
            m = max(len(pairs), 1)
            add(f"4 GO term ({name})", part, len(preds),
                f"exact P {ex_p / n:.2f} R {ex_r / m:.2f} | close P {cl_p / n:.2f} R {cl_r / m:.2f}",
                "close = same term or parent/child in GO")

    with open("final_scores.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["step", "papers", "n", "score", "note"])
        w.writeheader()
        w.writerows(rows)
    for part in ("test (13 papers)", "all 38 papers"):
        print(f"\n{part}")
        for r in rows:
            if r["papers"] == part:
                print(f"  {r['step']:40} n={r['n']:<4} {r['score']:46} {r['note']}")
    print("\nSaved: final_scores.csv")


if __name__ == "__main__":
    main()
