import argparse
import csv
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(script, *args, cwd="."):
    cmd = [sys.executable, str(HERE / script), *map(str, args)]
    print(f"\n===== {script} {' '.join(map(str, args))}")
    done = subprocess.run(cmd, cwd=cwd)
    if done.returncode != 0:
        sys.exit(f"Stopped: {script} failed")


def read(path):
    if not Path(path).exists():
        return []
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_results(folder="."):
    f = Path(folder)
    impacts = {(r["pmid"], r["mutation"]): r for r in read(f / "impacts.csv")}
    go = {(r["pmid"], r["mutation"]): r for r in read(f / "go_links.csv")}
    go_s = {(r["pmid"], r["mutation"]): r for r in read(f / "go_links_sentence_only.csv")}
    rows = []
    for r in read(f / "grounded_mutations.csv"):
        key = (r["pmid"], r["mutation"])
        i, g, s = impacts.get(key, {}), go.get(key, {}), go_s.get(key, {})
        rows.append({"pmid": r["pmid"], "mutation": r["mutation"], "uniprot_id": r["uniprot_id"],
                     "uniprot_position": r["uniprot_position"], "offset": r["offset"], "status": r["status"],
                     "effect": i.get("direction", ""), "go_id": g.get("go_id", ""), "go_name": g.get("go_name", ""),
                     "go_sentence_only": s.get("go_name", ""), "in_answer_list": r["in_gold"],
                     "sentence": i.get("evidence") or r["sentence"]})
    out = f / "mutamine_results.csv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["pmid"])
        w.writeheader()
        w.writerows(rows)
    return out, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--proteins", choices=["abstract", "corpus"], default="abstract",
                    help="abstract: find the protein from the abstract (PubTator3 + UniProt); corpus: use the answer file")
    ap.add_argument("--skip-3d", action="store_true")
    args = ap.parse_args()

    run("extract_mutations_mf.py", "--mode", "mf")
    run("ground_mutations.py")
    shutil.copy("grounded_mutations.csv", "grounded_mutations_corpus.csv")
    if args.proteins == "abstract":
        run("find_proteins.py", "--use-citations", "--out", "candidates_cited.tsv")
        run("ground_mutations.py", "--candidates", "candidates_cited.tsv", "--out", "grounded_mutations_cited.csv")
        run("find_proteins.py")
        run("ground_mutations.py", "--candidates", "candidates.tsv")
        run("fetch_go.py", "--grounded", "grounded_mutations.csv")
    run("impact_direction.py")
    run("link_go.py")
    run("link_go.py", "--sentence-only")
    if not args.skip_3d:
        run("map_structures.py")
    run("evaluate.py")
    out, rows = write_results()
    print(f"\nDone. One row per mutation in {out} ({len(rows)} rows).")


if __name__ == "__main__":
    main()
