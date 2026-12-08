import argparse
import csv
import html
import json
import re
from urllib.parse import quote
from collections import defaultdict
from pathlib import Path

import requests

ALPHAFOLD_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY = "https://rest.uniprot.org/uniprotkb/{acc}.json"
PROTVAR = "https://www.ebi.ac.uk/ProtVar"
FEATURES = {"Active site", "Binding site", "Site", "Domain", "Motif", "Region"}
ANNOTATIONS = ["set annotation cdd", "set annotation site", "set annotation snp"]
SENTENCE_CHARS = 150
ICN3D = "https://www.ncbi.nlm.nih.gov/Structure/icn3d/"
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
COLORS = {"-": "#d62728", "+": "#2ca02c", "O": "#1f77b4", "unknown": "#555555", "mixed": "#9467bd"}
WORDS = {"-": "worse", "+": "better", "O": "about the same", "unknown": "no label", "mixed": "mixed"}


def load_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def get_alphafold(acc):
    r = requests.get(ALPHAFOLD_API.format(acc=acc), timeout=30)
    if r.status_code != 200:
        return None, None
    entries = r.json()
    if not entries:
        return None, None
    url = entries[0].get("pdbUrl")
    if not url:
        return None, None
    pdb = requests.get(url, timeout=60)
    return (pdb.text, entries[0].get("entryId", url.rsplit("/", 1)[-1])) if pdb.status_code == 200 else (None, None)


def get_pdb_ids(acc):
    params = {"query": f"accession:{acc}", "fields": "accession,xref_pdb", "format": "tsv"}
    r = requests.get(UNIPROT_SEARCH, params=params, timeout=30)
    lines = r.text.strip().splitlines() if r.status_code == 200 else []
    if len(lines) < 2:
        return []
    cols = lines[1].split("\t")
    return [x for x in (cols[1] if len(cols) > 1 else "").split(";") if x]


def get_features(acc):
    r = requests.get(UNIPROT_ENTRY.format(acc=acc), timeout=30)
    if r.status_code != 200:
        return [], ""
    entry = r.json()
    taxid = str((entry.get("organism") or {}).get("taxonId", ""))
    out = []
    for f in entry.get("features", []):
        if f.get("type") not in FEATURES:
            continue
        loc = f.get("location", {})
        start, end = loc.get("start", {}).get("value"), loc.get("end", {}).get("value")
        if start is None or end is None:
            continue
        what = f.get("description") or (f.get("ligand") or {}).get("name") or ""
        out.append((int(start), int(end), f"{f['type']}: {what}".strip(": ")))
    return out, taxid


def protvar_link(acc, resi, wt, mt):
    return f"{PROTVAR}/p/{acc}/{resi}/{wt}/{mt}"


def features_at(features, resi):
    hits = [name for start, end, name in features if start <= resi <= end]
    sites = [h for h in hits if not h.startswith(("Domain", "Region"))]
    return "; ".join(dict.fromkeys(sites + [h for h in hits if h not in sites]))


def read_ca(pdb_text):
    residues = {}
    for line in pdb_text.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            resi = int(line[22:26])
            try:
                plddt = float(line[60:66])
            except ValueError:
                plddt = None
            residues[resi] = (THREE_TO_ONE.get(line[17:20].strip(), "X"),
                              float(line[30:38]), float(line[38:46]), float(line[46:54]), plddt)
    return residues


def confidence_word(plddt):
    if plddt is None:
        return ""
    if plddt > 90:
        return "very high"
    if plddt > 70:
        return "confident"
    if plddt > 50:
        return "low"
    return "very low"


def label_cmd(text, sp):
    return (f"add label {text} | x {sp['x']:.3f} y {sp['y']:.3f} z {sp['z']:.3f}"
            f" | color #000000 | background #ffffff | type custom")


def make_link(acc, cmds, annotations=False):
    extra = "&showanno=1" if annotations else ""
    return f"{ICN3D}?afid={acc}&afmem=off{extra}&command=" + quote("; ".join(cmds), safe="")


def label_text(text, limit=SENTENCE_CHARS):
    t = re.sub(r"[;|\"]", ",", " ".join(text.split()))
    return t if len(t) <= limit else t[:limit].rstrip() + "..."


def icn3d_mutation_link(acc, sp):
    cmds = ["set background white", "color dddddd", f"select :{sp['resi']} | name mutation",
            f"color {sp['color'].lstrip('#')}", "style sidec stick", "zoom selection",
            label_cmd(f"{sp['label']}: {label_text(sp['sentence'])}", sp), "clear all"]
    return make_link(acc, cmds)


def icn3d_link(acc, spots):
    cmds = ["set background white", "color dddddd"]
    groups = defaultdict(list)
    for sp in spots:
        groups[sp["color"]].append(sp)
    for n, (color, group) in enumerate(sorted(groups.items())):
        resis = ",".join(str(sp["resi"]) for sp in group)
        cmds += [f"select :{resis} | name group{n + 1}", f"color {color.lstrip('#')}", "style sidec stick"]
    for sp in spots:
        cmds.append(label_cmd(sp["label"], sp))
    cmds += ["clear all"] + ANNOTATIONS
    return make_link(acc, cmds, annotations=True)


def icn3d_confidence_link(acc, spots):
    cmds = ["set background white", "color confidence"]
    if spots:
        cmds += [f"select :{','.join(str(sp['resi']) for sp in spots)} | name mutations", "style sidec stick"]
    for sp in spots:
        p = f" (pLDDT {sp['plddt']:.0f})" if sp["plddt"] is not None else ""
        cmds.append(label_cmd(sp["label"] + p, sp))
    cmds.append("clear all")
    return make_link(acc, cmds)


def protvar_cell(items):
    links = [f'<a href="{html.escape(u)}" target="_blank">{html.escape(t)}</a>' for t, u in items]
    return " ".join(links) or "-"


def plddt_text(p):
    return "" if p is None else f"{p:.0f} ({confidence_word(p)})"


def write_viewer(path, acc, model_name, pdb_text, spots, viewer_js):
    rows = "".join(
        f"<tr><td>{html.escape(s['label'])}</td><td>{s['resi']}</td>"
        f"<td><span class='dot' style='background:{s['color']}'></span>{html.escape(s['effect'])}</td>"
        f"<td>{html.escape(s['go'])}</td><td>{plddt_text(s['plddt'])}</td>"
        f"<td>{html.escape(s['feature'])}</td><td>{html.escape(s['pmids'])}</td>"
        f"<td>{protvar_cell(s['protvar'])}</td>"
        f"<td><a href=\"{html.escape(icn3d_mutation_link(acc, s))}\" target=\"_blank\">open</a></td>"
        f"<td>{html.escape(s['sentence'])}</td></tr>"
        for s in spots)
    data = json.dumps([{k: s[k] for k in ("resi", "label", "color", "x", "y", "z")} for s in spots])
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>MutaMine {acc}</title>
<style>
body {{ font-family: Arial, sans-serif; margin: 16px; color: #111; background: #fff; }}
#v {{ width: 100%; height: 520px; position: relative; border: 1px solid #ccc; }}
table {{ border-collapse: collapse; margin-top: 12px; font-size: 14px; }}
td, th {{ border-bottom: 1px solid #ddd; padding: 4px 10px; text-align: left; }}
.dot {{ display: inline-block; width: 10px; height: 10px; border-radius: 5px; margin-right: 6px; }}
</style></head><body>
<h2>{acc}: mutations from MutaMine</h2>
<p>Model: {html.escape(model_name)}. Colour shows the effect our rules found:
<span class="dot" style="background:{COLORS['-']}"></span>worse
<span class="dot" style="background:{COLORS['+']}"></span>better
<span class="dot" style="background:{COLORS['O']}"></span>about the same
<span class="dot" style="background:{COLORS['mixed']}"></span>mixed (different changes at one spot)
<span class="dot" style="background:{COLORS['unknown']}"></span>no label</p>
<p><a href="{html.escape(icn3d_link(acc, spots))}" target="_blank">Open in iCn3D: effects and annotations</a> |
<a href="{html.escape(icn3d_confidence_link(acc, spots))}" target="_blank">Open in iCn3D: AlphaFold confidence</a> (needs internet)</p>
<div id="v"></div>
<table><tr><th>Mutation</th><th>Position</th><th>Effect</th><th>GO term</th><th>pLDDT</th><th>UniProt feature</th><th>Paper</th><th>ProtVar</th><th>iCn3D with sentence</th><th>Sentence</th></tr>{rows}</table>
<script>{viewer_js}</script>
<script>
const pdb = {json.dumps(pdb_text)};
const spots = {data};
const viewer = $3Dmol.createViewer("v", {{backgroundColor: "white"}});
viewer.addModel(pdb, "pdb");
viewer.setStyle({{}}, {{cartoon: {{color: "#d9d9d9"}}}});
for (const s of spots) {{
  viewer.setStyle({{resi: s.resi}}, {{cartoon: {{color: s.color}}, stick: {{color: s.color}}}});
  viewer.addSphere({{center: {{x: s.x, y: s.y, z: s.z}}, radius: 1.4, color: s.color}});
  viewer.addLabel(s.label, {{position: {{x: s.x, y: s.y, z: s.z}}, fontSize: 12, fontColor: "black",
    backgroundColor: "white", backgroundOpacity: 0.8}});
}}
viewer.zoomTo();
viewer.render();
</script></body></html>"""
    path.write_text(page, encoding="utf-8")


def write_jmol(path, pdb_file, spots):
    lines = [f'load "{pdb_file}"', "cartoon only", "color cartoon [217,217,217]"]
    for s in spots:
        r, g, b = (int(s["color"][i:i + 2], 16) for i in (1, 3, 5))
        lines += [f"select {s['resi']}", f"color cartoon [{r},{g},{b}]", "spacefill 1.4",
                  f"color atoms [{r},{g},{b}]", f'label "{s["label"]}"']
    lines.append("select none")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grounded", default="grounded_mutations.csv")
    ap.add_argument("--impacts", default="impacts.csv")
    ap.add_argument("--go-links", default="go_links.csv")
    ap.add_argument("--proteins", nargs="*", help="UniProt IDs to show (default: the top ones)")
    ap.add_argument("--top", type=int, default=3)
    ap.add_argument("--local-pdb", default="", help="folder with <UniProt ID>.pdb files to use instead of downloading")
    ap.add_argument("--out", default="structures")
    args = ap.parse_args()

    impacts = load_csv(args.impacts)
    direction = {(r["pmid"], r["mutation"]): r["direction"] for r in impacts}
    evidence = {(r["pmid"], r["mutation"]): r["evidence"] for r in impacts}
    go_name = {}
    if Path(args.go_links).exists():
        go_name = {(r["pmid"], r["mutation"]): r["go_name"] for r in load_csv(args.go_links)}

    by_protein = defaultdict(list)
    for r in load_csv(args.grounded):
        if r["status"] != "grounded":
            continue
        acc = r["uniprot_id"].split(",")[0].strip()
        key = (r["pmid"], r["mutation"])
        by_protein[acc].append({"pmid": r["pmid"], "mutation": r["mutation"], "wt": r["wt"], "mt": r["mt"],
                                "resi": int(r["uniprot_position"]), "in_gold": r["in_gold"] == "True",
                                "direction": direction.get(key, "unknown"), "go": go_name.get(key, ""),
                                "sentence": evidence.get(key) or r["sentence"]})

    chosen = args.proteins or sorted(by_protein, key=lambda a: (-sum(m["in_gold"] for m in by_protein[a]),
                                                                -len(by_protein[a]), a))[:args.top]
    out_dir = Path(args.out)
    out_dir.mkdir(exist_ok=True)
    viewer_js = (Path(__file__).with_name("viewer") / "3Dmol-min.js").read_text(encoding="utf-8")

    table, links, protvar_lines = [], [], []
    for acc in chosen:
        muts = by_protein.get(acc, [])
        local = Path(args.local_pdb) / f"{acc}.pdb" if args.local_pdb else None
        try:
            pdb_ids = [] if local else get_pdb_ids(acc)
            features, taxid = ([], "") if local else get_features(acc)
            if local and local.exists():
                pdb_text, model_name = local.read_text(encoding="utf-8"), local.name
            else:
                pdb_text, model_name = get_alphafold(acc)
        except requests.RequestException as e:
            print(f"{acc}: network error ({e.__class__.__name__})")
            continue
        if not pdb_text:
            print(f"{acc}: no 3D model found")
            continue

        ca = read_ca(pdb_text)
        feature_hits = 0
        spots, by_resi = [], defaultdict(list)
        for m in muts:
            by_resi[m["resi"]].append(m)
        matched = 0
        for resi, ms in sorted(by_resi.items()):
            res = ca.get(resi)
            ok = bool(res) and res[0] == ms[0]["wt"]
            matched += ok * len(ms)
            for m in ms:
                table.append({"uniprot_id": acc, "pmid": m["pmid"], "mutation": m["mutation"],
                              "uniprot_position": resi, "model_residue": res[0] if res else "",
                              "matches_wild_type": ok, "direction": m["direction"], "go_name": m["go"],
                              "plddt": res[4] if res else "", "confidence": confidence_word(res[4]) if res else "",
                              "uniprot_feature": features_at(features, resi), "model": model_name,
                              "protvar": protvar_link(acc, resi, m["wt"], m["mt"]) if taxid == "9606" else "",
                              "sentence": m["sentence"]})
            if not ok:
                continue
            dirs = {m["direction"] for m in ms}
            d = dirs.pop() if len(dirs) == 1 else "mixed"
            label = ms[0]["wt"] + str(resi) + "/".join(sorted({m["mt"] for m in ms}))
            feature = features_at(features, resi)
            feature_hits += bool(feature)
            spots.append({"resi": resi, "label": label, "color": COLORS[d], "effect": WORDS[d],
                          "go": "; ".join(sorted({m["go"] for m in ms if m["go"]})),
                          "pmids": ", ".join(sorted({m["pmid"] for m in ms})),
                          "x": res[1], "y": res[2], "z": res[3], "plddt": res[4], "feature": feature,
                          "sentence": ms[0]["sentence"],
                          "protvar": [(f"{m['wt']}{resi}{m['mt']}", protvar_link(acc, resi, m["wt"], m["mt"]))
                                      for m in ms] if taxid == "9606" else []})

        pdb_file = out_dir / f"{acc}.pdb"
        pdb_file.write_text(pdb_text, encoding="utf-8")
        write_viewer(out_dir / f"{acc}.html", acc, model_name, pdb_text, spots, viewer_js)
        write_jmol(out_dir / f"{acc}.spt", pdb_file.name, spots)
        print(f"{acc}: {model_name} | mutations {len(muts)}, right letter at that spot {matched}/{len(muts)}"
              f" | experimental PDB entries in UniProt: {len(pdb_ids)}"
              + (f" ({', '.join(pdb_ids[:5])}{', ...' if len(pdb_ids) > 5 else ''})" if pdb_ids else ""))
        with open(out_dir / f"{acc}_sentences.txt", "w", encoding="utf-8") as f:
            for sp in sorted(spots, key=lambda x: x["resi"]):
                f.write(f"{sp['label']}: {' '.join(sp['sentence'].split())}\n"
                        f"iCn3D: {icn3d_mutation_link(acc, sp)}\n\n")
        link, conf = icn3d_link(acc, spots), icn3d_confidence_link(acc, spots)
        links.append(f"{acc} effects and annotations\n{link}\n\n{acc} AlphaFold confidence\n{conf}\n")
        if taxid == "9606":
            pv = [f"{acc} all variants in ProtVar\n{PROTVAR}/{acc}\n"]
            pv += [f"{name}\n{url}" for sp in spots for name, url in sp["protvar"]]
            protvar_lines.append("\n".join(pv) + "\n")
        low = sum(sp["plddt"] is not None and sp["plddt"] <= 70 for sp in spots)
        print(f"   mutation spots on a UniProt site or domain: {feature_hits}/{len(spots)}"
              f" | spots where AlphaFold is not confident (pLDDT 70 or less): {low}/{len(spots)}")
        print(f"   iCn3D: {link[:90]}...")
        print(f"   or open {out_dir / (acc + '.html')} in a browser (works without internet)")
        print(f"   one iCn3D link per mutation, with its sentence: {out_dir / (acc + '_sentences.txt')}")
        print(f"   ProtVar: {PROTVAR}/{acc}" if taxid == "9606"
              else "   ProtVar: not available (ProtVar only covers human proteins)")

    if links:
        (out_dir / "icn3d_links.txt").write_text("\n".join(links), encoding="utf-8")
        print(f"\nAll iCn3D links saved in {out_dir / 'icn3d_links.txt'}: open that file and click a link.")
    if protvar_lines:
        (out_dir / "protvar_links.txt").write_text("\n".join(protvar_lines), encoding="utf-8")
        print(f"ProtVar links for human proteins saved in {out_dir / 'protvar_links.txt'}")
    if table:
        with open("structure_map.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(table[0]))
            w.writeheader()
            w.writerows(table)
        print("\nSaved: structure_map.csv and the files in " + str(out_dir) + "/")


if __name__ == "__main__":
    main()
