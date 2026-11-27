#!/usr/bin/env python3
"""Part A: provenance summary and the table of muon / track / track-extra / hit / segment / beam-spot /
vertex products, from the listings made by inventory.sh (content/*.content.txt, content/*.prov.txt).
Writes inventory.json and inventory_products.md. Run in /uscms_data/d3/murtazas/miniaod_probe/AB."""
import json, re

REL = re.compile(r"(?i)muon|track|vertex|vertice|beamspot|segment|rechit|displaced|stamuon|"
                 r"dt4d|csc|rpc|gem|lostTracks|packedPFCandidates|secondaryVertices|slimmedSecondary")

def parse_content(fn):
    rows = []
    for line in open(fn):
        line = line.rstrip("\n")
        if not line or line.startswith("Type") or line.startswith("-"):
            continue
        parts = re.findall(r'"([^"]*)"', line)
        typ = line.split()[0]
        if len(parts) == 3:
            rows.append(dict(type=typ, label=parts[0], instance=parts[1], process=parts[2]))
    return rows

def parse_prov(fn):
    hist, gts = [], {}
    lines = open(fn).read().splitlines()
    i = lines.index("Processing History:") if "Processing History:" in lines else None
    if i is not None:
        for l in lines[i + 1:]:
            m = re.match(r"\s+(\S+) '\"?([^'\"]+)\"?' \[\d+\]", l)
            if not m:
                break
            hist.append(dict(process=m.group(1), release=m.group(2)))
    cur = None
    for l in lines:
        m = re.match(r"ESSource: GlobalTag (\S+)", l)
        if m:
            cur = m.group(1)
        m = re.match(r"\s+globaltag: (?:deprecated_)?string tracked\s+=\s+'([^']+)'", l)
        if m and cur:
            gts[cur] = m.group(1); cur = None
    return hist, gts

out, md = [], []
for l in open("files_selected.txt"):
    era, tag, ds, lfn, size, nev, nfiles = l.split()[:7]
    key = f"{era}_{tag}"
    import os
    if not os.path.exists(f"content/{key}.prov.txt"):
        continue
    rows = parse_content(f"content/{key}.content.txt")
    hist, gts = parse_prov(f"content/{key}.prov.txt")
    rel = [r for r in rows if REL.search(r["type"] + " " + r["label"] + " " + r["instance"])]
    out.append(dict(era=era, tag=tag, dataset=ds, lfn=lfn, size=int(size), nevents=int(nev),
                    nfiles_in_dataset=int(nfiles), process_history=hist, globaltags=gts,
                    n_products=len(rows), relevant_products=rel))
    md.append(f"\n## {era} {tag}\n\n- dataset: `{ds}`\n- file: `{lfn}` ({nev} events)\n"
              f"- process history: " + " -> ".join(f"{h['process']} {h['release']}" for h in hist) +
              "\n- global tags: " + ", ".join(f"{k} `{v}`" for k, v in gts.items()) +
              f"\n- products in file: {len(rows)}; relevant below: {len(rel)}\n\n"
              "| type | label | instance | process |\n|---|---|---|---|\n" +
              "\n".join(f"| `{r['type']}` | {r['label']} | {r['instance']} | {r['process']} |" for r in rel))
json.dump(out, open("inventory.json", "w"), indent=1)
open("inventory_products.md", "w").write("# Part A: products relevant to muons, tracks, hits, segments, vertices\n"
     "Source: `edmDumpEventContent <file>` and `edmProvDump <file>` (CMSSW_15_0_22), listings in content/.\n" + "\n".join(md) + "\n")
print("wrote inventory.json, inventory_products.md")
