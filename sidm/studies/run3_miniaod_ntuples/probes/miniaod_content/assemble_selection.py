#!/usr/bin/env python3
"""Final file list. 2024 and 2023: the smallest file with >= 2000 events (first selection, any site;
these copied without trouble). 2022 and 2018: files_rest.txt from select_files.sh (US disk sites preferred,
because the first picks were on tape or did not copy). Writes files_selected.txt."""
import json
out = []
for l in open("datasets.txt"):
    era, tag, ds = l.split()
    if era not in ("2024", "2023"):
        continue
    files = {}
    for r in json.load(open(f"das_files_{era}_{tag}.json")):
        for f in r.get("file", []):
            if f.get("name") and f.get("size") and f.get("nevents"):
                files[f["name"]] = (int(f["size"]), int(f["nevents"]))
    s, e, n = sorted((s, e, n) for n, (s, e) in files.items() if e >= 2000)[0]
    out.append(f"{era} {tag} {ds} {n} {s} {e} {len(files)} any")
out += [l.strip() for l in open("files_rest.txt") if l.strip()]
open("files_selected.txt", "w").write("\n".join(out) + "\n")
print("\n".join(" ".join(x.split()[i] for i in (0, 1, 4, 5, 7)) for x in out))
