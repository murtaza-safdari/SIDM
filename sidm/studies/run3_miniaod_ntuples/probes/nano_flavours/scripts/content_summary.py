#!/usr/bin/env python3
"""Per-column content summary of selected collections of a NanoAOD file: is a surviving table filled?
For each collection X: events, mean nX, and per column: entries, fraction non-zero, min, mean, max.
usage: python3 content_summary.py <file> <out.csv> <collection> [<collection> ...]
"""
import sys, csv
import numpy as np, uproot, awkward as ak
f = uproot.open(sys.argv[1])["Events"]
keys = set(f.keys())
rows = []
for c in sys.argv[3:]:
    cols = sorted(k for k in keys if k.startswith(c + "_"))
    cnt = f"n{c}"
    nmean = float(np.mean(f[cnt].array(library="np"))) if cnt in keys else float("nan")
    for k in cols:
        arr = f[k].array()
        flat = ak.to_numpy(ak.flatten(arr, axis=None)).astype(float) if arr.ndim > 1 else ak.to_numpy(arr).astype(float)
        n = flat.size
        rows.append([c, k, f.num_entries, round(nmean, 3), n,
                     round(float(np.mean(flat != 0)), 4) if n else "",
                     float(np.min(flat)) if n else "", round(float(np.mean(flat)), 4) if n else "", float(np.max(flat)) if n else ""])
with open(sys.argv[2], "w", newline="") as fo:
    w = csv.writer(fo)
    w.writerow(["collection", "branch", "events", "mean_count", "entries", "frac_nonzero", "min", "mean", "max"])
    w.writerows(rows)
print(f"{sys.argv[1]}: {len(rows)} columns summarised")
