#!/usr/bin/env python3
"""Which DSAMuon columns carry information and which hold only default values, in the EXO nano made from
central MiniAOD (data, MC) and, as the positive control, in one v2 EXONanoAOD file made from AODSIM by the
same table code (CMSSW_16_0_10). Also lists every EXO-added column that holds a single value.
usage: python3 dsa_defaults.py <cmp_exo_mc.json> <cmp_exo_data.json> <out.csv> tag=file [tag=file ...]
"""
import sys, json, csv
import numpy as np, uproot, awkward as ak
cmp_mc, cmp_data, out = sys.argv[1:4]
files = dict(a.split("=", 1) for a in sys.argv[4:])
added = {**json.load(open(cmp_mc))["exo_added_vs_std"], **json.load(open(cmp_data))["exo_added_vs_std"]}
rows = []
for tag, f in files.items():
    t = uproot.open(f)["Events"]; keys = set(t.keys())
    a = t.arrays(["DSAMuon_trkNumHits", "DSAMuon_nSegments", "DSAMuon_muonMatch1", "DSAMuon_outerEta", "nMuon", "nDSAMuon"])
    h, s, m, o = (ak.flatten(a[k]) for k in ["DSAMuon_trkNumHits", "DSAMuon_nSegments", "DSAMuon_muonMatch1", "DSAMuon_outerEta"])
    n = len(h)
    fr = lambda x: f"{float(np.mean(x)):.4f} +- {float(np.sqrt(np.mean(x) * (1 - np.mean(x)) / n)):.4f}"
    print(f"{tag}: {t.num_entries} events, {n} DSAMuon rows; events with nMuon>0 {float(np.mean(a.nMuon > 0)):.3f}")
    print(f"   frac nSegments>0 {fr(s > 0)}   frac muonMatch1>0 {fr(m > 0)}   frac muonMatch1 in {{0,-1}} {fr((m == 0) | (m == -1))}"
          f"   frac outerEta==-999 {fr(o == -999)}   frac trkNumHits==0 {fr(h == 0)}")
    for c, bl in added.items():
        for b in bl:
            if b not in keys or b.startswith("n"): continue
            x = t[b].array()
            x = ak.to_numpy(ak.flatten(x, axis=None)).astype(float) if x.ndim > 1 else ak.to_numpy(x).astype(float)
            rows.append([tag, c, b, t.num_entries, x.size, len(np.unique(x)) if x.size else 0,
                         float(np.nanmin(x)) if x.size else "", float(np.nanmax(x)) if x.size else ""])
with open(out, "w", newline="") as fo:
    w = csv.writer(fo); w.writerow(["file", "collection", "branch", "events", "entries", "n_distinct_values", "min", "max"]); w.writerows(rows)
by = {}
for r in rows: by.setdefault(r[2], {})[r[0]] = r
print("EXO-added columns with a single value in a MiniAOD-based output (entries, distinct values, value) per file:")
for b, v in sorted(by.items()):
    if any(t != "v2" and v[t][4] > 0 and v[t][5] <= 1 for t in v):
        print("  ", b, {t: (v[t][4], v[t][5], v[t][6]) for t in v})
