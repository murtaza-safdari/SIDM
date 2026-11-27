#!/usr/bin/env python3
"""G5: trigger-bit fractions (technical quantity) in an unfiltered NANO output, and consistency with the filtered jobs.

usage (sidm_venv, from G5/): python3 scripts/trigfrac.py <std_job> [<trigC_job> <trigD_job>]
Fraction of events with the OR of the four analysis paths (C) and with any HLT_DoubleL2Mu* path (D), from the HLT_*
branches of out/<std_job>.root; compared with the written/processed counts of the filtered jobs.
"""
import json
import sys

import numpy as np
import uproot

G5 = "/uscms_data/d3/murtazas/miniaod_probe/G5"
C = ["HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed", "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4",
     "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4"]
std = sys.argv[1]
with uproot.open(f"{G5}/out/{std}.root") as f:
    ev = f["Events"]
    keys = ev.keys()
    dl2 = sorted(k for k in keys if k.startswith("HLT_DoubleL2Mu"))
    a = ev.arrays(dl2, library="np")
    n = ev.num_entries
missing = [p for p in C if p not in dl2]
orc = np.zeros(n, bool)
for p in C:
    if p in a:
        orc |= a[p]
ord_ = np.zeros(n, bool)
for p in dl2:
    ord_ |= a[p]
res = {"job": std, "n": n, "paths_DoubleL2Mu": dl2, "missing_C": missing, "n_C": int(orc.sum()), "n_D": int(ord_.sum()),
       "frac_C": float(orc.mean()), "frac_D": float(ord_.mean()),
       "per_path": {p: int(a[p].sum()) for p in dl2}}
for j in sys.argv[2:]:
    s = json.load(open(f"{G5}/results/summary_{j}.json"))
    res[f"{j}_written_over_processed"] = [s["n_out"], s["NumberEvents"]]
json.dump(res, open(f"{G5}/results/trigfrac_{std}.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "per_path"}))
print("per path:", res["per_path"])
