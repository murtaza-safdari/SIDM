#!/usr/bin/env python3
"""Golden lumi sections absent from the reference central AOD lumi lists of the trigger PD, by run,
and whether those runs appear in any reference AOD at all.
    python3 notref.py OUT GOLDEN22 GOLDEN23
"""
import collections
import gzip
import json
import os
import sys

out, g22p, g23p = sys.argv[1:4]
index = json.load(open(os.path.join(out, "raw", "index.json")))
ref = collections.defaultdict(set)
for it in index:
    if it["role"] != "ref":
        continue
    r = json.load(gzip.open(os.path.join(out, "raw", it["file"]), "rt"))
    pd = it["dataset"].split("/")[1]
    for fi, run, ls, n in r["lumis"]:
        ref[pd].add((run, ls))


def load(p):
    g = json.load(open(p))
    return {(int(r), l) for r, rr in g.items() for a, b in rr for l in range(a, b + 1)}


g22, g23 = load(g22p), load(g23p)
res = {}
for label, gs, pds in (("2022", g22, None), ("2023", g23, ("Muon0", "Muon1"))):
    for pd in (pds or ("DoubleMuon", "Muon")):
        if label == "2022":
            sel = {k for k in gs if (k[0] <= 356386) == (pd == "DoubleMuon")}
        else:
            sel = gs
        miss = sorted(k for k in sel if k not in ref[pd])
        runs_in_ref = {k[0] for k in ref[pd]}
        byrun = collections.Counter(k[0] for k in miss)
        res[f"{label}_{pd}"] = {"n": len(miss), "by_run": {str(r): {"n_ls": n, "run_in_ref": r in runs_in_ref,
                                                                     "golden_ls_of_run": sum(1 for k in sel if k[0] == r)}
                                                            for r, n in sorted(byrun.items())}}
json.dump(res, open(os.path.join(out, "golden_not_in_reference.json"), "w"), indent=1)
for k, v in res.items():
    print(k, v["n"], "runs:", len(v["by_run"]),
          "runs absent from ref:", sum(1 for x in v["by_run"].values() if not x["run_in_ref"]),
          [(r, x["n_ls"], x["golden_ls_of_run"]) for r, x in list(v["by_run"].items())[:12]])
