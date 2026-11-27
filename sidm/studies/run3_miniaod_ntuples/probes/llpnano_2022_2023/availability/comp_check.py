#!/usr/bin/env python3
"""Component check of one private dataset against one reference dataset (any tier), from fetch_dbs dumps.
Valid private files linked by shared (run, lumi); per component private events vs the reference per-lumi
event counts of the distinct lumis it holds.
    python3 comp_check.py PRIVATE_DUMP.json.gz REFERENCE_DUMP.json.gz
"""
import collections
import gzip
import json
import sys

p = json.load(gzip.open(sys.argv[1], "rt"))
r = json.load(gzip.open(sys.argv[2], "rt"))
aev = collections.Counter()
for fi, run, ls, n in r["lumis"]:
    aev[(run, ls)] += n or 0
valid = {i for i, f in enumerate(p["files"]) if f["valid"] == 1}
ls_files = collections.defaultdict(set)
for fi, run, ls, n in p["lumis"]:
    if fi in valid:
        ls_files[(run, ls)].add(fi)
par = {i: i for i in valid}


def find(x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


for v in ls_files.values():
    v = sorted(v)
    for x in v[1:]:
        par[find(x)] = find(v[0])
comps = collections.defaultdict(list)
for i in valid:
    comps[find(i)].append(i)
fls = collections.defaultdict(set)
for k, v in ls_files.items():
    for fi in v:
        fls[fi].add(k)
st = collections.Counter()
exc = dfc = 0
for fis in comps.values():
    lsu = set().union(*(fls[f] for f in fis))
    ep = sum(p["files"][f]["events"] for f in fis)
    ea = sum(aev.get(k, 0) for k in lsu)
    if ep == ea:
        st["exact"] += 1
    elif ep > ea:
        st["excess"] += 1
        exc += ep - ea
    else:
        st["deficit"] += 1
        dfc += ea - ep
absent = set(aev) - set(ls_files)
print(json.dumps({"private": p["dataset"], "reference": r["dataset"], "components": dict(st),
                  "excess_events": exc, "deficit_events": dfc,
                  "private_events": sum(p["files"][i]["events"] for i in valid),
                  "reference_events_per_lumi_sum": sum(aev.values()),
                  "reference_ls_absent_from_private": len(absent),
                  "reference_events_in_absent_ls": sum(aev[k] for k in absent),
                  "private_ls_not_in_reference": sum(1 for k in ls_files if k not in aev)}))
