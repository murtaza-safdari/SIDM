#!/usr/bin/env python3
"""Proposed file-level de-duplication of the private LLPNanoAOD datasets, from DBS records only.

For each excess component (see analyze.py) try to drop files so that the kept files hold the same
distinct lumis and exactly the reference AOD event count of those lumis:
  rule A (two CRAB tasks in the component): drop the files of the later task(s);
  rule B (one task): drop the file(s) with the higher output number, keeping one file per lumi set.
Writes OUT/dedup_plan.json: per dataset, the files to drop and the components the rules did not resolve.
    python3 dedup_plan.py OUT
"""
import collections
import gzip
import json
import os
import re
import sys

out = sys.argv[1]
index = json.load(open(os.path.join(out, "raw", "index.json")))
recs = {it["dataset"]: json.load(gzip.open(os.path.join(out, "raw", it["file"]), "rt")) for it in index}


def aod_from_name(ds):
    pd = ds.split("/")[1]
    m = re.search(r"(Run20\d\d[A-Z])-(27Jun2023|PromptReco)[-_](v\d)", ds)
    return f"/{pd}/{m.group(1)}-{m.group(2)}-{m.group(3)}/AOD"


def task(lfn):
    return re.search(r"/(\d{6}_\d{6})/\d{4}/", lfn).group(1)


def onum(lfn):
    return int(re.search(r"output_(\d+)\.root$", lfn).group(1))


plan = {}
for ds, r in recs.items():
    if r["role"] != "private" or r["status"] != "VALID":
        continue
    aev = collections.Counter()
    for fi, run, ls, n in recs[aod_from_name(ds)]["lumis"]:
        aev[(run, ls)] += n or 0
    files = r["files"]
    valid = {i for i, f in enumerate(files) if f["valid"] == 1}
    fls = collections.defaultdict(set)
    lsf = collections.defaultdict(set)
    for fi, run, ls, n in r["lumis"]:
        if fi in valid:
            fls[fi].add((run, ls))
            lsf[(run, ls)].add(fi)
    par = {i: i for i in valid}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for v in lsf.values():
        v = sorted(v)
        for x in v[1:]:
            par[find(x)] = find(v[0])
    comps = collections.defaultdict(list)
    for i in valid:
        comps[find(i)].append(i)
    drop, unresolved, rules = [], [], collections.Counter()
    for fis in comps.values():
        lsu = set().union(*(fls[f] for f in fis))
        ep = sum(files[f]["events"] for f in fis)
        ea = sum(aev.get(k, 0) for k in lsu)
        if ep <= ea or len(fis) < 2:
            continue
        tasks = sorted({task(files[f]["lfn"]) for f in fis})
        if len(tasks) > 1:
            keep = [f for f in fis if task(files[f]["lfn"]) == tasks[0]]
            rule = "A"
        else:
            keep, seen = [], set()
            for f in sorted(fis, key=lambda f: onum(files[f]["lfn"])):
                if not fls[f] <= seen:
                    keep.append(f)
                    seen |= fls[f]
            rule = "B"
        kls = set().union(*(fls[f] for f in keep)) if keep else set()
        kev = sum(files[f]["events"] for f in keep)
        if kls == lsu and kev == ea:
            rules[rule] += 1
            drop += [files[f]["lfn"] for f in fis if f not in keep]
        else:
            unresolved.append({"files": [files[f]["lfn"] for f in fis], "private_events": ep, "aod_events": ea,
                               "kept_events_by_rule": kev, "kept_covers_lumis": kls == lsu})
    if drop or unresolved:
        plan[ds] = {"n_drop": len(drop), "events_dropped": sum(f["events"] for f in files if f["lfn"] in set(drop)),
                    "bytes_dropped": sum(f["bytes"] for f in files if f["lfn"] in set(drop)),
                    "resolved_by_rule": dict(rules), "n_unresolved": len(unresolved),
                    "unresolved": unresolved, "drop": sorted(drop)}
json.dump(plan, open(os.path.join(out, "dedup_plan.json"), "w"), indent=1)
for ds, p in plan.items():
    print(ds, {k: v for k, v in p.items() if k not in ("drop", "unresolved")},
          [(u["private_events"], u["aod_events"], u["kept_events_by_rule"], len(u["files"])) for u in p["unresolved"][:5]])
