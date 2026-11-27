#!/usr/bin/env python3
"""Per-lumi event counts read from private LLPNanoAOD files, against the file's DBS lumi list and the
per-lumi event counts of the input AOD in DBS. Event identifiers only, no selection.

    python3 lumi_check.py --out OUT --dataset DATASET --aod AOD_DATASET LFN [LFN ...]
Appends records to OUT/lumi_check.json.
"""
import argparse
import collections
import gzip
import json
import os

import uproot

REDIR = "root://cms-xrd-global.cern.ch/"


def load(out, ds):
    index = json.load(open(os.path.join(out, "raw", "index.json")))
    it = [i for i in index if i["dataset"] == ds][0]
    return json.load(gzip.open(os.path.join(out, "raw", it["file"]), "rt"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--aod", required=True)
    ap.add_argument("lfns", nargs="+")
    a = ap.parse_args()
    p = load(a.out, a.dataset)
    r = load(a.out, a.aod)
    idx = {f["lfn"]: i for i, f in enumerate(p["files"])}
    dbs_ls = collections.defaultdict(set)
    for fi, run, ls, n in p["lumis"]:
        dbs_ls[fi].add((run, ls))
    owner = collections.defaultdict(list)  # private (run, ls) -> lfns listing it
    for fi, s in dbs_ls.items():
        for k in s:
            owner[k].append(p["files"][fi]["lfn"])
    aev = collections.Counter()
    for fi, run, ls, n in r["lumis"]:
        aev[(run, ls)] += n or 0
    path = os.path.join(a.out, "lumi_check.json")
    allrec = json.load(open(path)) if os.path.exists(path) else []
    for lfn in a.lfns:
        with uproot.open(REDIR + lfn, timeout=180) as fh:
            ar = fh["Events"].arrays(["run", "luminosityBlock", "event"], library="np")
        cnt = collections.Counter(zip(ar["run"].tolist(), ar["luminosityBlock"].tolist()))
        listed = dbs_ls[idx[lfn]]
        rows = []
        for k in sorted(set(cnt) | listed):
            rows.append({"run": k[0], "ls": k[1], "n_in_file": cnt.get(k, 0), "in_dbs_list": k in listed,
                         "aod_events": aev.get(k), "other_files_listing_ls": [x for x in owner.get(k, []) if x != lfn]})
        rec = {"dataset": a.dataset, "lfn": lfn, "entries": int(len(ar["event"])),
               "dbs_events": p["files"][idx[lfn]]["events"],
               "distinct_events": len(set(zip(ar["run"].tolist(), ar["luminosityBlock"].tolist(), ar["event"].tolist()))),
               "lumis": rows}
        print(json.dumps(rec), flush=True)
        allrec.append(rec)
    json.dump(allrec, open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
