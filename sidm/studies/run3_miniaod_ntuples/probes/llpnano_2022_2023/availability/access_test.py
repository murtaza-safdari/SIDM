#!/usr/bin/env python3
"""Read access test of the private LLPNanoAOD data through the global xrootd redirector.

For each VALID private dataset in OUT/raw (role private): the first, middle and last valid file of the
LFN-sorted list: time uproot.open + reading the branch 'run' of tree Events (all entries) through
root://cms-xrd-global.cern.ch/ . One process, files done one after the other.

    python3 access_test.py --out OUT [--timeout 120]
Writes OUT/access_uproot.json.
"""
import argparse
import gzip
import json
import os
import time
import traceback

import uproot

REDIR = "root://cms-xrd-global.cern.ch/"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--timeout", type=float, default=120)
    a = ap.parse_args()
    index = json.load(open(os.path.join(a.out, "raw", "index.json")))
    res = []
    for it in index:
        if it["role"] != "private":
            continue
        with gzip.open(os.path.join(a.out, "raw", it["file"]), "rt") as f:
            r = json.load(f)
        if r["status"] != "VALID":
            continue
        site = {b["block_name"]: b["origin_site_name"] for b in r["blocks"]}
        files = sorted((f for f in r["files"] if f["valid"] == 1), key=lambda f: f["lfn"])
        picks = [files[0], files[len(files) // 2], files[-1]]
        for pos, f in zip(("first", "middle", "last"), picks):
            rec = {"dataset": it["dataset"], "pos": pos, "lfn": f["lfn"], "origin_site": site.get(f["block"]),
                   "dbs_events": f["events"], "bytes": f["bytes"]}
            t0 = time.time()
            try:
                fh = uproot.open(REDIR + f["lfn"], timeout=a.timeout)
                t1 = time.time()
                t = fh["Events"]
                arr = t["run"].array(library="np")
                t2 = time.time()
                rec.update({"ok": True, "t_open_s": round(t1 - t0, 2), "t_read_run_s": round(t2 - t1, 2),
                            "entries": int(t.num_entries), "n_run_values": int(len(arr)),
                            "entries_match_dbs": int(t.num_entries) == f["events"]})
                fh.close()
            except Exception as e:  # noqa: BLE001
                rec.update({"ok": False, "t_fail_s": round(time.time() - t0, 2),
                            "error": f"{type(e).__name__}: {str(e)[:300]}"})
            print(json.dumps(rec), flush=True)
            res.append(rec)
    json.dump(res, open(os.path.join(a.out, "access_uproot.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
