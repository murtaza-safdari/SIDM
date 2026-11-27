#!/usr/bin/env python3
"""Event-level check of lumi sections shared by several files of a private LLPNanoAOD dataset.

For the excess components listed in OUT/duplicates.json (examples_excess of each dataset, at most
--max-comp per dataset, at most --max-files files per component) read run, luminosityBlock, event of
every file through the global redirector and count (run, lumi, event) triplets present in more than
one file, and per-file entries. Event identifiers only; no selection is applied.

    python3 dup_confirm.py --out OUT [--max-comp 2] [--max-files 4] [--datasets substr,...]
Writes OUT/dup_confirm.json.
"""
import argparse
import collections
import json
import os

import numpy as np
import uproot

REDIR = "root://cms-xrd-global.cern.ch/"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-comp", type=int, default=2)
    ap.add_argument("--max-files", type=int, default=4)
    ap.add_argument("--datasets", default="")
    a = ap.parse_args()
    dup = json.load(open(os.path.join(a.out, "duplicates.json")))["within_dataset"]
    want = [s for s in a.datasets.split(",") if s]
    res = []
    for ds, d in dup.items():
        if want and not any(s in ds for s in want):
            continue
        for comp in d.get("examples_excess", [])[: a.max_comp]:
            files = comp["files"][: a.max_files]
            seen = collections.Counter()
            per_file = {}
            for lfn in files:
                with uproot.open(REDIR + lfn, timeout=180) as fh:
                    ar = fh["Events"].arrays(["run", "luminosityBlock", "event"], library="np")
                trip = set(zip(ar["run"].tolist(), ar["luminosityBlock"].tolist(), ar["event"].tolist()))
                per_file[lfn] = {"entries": int(len(ar["event"])), "distinct_triplets": len(trip),
                                 "lumis": len(set(zip(ar["run"].tolist(), ar["luminosityBlock"].tolist())))}
                for t in trip:
                    seen[t] += 1
            n_multi = sum(1 for v in seen.values() if v > 1)
            extra = sum(v - 1 for v in seen.values() if v > 1)
            rec = {"dataset": ds, "files": files, "n_files_in_component": comp["n_files"],
                   "dbs_private_events": comp["private_events"], "dbs_aod_events": comp["aod_events"],
                   "per_file": per_file, "distinct_events_read": len(seen),
                   "events_in_2plus_files": n_multi, "extra_copies": extra}
            print(json.dumps(rec), flush=True)
            res.append(rec)
    json.dump(res, open(os.path.join(a.out, "dup_confirm.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
