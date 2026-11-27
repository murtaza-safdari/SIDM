#!/usr/bin/env python3
"""Run, luminosity-block and event-count inventory of the 2018 LLPNanoAOD data ntuples.

Usage: ntuple_lumis.py BASEURL FILELIST OUT.json [NPROC]
  BASEURL: xrootd directory; FILELIST: file names in it, one per line (xrdfs ls; the numbering has gaps)
Writes {file name: {"n_events": int, "lumis": [[run, lumi], ...]}}; unreadable files get {"error": "..."}.
"""
import json
import sys
from multiprocessing import Pool

import uproot


def one(url):
    try:
        with uproot.open(url, timeout=120) as f:
            lb = f["LuminosityBlocks"].arrays(["run", "luminosityBlock"], library="np")
            return url, {"n_events": int(f["Events"].num_entries),
                         "lumis": sorted({(int(r), int(l)) for r, l in zip(lb["run"], lb["luminosityBlock"])})}
    except Exception as e:  # report, do not stop the inventory
        return url, {"error": f"{type(e).__name__}: {e}"}


def main():
    base, filelist, out = sys.argv[1:4]
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    urls = [f"{base.rstrip('/')}/{n.strip()}" for n in open(filelist) if n.strip()]
    with Pool(nproc) as pool:
        res = dict(pool.imap_unordered(one, urls))
    json.dump({u.rsplit("/", 1)[1]: res[u] for u in urls}, open(out, "w"))
    bad = [u for u in urls if "error" in res[u]]
    print(f"{len(urls)} files, {len(bad)} unreadable, "
          f"{sum(r.get('n_events', 0) for r in res.values())} events")


if __name__ == "__main__":
    main()
