#!/usr/bin/env python3
"""Map ntuple files to the MiniAOD files holding their luminosity blocks and pick a same-event sample.

Usage: pick_sample.py NTUPLE_LUMIS.json MINI_FILELUMIS_DIR OUTDIR [NTUPLE_FILE ...]
  NTUPLE_LUMIS.json: from ntuple_lumis.py
  MINI_FILELUMIS_DIR: one `dasgoclient -query="lumi file=F" -json` output per MiniAOD file
  NTUPLE_FILE ...: the sample; without them, the three ntuple files covered by the fewest MiniAOD files
Writes OUTDIR/selected.txt (NTUPLE and MINI lines) and OUTDIR/lumis_selected.json (input of mini_dump.py).
"""
import collections
import glob
import json
import os
import sys


def main():
    nt_json, mini_dir, outdir, chosen = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
    lumi_files, lumi_events = collections.defaultdict(set), collections.Counter()
    for fn in glob.glob(os.path.join(mini_dir, "*.json")):
        for rec in json.load(open(fn)):
            for x in rec["lumi"]:
                k = (x["run_number"], x["number"])
                lumi_files[k].add(x["file"])
                lumi_events[k] += x["event_count"]
    nt = json.load(open(nt_json))
    nt_lumis = collections.Counter(tuple(x) for v in nt.values() for x in v["lumis"])
    print(f"MiniAOD: {len(lumi_files)} lumis, {sum(lumi_events.values())} events, "
          f"{sum(len(v) > 1 for v in lumi_files.values())} lumis split over files")
    print(f"ntuples: {len(nt)} files, {len(nt_lumis)} lumis, {sum(v['n_events'] for v in nt.values())} events; "
          f"lumis in >1 ntuple file {sum(c > 1 for c in nt_lumis.values())}; "
          f"not in MiniAOD {sum(k not in lumi_files for k in nt_lumis)}")
    absent = [k for k in lumi_files if k not in nt_lumis]
    print(f"MiniAOD lumis absent from the ntuples: {len(absent)} ({sum(lumi_events[k] for k in absent)} events)")
    for v in nt.values():
        v["mini"] = sorted({f for x in v["lumis"] for f in lumi_files[tuple(x)]})
        v["mini_events"] = sum(lumi_events[tuple(x)] for x in v["lumis"])
    print(f"ntuple files whose event count differs from the MiniAOD count of their lumis: "
          f"{sum(v['n_events'] != v['mini_events'] for v in nt.values())}")
    if not chosen:
        by_mini = collections.defaultdict(set)
        for f, v in nt.items():
            for m in v["mini"]:
                by_mini[m].add(f)
        best = None
        for a in nt:
            near = set().union(*(by_mini[m] for m in nt[a]["mini"]))
            for b in near:
                for c in near | set().union(*(by_mini[m] for m in nt[b]["mini"])):
                    if not a < b < c:
                        continue
                    trio = (a, b, c)
                    cover = set().union(*(nt[f]["mini"] for f in trio))
                    key = (len(cover), -sum(nt[f]["n_events"] for f in trio))
                    if best is None or key < best[0]:
                        best = (key, trio)
        chosen = list(best[1])
    minis = sorted({m for f in chosen for m in nt[f]["mini"]})
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "selected.txt"), "w") as out:
        for f in chosen:
            v = nt[f]
            runs = sorted({r for r, _ in v["lumis"]})
            ranges = {r: [min(l for rr, l in v["lumis"] if rr == r), max(l for rr, l in v["lumis"] if rr == r)]
                      for r in runs}
            out.write(f"NTUPLE {f} {v['n_events']} events {len(v['lumis'])} lumis {ranges}\n")
        for m in minis:
            out.write(f"MINI {m}\n")
    json.dump(sorted(x for f in chosen for x in nt[f]["lumis"]), open(os.path.join(outdir, "lumis_selected.json"), "w"))
    print(open(os.path.join(outdir, "selected.txt")).read(), end="")


if __name__ == "__main__":
    main()
