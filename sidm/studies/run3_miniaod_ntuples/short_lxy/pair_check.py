#!/usr/bin/env python
"""Bookkeeping of the selected points: every job of a point must have its EXONanoAOD (reference) and its SIDMNANO
(our ntuple) with the same events: equal counts, no (run, lumi, event) key repeated on either side, none on one side
only. A job that fails is dropped and listed with the reason; the others are written as the job list of the
comparison.

usage: python pair_check.py ERA [--points points_<ERA>.txt] [--out jobs_<ERA>.txt]
Output lines: NAME LABEL j000 j001 ...; dropped jobs go to dropped_<ERA>.txt (NAME JOB REASON).
"""
import argparse
import os
import sys

import numpy as np
import uproot

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid


def keys(f):
    a = uproot.open(f)["Events"].arrays(["run", "luminosityBlock", "event"], library="np")
    return np.rec.fromarrays([a["run"].astype(np.int64), a["luminosityBlock"].astype(np.int64), a["event"].astype(np.int64)],
                             names="run,lumi,event")


def check(era, name, j):
    try:
        kr, ks = keys(grid.url(era, name, j, "ref")), keys(grid.url(era, name, j, "sidm"))
    except Exception as e:  # unreadable file
        return f"unreadable: {e}".replace("\n", " "), 0
    if len(kr) != len(ks):
        return f"events differ: reference {len(kr)}, ours {len(ks)}", len(kr)
    for side, k in (("reference", kr), ("ours", ks)):
        if len(np.unique(k)) != len(k):
            return f"repeated keys in {side}: {len(k) - len(np.unique(k))}", len(kr)
    if len(np.setxor1d(kr, ks)) != 0:
        return f"keys on one side only: {len(np.setdiff1d(kr, ks))} reference, {len(np.setdiff1d(ks, kr))} ours", len(kr)
    return None, len(kr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("era")
    ap.add_argument("--points")
    ap.add_argument("--out")
    a = ap.parse_args()
    pts = [l.split() for l in open(a.points or f"points_{a.era}.txt") if l.strip()]
    out, dropped, nev, njobs = [], [], 0, 0
    for name, label, _ in pts:
        tiers = grid.jobs(a.era, name)
        ok = []
        for j in sorted(tiers):
            miss = {"ref", "sidm"} - tiers[j]
            if miss:
                dropped.append(f"{name} {j} missing tier {','.join(sorted(miss))}")
                continue
            why, n = check(a.era, name, j)
            if why:
                dropped.append(f"{name} {j} {why}")
                continue
            ok.append(j)
            nev += n
        njobs += len(tiers)
        out.append(f"{name} {label} {' '.join(ok)}")
        print(f"{name} {label}: {len(ok)} of {len(tiers)} jobs paired", flush=True)
    open(a.out or f"jobs_{a.era}.txt", "w").write("\n".join(out) + "\n")
    open(f"dropped_{a.era}.txt", "w").write("".join(d + "\n" for d in dropped))
    print(f"points {len(pts)}, jobs found {njobs}, paired {njobs - len(dropped)}, dropped {len(dropped)}, events paired {nev}")
    for d in dropped:
        print("DROPPED", d)


if __name__ == "__main__":
    main()
