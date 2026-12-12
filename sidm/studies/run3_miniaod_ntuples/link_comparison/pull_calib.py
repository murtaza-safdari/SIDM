#!/usr/bin/env python
"""W-cms pull calibration on Z -> mumu duplicates (control_samples.py segment tables, 81 < m < 101 GeV, opposite charge).

Segments: the probe PF muon's segment matches against the propagated probe DSA track, live (hit station, propagation
ok), with an x measurement, passing our windows (|dx| < 3 s, |dy| < 5 s where measured: passWnoyY). Width = 1.4826 x the
median absolute deviation of pullX = dx / sqrt(segXErr^2 + trkXErr^2). Calibration factor c per (subdetector, station):
the value for which the width of dx / sqrt(segXErr^2 + (c trkXErr)^2) on simulation is 1 (bisection on c in [0, 20]; the
width falls monotonically with c). Where the width with the segment error alone (c = 0) is already below 1, no c reaches
1: c = 0 is used and the table says so.

usage: python -I pull_calib.py OUT.json ANA_DIR [ANA_DIR ...] > widths.md
"""
import glob, json, os, sys

import numpy as np, pandas as pd

PT = [10, 20, 30, 45, 60, np.inf]


def width(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def load(d, pat):
    return pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(os.path.join(d, pat)))], ignore_index=True)


def sel(s):
    s = s[(s.mass > 81) & (s.mass < 101) & (s.hitStation > 0) & (s.propOk > 0) & (s.passWnoyY > 0)]
    return s[(s.subdet == 2) | (s.hasPhi > 0)]


def main():
    out, dirs = sys.argv[1], sys.argv[2:]
    D = sel(pd.concat([load(d, "Data_*_zseg.parquet") for d in dirs], ignore_index=True))
    S = sel(pd.concat([load(d, "DY_*_zseg.parquet") for d in dirs], ignore_index=True))
    cal = {}
    print("| subdet | station | segments data / sim | pull width data | pull width sim | sim width, segment error alone | c (sim width 1) | width data after c |")
    print("|---|---|---|---|---|---|---|---|")
    for sub in (1, 2):
        for st in (1, 2, 3, 4):
            a, b = D[(D.subdet == sub) & (D.station == st)], S[(S.subdet == sub) & (S.station == st)]
            tx = lambda x: np.where(x.trkXErr > 0, x.trkXErr, 0.0)
            f = lambda x, c: x.dx / np.sqrt(x.segXErr ** 2 + (c * tx(x)) ** 2)
            w0 = width(f(b, 0.0))
            if w0 <= 1:
                c = 0.0
            else:
                lo, hi = 0.0, 20.0
                for _ in range(60):
                    mid = 0.5 * (lo + hi)
                    lo, hi = (mid, hi) if width(f(b, mid)) > 1 else (lo, mid)
                c = 0.5 * (lo + hi)
            cal[f"{sub}_{st}"] = c
            print(f"| {'DT' if sub == 1 else 'CSC'} | {st} | {len(a):,} / {len(b):,} | {width(a.pullX):.3f} | {width(b.pullX):.3f} | {w0:.3f} | {c:.4f}{' (no c reaches 1)' if c == 0 else ''} | {width(f(a, c)):.3f} |")
    print()
    print("By DSA pT (all stations): | pT bin | width data | width sim |")
    print("|---|---|---|")
    for lo_, hi_ in zip(PT[:-1], PT[1:]):
        a, b = D[(D.dsa_pt >= lo_) & (D.dsa_pt < hi_)], S[(S.dsa_pt >= lo_) & (S.dsa_pt < hi_)]
        print(f"| {lo_:g}-{hi_:g} | {width(a.pullX):.3f} | {width(b.pullX):.3f} |")
    json.dump(cal, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
