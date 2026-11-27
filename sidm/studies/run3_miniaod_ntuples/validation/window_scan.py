#!/usr/bin/env python3
"""Choice of the CSC segment count and of the shared-segment window of definition G, on AOD jobs.

usage: python3 window_scan.py <aod_nano.root> [<aod_nano.root> ...]

For DSA muons passing pt > 10 GeV, |eta| < 2.4 and displacedID it prints
  - agreement of the three hit-pattern CSC counts (and of nDTSegments) with ref_;
  - for a grid of windows: chamber-level confusion of G against the reference (a PF muon chamber counts as shared by
    the reference when it holds an isRef segment) and the decision of "all" from G (counts from the aux table, the
    hit-pattern denominator, the propagated outer directions) against ref_, per file and summed.
"""
import itertools
import sys

import numpy as np

from g_lib import Sample, table_2x2

GRID_DT_X = [0.5, 1, 2, 3, 5, 10]
GRID_DT_Y = [1, 2, 3, 5, 10]
GRID_CSC_X = [0.5, 1, 2, 3, 5, 10]
GRID_CSC_Y = [1, 2, 3, 5, 10]


def main(paths):
    samples = [Sample(p) for p in paths]
    print("CSC segment count against ref_nCSCSegments (selected DSA muons)")
    for s in samples:
        ref_dt, ref_csc = s.col("ref_nDTSegments")[s.sel], s.col("ref_nCSCSegments")[s.sel]
        print(f"  {s.path}: N={s.sel.sum()}  nDTSegments == DT stations: {np.mean(s.col('G_nDTSegments')[s.sel] == ref_dt):.2%}")
        for c in ("G_nCSCStations", "G_nCSCStationRings", "G_nCSCCeil6"):
            v = s.col(c)[s.sel]
            print(f"    {c:20s} equal {np.mean(v == ref_csc):7.2%}  lower {np.mean(v < ref_csc):6.2%}  higher {np.mean(v > ref_csc):6.2%}")
    refs = [s.decision_ref()[s.sel] for s in samples]
    print("\nwindow (dtX dtY cscX cscY, cm): decision of 'all' from G against ref_, per file and total; nSegments from"
          " DT stations + CSC count")
    for csc_count in ("G_nCSCStations", "G_nCSCStationRings", "G_nCSCCeil6"):
        nsegs = [s.col("G_nDTSegments") + s.col(csc_count) for s in samples]
        print(f"--- CSC count {csc_count}")
        best = []
        for w in itertools.product(GRID_DT_X, GRID_DT_Y, GRID_CSC_X, GRID_CSC_Y):
            dis = []
            for s, ref, nseg in zip(samples, refs, nsegs):
                dec = s.decision_g(counts=s.counts_from_aux(w), nseg=nseg)[s.sel]
                dis.append(int(np.sum(dec != ref)))
            best.append((sum(dis), w, dis))
        best.sort(key=lambda b: (b[0], -sum(b[1])))
        for tot, w, dis in best[:8]:
            print(f"  window {w}: disagreements {dis} total {tot}")
        worst = max(b[0] for b in best)
        print(f"  (grid range of total disagreements: {best[0][0]} .. {worst})")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
