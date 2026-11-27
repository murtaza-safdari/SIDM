#!/usr/bin/env python3
"""Class S closure of definition G: G against ex_ (the hits stored with the displaced PAT muon), in any job that ran
our DSA table, including MiniAOD-only jobs on data.

usage: python3 closure.py <nano.root[,more]> [--lean] [--label=NAME]
  --lean: the lean configuration (our columns are extensions of DSAMuon and Muon); otherwise DSAMuonMA / MuonMA.

For class-S DSA muons passing pt > 10 GeV, |eta| < 2.4 and displacedID it prints the agreement of the G segment counts
and shared-segment counts with ex_, the outer directions, and the decision of "all" from G against the one from ex_
(ex_ counts, ex_nSegments, the direction stored in the extra; the PF muons' rebuilt directions on both sides, since a
PF muon's stored extra is not the global track's).
"""
import sys

import numpy as np

from g_lib import ETA_REGIONS, PT_EDGES, Sample, table_2x2


def main(path, lean, label):
    s = Sample(path, dsa="DSAMuon", mu="Muon") if lean else Sample(path)
    m = s.sel & (s.cls == 1)
    print(f"=== {label}: {path}")
    print(f"events {len(s.ev)}, DSA muons {s.n}, selected {int(s.sel.sum())}, selected class S {int(m.sum())}"
          f" ({m.sum() / max(s.sel.sum(), 1):.2%}); class T {int(np.sum(s.sel & (s.cls == 2)))}, N {int(np.sum(s.sel & (s.cls == 0)))}")
    if not m.any():
        return 0
    for c in ("nDTSegments", "nCSCSegments", "nSegments"):
        g, e = s.col(f"G_{c}")[m], s.col(f"ex_{c}")[m]
        print(f"  {c:14s} G == ex_ {np.mean(g == e):7.2%}  G < ex_ {np.mean(g < e):6.2%}  G > ex_ {np.mean(g > e):6.2%}")
    cg, ce = s.counts_from_columns("G_")[m], s.counts_from_columns("ex_")[m]
    slots = ce >= 0
    print(f"  shared segments per (DSA, PF muon) pair: {int(slots.sum())} pairs, G == ex_ {np.mean(cg[slots] == ce[slots]):.2%},"
          f" G > ex_ {np.mean(cg[slots] > ce[slots]):.2%}, G < ex_ {np.mean(cg[slots] < ce[slots]):.2%}")
    print(f"  muonMatch1 equal {np.mean(s.col('G_muonMatch1')[m] == s.col('ex_muonMatch1')[m]):.2%},"
          f" muonMatch1idx equal {np.mean(s.col('G_muonMatch1idx')[m] == s.col('ex_muonMatch1idx')[m]):.2%}")
    de = s.col("G_outerEta")[m] - s.col("ex_outerEta")[m]
    dp = (s.col("G_outerPhi")[m] - s.col("ex_outerPhi")[m] + np.pi) % (2 * np.pi) - np.pi
    print(f"  outer direction G - ex_: |deta| q50/q90/q99 {np.quantile(abs(de), [0.5, 0.9, 0.99]).round(4).tolist()},"
          f" |dphi| q50/q90/q99 {np.quantile(abs(dp), [0.5, 0.9, 0.99]).round(4).tolist()}")
    pf = (s.ev[f"{s.mu}_gOuterEta"], s.ev[f"{s.mu}_gOuterPhi"])
    dec_ex = s.decision(s.counts_from_columns("ex_"), s.col("ex_nSegments"), (s.col("ex_outerEta"), s.col("ex_outerPhi")), pf)
    dec_g = s.decision_g()
    print('  decision of "all", rows ex_, columns G:')
    print(f"    {'class S':<22s} {table_2x2(dec_ex[m], dec_g[m])}")
    for i in range(len(PT_EDGES) - 1):
        mm = m & (s.pt >= PT_EDGES[i]) & (s.pt < PT_EDGES[i + 1])
        if mm.any():
            print(f"    {'pt %g-%g' % (PT_EDGES[i], PT_EDGES[i + 1]):<22s} {table_2x2(dec_ex[mm], dec_g[mm])}")
    for name, lo, hi in ETA_REGIONS:
        mm = m & (np.abs(s.eta) >= lo) & (np.abs(s.eta) < hi)
        if mm.any():
            print(f"    {'|eta| ' + name:<22s} {table_2x2(dec_ex[mm], dec_g[mm])}")
    return 0


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    label = next((x.split("=", 1)[1] for x in sys.argv[1:] if x.startswith("--label=")), "sample")
    if len(args) != 1:
        sys.exit(__doc__)
    sys.exit(main(args[0], "--lean" in sys.argv, label))
