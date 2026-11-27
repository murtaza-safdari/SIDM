#!/usr/bin/env python
"""Compare two processor outputs (run_proc_alias.py) histogram by histogram.

usage: PYTHONPATH=<pkg> python cmp_coffea.py A.coffea B.coffea

Prints, for every histogram that differs, the summed content of A and B per channel and the summed absolute
bin difference (flow bins included), then one line with the number of identical histograms.
Simulation only (run_proc_alias.py refuses data paths).
"""
import sys

import numpy as np
from coffea import util

a, b = (util.load(f) for f in sys.argv[1:3])
(sa, oa), = a.items()
(sb, ob), = b.items()
ha, hb = oa["hists"], ob["hists"]
names = sorted(set(ha) | set(hb))
nsame = ndiff = 0
for n in names:
    if n not in ha or n not in hb:
        side = "A" if n in ha else "B"
        print(f"{n:55s} only in {side}")
        ndiff += 1
        continue
    va, vb = ha[n].values(flow=True), hb[n].values(flow=True)
    if va.shape != vb.shape:
        print(f"{n:55s} shapes differ {va.shape} {vb.shape}")
        ndiff += 1
        continue
    d = float(np.abs(va - vb).sum())
    if d == 0:
        nsame += 1
        continue
    ndiff += 1
    # axis 0 is the channel axis (plus its two flow bins)
    per = []
    for i in range(va.shape[0]):
        da = float(np.abs(va[i] - vb[i]).sum())
        if da:
            per.append(f"ch[{i}]: {float(va[i].sum()):.6g} vs {float(vb[i].sum()):.6g} (|diff| {da:.4g})")
    print(f"{n:55s} " + " ; ".join(per))
tot = sum(float(ha[n].values(flow=True).sum()) for n in names if n in ha)
print(f"histograms: {len(names)}, identical {nsame}, different {ndiff}; summed content of A {tot:.6g}")
