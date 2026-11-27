#!/usr/bin/env python3
"""G columns of a lean job (DSAMuon_G_*, Muon_gOuter*) against a side-by-side job (DSAMuonMA_G_*, MuonMA_gOuter*) on
their common events (run, lumi, event).

usage: python3 lean_vs_sbs.py <side_by_side.root> <lean.root[,more]>
"""
import sys

import awkward as ak
import numpy as np
import uproot


def main(sbs, lean):
    s = uproot.open(sbs)["Events"]
    cols = sorted(k[len("DSAMuonMA_"):] for k in s.keys() if k.startswith("DSAMuonMA_G_"))
    pf = ["gOuterEta", "gOuterPhi", "gOuterSubdet", "rbOuterEta", "rbOuterPhi"]
    key = ["run", "luminosityBlock", "event"]
    a = s.arrays(key + [f"DSAMuonMA_{c}" for c in cols] + [f"MuonMA_{c}" for c in pf])
    b = uproot.concatenate([f"{p}:Events" for p in lean.split(",")], key + [f"DSAMuon_{c}" for c in cols] + [f"Muon_{c}" for c in pf])
    k = lambda e: list(zip(e.run.to_list(), e.luminosityBlock.to_list(), e.event.to_list()))
    pos = {x: i for i, x in enumerate(k(b))}
    o = np.array([pos.get(x, -1) for x in k(a)])
    a, b = a[o >= 0], b[o[o >= 0]]
    print(f"common events {len(a)}; columns {len(cols)} DSA + {len(pf)} PF")
    bad = []
    for c in cols:
        x, y = ak.flatten(a[f"DSAMuonMA_{c}"]).to_numpy(), ak.flatten(b[f"DSAMuon_{c}"]).to_numpy()
        nd = int(np.sum(x != y)) if len(x) == len(y) else -1
        if nd:
            bad.append((c, nd))
    for c in pf:
        x, y = ak.flatten(a[f"MuonMA_{c}"]).to_numpy(), ak.flatten(b[f"Muon_{c}"]).to_numpy()
        nd = int(np.sum(x != y)) if len(x) == len(y) else -1
        if nd:
            bad.append((c, nd))
    print(f"DSA rows {len(ak.flatten(a.DSAMuonMA_G_nSegments))}; differing columns: {bad if bad else 'none'}")
    return 1 if bad else 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
