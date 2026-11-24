#!/usr/bin/env python3
"""Every branch present in both files equal, events joined on run, lumi, event.

usage: python3 regression.py <reference_nano.root> <new_nano.root>
Prints the branches only in one file and, for floats, the largest absolute difference of differing branches.
Exit 1 if a common branch differs.
"""
import sys

import awkward as ak
import numpy as np
import uproot


def main(ref, new):
    a, b = uproot.open(ref)["Events"], uproot.open(new)["Events"]
    ka, kb = set(a.keys()), set(b.keys())
    key = lambda t: list(zip(*[t[k].array(library="np").tolist() for k in ("run", "luminosityBlock", "event")]))
    pos = {k: i for i, k in enumerate(key(b))}
    order = np.array([pos[k] for k in key(a)])
    bad = []
    for k in sorted(ka & kb):
        x, y = a[k].array(), b[k].array()[order]
        fx = ak.flatten(x, axis=None).to_numpy() if x.ndim > 1 else ak.to_numpy(x)
        fy = ak.flatten(y, axis=None).to_numpy() if y.ndim > 1 else ak.to_numpy(y)
        if len(fx) != len(fy):
            bad.append((k, "structure"))
            continue
        d = (fx != fy) & ~(np.isnan(fx) & np.isnan(fy)) if fx.dtype.kind == "f" else fx != fy
        if d.any():
            bad.append((k, int(d.sum()), float(np.max(np.abs(fx[d] - fy[d]))) if fx.dtype.kind == "f" else None))
    print(f"{len(ka & kb)} common branches, {len(order)} events; only in {new}: {sorted(kb - ka)}; only in {ref}: {sorted(ka - kb)}")
    print(f"differing: {bad if bad else 'none'}")
    return 1 if bad else 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
