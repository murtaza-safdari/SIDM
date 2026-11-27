#!/usr/bin/env python3
"""Every branch of Events in two NANO outputs, compared on their common events (run, lumi, event). Read only.

usage: own_nanodiff.py LABEL A[,A2,...] B[,B2,...]
"""
import sys
from collections import defaultdict

import awkward as ak
import numpy as np
import uproot

K = ["run", "luminosityBlock", "event"]


def differ(xa, xb):
    """('structure'|'dtype'|None, n differing values, n values, largest |a-b|)"""
    if (xa.ndim > 1) != (xb.ndim > 1):
        return "structure", -1, -1, np.nan
    if xa.ndim > 1:
        if not bool(ak.all(ak.num(xa) == ak.num(xb))):
            return "structure", -1, -1, np.nan
        xa, xb = ak.flatten(xa), ak.flatten(xb)
    fa, fb = ak.to_numpy(xa), ak.to_numpy(xb)
    kind = None if fa.dtype == fb.dtype else "dtype"
    if fa.dtype.kind == "f" or fb.dtype.kind == "f":
        d = ~((fa == fb) | (np.isnan(fa) & np.isnan(fb)))
        m = float(np.nanmax(np.abs(fa[d].astype(float) - fb[d].astype(float)))) if d.any() else 0.0
    else:
        d = fa != fb
        m = float(np.max(np.abs(fa[d].astype(float) - fb[d].astype(float)))) if d.any() else 0.0
    return kind, int(d.sum()), int(d.size), m


def selftest():
    a = ak.Array([[1.0, np.nan], [], [3.0]])
    assert differ(a, ak.Array([[1.0, np.nan], [], [3.0]]))[1] == 0
    assert differ(a, ak.Array([[1.0, np.nan], [], [3.0000001]]))[1] == 1
    assert differ(a, ak.Array([[1.0, 2.0], [], [3.0]]))[1] == 1
    assert differ(a, ak.Array([[1.0], [np.nan], [3.0]]))[0] == "structure"
    assert differ(ak.Array([1, 2, 3]), ak.Array([1, 2, 4]))[1] == 1
    assert differ(ak.Array([True, False]), ak.Array([True, True]))[1] == 1


def main(label, sa, sb):
    selftest()
    ta = [uproot.open(p)["Events"] for p in sa.split(",")]
    tb = [uproot.open(p)["Events"] for p in sb.split(",")]
    ka = [list(map(tuple, np.stack([t[k].array(library="np").astype(np.int64) for k in K], axis=1).tolist())) for t in ta]
    kb = [list(map(tuple, np.stack([t[k].array(library="np").astype(np.int64) for k in K], axis=1).tolist())) for t in tb]
    fa = [k for ks in ka for k in ks]
    fb = [k for ks in kb for k in ks]
    assert len(set(fa)) == len(fa), "duplicate events in A"
    assert len(set(fb)) == len(fb), "duplicate events in B"
    where = {k: (i, j) for i, ks in enumerate(kb) for j, k in enumerate(ks)}
    hit = [where.get(k) for k in fa]
    has = np.array([h is not None for h in hit])
    rng = {}
    for h in hit:
        if h is not None:
            lo, hi = rng.get(h[0], (h[1], h[1]))
            rng[h[0]] = (min(lo, h[1]), max(hi, h[1]))
    off, o = {}, 0
    for i in sorted(rng):
        off[i] = o
        o += rng[i][1] - rng[i][0] + 1
    order = np.array([off[h[0]] + h[1] - rng[h[0]][0] for h in hit if h is not None], dtype=np.int64)
    print(f"== {label}: events A {len(fa)}, B {len(fb)}, common {int(has.sum())}; B entries read {o}")
    na = [set(t.keys()) for t in ta]
    nb = [set(t.keys()) for t in tb]
    assert all(s == na[0] for s in na), "A files have different branch sets"
    assert all(s == nb[0] for s in nb), "B files have different branch sets"
    only_a, only_b = sorted(na[0] - nb[0]), sorted(nb[0] - na[0])
    names = sorted((na[0] & nb[0]) - set(K))
    print(f"branches: A {len(na[0])}, B {len(nb[0])}, common (without the three keys) {len(names)}, only A {len(only_a)}, only B {len(only_b)}")
    pre = lambda n: n.split("_")[0] if "_" in n else n
    for tag, lst in (("only A", only_a), ("only B", only_b)):
        g = defaultdict(int)
        for n in lst:
            g[pre(n)] += 1
        if lst:
            print(f"  {tag} by prefix: " + ", ".join(f"{p} {c}" for p, c in sorted(g.items())))
    unequal, nval = [], 0
    for c0 in range(0, len(names), 150):
        chunk = names[c0:c0 + 150]
        A = [t.arrays(chunk, how=dict) for t in ta]
        B = {i: tb[i].arrays(chunk, entry_start=rng[i][0], entry_stop=rng[i][1] + 1, how=dict) for i in sorted(rng)}
        for n in chunk:
            xa = ak.concatenate([x[n] for x in A])[has]
            xb = ak.concatenate([B[i][n] for i in sorted(rng)])[order]
            kind, nd, nv, m = differ(xa, xb)
            nval += max(nv, 0)
            if kind or nd:
                unequal.append((n, kind or "values", nd, nv, m))
    print(f"compared {len(names)} branches, {nval} values: equal {len(names) - len(unequal)}, unequal {len(unequal)}")
    g = defaultdict(int)
    for u in unequal:
        g[pre(u[0])] += 1
    if unequal:
        print("  unequal by prefix: " + ", ".join(f"{p} {c}" for p, c in sorted(g.items())))
    for n, kind, nd, nv, m in unequal:
        print(f"  {n}: {kind}, differing {nd} of {nv}, largest |a-b| {m:.4g}")
    mu = [n for n in names if n.startswith("Muon_")]
    print(f"Muon_ branches in common {len(mu)}, unequal {sum(1 for u in unequal if u[0].startswith('Muon_'))}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
