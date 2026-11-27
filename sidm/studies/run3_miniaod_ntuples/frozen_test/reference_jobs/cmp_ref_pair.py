#!/usr/bin/env python3
"""Information (D1 addendum 15:48): the condor output and the local output of the same reference job, compared.
usage: python -I cmp_ref_pair.py NAME [NAME ...]     (aodref/out/NAME.root against aodref/out_local/NAME.root)
 1. events and their order;
 2. every branch of Events: identical or not (jagged structure and values; NaN equal to NaN), names of those that differ;
 3. the reference decision of cut "all" through the frozen g_vs_ref.load / decide, called unchanged (tables
    DSAMuonMA with prefix ref_, MuonMA): selected DSA muons, selections, decisions and 'near' flags that differ.
Only reads."""
import sys, numpy as np, awkward as ak, uproot
W = "/uscms_data/d3/murtazas/miniaod_probe/verify/aodref"
sys.path.insert(0, "/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen")
import g_vs_ref as GV

def flat(x):
    return ak.to_numpy(ak.flatten(x, axis=None))

def same(x, y):
    if x.ndim != y.ndim:
        return False
    if x.ndim > 1 and not np.array_equal(ak.to_numpy(ak.num(x)), ak.to_numpy(ak.num(y))):
        return False
    fx, fy = flat(x), flat(y)
    if fx.shape != fy.shape or fx.dtype != fy.dtype:
        return False
    return np.array_equal(fx, fy, equal_nan=True) if fx.dtype.kind == "f" else np.array_equal(fx, fy)

for name in sys.argv[1:]:
    f1, f2 = f"{W}/out/{name}.root", f"{W}/out_local/{name}.root"
    t1, t2 = uproot.open(f1)["Events"], uproot.open(f2)["Events"]
    k1, k2 = set(t1.keys()), set(t2.keys())
    print(f"===== {name}: condor {t1.num_entries} events, {len(k1)} branches | local {t2.num_entries} events, {len(k2)} branches | branches only in one: {len(k1 ^ k2)}")
    e1, e2 = t1["event"].array(library="np"), t2["event"].array(library="np")
    order = len(e1) == len(e2) and bool(np.array_equal(e1, e2))
    print(f"  same events in the same order: {order}; same set of events: {set(e1.tolist()) == set(e2.tolist())}")
    if not order:
        print("  branch comparison skipped (order differs)")
    else:
        common = sorted(k1 & k2); diff = []; unread = []
        for b in common:
            try:
                x, y = t1[b].array(), t2[b].array()
            except Exception as ex:
                unread.append(b); continue
            if not same(x, y):
                diff.append(b)
        print(f"  branches compared {len(common) - len(unread)}; identical {len(common) - len(unread) - len(diff)}; differing {len(diff)}; unreadable {len(unread)}")
        if diff:
            print("  differing: " + ", ".join(diff[:40]) + (" ..." if len(diff) > 40 else ""))
            for b in diff[:40]:
                x, y = t1[b].array(), t2[b].array()
                if x.ndim > 1 and not np.array_equal(ak.to_numpy(ak.num(x)), ak.to_numpy(ak.num(y))):
                    print(f"    {b}: different number of entries per event"); continue
                fx, fy = flat(x).astype(np.float64), flat(y).astype(np.float64)
                d = np.abs(fx - fy); nz = d > 0
                rel = d[nz] / np.maximum(np.abs(fx[nz]), 1e-30)
                print(f"    {b}: {int(nz.sum())} of {len(fx)} values differ; largest absolute difference {d.max():.3g}, largest relative {rel.max() if len(rel) else 0:.3g}")
    kw = dict(dsa_table="DSAMuonMA", prefix="ref_", mu_table="MuonMA")
    A, B = GV.load([f1], **kw), GV.load([f2], **kw)
    _, iA, iB = np.intersect1d(GV.keyrec(A), GV.keyrec(B), return_indices=True)
    A, B = A[iA], B[iB]
    same_n = ak.to_numpy(ak.num(A.DSAMuon_pt) == ak.num(B.DSAMuon_pt))
    A, B = A[same_n], B[same_n]
    dA, dB = GV.decide(A), GV.decide(B)
    sel = dA["sel"] & dB["sel"]
    print(f"  decisions: events common {len(iA)}, with a different number of DSA muons {int((~same_n).sum())}; DSA rows {int(ak.sum(ak.num(A.DSAMuon_pt)))}; "
          f"selection differs {int(ak.sum(dA['sel'] != dB['sel']))}; selected {int(ak.sum(sel))}; kept by condor {int(ak.sum(sel & dA['keep_nv']))}, by local {int(ak.sum(sel & dB['keep_nv']))}; "
          f"decision differs (no veto) {int(ak.sum(sel & (dA['keep_nv'] != dB['keep_nv'])))}, (veto) {int(ak.sum(sel & (dA['keep_v'] != dB['keep_v'])))}; near flag differs {int(ak.sum(sel & (dA['near_nv'] != dB['near_nv'])))}")
