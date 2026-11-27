#!/usr/bin/env python3
"""Check of my own: the maker's production-layout output against the evaluator's columns.

usage: python -I own_closure.py <tag> <evaluator_g2.root> <maker.root[,maker2.root,...]>

Events are joined on (run, lumi, event). For every DSA muon of the joined events: the ten slot columns and nSegments
of the maker against the evaluator's successor columns (DSAMuon_G2_*), and, as a control that the comparison can
fail, against the evaluator's fixed-window columns (DSAMuon_G_*). Outer directions: largest difference, and the number
of (DSA muon, slot) pairs whose dR_outer falls on the other side of 0.1 when the maker's directions replace the
evaluator's.

Exit 0 only if all of these hold: every event of each file is distinct; every evaluator event is in the maker output
and every maker event in the evaluator file; no joined event has unequal DSA or PF muon counts; DSA pt, eta, phi and
PF pt are equal; no slot or nSegments value differs from the successor columns; no slot index points outside the PF
list; no dR_outer changes side. Anything else prints the failed conditions and exits 1.
"""
import sys

import awkward as ak
import numpy as np
import uproot

SL = [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
BASE = ["run", "luminosityBlock", "event", "DSAMuon_pt", "DSAMuon_eta", "DSAMuon_phi", "Muon_pt"]


def load(paths, names):
    arrs = [uproot.open(p)["Events"].arrays(names) for p in paths]
    return arrs[0] if len(arrs) == 1 else ak.concatenate(arrs)


def keys(a):
    return list(zip(ak.to_list(a.run), ak.to_list(a.luminosityBlock), ak.to_list(a.event)))


def flat(x):
    return ak.to_numpy(ak.flatten(x))


def dr(e1, p1, e2, p2):
    dp = np.abs(p1.astype(np.float64) - p2.astype(np.float64))
    dp = np.where(dp > np.pi, 2 * np.pi - dp, dp)
    return np.hypot(e1.astype(np.float64) - e2.astype(np.float64), dp)


def main(tag, evf, makers):
    ev_keys = set(uproot.open(evf)["Events"].keys())
    mk_keys = set(uproot.open(makers[0])["Events"].keys())
    has_g2dir = "DSAMuon_G2_outerEta" in ev_keys
    m = load(makers, BASE + ["DSAMuon_" + c for c in SL + ["nSegments", "outerEta", "outerPhi"]]
             + ["Muon_outerEta", "Muon_outerPhi"])
    e_names = (BASE + ["DSAMuon_G2_" + c for c in SL + ["nSegments"]] + ["DSAMuon_G_" + c for c in SL + ["nSegments"]]
               + ["DSAMuon_G_outerEta", "DSAMuon_G_outerPhi", "Muon_gOuterEta", "Muon_gOuterPhi",
                  "Muon_g2OuterEta", "Muon_g2OuterPhi"])
    if has_g2dir:
        e_names += ["DSAMuon_G2_outerEta", "DSAMuon_G2_outerPhi"]
    e = load([evf], e_names)
    print(f"== {tag}: maker {len(makers)} file(s), {len(mk_keys)} branches; evaluator {len(ev_keys)} branches")
    km, ke = keys(m), keys(e)
    print(f"events: maker {len(km)} (distinct {len(set(km))}), evaluator {len(ke)} (distinct {len(set(ke))})")
    pos = {k: i for i, k in enumerate(ke)}
    im = np.array([i for i, k in enumerate(km) if k in pos], dtype=np.int64)
    ie = np.array([pos[km[i]] for i in im], dtype=np.int64)
    n_mk_only, n_ev_only = len(km) - len(im), len(set(ke) - set(km))
    n_dup = (len(km) - len(set(km))) + (len(ke) - len(set(ke)))
    print(f"joined {len(im)}; maker only {n_mk_only}; evaluator only {n_ev_only}")
    m, e = m[im], e[ie]
    nd_m, nd_e = ak.to_numpy(ak.num(m.DSAMuon_pt)), ak.to_numpy(ak.num(e.DSAMuon_pt))
    nm_m, nm_e = ak.to_numpy(ak.num(m.Muon_pt)), ak.to_numpy(ak.num(e.Muon_pt))
    okc = (nd_m == nd_e) & (nm_m == nm_e)
    print(f"events with unequal DSA or PF muon counts: {int((~okc).sum())}")
    m, e, nd, nm = m[okc], e[okc], nd_m[okc], nm_m[okc]
    pt, eta = flat(m.DSAMuon_pt), flat(m.DSAMuon_eta)
    kin = int(np.sum((pt != flat(e.DSAMuon_pt)) | (eta != flat(e.DSAMuon_eta)) | (flat(m.DSAMuon_phi) != flat(e.DSAMuon_phi))))
    kin_pf = int(np.sum(flat(m.Muon_pt) != flat(e.Muon_pt)))
    sel = (pt > 10) & (np.abs(eta) < 2.4)
    print(f"DSA muons {len(pt)} (pt > 10 and |eta| < 2.4: {int(sel.sum())}); DSA kinematics unequal {kin}; PF muons {int(nm.sum())}, PF pt unequal {kin_pf}")
    d2 = np.zeros(len(pt), bool)
    dg = np.zeros(len(pt), bool)
    for c in SL + ["nSegments"]:
        mv = flat(m["DSAMuon_" + c]).astype(np.float64)
        d2 |= mv != flat(e["DSAMuon_G2_" + c]).astype(np.float64)
        dg |= mv != flat(e["DSAMuon_G_" + c]).astype(np.float64)
    print(f"slots or nSegments unequal to the successor columns: {int(d2.sum())} (selected {int((d2 & sel).sum())})")
    print(f"control, unequal to the fixed-window columns:        {int(dg.sum())} (selected {int((dg & sel).sum())})")
    de_m, dp_m = flat(m.DSAMuon_outerEta), flat(m.DSAMuon_outerPhi)
    de_e, dp_e = flat(e.DSAMuon_G_outerEta), flat(e.DSAMuon_G_outerPhi)
    if has_g2dir:
        x = np.maximum(np.abs(de_e - flat(e.DSAMuon_G2_outerEta)), np.abs(dp_e - flat(e.DSAMuon_G2_outerPhi)))
        print(f"evaluator: DSA outer direction of G against G2 columns, largest difference {x.max() if len(x) else 0:.3g}")
    pe_m, pp_m = flat(m.Muon_outerEta), flat(m.Muon_outerPhi)
    pe_g, pp_g = flat(e.Muon_gOuterEta), flat(e.Muon_gOuterPhi)
    pe_2, pp_2 = flat(e.Muon_g2OuterEta), flat(e.Muon_g2OuterPhi)
    same = lambda a, b: (a == b) | (np.isnan(a) & np.isnan(b))
    gg = int(np.sum(~same(pe_g, pe_2) | ~same(pp_g, pp_2)))
    print(f"evaluator: PF outer direction, G columns unequal to successor columns for {gg} PF muons")
    dd = np.maximum(np.abs(de_m.astype(np.float64) - de_e), np.abs(dp_m.astype(np.float64) - dp_e))
    pd = np.maximum(np.abs(pe_m.astype(np.float64) - pe_2), np.abs(pp_m.astype(np.float64) - pp_2))
    nan_d = int(np.sum(np.isnan(dd) & ~(np.isnan(de_m) & np.isnan(de_e))))
    nan_p = int(np.sum(np.isnan(pd) & ~(np.isnan(pe_m) & np.isnan(pe_2))))
    print(f"outer direction, maker against evaluator: DSA unequal {int(np.sum(dd > 0))}, largest {np.nanmax(dd) if len(dd) else 0:.3g}, above 1e-6: {int(np.sum(dd > 1e-6))}, NaN on one side only {nan_d};"
          f" PF unequal {int(np.sum(pd > 0))}, largest {np.nanmax(pd) if len(pd) else 0:.3g}, above 1e-6: {int(np.sum(pd > 1e-6))}, NaN on one side only {nan_p}")
    ev_of = np.repeat(np.arange(len(nd)), nd)
    off = np.concatenate([[0], np.cumsum(nm)])[:-1]
    flips = pairs = bad_idx = 0
    nearest = np.inf
    for k in range(1, 6):
        idx = flat(m[f"DSAMuon_muonMatch{k}idx"]).astype(np.int64)
        has = idx >= 0
        inr = has & (idx < nm[ev_of])
        bad_idx += int((has & ~inr).sum())
        g = off[ev_of[inr]] + idx[inr]
        a = dr(de_m[inr], dp_m[inr], pe_m[g], pp_m[g])
        b = dr(de_e[inr], dp_e[inr], pe_2[g], pp_2[g])
        fin = np.isfinite(a) & np.isfinite(b)
        flips += int(np.sum((a > 0.1) != (b > 0.1)))
        pairs += int(inr.sum())
        if fin.any():
            nearest = min(nearest, float(np.min(np.abs(b[fin] - 0.1))))
    print(f"dR_outer over {pairs} (DSA muon, slot) pairs: on the other side of 0.1 with the maker's directions: {flips}; closest evaluator dR_outer to 0.1: {nearest:.3g}; slot index outside the PF list: {bad_idx}")
    failed = [name for name, n in (("repeated events", n_dup), ("maker-only events", n_mk_only),
                                   ("evaluator-only events", n_ev_only), ("events with unequal counts", int((~okc).sum())),
                                   ("DSA kinematics", kin), ("PF pt", kin_pf), ("slots or nSegments", int(d2.sum())),
                                   ("slot index outside the PF list", bad_idx), ("dR_outer side", flips)) if n]
    if len(im) == 0:
        failed.append("no joined event")
    print(f"RESULT {tag}: {'equal' if not failed else 'NOT equal (' + '; '.join(failed) + ')'}")
    return 0 if not failed else 1


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3].split(",")))
