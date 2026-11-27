#!/usr/bin/env python
"""Candidate successors of definition G against the reference: every window variant of win_study.py times every
candidate for the PF muon's outer direction. The match columns are rebuilt with g2lib from a file of the diagnostic
build and the decision of cut "all" is taken by g_vs_ref.decide(), the function the frozen tests use.

Printed per (window, PF direction): selected DSA muons the reference keeps and the variant removes (refK/varR), the
reverse (refR/varK), and N = selected DSA muons kept with a good PF muon within dR < 0.4, variant / reference.
Then the direction table: for good PF muons with a reference outer direction, the distance of each candidate from
the reference direction in bins of PF pT.

Object-level counts only: no event selection is applied and no event-level yield is printed.

usage: python -I succ_study.py TAG --ref REF.root [...] --diag DIAG.root [...]
       [--ref-dsa-table T --ref-prefix P --ref-mu-table M] [--ref-nseg-ceil6] [--out DIR]
"""
import argparse
import json
import os
import sys

import awkward as ak
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I does not add the script directory
from g_vs_ref import load, decide, keyrec, dphi  # noqa: E402
from g2lib import Diag, WINDOWS, FROZEN, PFDIRS  # noqa: E402

DIRS = ["prop", "sa", "prop1", "segA", "ref"]
PTBINS = [(5, 10), (10, 20), (20, 50), (50, 1e9)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tag")
    ap.add_argument("--ref", nargs="+", required=True)
    ap.add_argument("--diag", nargs="+", required=True)
    ap.add_argument("--ref-dsa-table", default="DSAMuon")
    ap.add_argument("--ref-prefix", default="")
    ap.add_argument("--ref-mu-table", default="Muon")
    ap.add_argument("--ref-nseg-ceil6", action="store_true")
    ap.add_argument("--out", default=".")
    a = ap.parse_args()

    R = load(a.ref, a.ref_dsa_table, a.ref_prefix, a.ref_mu_table, ("outerEta", "outerPhi"), a.ref_nseg_ceil6)
    D = Diag(a.diag)
    _, iR, iD = np.intersect1d(keyrec(R), D.keys(), return_indices=True)
    n_common = len(iR)
    R, D = R[iR], D.take(iD)
    same = ak.to_numpy((ak.num(R.DSAMuon_pt) == ak.num(D.A["DSAMuon_pt"])) & (ak.num(R.Muon_pt) == ak.num(D.A["Muon_pt"])))
    R, D = R[same], D.take(np.flatnonzero(same))
    fl = lambda x: ak.to_numpy(ak.flatten(x))
    res = {"tag": a.tag, "ref_files": a.ref, "diag_files": a.diag, "events_common": int(n_common), "events_used": int(len(R))}
    print(f"{a.tag}: events joined {n_common}, with equal DSA and Muon row counts {len(R)}")

    dref = decide(R)
    sel, near, keepR = fl(dref["sel"]), fl(dref["near_nv"]), fl(dref["keep_nv"])
    nsel, nr = int(sel.sum()), int((keepR & near)[sel].sum())
    res.update(n_sel=nsel, near_ref=nr, kept_ref=int(keepR[sel].sum()))

    # controls: the rebuilt frozen definition against the stored frozen columns
    c = D.control()
    d_st = decide(D.record(stored=True))
    k_st = fl(d_st["keep_nv"])
    k_rb = fl(decide(D.record(WINDOWS[FROZEN], "prop"))["keep_nv"])
    c["selection_differs_from_reference"] = int((fl(d_st["sel"]) != sel).sum())
    c["near_flag_differs_from_reference"] = int((fl(d_st["near_nv"]) != near)[sel].sum())
    c["decision_rebuilt_vs_stored_all_rows"] = int((k_st != k_rb).sum())
    res["control"] = c
    print("control (all must be 0 except aux_rows):", c)
    print(f"selected DSA {nsel}; reference keeps {res['kept_ref']}, of which with a good PF muon within 0.4: {nr}")
    print(f"stored frozen columns vs reference: refK/varR {int((keepR & ~k_st)[sel].sum())} refR/varK {int((~keepR & k_st)[sel].sum())} near {int((k_st & near)[sel].sum())}/{nr}")

    F = D.flat()
    um = lambda x: ak.unflatten(x, F["nm"])
    ref_pf = (fl(R.Muon_outerEta).astype(np.float32), fl(R.Muon_outerPhi).astype(np.float32))

    def one(spec, pfdir, dsadir="G"):
        S = D.record(spec, "prop" if pfdir == "ref" else pfdir, dsadir)
        if pfdir == "ref":
            S = ak.with_field(ak.with_field(S, um(ref_pf[0]), "Muon_outerEta"), um(ref_pf[1]), "Muon_outerPhi")
        k = fl(decide(S)["keep_nv"])
        return [int((keepR & ~k)[sel].sum()), int((~keepR & k)[sel].sum()), int((k & near)[sel].sum())]

    print("\nwindow variant                     | per PF outer direction: refK/varR (reference kept, variant removed), refR/varK, near = variant/reference")
    res["combos"] = {}
    for name, spec in WINDOWS.items():
        res["combos"][name] = {}
        cells = []
        for pfdir in DIRS:
            v = one(spec, pfdir)
            res["combos"][name][pfdir] = v
            cells.append(f"{pfdir}: refK/varR {v[0]:3d} refR/varK {v[1]:3d} near {v[2]}/{nr}={v[2] / max(nr, 1):.3f}")
        print(f"{name:34s} | " + " | ".join(cells))

    print("\nDSA outer direction with the fall-back to inner stations (G2try) instead of the frozen one")
    res["combos_g2try"] = {}
    for name in (FROZEN, "(3 x 5) * max(1, 20/pT)"):
        res["combos_g2try"][name] = {}
        cells = []
        for pfdir in ("prop", "sa"):
            v = one(WINDOWS[name], pfdir, "G2try")
            res["combos_g2try"][name][pfdir] = v
            cells.append(f"{pfdir}: refK/varR {v[0]:3d} refR/varK {v[1]:3d} near {v[2]}/{nr}={v[2] / max(nr, 1):.3f}")
        print(f"{name:34s} | " + " | ".join(cells))

    # failure counters on the DSA side, selected muons
    A = D.A
    oe, op = fl(A["DSAMuon_G_outerEta"]), fl(A["DSAMuon_G_outerPhi"])
    te = fl(A["DSAMuon_G2try_outerEta"])
    miss_g = (oe < -4.9) & sel
    res["dsa_sel_outer_missing"] = int(miss_g.sum())
    res["dsa_sel_outer_missing_filled_by_g2try"] = int((miss_g & (te > -4.9)).sum())
    res["dsa_sel_with_failed_propagation_in_hit_station"] = int(((fl(A["DSAMuon_nPropFailHitSt"]) > 0) & sel).sum())
    print(f"\nselected DSA without a frozen outer direction: {res['dsa_sel_outer_missing']} (filled by the fall-back: {res['dsa_sel_outer_missing_filled_by_g2try']}); with at least one failed chamber propagation in a hit station: {res['dsa_sel_with_failed_propagation_in_hit_station']}")

    # direction table
    good = fl((R.Muon_looseId > 0) & (R.Muon_pt > 5) & (abs(R.Muon_eta) < 2.4) & (R.Muon_trkNumDTHits + R.Muon_trkNumCSCHits > 3))
    mpt = fl(R.Muon_pt).astype(float)
    has_ref = ~((ref_pf[0] == -5) & (ref_pf[1] == -5))
    base = good & has_ref
    res["dir"] = {"good_pf": int(good.sum()), "good_pf_with_reference_direction": int(base.sum()), "bins": {}}
    print(f"\ngood PF muons {int(good.sum())}, with a reference outer direction {int(base.sum())}")
    print("PF pT bin        N | per candidate: missing % | dR > 0.1 among existing % | dR > 0.1 after the fall-back to the propagated direction % | median dR (existing)")
    for lo, hi in PTBINS + [(5, 1e9)]:
        m = base & (mpt >= lo) & (mpt < hi)
        n = int(m.sum())
        lab = f"{lo}-{hi:g}" if hi < 1e8 else f"{lo}-inf"
        res["dir"]["bins"][lab] = {"n": n}
        cells = []
        for cand in PFDIRS:
            e, p = F["pf_" + cand]
            miss = (e == -5) & (p == -5)
            fe, fp = D.pf_direction(cand)
            dr = np.sqrt((e - ref_pf[0]) ** 2 + dphi(p, ref_pf[1]) ** 2)
            drf = np.where((fe == -5) & (fp == -5), np.inf, np.sqrt((fe - ref_pf[0]) ** 2 + dphi(fp, ref_pf[1]) ** 2))
            ex = m & ~miss
            v = [int((m & miss).sum()), int((ex & (dr > 0.1)).sum()), int(ex.sum()), int((m & (drf > 0.1)).sum())]
            res["dir"]["bins"][lab][cand] = v
            med = float(np.median(dr[ex])) if ex.any() else float("nan")
            cells.append(f"{cand}: {100 * v[0] / max(n, 1):5.1f} | {100 * v[1] / max(v[2], 1):5.1f} | {100 * v[3] / max(n, 1):5.1f} | {med:.4f}")
        print(f"{lab:10s} {n:7d} | " + " || ".join(cells))

    json.dump(res, open(os.path.join(a.out, f"succ_{a.tag}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
