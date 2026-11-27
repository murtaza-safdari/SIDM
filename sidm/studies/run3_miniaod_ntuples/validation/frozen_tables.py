#!/usr/bin/env python3
"""Test of the fixed windows (definition G): G read from the MiniAOD-route job against the reference (ref_) of the
AOD-route job.

usage: python3 frozen_tables.py <aod_job_nano.root[,more]> <miniaod_job_nano.root[,more]> [--label=NAME]

Events joined on run, lumi, event; DSA rows by position after checking pt (relative 1e-3) and eta (1e-3). For
selected DSA muons (pt > 10 GeV, |eta| < 2.4, displacedID), without the 2018 eta-phi veto:
  - agreement of the decision of "all" per DSA muon, overall and (MC) per generated Lxy, with 68% Clopper-Pearson
    intervals; the 2 x 2 table;
  - (MC) P(removed | duplicate) and P(kept | distinct) for G and for the reference, overall and per Lxy;
  - "reference removed, G kept" and "reference kept, G removed" per selected DSA muon by DSA pt and |eta|;
  - DSA muons whose nearest PF muon passing the PF object cuts within dR < 0.4 (directions at the vertex) has a Muon
    row index >= 5, which the central and G algorithms never consider, and the events holding them.
The 2 x 2 tables with and without the veto and N(ref), N(G) come from ../frozen_test/tools/g_vs_ref.py, the comparison
script of the test.
"""
import sys

import awkward as ak
import numpy as np

from g_lib import LXY_EDGES, Sample, clopper_pearson

PT_BINS = [(10, 15), (15, 20), (20, 30), (30, 50), (50, np.inf)]
ETA_BINS = [(0, 0.9), (0.9, 1.2), (1.2, 2.4)]


def lab(lo, hi, unit):
    return f"{lo:g}-{hi:g} {unit}" if np.isfinite(hi) else f">= {lo:g} {unit}"


def rate(k, n):
    if n == 0:
        return f"{k}/{n}"
    lo, hi = clopper_pearson(k, n)
    return f"{k}/{n} = {k / n:.2%} [{lo:.2%}, {hi:.2%}]"


def main(aod, mini, label):
    a, m = Sample(aod), Sample(mini)
    key = lambda s: list(zip(s.ev.run.to_list(), s.ev.luminosityBlock.to_list(), s.ev.event.to_list()))
    pos = {k: i for i, k in enumerate(key(m))}
    ev_a = np.arange(len(a.ev))
    ev_m = np.array([pos.get(k, -1) for k in key(a)])
    print(f"=== {label}\n  AOD route {aod}\n  MiniAOD route {mini}")
    print(f"  events: AOD route {len(a.ev)}, MiniAOD route {len(m.ev)}, AOD-route events missing in the MiniAOD route:"
          f" {int(np.sum(ev_m < 0))}")
    # DSA rows of the AOD route and their positions in the MiniAOD route
    rows_a, rows_m = [], []
    bad_events = 0
    for e_a, e_m in zip(ev_a, ev_m):
        if e_m < 0:
            continue
        na, nm = a.n_per_event[e_a], m.n_per_event[e_m]
        ia = np.arange(a.offsets[e_a], a.offsets[e_a + 1])
        im = np.arange(m.offsets[e_m], m.offsets[e_m + 1])
        if na != nm or not (np.all(np.abs(a.pt[ia] - m.pt[im]) <= 1e-3 * a.pt[ia]) and np.all(np.abs(a.eta[ia] - m.eta[im]) < 1e-3)):
            bad_events += 1
            continue
        rows_a.append(ia)
        rows_m.append(im)
    ra, rm = np.concatenate(rows_a), np.concatenate(rows_m)
    print(f"  events with different DSA rows (skipped): {bad_events}; DSA rows joined: {len(ra)}")
    sel = a.sel[ra] & m.sel[rm]
    ref = a.decision_ref()[ra]
    g = m.decision_g()[rm]
    pt, eta = a.pt[ra], a.eta[ra]
    n = int(sel.sum())
    agree = int(np.sum(sel & (ref == g)))
    print(f"\n  selected DSA muons {n}; decision agreement {rate(agree, n)}")
    print(f"  kept both {int(np.sum(sel & ref & g))}, ref kept G removed {int(np.sum(sel & ref & ~g))},"
          f" ref removed G kept {int(np.sum(sel & ~ref & g))}, removed both {int(np.sum(sel & ~ref & ~g))};"
          f" of the muons the reference removes, G removes {rate(int(np.sum(sel & ~ref & ~g)), int(np.sum(sel & ~ref)))}")
    lxy = None
    if a.is_mc:
        _, lxy_all = a.gen_match()
        dup_all = a.duplicate()
        lxy, dup = lxy_all[ra], dup_all[ra]
        print("\n  agreement per generated Lxy (68% CP)")
        bins = [(LXY_EDGES[i], LXY_EDGES[i + 1]) for i in range(len(LXY_EDGES) - 1)]
        for lo, hi in bins + [(-np.inf, 0)]:
            mm = sel & (lxy >= lo) & (lxy < hi)
            name = "no gen match" if lo == -np.inf else "Lxy " + lab(lo, hi, "cm")
            if mm.sum():
                print(f"    {name:<16s} {rate(int(np.sum(mm & (ref == g))), int(mm.sum()))}")
        print("\n  truth (duplicate: a PF muon passing the object cuts matched to the same generated muon; 68% CP)")
        for lo, hi in [(-0.5, np.inf)] + bins:
            mm = sel & (lxy >= lo) & (lxy < hi)
            d, s = mm & (dup == 1), mm & (dup == 0)
            if not (d.sum() or s.sum()):
                continue
            name = "all matched" if lo < 0 else "Lxy " + lab(lo, hi, "cm")
            print(f"    {name}: duplicates {int(d.sum())}, distinct {int(s.sum())}")
            for nm_, dec in (("ref", ref), ("G", g)):
                print(f"      {nm_:3s} P(removed | duplicate) {rate(int(np.sum(d & ~dec)), int(d.sum()))};"
                      f" P(kept | distinct) {rate(int(np.sum(s & dec)), int(s.sum()))}")
    print("\n  per selected DSA muon, by DSA pt: ref removed & G kept | ref kept & G removed")
    for lo, hi in PT_BINS:
        mm = sel & (pt >= lo) & (pt < hi)
        print(f"    pt {lab(lo, hi, 'GeV'):<12s} N={int(mm.sum()):6d}  {rate(int(np.sum(mm & ~ref & g)), int(mm.sum()))}"
              f" | {rate(int(np.sum(mm & ref & ~g)), int(mm.sum()))}")
    print("  by |eta|")
    for lo, hi in ETA_BINS:
        mm = sel & (np.abs(eta) >= lo) & (np.abs(eta) < hi)
        print(f"    |eta| {lab(lo, hi, ''):<10s} N={int(mm.sum()):6d}  {rate(int(np.sum(mm & ~ref & g)), int(mm.sum()))}"
              f" | {rate(int(np.sum(mm & ref & ~g)), int(mm.sum()))}")
    # nearest good PF muon beyond the first five rows (AOD route)
    ev = a.ev
    good = (ev.Muon_looseId & (ev.Muon_pt > 5) & (abs(ev.Muon_eta) < 2.4)
            & ((ev.Muon_trkNumDTHits + ev.Muon_trkNumCSCHits) > 3))
    pairs = ak.cartesian({"d": ak.zip({"eta": ev.DSAMuon_eta, "phi": ev.DSAMuon_phi}),
                          "m": ak.zip({"eta": ev.Muon_eta, "phi": ev.Muon_phi, "good": good,
                                       "idx": ak.local_index(ev.Muon_pt)})}, nested=True)
    dr = np.hypot(pairs.d.eta - pairs.m.eta, (pairs.d.phi - pairs.m.phi + np.pi) % (2 * np.pi) - np.pi)
    dr = ak.where(pairs.m.good, dr, np.inf)
    best = ak.argmin(dr, axis=2, keepdims=True)
    best_dr = ak.flatten(ak.fill_none(ak.firsts(dr[best], axis=2), np.inf)).to_numpy()
    best_idx = ak.flatten(ak.fill_none(ak.firsts(pairs.m.idx[best], axis=2), -1)).to_numpy()
    beyond = (best_dr < 0.4) & (best_idx >= 5)
    b_sel = sel & beyond[ra]
    print(f"\n  selected DSA muons whose nearest good PF muon (dR < 0.4) has Muon index >= 5: {int(b_sel.sum())}"
          f" in {len(np.unique(a.evt_of_dsa[ra][b_sel]))} events; of them ref removes {int(np.sum(b_sel & ~ref))},"
          f" G removes {int(np.sum(b_sel & ~g))}; events with more than five PF muons: {int(np.sum(a.n_mu > 5))} of {len(a.ev)}")
    return 0


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    label = next((x.split("=", 1)[1] for x in sys.argv[1:] if x.startswith("--label=")), "sample")
    if len(args) != 2:
        sys.exit(__doc__)
    sys.exit(main(args[0], args[1], label))
