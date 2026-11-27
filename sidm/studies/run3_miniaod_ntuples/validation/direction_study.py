#!/usr/bin/env python3
"""Candidates for a PF muon's outer direction (diagnostic build) against the central outerEta/outerPhi.

usage: python3 direction_study.py <diag_nano.root> <aod_job_nano.root[,more]> [--label=NAME]

diag_nano: a MiniAOD-route job of the diagnostic build in the lean configuration (our PF columns are Muon_*).
aod_job_nano: AOD-route job(s) of the same events (side-by-side configuration), whose central Muon_outerEta/outerPhi
(the global track's momentum direction at its outermost hit) is the reference. Events are joined on run, lumi,
event; an event is used only if its PF muons are the same in both files (same count and pt).

Good PF muons: looseId, pt > 5 GeV, |eta| < 2.4, DT+CSC hits > 3, with a reference direction. Per PF pt bin and per
|eta| region: median and q90 of dR(candidate, reference), the fraction with dR > 0.1 (among muons where the candidate
exists), and the fraction where the candidate does not exist. Candidates: gOuter (frozen G), prop1, sa, segA, segB,
and segA with the polar angle of the chord from seg2 to seg1 ("segA+chord").
"""
import sys

import awkward as ak
import numpy as np
import uproot

PT_BINS = [(5, 10), (10, 20), (20, 50), (50, np.inf)]
ETA_BINS = [("barrel", 0, 0.9), ("overlap", 0.9, 1.2), ("endcap", 1.2, 2.4)]
CANDIDATES = ["gOuter", "prop1", "sa", "segA", "segB", "segA+chord"]


def load(paths, names):
    return uproot.concatenate([f"{p}:Events" for p in paths.split(",")], filter_name=["run", "luminosityBlock", "event"] + names)


def main(diag, aod, label):
    cand_cols = ["Muon_gOuterEta", "Muon_gOuterPhi", "Muon_prop1_*", "Muon_sa_*", "Muon_segA_*", "Muon_segB_*",
                 "Muon_seg1_*", "Muon_seg2_*", "Muon_dirStatus", "Muon_pt"]
    d = load(diag, cand_cols)
    a = load(aod, ["Muon_pt", "Muon_eta", "Muon_looseId", "Muon_trkNumDTHits", "Muon_trkNumCSCHits",
                   "Muon_outerEta", "Muon_outerPhi"])
    key = lambda e: list(zip(e.run.to_list(), e.luminosityBlock.to_list(), e.event.to_list()))
    pos = {k: i for i, k in enumerate(key(d))}
    order = np.array([pos.get(k, -1) for k in key(a)])
    a = a[order >= 0]
    d = d[order[order >= 0]]
    same = (ak.num(a.Muon_pt) == ak.num(d.Muon_pt))
    same = same & ak.all(np.abs(a.Muon_pt - ak.where(same, d.Muon_pt, a.Muon_pt)) < 1e-3, axis=1)
    print(f"=== {label}: events joined {len(a)} (AOD-route events without a MiniAOD-route match: {int(np.sum(order < 0))});"
          f" events with different PF muons, skipped: {int(np.sum(~same))}")
    a, d = a[same], d[same]
    f = lambda x: ak.flatten(x).to_numpy()
    pt, eta = f(a.Muon_pt), f(a.Muon_eta)
    good = (f(a.Muon_looseId) & (pt > 5) & (np.abs(eta) < 2.4) & ((f(a.Muon_trkNumDTHits) + f(a.Muon_trkNumCSCHits)) > 3)
            & (f(a.Muon_outerEta) != -5))
    re, rp = f(a.Muon_outerEta), f(a.Muon_outerPhi)
    cands = {
        "gOuter": (f(d.Muon_gOuterEta), f(d.Muon_gOuterPhi)),
        "prop1": (f(d.Muon_prop1_eta), f(d.Muon_prop1_phi)),
        "sa": (f(d.Muon_sa_eta), f(d.Muon_sa_phi)),
        "segA": (f(d.Muon_segA_eta), f(d.Muon_segA_phi)),
        "segB": (f(d.Muon_segB_eta), f(d.Muon_segB_phi)),
    }
    # segA with the polar angle of the chord seg2 -> seg1
    cx = f(d.Muon_seg1_x) - f(d.Muon_seg2_x)
    cy = f(d.Muon_seg1_y) - f(d.Muon_seg2_y)
    cz = f(d.Muon_seg1_z) - f(d.Muon_seg2_z)
    has2 = f(d.Muon_seg2_subdet) > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        chord_eta = np.arcsinh(cz / np.hypot(cx, cy))
    seg_eta, seg_phi = cands["segA"]
    ok = has2 & (seg_eta != -5) & np.isfinite(chord_eta)
    cands["segA+chord"] = (np.where(ok, chord_eta, -5), np.where(ok, seg_phi, -5))
    status = f(d.Muon_dirStatus)
    print(f"  good PF muons with a reference direction: {int(good.sum())}; dirStatus among them:"
          f" no arbitrated segment {np.mean((status[good] & 1) > 0):.2%}, one station only {np.mean((status[good] & 2) > 0):.2%},"
          f" seg1 propagation failed {np.mean((status[good] & 4) > 0):.2%}, no standalone track {np.mean((status[good] & 8) > 0):.2%},"
          f" standalone direction failed {np.mean((status[good] & 16) > 0):.2%}")
    slices = [(f"pt {lo:g}-{hi:g}", (pt >= lo) & (pt < hi)) for lo, hi in PT_BINS]
    slices += [(f"{n} {lo:g}-{hi:g}", (np.abs(eta) >= lo) & (np.abs(eta) < hi)) for n, lo, hi in ETA_BINS]
    slices += [("all", np.ones_like(good))]
    print(f"  {'slice':<16s} {'N':>6s}  " + "  ".join(f"{c:>30s}" for c in CANDIDATES))
    print(f"  {'':<16s} {'':>6s}  " + "  ".join(f"{'med / q90 / >0.1 / missing':>30s}" for _ in CANDIDATES))
    for lab, m in slices:
        mm = good & m
        cells = []
        for c in CANDIDATES:
            ce, cp = cands[c]
            exists = mm & (ce != -5) & (ce > -900)
            if exists.sum():
                dphi = (cp[exists] - rp[exists] + np.pi) % (2 * np.pi) - np.pi
                dr = np.hypot(ce[exists] - re[exists], dphi)
                cell = f"{np.median(dr):.4f} / {np.quantile(dr, 0.9):.4f} / {np.mean(dr > 0.1):5.1%} / {1 - exists.sum() / mm.sum():5.1%}"
            else:
                cell = f"- / - / - / {1.0 if mm.sum() else float('nan'):5.1%}"
            cells.append(f"{cell:>30s}")
        print(f"  {lab:<16s} {int(mm.sum()):6d}  " + "  ".join(cells))
    return 0


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    label = next((x.split("=", 1)[1] for x in sys.argv[1:] if x.startswith("--label=")), "sample")
    if len(args) != 2:
        sys.exit(__doc__)
    sys.exit(main(args[0], args[1], label))
