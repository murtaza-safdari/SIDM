#!/usr/bin/env python3
"""Residuals behind the shared-segment window of definition G, from the auxiliary table DSAMuonMASeg of AOD jobs.

usage: python3 window_study.py <aod_nano.root> [<aod_nano.root> ...] [--scan]

Rows: one per (DSA muon, PF muon among the first five, chamber with segment matches, segment). isRef = 1 when the
segment is a hit of the DSA track (the central rule on the track's own extra). For DSA muons passing pt > 10 GeV,
|eta| < 2.4 and displacedID, in rows with a successful propagation and valid DSA hits in that station, it prints
  - quantiles of |dx|, |dy| (cm) of the isRef segments, per subdetector, station, DSA pt bin and class (S, T);
  - quantiles of the smallest |dx| (|dy|) of the non-isRef segments in a chamber that also holds an isRef segment
    (the closest competitor), same slicing;
  - with --scan, for a grid of windows: isRef segments outside the window and non-isRef segments inside it.
"""
import sys

import awkward as ak
import numpy as np
import uproot

PT_EDGES = [10, 20, 30, 50, 100, np.inf]
QS = [0.5, 0.9, 0.95, 0.99]
SUB = {1: "DT", 2: "CSC"}
CLS = {1: "S", 2: "T", 0: "N"}


def load_rows(paths):
    """Flat per-row arrays of the aux table, with the DSA muon's pt, class and selection attached."""
    out = {}
    for path in paths:
        ev = uproot.open(path)["Events"].arrays(filter_name=["DSAMuonMASeg_*", "DSAMuon_pt", "DSAMuon_eta",
                                                             "DSAMuon_displacedID", "DSAMuonMA_cls", "event"])
        idx = ev.DSAMuonMASeg_dsaIdx
        sel = (ev.DSAMuon_pt > 10) & (abs(ev.DSAMuon_eta) < 2.4) & (ev.DSAMuon_displacedID > 0)
        cols = {k[len("DSAMuonMASeg_"):]: ak.flatten(ev[k]).to_numpy() for k in ev.fields if k.startswith("DSAMuonMASeg_")}
        cols["pt"] = ak.flatten(ev.DSAMuon_pt[idx]).to_numpy()
        cols["cls"] = ak.flatten(ev.DSAMuonMA_cls[idx]).to_numpy()
        cols["sel"] = ak.flatten(sel[idx]).to_numpy()
        cols["evt"] = ak.flatten(ak.broadcast_arrays(ev.event, idx)[0]).to_numpy()
        for k, v in cols.items():
            out.setdefault(k, []).append(v)
    return {k: np.concatenate(v) for k, v in out.items()}


def quant(x):
    if len(x) == 0:
        return "      -"
    q = np.quantile(x, QS)
    return " ".join(f"{v:7.3g}" for v in q)


def nearest_competitor(r, mask_ref_chambers):
    """For every (event, DSA, chamber) holding an isRef segment: smallest |dx| and |dy| among non-isRef segments."""
    key = np.stack([r["evt"], r["dsaIdx"], r["rawId"]], axis=1)
    ref_keys = {tuple(k) for k in key[mask_ref_chambers & (r["isRef"] == 1)]}
    best = {}
    comp = mask_ref_chambers & (r["isRef"] == 0)
    for k, dx, dy, sub, st, pt, c, hp, hz in zip(map(tuple, key[comp]), r["dx"][comp], r["dy"][comp], r["subdet"][comp],
                                                r["station"][comp], r["pt"][comp], r["cls"][comp], r["hasPhi"][comp], r["hasZed"][comp]):
        if k not in ref_keys:
            continue
        b = best.setdefault(k, [np.inf, np.inf, sub, st, pt, c])
        if sub == 2 or hp:
            b[0] = min(b[0], abs(dx))
        if sub == 2 or hz:
            b[1] = min(b[1], abs(dy))
    return np.array(list(best.values())) if best else np.zeros((0, 6))


def main(paths, scan):
    r = load_rows(paths)
    base = (r["sel"]) & (r["propOk"] == 1) & (r["hitStation"] == 1)
    print(f"files: {paths}")
    print(f"rows {len(r['dx'])}; selected DSA, propagation ok, DSA hits in the station: {base.sum()};"
          f" isRef among them {np.sum(base & (r['isRef'] == 1))}")
    print(f"isRef rows without DSA hits in the station: {np.sum(r['sel'] & (r['isRef'] == 1) & (r['hitStation'] == 0))};"
          f" isRef rows with failed propagation: {np.sum(r['sel'] & (r['isRef'] == 1) & (r['propOk'] == 0))}")
    comp = nearest_competitor(r, base)
    for coord in ("dx", "dy"):
        print(f"\n|{coord}| (cm) quantiles {QS}: isRef segments | nearest non-isRef segment in the same chamber")
        for sub in (1, 2):
            proj = r["hasPhi"] if coord == "dx" else r["hasZed"]
            m_sub = base & (r["subdet"] == sub) & ((proj == 1) | (sub == 2))
            ci = 0 if coord == "dx" else 1
            for st in (1, 2, 3, 4):
                m = m_sub & (r["station"] == st) & (r["isRef"] == 1)
                cm = (comp[:, 2] == sub) & (comp[:, 3] == st) & np.isfinite(comp[:, ci])
                print(f"  {SUB[sub]:3s} st{st}  N={m.sum():5d} {quant(np.abs(r[coord][m]))} | N={cm.sum():5d} {quant(comp[cm, ci])}")
            for i in range(len(PT_EDGES) - 1):
                m = m_sub & (r["isRef"] == 1) & (r["pt"] >= PT_EDGES[i]) & (r["pt"] < PT_EDGES[i + 1])
                cm = (comp[:, 2] == sub) & (comp[:, 4] >= PT_EDGES[i]) & (comp[:, 4] < PT_EDGES[i + 1]) & np.isfinite(comp[:, ci])
                print(f"  {SUB[sub]:3s} pt {PT_EDGES[i]:g}-{PT_EDGES[i+1]:g}  N={m.sum():5d} {quant(np.abs(r[coord][m]))} | N={cm.sum():5d} {quant(comp[cm, ci])}")
            for c in (1, 2):
                m = m_sub & (r["isRef"] == 1) & (r["cls"] == c)
                cm = (comp[:, 2] == sub) & (comp[:, 5] == c) & np.isfinite(comp[:, ci])
                print(f"  {SUB[sub]:3s} class {CLS[c]}  N={m.sum():5d} {quant(np.abs(r[coord][m]))} | N={cm.sum():5d} {quant(comp[cm, ci])}")
    if scan:
        print("\nwindow scan (selected DSA, propagation ok, DSA hits in station): isRef outside | non-isRef inside")
        for sub in (1, 2):
            m_sub = base & (r["subdet"] == sub)
            for wx in (1, 2, 3, 5, 10, 20):
                for wy in (2, 5, 10, 20, 40):
                    inside = ((np.abs(r["dx"]) < wx) | ((sub == 1) & (r["hasPhi"] == 0))) & \
                             ((np.abs(r["dy"]) < wy) | ((sub == 1) & (r["hasZed"] == 0)))
                    lost = np.sum(m_sub & (r["isRef"] == 1) & ~inside)
                    fake = np.sum(m_sub & (r["isRef"] == 0) & inside)
                    print(f"  {SUB[sub]:3s} wx={wx:3g} wy={wy:3g}  isRef outside {lost:5d} / {np.sum(m_sub & (r['isRef'] == 1)):5d}"
                          f"   non-isRef inside {fake:5d} / {np.sum(m_sub & (r['isRef'] == 0)):5d}")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        sys.exit(__doc__)
    main(args, "--scan" in sys.argv)
