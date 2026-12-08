#!/usr/bin/env python
"""2018: the DSA cross-cleaning decision (cut "all") from the stored LLPNanoAOD columns, counted from the DSA hits on
AOD, against the same cut from the columns the MiniAOD route rebuilds (rebuild_2018_cfg.py) on the same events.

usage: python -I compare_rebuild.py --ref REF.root [...] --g0 REBUILD_WS0.root --g20 REBUILD_WS20.root
                                    [--json OUT.json] [--discordant OUT.txt] [--sim] [--gen-lxy EDGE ...]

The decision is that of the frozen test, g_vs_ref.decide (../../frozen_test/tools, imported unchanged; its sha256 is
checked against tools.sha256). Each rebuilt record is the reference record with only the rebuilt columns replaced:
DSAMuon_{nSegments, outerEta, outerPhi, muonMatch1..5, muonMatch1..5idx} and Muon_{outerEta, outerPhi}. Kinematics,
displacedID, looseId and the hit counts stay those of the ntuple, so a difference in the decision comes from the
rebuilt columns only.

Variants:
  G        windowScalePt 0 (definition G, fixed 3 x 5 cm windows), the --g0 file
  G2       windowScalePt 20 (its successor), the --g20 file
  G_pfref  G with the stored PF-muon outer direction (splits the DSA columns from the PF direction)
  ctl_half       control: G with both windows halved (1.5 x 2.5 cm), rebuilt offline from DSAMuonSeg of --g0
  ctl_shift      control: G with every segment moved by one window half-width (dx + 3 cm, dy + 5 cm), same way
The offline rebuild from DSAMuonSeg is first checked to give the stored G and G2 match columns exactly.

Exit code 0 only if: the events, DSA rows and Muon rows of the two sides line up (same keys, same multiplicities,
identical DSA pt, eta, phi and Muon pt, charge), the offline rebuild reproduces both stored definitions, and each
control's agreement is below that of G by more than three standard errors (analysis configuration). The agreement
itself is a measurement and has no threshold.

--sim (privately produced simulation, where every job numbered its events from 1, so that run:lumi:event repeats
across jobs): events are keyed by (run, luminosityBlock, event, hash of the list of DSA pt in float32), events without
DSA tracks are dropped on both sides (counted; they hold no DSA muon), and the reference may hold more events than the
rebuild (ntuple files that merge several jobs). The event condition is then: every rebuilt event is found exactly
once in the reference, and no key repeats on either side.
--gen-lxy EDGE ... (simulation): the agreement is also split by the transverse decay length (cm) of the dark photon
(pdgId 32) whose daughter muon is nearest the DSA muon within dR < 0.3 (eta, phi at the vertex); bins between the
edges, the last one open; DSA muons with no such muon are a bin of their own.
"""
import argparse
import hashlib
import json
import os
import sys

import awkward as ak
import numpy as np
import uproot
from scipy.stats import beta

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "..", "..", "frozen_test", "tools")
sys.path.insert(0, TOOLS)
from g_vs_ref import load, decide, keyrec, inreg, dphi  # noqa: E402

NPAT = 5
MATCH = [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
DSA_REB = ["nSegments", "outerEta", "outerPhi"] + MATCH
AUX = ["dsaIdx", "muIdx", "rawId", "subdet", "dx", "dy", "hasPhi", "hasZed", "hitStation", "propOk"]
FAILS = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        FAILS.append(name)


def tool_checksum():
    want = {}
    for line in open(os.path.join(TOOLS, "..", "tools.sha256")):
        h, f = line.split()
        want[os.path.basename(f)] = h
    got = hashlib.sha256(open(os.path.join(TOOLS, "g_vs_ref.py"), "rb").read()).hexdigest()
    check("g_vs_ref.py is the frozen file", got == want.get("g_vs_ref.py"), got[:16])


def simkeys(a):
    """(run, lumi, event, hash of the DSA pt list in float32) per event."""
    fp = [hash(tuple(np.asarray(x, dtype=np.float32).tolist())) for x in ak.to_list(a.DSAMuon_pt)]
    return np.rec.fromarrays([ak.to_numpy(a.run).astype(np.int64), ak.to_numpy(a.luminosityBlock).astype(np.int64),
                              ak.to_numpy(a.event).astype(np.int64), np.array(fp, dtype=np.int64)],
                             names="run,lumi,event,fp")


def gen_lxy(G):
    """Per DSA row: Lxy (cm) of the dark photon of the nearest of its daughter muons within dR < 0.3, else -1."""
    mom = G.GenPart_genPartIdxMother
    pad = lambda x: ak.fill_none(ak.pad_none(x, 1, clip=False), 0)
    safe = ak.where(mom >= 0, mom, 0)
    is_d = (abs(G.GenPart_pdgId) == 13) & (mom >= 0) & (pad(G.GenPart_pdgId)[safe] == 32)
    lxy = np.hypot(G.GenPart_vx - pad(G.GenPart_vx)[safe], G.GenPart_vy - pad(G.GenPart_vy)[safe])
    mu = ak.zip({"eta": G.GenPart_eta[is_d], "phi": G.GenPart_phi[is_d], "lxy": lxy[is_d]})
    pairs = ak.cartesian({"d": ak.zip({"eta": G.DSAMuon_eta, "phi": G.DSAMuon_phi}), "m": mu}, nested=True)
    dr = np.sqrt((pairs.d.eta - pairs.m.eta) ** 2 + dphi(pairs.d.phi, pairs.m.phi) ** 2)
    best = ak.argmin(dr, axis=2, keepdims=True)
    drb = ak.fill_none(ak.flatten(dr[best], axis=2), np.inf)
    lb = ak.fill_none(ak.flatten(pairs.m.lxy[best], axis=2), -1)
    return ak.where(drb < 0.3, lb, -1)


def read_rebuild(f):
    t = uproot.open(f)["Events"]
    br = (["run", "luminosityBlock", "event", "DSAMuon_pt", "DSAMuon_eta", "DSAMuon_phi", "Muon_pt", "Muon_charge",
           "Muon_outerEta", "Muon_outerPhi"] + [f"DSAMuon_{c}" for c in DSA_REB + ["nDTSegments", "nCSCSegments"]]
          + [f"DSAMuonSeg_{c}" for c in AUX])
    return t.arrays(br)


def read_ref_extra(files, gen=False):
    cols = ["DSAMuon_trkNumDTHits", "DSAMuon_trkNumCSCHits", "DSAMuon_nDTSegments", "DSAMuon_nCSCSegments", "Muon_charge"]
    if gen:
        cols += ["DSAMuon_eta", "DSAMuon_phi"] + [f"GenPart_{c}" for c in
                                                   ("pdgId", "genPartIdxMother", "eta", "phi", "vx", "vy")]
    return ak.concatenate([uproot.open(f)["Events"].arrays(cols) for f in files])


def offline_matches(A, scale_pt, half=1.0, shift=(0.0, 0.0)):
    """Match columns rebuilt from DSAMuonSeg, as the producer's G block does: a segment match is shared when the
    propagation reached the chamber, the DSA track has valid hits of that subdetector in the station, and the
    segment is inside the window (DT: x tested only with a phi projection, y only with a z projection); one count
    per chamber; slots sorted by (count, index) downwards; (-1, -1) where the event has fewer PF muons."""
    fl = lambda x: ak.to_numpy(ak.flatten(x))
    nd = ak.to_numpy(ak.num(A.DSAMuon_pt))
    nm = ak.to_numpy(ak.num(A.Muon_pt))
    nx = ak.to_numpy(ak.num(A.DSAMuonSeg_dsaIdx))
    nD = int(nd.sum())
    off = np.concatenate([[0], np.cumsum(nd)[:-1]]).astype(np.int64)
    rd = np.repeat(off, nx) + fl(A.DSAMuonSeg_dsaIdx).astype(np.int64)
    slot = rd * NPAT + fl(A.DSAMuonSeg_muIdx).astype(np.int64)
    raw = fl(A.DSAMuonSeg_rawId).astype(np.int64) & 0xffffffff
    isdt = fl(A.DSAMuonSeg_subdet) == 1
    pt = fl(A.DSAMuon_pt).astype(np.float32)[rd].astype(np.float64)
    scale = np.maximum(1.0, scale_pt / pt) if scale_pt > 0 else np.ones(len(pt))
    wx, wy = 3.0 * half * scale, 5.0 * half * scale
    dx = fl(A.DSAMuonSeg_dx).astype(np.float64) + shift[0]
    dy = fl(A.DSAMuonSeg_dy).astype(np.float64) + shift[1]
    xt = ~isdt | (fl(A.DSAMuonSeg_hasPhi) > 0)
    yt = ~isdt | (fl(A.DSAMuonSeg_hasZed) > 0)
    live = (fl(A.DSAMuonSeg_hitStation) > 0) & (fl(A.DSAMuonSeg_propOk) > 0)
    p = live & (~xt | (np.abs(dx) < wx)) & (~yt | (np.abs(dy) < wy))
    u = np.unique(slot[p] * (1 << 32) + raw[p])
    n = np.zeros(nD * NPAT, np.int32)
    np.add.at(n, u >> 32, 1)
    cnt = n.reshape(nD, NPAT).astype(np.float32)
    idx = np.tile(np.arange(NPAT, dtype=np.float32), (nD, 1))
    absent = idx >= np.repeat(nm, nd)[:, None]
    cnt[absent] = -1
    idx[absent] = -1
    order = np.argsort(-(cnt * 16 + idx), axis=1, kind="stable")
    cnt, idx = np.take_along_axis(cnt, order, 1), np.take_along_axis(idx, order, 1)
    out = {}
    for k in range(NPAT):
        out[f"muonMatch{k + 1}"] = ak.unflatten(cnt[:, k], nd)
        out[f"muonMatch{k + 1}idx"] = ak.unflatten(idx[:, k], nd)
    return out


def replaced(R, G, matches=None, pf_from_ref=False):
    rec = {f: R[f] for f in R.fields}
    for c in DSA_REB:
        rec["DSAMuon_" + c] = G["DSAMuon_" + c]
    if matches is not None:
        for c in MATCH:
            rec["DSAMuon_" + c] = matches[c]
    if not pf_from_ref:
        rec["Muon_outerEta"], rec["Muon_outerPhi"] = G.Muon_outerEta, G.Muon_outerPhi
    return ak.zip(rec, depth_limit=1)


def binom(k, n):
    if n == 0:
        return None, None, None, None
    p = k / n
    lo = beta.ppf(0.15865, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(0.84135, k + 1, n - k) if k < n else 1.0
    return p, float(np.sqrt(p * (1 - p) / n)), float(lo), float(hi)


def table(dR, dG, mask, lab):
    kR, kG = dR["keep_" + lab], dG["keep_" + lab]
    c = lambda x: int(ak.sum(mask & x))
    t = {"n": c(kR | ~kR), "kept_both": c(kR & kG), "kept_ref_removed_reb": c(kR & ~kG),
         "removed_ref_kept_reb": c(~kR & kG), "removed_both": c(~kR & ~kG),
         "kept_near_ref": c(kR & dR["near_" + lab]), "kept_near_reb": c(kG & dG["near_" + lab])}
    p, e, lo, hi = binom(t["kept_both"] + t["removed_both"], t["n"])
    t.update(agreement=p, err=e, cp68=[lo, hi])
    rem = t["removed_ref_kept_reb"] + t["removed_both"]
    t["removed_also_removed"] = t["removed_both"] / rem if rem else None
    t["kept_near_ratio"] = t["kept_near_reb"] / t["kept_near_ref"] if t["kept_near_ref"] else None
    return t


def fmt(t):
    if t["n"] == 0:
        return "%8d  (empty)" % 0
    r = t["kept_near_ratio"]
    return "%8d  %.5f +- %.5f [%.5f, %.5f]  %6d %6d  %6d %6d  %s" % (
        t["n"], t["agreement"], t["err"], t["cp68"][0], t["cp68"][1], t["kept_ref_removed_reb"],
        t["removed_ref_kept_reb"], t["kept_near_ref"], t["kept_near_reb"], "%.3f" % r if r is not None else "-")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", nargs="+", required=True)
    ap.add_argument("--g0", required=True)
    ap.add_argument("--g20", required=True)
    ap.add_argument("--json", default="")
    ap.add_argument("--discordant", default="")
    ap.add_argument("--sim", action="store_true", help="privately produced simulation: see the module doc")
    ap.add_argument("--gen-lxy", nargs="+", type=float, default=None, help="bin edges (cm) of the dark-photon Lxy split")
    a = ap.parse_args()
    tool_checksum()

    R = load(a.ref)
    RX = read_ref_extra(a.ref, gen=a.gen_lxy is not None)
    G0, G20 = read_rebuild(a.g0), read_rebuild(a.g20)
    res = {"ref_files": a.ref, "g0": a.g0, "g20": a.g20, "sim": a.sim}

    # ---- line-up ----
    if a.sim:
        has = lambda x: ak.to_numpy(ak.num(x.DSAMuon_pt) > 0)
        res["events_without_dsa_dropped"] = {"ref": int((~has(R)).sum()), "g0": int((~has(G0)).sum()),
                                             "g20": int((~has(G20)).sum())}
        print("events without DSA tracks, dropped:", res["events_without_dsa_dropped"])
        mR = has(R)
        R, RX, G0, G20 = R[mR], RX[mR], G0[has(G0)], G20[has(G20)]
        kR, k0, k20 = simkeys(R), simkeys(G0), simkeys(G20)
    else:
        kR, k0, k20 = keyrec(R), keyrec(G0), keyrec(G20)
    res["events"] = {"ref": len(kR), "g0": len(k0), "g20": len(k20)}
    print("events: ref %d, rebuild ws0 %d, ws20 %d" % (len(kR), len(k0), len(k20)))
    check("no duplicated event key", all(len(k) == len(np.unique(k)) for k in (kR, k0, k20)))
    if a.sim:
        n0, n20 = len(np.intersect1d(kR, k0)), len(np.intersect1d(kR, k20))
        check("every rebuilt event found once in the reference", n0 == len(k0) == len(k20) == n20,
              "%d/%d, %d/%d; reference events not rebuilt: %d" % (n0, len(k0), n20, len(k20), len(kR) - n0))
        res["ref_events_not_rebuilt"] = len(kR) - n0
    else:
        check("same event set on the three sides", len(kR) == len(k0) == len(k20) and
              len(np.intersect1d(kR, k0)) == len(kR) and len(np.intersect1d(kR, k20)) == len(kR))
    _, iR, i0 = np.intersect1d(kR, k0, return_indices=True)
    _, iR2, i20 = np.intersect1d(kR, k20, return_indices=True)
    assert np.array_equal(iR, iR2)
    R, RX, G0, G20 = R[iR], RX[iR], G0[i0], G20[i20]
    for nm, G in (("ws0", G0), ("ws20", G20)):
        same_nd = ak.all(ak.num(R.DSAMuon_pt) == ak.num(G.DSAMuon_pt))
        same_nm = ak.all(ak.num(R.Muon_pt) == ak.num(G.Muon_pt))
        check(f"{nm}: same DSA and Muon multiplicity in every event", bool(same_nd and same_nm))
        if not (same_nd and same_nm):
            sys.exit(1)
        dsa_id = ak.sum((R.DSAMuon_pt == G.DSAMuon_pt) & (R.DSAMuon_eta == G.DSAMuon_eta) & (R.DSAMuon_phi == G.DSAMuon_phi))
        nds = int(ak.sum(ak.num(R.DSAMuon_pt)))
        check(f"{nm}: DSA pt, eta, phi identical row by row", int(dsa_id) == nds, f"{int(dsa_id)}/{nds}")
        mu_id = ak.sum((R.Muon_pt == G.Muon_pt) & (RX.Muon_charge == G.Muon_charge))
        nmu = int(ak.sum(ak.num(R.Muon_pt)))
        check(f"{nm}: Muon pt and charge identical row by row", int(mu_id) == nmu, f"{int(mu_id)}/{nmu}")
    res["dsa_rows"], res["muon_rows"] = nds, nmu

    # ---- offline rebuild from the auxiliary table reproduces the stored definitions ----
    for nm, G, s in (("G (ws0)", G0, 0.0), ("G2 (ws20)", G20, 20.0)):
        m = offline_matches(G, s)
        nd = sum(int(ak.sum(m[c] != G["DSAMuon_" + c])) for c in MATCH)
        check(f"offline rebuild from DSAMuonSeg gives the stored {nm} match columns", nd == 0, f"{nd} values differ")
    m_half = offline_matches(G0, 0.0, half=0.5)
    m_shift = offline_matches(G0, 0.0, shift=(3.0, 5.0))

    variants = {"G": replaced(R, G0), "G2": replaced(R, G20), "G_pfref": replaced(R, G0, pf_from_ref=True),
                "ctl_half": replaced(R, G0, m_half), "ctl_shift": replaced(R, G0, m_shift)}
    dR = decide(R)
    dV = {k: decide(v) for k, v in variants.items()}
    sel = dR["sel"]
    check("selection identical on both sides", all(bool(ak.all(d["sel"] == sel)) for d in dV.values()))
    reg = dR["reg"]
    ndt, ncsc = RX.DSAMuon_trkNumDTHits, RX.DSAMuon_trkNumCSCHits
    sub = {"DT only": (ndt > 0) & (ncsc == 0), "CSC only": (ndt == 0) & (ncsc > 0), "DT and CSC": (ndt > 0) & (ncsc > 0)}
    many = ak.broadcast_arrays(ak.num(R.Muon_pt) > NPAT, R.DSAMuon_pt)[0]
    lxybins = {}
    if a.gen_lxy is not None:
        lxy = gen_lxy(RX)
        e = list(a.gen_lxy)
        for lo, hi in zip(e, e[1:] + [np.inf]):
            lxybins["gen Lxy %g-%g cm" % (lo, hi)] = (lxy >= lo) & (lxy < hi)
        lxybins["no gen muon dR<0.3"] = lxy < 0

    # the 29 of the y2018 README: kept (analysis configuration), all good PF muons within dR < 0.4 at row >= 5
    good_v = ((R.Muon_looseId > 0) & (R.Muon_pt > 5) & (abs(R.Muon_eta) < 2.4) &
              (R.Muon_trkNumDTHits + R.Muon_trkNumCSCHits > 3) & ~inreg(R.Muon_eta, R.Muon_phi))
    pairs = ak.cartesian({"d": ak.zip({"eta": R.DSAMuon_eta, "phi": R.DSAMuon_phi}),
                          "m": ak.zip({"eta": R.Muon_eta, "phi": R.Muon_phi, "good": good_v,
                                       "i": ak.local_index(R.Muon_pt)})}, nested=True)
    nearp = (np.sqrt((pairs.d.eta - pairs.m.eta) ** 2 + dphi(pairs.d.phi, pairs.m.phi) ** 2) < 0.4) & pairs.m.good
    beyond = ak.any(nearp & (pairs.m.i >= NPAT), axis=2) & ~ak.any(nearp & (pairs.m.i < NPAT), axis=2)
    conf = sel & ~reg & dR["keep_v"] & beyond
    res["confounder_kept_all_near_good_beyond_row4"] = int(ak.sum(conf))
    print("selected DSA muons kept (analysis configuration) whose good PF muons within dR < 0.4 are all at row >= 5:",
          int(ak.sum(conf)), "(y2018 README: 29)")

    pops = {"analysis configuration (veto), outside the DSA veto region": ("v", sel & ~reg),
            "analysis configuration (veto), inside the DSA veto region": ("v", sel & reg),
            "no eta-phi veto, all selected": ("nv", sel)}
    hdr = "%-36s %8s  %-40s %6s %6s  %6s %6s  %s" % ("", "n", "agreement +- binomial [CP 68%]", "K->R", "R->K",
                                                    "KNref", "KNreb", "ratio")
    print("\nK->R: kept by the stored columns, removed by the rebuilt ones; R->K the other way. KN: kept and near a good"
          " PF muon (dR < 0.4).")
    res["tables"] = {}
    for pname, (lab, m) in pops.items():
        print("\n== " + pname + " ==\n" + hdr)
        res["tables"][pname] = {}
        for vn, dG in dV.items():
            t = table(dR, dG, m, lab)
            res["tables"][pname][vn] = t
            print("%-36s %s" % (vn, fmt(t)))
            if vn not in ("G", "G2"):
                continue
            for sn, sm in sub.items():
                t = table(dR, dG, m & sm, lab)
                res["tables"][pname][f"{vn} | {sn}"] = t
                print("%-36s %s" % (f"  {vn} | {sn}", fmt(t)))
            for cn, cm in [("events with > 5 Muon rows", m & many), ("the kept-beyond-row-4 muons", m & conf),
                           ("without those two", m & ~many & ~conf)] + [(k, m & v) for k, v in lxybins.items()]:
                t = table(dR, dG, cm, lab)
                res["tables"][pname][f"{vn} | {cn}"] = t
                print("%-36s %s" % (f"  {vn} | {cn}", fmt(t)))

    # ---- per-column agreement on the selected DSA muons ----
    print("\n== per-column agreement, selected DSA muons (n = %d) ==" % int(ak.sum(sel)))
    res["columns"] = {}
    ref_cols = {"nSegments": R.DSAMuon_nSegments, "nDTSegments": RX.DSAMuon_nDTSegments,
                "nCSCSegments": RX.DSAMuon_nCSCSegments}
    for c in MATCH:
        ref_cols[c] = R["DSAMuon_" + c]
    nsel = int(ak.sum(sel))
    for vn, G in (("G", G0), ("G2", G20)):
        res["columns"][vn] = {}
        for c, rc in ref_cols.items():
            k = int(ak.sum(sel & (rc == G["DSAMuon_" + c])))
            res["columns"][vn][c] = k
            p, e, _, _ = binom(k, nsel)
            print("%-4s %-15s %7d / %d  %.5f +- %.5f" % (vn, c, k, nsel, p, e))
        pair_ok = sel
        for kk in range(1, 6):
            pair_ok = pair_ok & (R[f"DSAMuon_muonMatch{kk}"] == G[f"DSAMuon_muonMatch{kk}"]) & (
                R[f"DSAMuon_muonMatch{kk}idx"] == G[f"DSAMuon_muonMatch{kk}idx"])
        k = int(ak.sum(pair_ok))
        res["columns"][vn]["all ten match columns"] = k
        print("%-4s %-15s %7d / %d  %.5f" % (vn, "all 10 match", k, nsel, k / nsel))
        # counts per PF muon index, independent of the slot order (ties)
        def per_index(A):
            cols = []
            for j in range(NPAT):
                v = ak.zeros_like(A.DSAMuon_pt) - 1
                for kk in range(1, 6):
                    v = ak.where(A[f"DSAMuon_muonMatch{kk}idx"] == j, A[f"DSAMuon_muonMatch{kk}"], v)
                cols.append(v)
            return cols
        same = sel
        for x, y in zip(per_index(R), per_index(G)):
            same = same & (x == y)
        k = int(ak.sum(same))
        res["columns"][vn]["shared count per PF index (first five)"] = k
        print("%-4s %-15s %7d / %d  %.5f" % (vn, "count per idx", k, nsel, k / nsel))

    # ---- discordant muons of G and G2, analysis configuration, outside the region ----
    if a.discordant:
        lines = []
        for vn in ("G", "G2"):
            dG, V = dV[vn], variants[vn]
            disc = sel & ~reg & (dR["keep_v"] != dG["keep_v"])
            bc = lambda x: ak.to_numpy(ak.flatten(ak.broadcast_arrays(x, R.DSAMuon_pt)[0][disc]))
            f = lambda x: ak.to_numpy(ak.flatten(x[disc]))
            cols = [bc(R.run), bc(R.luminosityBlock), bc(R.event), f(ak.local_index(R.DSAMuon_pt)), f(R.DSAMuon_pt),
                    f(R.DSAMuon_eta), f(R.DSAMuon_phi), f(dR["keep_v"]), f(dG["keep_v"]),
                    f(ndt), f(ncsc), f(R.DSAMuon_nSegments), f(V.DSAMuon_nSegments)]
            for kk in range(1, 4):
                cols += [f(R[f"DSAMuon_muonMatch{kk}"]), f(R[f"DSAMuon_muonMatch{kk}idx"]),
                         f(V[f"DSAMuon_muonMatch{kk}"]), f(V[f"DSAMuon_muonMatch{kk}idx"])]
            cols += [f(R.DSAMuon_outerEta), f(V.DSAMuon_outerEta), f(R.DSAMuon_outerPhi), f(V.DSAMuon_outerPhi), f(beyond), bc(ak.num(R.Muon_pt))]
            for row in zip(*cols):
                lines.append(vn + " %d:%d:%d dsa %d pt %.2f eta %.3f phi %.3f keep ref/reb %d/%d DThits %d CSChits %d "
                             "nSeg %g/%g m1 %g(%g)/%g(%g) m2 %g(%g)/%g(%g) m3 %g(%g)/%g(%g) outerEta %.3f/%.3f "
                             "outerPhi %.3f/%.3f beyond4 %d nMuon %d" % row)
        open(a.discordant, "w").write("\n".join(lines) + "\n")
        print("\n%d discordant rows (G and G2, analysis configuration, outside the region) written to %s" %
              (len(lines), a.discordant))

    # ---- controls must lower the agreement ----
    pn = "analysis configuration (veto), outside the DSA veto region"
    g = res["tables"][pn]["G"]
    for cn in ("ctl_half", "ctl_shift"):
        c = res["tables"][pn][cn]
        d = g["agreement"] - c["agreement"]
        s = np.hypot(g["err"], c["err"])
        check(f"control {cn} lowers the agreement by > 3 sigma", d > 3 * s,
              "%.5f -> %.5f (%.1f sigma)" % (g["agreement"], c["agreement"], d / s if s else np.inf))
    res["fails"] = FAILS
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1, default=float)
    print("\nRESULT:", "checks pass" if not FAILS else "checks FAIL: " + "; ".join(FAILS))
    sys.exit(0 if not FAILS else 1)


if __name__ == "__main__":
    main()
