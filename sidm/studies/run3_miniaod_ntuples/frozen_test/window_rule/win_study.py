#!/usr/bin/env python
"""Offline study of the two inputs of definition G that differ from the reference at low pT: the window in which the
propagated DSA track finds a PAT muon's segments, and the outer directions. Reads the auxiliary segment table of a
file made with writeAux = True (one row per DSA muon, PAT muon among the first five, chamber and segment match) and
recomputes the shared counts and the decision of cut "all" for other windows, with G's own outer directions, with the
reference's PF outer direction, and with the reference's on both sides.

Object-level counts only: no event selection is applied and no event-level yield is printed.

usage: python -I win_study.py TAG --ref REF.root [...] --aux AUX.root [...]
       [--ref-dsa-table T --ref-prefix P --ref-mu-table M] [--g-dsa-table T --g-prefix P --g-mu-table M]
       [--g-mu-outer ETA PHI] [--aux-table DSAMuonSeg] [--ref-nseg-ceil6]
"""
import argparse, os, sys
import numpy as np, awkward as ak, uproot
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I does not add the script directory
from g_vs_ref import load, decide, keyrec, dphi

AUX = ["dsaIdx", "muIdx", "rawId", "subdet", "station", "dx", "dy", "hasPhi", "hasZed", "hitStation", "propOk", "shared"]
NS = 8  # pair slots per DSA row (PAT muon rows 0-7; the producer fills 0-4)


def fixed(x, y):
    return lambda pt, sub, st: (np.full(pt.shape, float(x)), np.full(pt.shape, float(y)))


def ptscale(p0, power=1.0):
    return lambda pt, sub, st: (3 * np.maximum(1, (p0 / pt) ** power), 5 * np.maximum(1, (p0 / pt) ** power))


def yscale(p0):
    return lambda pt, sub, st: (np.full(pt.shape, 3.0), 5 * np.maximum(1, p0 / pt))


def xscale(p0):
    return lambda pt, sub, st: (3 * np.maximum(1, p0 / pt), np.full(pt.shape, 5.0))


VARIANTS = [("3 x 5 (frozen)", fixed(3, 5)), ("4 x 8", fixed(4, 8)), ("5 x 10", fixed(5, 10)), ("6 x 15", fixed(6, 15)),
            ("10 x 20", fixed(10, 20)), ("20 x 40", fixed(20, 40)),
            ("(3 x 5) * max(1, 20/pT)", ptscale(20)), ("(3 x 5) * max(1, 30/pT)", ptscale(30)),
            ("(3 x 5) * max(1, 40/pT)", ptscale(40)), ("(3 x 5) * max(1, 60/pT)", ptscale(60)),
            ("(3 x 5) * max(1, (20/pT)^2)", ptscale(20, 2.0)), ("(3 x 5) * max(1, (30/pT)^2)", ptscale(30, 2.0)),
            ("3 x 5*max(1, 40/pT)  (y only)", yscale(40)), ("3*max(1, 40/pT) x 5  (x only)", xscale(40))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tag")
    ap.add_argument("--ref", nargs="+", required=True)
    ap.add_argument("--aux", nargs="+", required=True)
    ap.add_argument("--ref-dsa-table", default="DSAMuon")
    ap.add_argument("--ref-prefix", default="")
    ap.add_argument("--ref-mu-table", default="Muon")
    ap.add_argument("--ref-nseg-ceil6", action="store_true")
    ap.add_argument("--g-dsa-table", default="DSAMuon")
    ap.add_argument("--g-prefix", default="G_")
    ap.add_argument("--g-mu-table", default="Muon")
    ap.add_argument("--g-mu-outer", nargs=2, default=["gOuterEta", "gOuterPhi"])
    ap.add_argument("--aux-table", default="DSAMuonSeg")
    a = ap.parse_args()

    R = load(a.ref, a.ref_dsa_table, a.ref_prefix, a.ref_mu_table, ("outerEta", "outerPhi"), a.ref_nseg_ceil6)
    G = load(a.aux, a.g_dsa_table, a.g_prefix, a.g_mu_table, tuple(a.g_mu_outer))
    X = ak.concatenate([uproot.open(f)["Events"].arrays([f"{a.aux_table}_{c}" for c in AUX]) for f in a.aux])
    kR, kG = keyrec(R), keyrec(G)
    _, iR, iG = np.intersect1d(kR, kG, return_indices=True)
    R, G, X = R[iR], G[iG], X[iG]
    same = ak.to_numpy((ak.num(R.DSAMuon_pt) == ak.num(G.DSAMuon_pt)) & (ak.num(R.Muon_pt) == ak.num(G.Muon_pt)))
    R, G, X = R[same], G[same], X[same]
    nev = len(R)
    print(f"{a.tag}: events joined {len(iR)}, with equal DSA and Muon row counts {nev}")

    fl = lambda x: ak.to_numpy(ak.flatten(x))
    nd = ak.to_numpy(ak.num(G.DSAMuon_pt)); nm = ak.to_numpy(ak.num(G.Muon_pt))
    nD = int(nd.sum())
    dsa_off = np.concatenate([[0], np.cumsum(nd)[:-1]]); mu_off = np.concatenate([[0], np.cumsum(nm)[:-1]])
    evd = np.repeat(np.arange(nev), nd)
    dR_, dG_ = decide(R), decide(G)
    sel = fl(dR_["sel"]); near = fl(dR_["near_nv"]); keepR = fl(dR_["keep_nv"]); keepG = fl(dG_["keep_nv"])
    assert (fl(dG_["sel"]) == sel).all()
    pt = fl(G.DSAMuon_pt).astype(float); eta = fl(G.DSAMuon_eta).astype(float)
    nsegG = fl(G.DSAMuon_nSegments).astype(float); nsegR = fl(R.DSAMuon_nSegments).astype(float)
    dEtaG, dPhiG = fl(G.DSAMuon_outerEta).astype(float), fl(G.DSAMuon_outerPhi).astype(float)
    dEtaR, dPhiR = fl(R.DSAMuon_outerEta).astype(float), fl(R.DSAMuon_outerPhi).astype(float)
    goodf = fl((R.Muon_looseId > 0) & (R.Muon_pt > 5) & (abs(R.Muon_eta) < 2.4) & (R.Muon_trkNumDTHits + R.Muon_trkNumCSCHits > 3))
    mEtaG, mPhiG = fl(G.Muon_outerEta).astype(float), fl(G.Muon_outerPhi).astype(float)
    mEtaR, mPhiR = fl(R.Muon_outerEta).astype(float), fl(R.Muon_outerPhi).astype(float)
    mPt = fl(R.Muon_pt).astype(float)

    # pair slots: slot = (global DSA row) * NS + (PAT muon row)
    sd = np.repeat(np.arange(nD), NS); sm = np.tile(np.arange(NS), nD)
    exists = sm < nm[evd][sd]
    gm = np.where(exists, mu_off[evd][sd] + sm, 0)
    good = exists & goodf[gm]
    pfG = (mEtaG[gm], mPhiG[gm]); pfR = (mEtaR[gm], mPhiR[gm]); pfPt = np.where(exists, mPt[gm], 0)

    def slots_from_columns(A):
        n = np.zeros(nD * NS, np.int32); past = 0
        for k in range(1, 6):
            idx = fl(A[f"DSAMuon_muonMatch{k}idx"]).astype(np.int64); c = fl(A[f"DSAMuon_muonMatch{k}"])
            v = (idx >= 0) & (c > 0)
            past += int((v & (idx >= NS)).sum())
            v &= idx < NS
            n[np.arange(nD)[v] * NS + idx[v]] = c[v].astype(np.int32)
        return n, past
    nref, pastR = slots_from_columns(R); nGst, pastG = slots_from_columns(G)

    def decision(n, nseg, dsa, pf):
        ns = nseg[sd]
        fr = np.where(ns > 0, n / np.where(ns > 0, ns, 1), np.where(n > 0, np.inf, np.nan))
        miss = ((dsa[0][sd] == -5) & (dsa[1][sd] == -5)) | ((pf[0] == -5) & (pf[1] == -5))
        dro = np.where(miss, np.inf, np.sqrt((dsa[0][sd] - pf[0]) ** 2 + dphi(dsa[1][sd], pf[1]) ** 2))
        with np.errstate(invalid="ignore"):
            ok = ((n < 1) | (dro > 0.1) | (fr < 0.34)) & ((n < 1) | (fr < 1))
        rem = np.zeros(nD, bool); rem[sd[good & ~ok]] = True
        return ~rem

    # controls of the pair-level code against the stored columns
    c1 = decision(nref, nsegR, (dEtaR, dPhiR), pfR); c2 = decision(nGst, nsegG, (dEtaG, dPhiG), pfG)
    print(f"control: pair-level decision from the stored reference columns differs from decide() on {int((c1 != keepR)[sel].sum())} selected rows; from the stored G columns on {int((c2 != keepG)[sel].sum())}; match indices >= {NS}: ref {pastR}, G {pastG}")

    # aux rows
    nx = ak.to_numpy(ak.num(X[f"{a.aux_table}_dsaIdx"]))
    g = lambda c: fl(X[f"{a.aux_table}_{c}"])
    rd = np.repeat(dsa_off, nx) + g("dsaIdx"); rmu = g("muIdx").astype(np.int64)
    slot = rd * NS + rmu
    raw = g("rawId").astype(np.int64) & 0xffffffff
    sub, st = g("subdet").astype(np.int64), g("station").astype(np.int64)
    dx, dy = g("dx").astype(float), g("dy").astype(float)
    hasPhi, hasZed = g("hasPhi") > 0, g("hasZed") > 0
    live = (g("hitStation") > 0) & (g("propOk") > 0)
    rpt = pt[rd]
    isdt = sub == 1
    xt = ~isdt | hasPhi; yt = ~isdt | hasZed   # coordinate is tested

    def passrow(wx, wy):
        return live & (~xt | (np.abs(dx) < wx)) & (~yt | (np.abs(dy) < wy))

    def count(p, per_station=False):
        key2 = (sub * 8 + st) if per_station else raw
        u = np.unique(slot[p] * (1 << 32) + key2[p])
        n = np.zeros(nD * NS, np.int32); np.add.at(n, u >> 32, 1)
        return n

    p0 = passrow(3.0, 5.0); n0 = count(p0)
    print(f"control: rows {len(slot)}; frozen-window pass differs from the stored 'shared' flag on {int((p0 != (g('shared') > 0)).sum())} rows; recomputed counts differ from the stored G counts on {int((n0 != nGst).sum())} pair slots")

    rel = good & sel[sd]
    print(f"selected DSA {int(sel.sum())}; pairs (selected DSA, good PF muon among rows 0-{NS-1}) {int(rel.sum())}; of which the reference shares >= 1 segment: {int((rel & (nref >= 1)).sum())}")

    def report(name, n):
        out = []
        for lab, dsa, pf in (("G dirs", (dEtaG, dPhiG), pfG), ("PF ref dir", (dEtaG, dPhiG), pfR), ("both ref dirs", (dEtaR, dPhiR), pfR)):
            k = decision(n, nsegG, dsa, pf)
            kb = int((keepR & k)[sel].sum()); a_ = int((keepR & ~k)[sel].sum()); b_ = int((~keepR & k)[sel].sum())
            nr = int((keepR & near)[sel].sum()); nv = int((k & near)[sel].sum())
            out.append(f"{lab}: refK/varR {a_:3d} refR/varK {b_:3d} near {nv}/{nr}={nv / max(nr, 1):.3f}")
        lo = int((rel & (nref >= 1) & (n < nref)).sum()); hi = int((rel & (nref >= 1) & (n > nref)).sum())
        fs = int((rel & (nref == 0) & (n >= 1)).sum())
        print(f"{name:34s} | " + " | ".join(out) + f" | pairs n<ref {lo} n>ref {hi} ref=0&n>=1 {fs}")

    print("\nwindow variant                     | decision vs reference (selected DSA; refK/varR = reference kept, variant removed; near = kept with a good PF muon within 0.4, variant/reference) | pair-level counts")
    report("stored G columns", nGst)
    for name, w in VARIANTS:
        wx, wy = w(rpt, sub, st)
        p = passrow(wx, wy)
        report(name, count(p))
        report(name + " /station", count(p, True))
    report("reference counts, G nSegments", nref)

    # chambers the frozen window misses: per pair with a deficit, the (nref - n) unshared live chambers closest to the window
    deficit = np.where(rel, nref - n0, 0)
    cand = live & ~p0 & (deficit[slot] > 0)
    met = np.maximum(np.where(xt, np.abs(dx) / 3.0, 0), np.where(yt, np.abs(dy) / 5.0, 0))
    # chambers already shared are excluded
    shared_ch = set((slot[p0] * (1 << 32) + raw[p0]).tolist())
    ck = slot * (1 << 32) + raw
    cand &= ~np.isin(ck, np.fromiter(shared_ch, np.int64, len(shared_ch)))
    ii = np.flatnonzero(cand)
    o = ii[np.lexsort((met[ii], ck[ii]))]
    first = np.ones(len(o), bool); first[1:] = ck[o][1:] != ck[o][:-1]; o = o[first]          # nearest row per chamber
    o = o[np.lexsort((met[o], slot[o]))]
    grp = np.ones(len(o), bool); grp[1:] = slot[o][1:] != slot[o][:-1]
    rank = np.arange(len(o)) - np.maximum.accumulate(np.where(grp, np.arange(len(o)), 0))
    o = o[rank < deficit[slot[o]]]
    tot_def = int(deficit[deficit > 0].sum())
    print(f"\npairs with fewer shared chambers than the reference (frozen window): {int((deficit > 0).sum())}, missing chambers {tot_def}, with a live unshared candidate chamber {len(o)} (the rest: no propagation or no hit station)")
    q = lambda v: "n/a" if len(v) == 0 else "q50 %.1f q90 %.1f max %.1f" % tuple(np.quantile(v, [0.5, 0.9, 1.0]))
    for lab, m in (("DT", isdt[o]), ("CSC", ~isdt[o])):
        for s in (1, 2, 3, 4):
            r = o[m & (st[o] == s)]
            if len(r):
                print(f"  {lab} station {s}: {len(r):4d} | |dx| {q(np.abs(dx[r][xt[r]]))} | |dy| {q(np.abs(dy[r][yt[r]]))} | x fails only {int(((np.abs(dx[r]) >= 3) & xt[r] & ~((np.abs(dy[r]) >= 5) & yt[r])).sum())}, y only {int(((np.abs(dy[r]) >= 5) & yt[r] & ~((np.abs(dx[r]) >= 3) & xt[r])).sum())}, both {int(((np.abs(dx[r]) >= 3) & xt[r] & (np.abs(dy[r]) >= 5) & yt[r]).sum())}")
    for lo_, hi_ in ((10, 15), (15, 20), (20, 30), (30, 1e9)):
        r = o[(rpt[o] >= lo_) & (rpt[o] < hi_)]
        print(f"  DSA pT [{lo_}, {hi_:g}): {len(r):4d} candidate chambers | |dx| {q(np.abs(dx[r][xt[r]]))} | |dy| {q(np.abs(dy[r][yt[r]]))} | |dx|*pT {q(np.abs(dx[r][xt[r]]) * rpt[r][xt[r]])} | |dy|*pT {q(np.abs(dy[r][yt[r]]) * rpt[r][yt[r]])}")
    # pairs the reference does not share at all: how close do their segments come
    z = live & rel[slot] & (nref[slot] == 0)
    for lab, m in (("DT", isdt), ("CSC", ~isdt)):
        r = z & m & xt
        v = np.abs(dx[r])
        print(f"  pairs with reference count 0, {lab} live rows {int(r.sum())}: |dx| < 3: {int((v < 3).sum())}, < 6: {int((v < 6).sum())}, < 10: {int((v < 10).sum())}, < 20: {int((v < 20).sum())}")


if __name__ == "__main__":
    main()
