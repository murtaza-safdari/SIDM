#!/usr/bin/env python
"""The cross-cleaning cut on control samples with known truth, data and simulation alike.

Z -> mumu (duplicate removal): events with HLT_IsoMu24; tag = PF muon with tightId, pt > 26 GeV, |eta| < 2.4,
  pfRelIso04_all < 0.15, within dR < 0.1 of an IsoMu24 trigger object (TrigObj id 13 with filter bits Iso and 1mu);
  probe = good PF muon (frozen-test definition: looseId, pt > 5 GeV, |eta| < 2.4, DT + CSC hits > 3) with pt > 20 GeV,
  opposite charge to the tag; every (tag, probe) pair with 70 < m < 111 GeV is written (window and sidebands are applied
  when reading). Probe DSA muon = the selected DSA muon (pt > 10 GeV, |eta| < 2.4, displacedID) closest to the probe
  within dR < 0.2 at the vertex.
J/psi -> mumu (sibling false removal): events with HLT_Dimuon25_Jpsi; every pair of opposite-charge good PF muons with
  2.5 < m < 3.7 GeV and both pt > 5 GeV, written once per ordered (i, j); the DSA muon of i is the DSA muon (pt > 5 GeV,
  |eta| < 2.4, displacedID) closest to i within dR < 0.2 (its distance to j is kept, so that a DSA muon nearer to j
  can be dropped when reading). "removed by j" asks whether cut all fails on the match slot holding PF muon j: the cut
  removes the DSA muon because of j alone, whatever the other slots say.

Decisions, all with g_vs_ref.decide (frozen tools, unchanged) on records of the job's own columns:
  Ours = scaled windows: the record written by frozen_test/tools/g2_make.py from the job file (G2_);
  Wnoy, Wcms: the same record with the match slots of ArbitratedLinkTableProducer's window sets;
  prod: the producer run a second time in the production layout (tables DSAMuonProd, MuonProd), the oracle of this table;
  D1: arbitrated-identity segment link (DSAArb_maxF > 0.49); its "by j" form uses the DSAArbPair row of PF muon j.
The per-slot failures are computed with the formula of g_vs_ref.decide (copied in slot_fail); their OR over the slots
is checked against decide's own decision on every DSA row (the script stops on a difference).

usage: python -I control_samples.py --sample NAME --job JOB.root --g2 G2.root --out DIR
Writes DIR/<NAME>_z.parquet, <NAME>_zseg.parquet, <NAME>_jpsi.parquet, <NAME>_r3info.json.
"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "frozen_test", "tools"))
import numpy as np, awkward as ak, uproot, pandas as pd
import g_vs_ref as gv

MMU = 0.1056583755
WSETS = ["Wnoy", "Wcms"]
EV = ["run", "luminosityBlock", "event", "HLT_IsoMu24", "HLT_Dimuon25_Jpsi"]
MU = ["pt", "eta", "phi", "charge", "tightId", "looseId", "pfRelIso04_all", "trkNumDTHits", "trkNumCSCHits", "gOuterEta", "gOuterPhi"]
TRG = ["id", "pt", "eta", "phi", "filterBits"]
SEG = ["dsaIdx", "muIdx", "subdet", "station", "hasPhi", "hasZed", "hitStation", "propOk", "dx", "dy", "segXErr", "segYErr",
       "trkXErr", "trkYErr", "pullX", "passWnoy", "passWcms", "passWnoyY", "passWcmsY"]


def slot_fail(a):
    """Per DSA row and match slot (k = 1..5): the PF index of the slot and whether cut all fails on it (no eta-phi veto),
    with the formula of g_vs_ref.decide."""
    nmu = ak.num(a.Muon_pt)
    good = (a.Muon_looseId > 0) & (a.Muon_pt > 5) & (abs(a.Muon_eta) < 2.4) & (a.Muon_trkNumDTHits + a.Muon_trkNumCSCHits > 3)
    pad = lambda x: ak.fill_none(ak.pad_none(x, 1, clip=False), 0)
    idxs, fails = [], []
    for k in range(1, 6):
        idx = ak.values_astype(a[f"DSAMuon_muonMatch{k}idx"], np.int64)
        nm = a[f"DSAMuon_muonMatch{k}"]
        valid = (idx >= 0) & (idx < nmu)
        safe = ak.where(valid, idx, 0)
        g = ak.where(valid, pad(good)[safe] > 0, False)
        moe, mop = pad(a.Muon_outerEta)[safe], pad(a.Muon_outerPhi)[safe]
        miss = ((a.DSAMuon_outerEta == -5) & (a.DSAMuon_outerPhi == -5)) | ((moe == -5) & (mop == -5))
        dro = ak.where(miss, np.inf, np.sqrt((a.DSAMuon_outerEta - moe) ** 2 + gv.dphi(a.DSAMuon_outerPhi, mop) ** 2))
        nseg = a.DSAMuon_nSegments
        fr = ak.where(nseg > 0, nm / ak.where(nseg > 0, nseg, 1), ak.where(nm > 0, np.inf, np.nan))
        ok = ((nm < 1) | (dro > 0.1) | (fr < 0.34)) & ((nm < 1) | (fr < 1))
        idxs.append(ak.to_numpy(ak.flatten(ak.where(valid, idx, -1))))
        fails.append(ak.to_numpy(ak.flatten(valid & g & ~ok)))
    return np.stack(idxs, 1), np.stack(fails, 1)


def swap(rec, X, s):
    for k in range(1, 6):
        for x in ("", "idx"):
            rec = ak.with_field(rec, X[f"DSAArb_{s}_muonMatch{k}{x}"], f"DSAMuon_muonMatch{k}{x}")
    return rec


def dr(e1, p1, e2, p2):
    return np.hypot(e1 - e2, gv.dphi(p1, p2))


def mass(pt1, eta1, phi1, pt2, eta2, phi2):
    def p4(pt, eta, phi):
        px, py, pz = pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)
        return np.sqrt(px * px + py * py + pz * pz + MMU * MMU), px, py, pz
    a, b = p4(pt1, eta1, phi1), p4(pt2, eta2, phi2)
    m2 = (a[0] + b[0]) ** 2 - (a[1] + b[1]) ** 2 - (a[2] + b[2]) ** 2 - (a[3] + b[3]) ** 2
    return float(np.sqrt(max(m2, 0.0)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--job", required=True)
    ap.add_argument("--g2", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    t = uproot.open(args.job)["Events"]
    ismc = "GenPart_pdgId" in t.keys()
    X = t.arrays(EV + [f"Muon_{c}" for c in MU] + [f"TrigObj_{c}" for c in TRG]
                 + ["DSAMuon_pt", "DSAMuon_eta", "DSAMuon_phi", "DSAMuon_displacedID", "DSAMuon_G_outerEta", "DSAMuon_G_outerPhi",
                    "DSAMuon_G_nSegments", "DSAArb_maxF", "DSAArb_nArb", "DSAArbPair_dsaIdx", "DSAArbPair_muIdx", "DSAArbPair_nShared",
                    "DSAArbMuPair_j", "DSAArbMuPair_k", "DSAArbMuPair_dist", "DSAArbMuPair_subdet", "DSAArbMuPair_station"]
                 + [f"DSAArb_{s}_muonMatch{k}{x}" for s in WSETS for k in range(1, 6) for x in ("", "idx")]
                 + [f"DSAArbSeg_{c}" for c in SEG])
    O = gv.load([args.g2], "DSAMuon", "G2_", "Muon", ("g2OuterEta", "g2OuterPhi"))
    P = gv.load([args.job], "DSAMuonProd", "", "MuonProd", ("outerEta", "outerPhi"))
    if not (np.array_equal(gv.keyrec(O), gv.keyrec(X)) and np.array_equal(gv.keyrec(P), gv.keyrec(X))):
        sys.exit("event order of the job file and the g2 file differ")
    recs = {"Ours": O, "Wnoy": swap(O, X, "Wnoy"), "Wcms": swap(O, X, "Wcms"), "prod": P}
    info = {"sample": args.sample, "job": args.job, "events": len(X), "mc": ismc}
    keep, sidx, sfail = {}, {}, {}
    for n, r in recs.items():
        d = gv.decide(r)
        keep[n] = ak.to_numpy(ak.flatten(d["keep_nv"]))
        sidx[n], sfail[n] = slot_fail(r)
        bad = int((sfail[n].any(1) != ~keep[n]).sum())
        info[f"slot_or_vs_decide_differs_{n}"] = bad
        if bad:
            sys.exit(f"{n}: per-slot failures do not reproduce decide on {bad} rows")
    nd = ak.to_numpy(ak.num(X.DSAMuon_pt)); off = np.concatenate([[0], np.cumsum(nd)[:-1]])
    maxF = ak.to_numpy(ak.flatten(X.DSAArb_maxF)); nArb = ak.to_numpy(ak.flatten(X.DSAArb_nArb))
    keep["D1"] = ~(maxF > 0.49)
    dsa_outer = (ak.to_numpy(ak.flatten(X.DSAMuon_G_outerEta)), ak.to_numpy(ak.flatten(X.DSAMuon_G_outerPhi)))
    nseg = ak.to_numpy(ak.flatten(X.DSAMuon_G_nSegments))
    L = lambda x: ak.to_list(x)
    ev = {c: ak.to_numpy(X[c]) for c in EV}
    mu = {c: L(X[f"Muon_{c}"]) for c in MU}
    trg = {c: L(X[f"TrigObj_{c}"]) for c in TRG}
    dsa = {c: L(X[f"DSAMuon_{c}"]) for c in ("pt", "eta", "phi", "displacedID")}
    pr = {c: L(X[f"DSAArbPair_{c}"]) for c in ("dsaIdx", "muIdx", "nShared")}
    mp = {c: L(X[f"DSAArbMuPair_{c}"]) for c in ("j", "k", "dist", "subdet", "station")}
    seg = {c: L(X[f"DSAArbSeg_{c}"]) for c in SEG}
    slot_n = {}
    for n in ("Ours", "Wnoy", "Wcms"):   # shared count of each PF muon, from the record's slots
        r = recs[n]
        slot_n[n] = (np.stack([ak.to_numpy(ak.flatten(r[f"DSAMuon_muonMatch{k}idx"])) for k in range(1, 6)], 1),
                     np.stack([ak.to_numpy(ak.flatten(r[f"DSAMuon_muonMatch{k}"])) for k in range(1, 6)], 1))

    def by_j(n, row, j):
        if n == "D1":
            return None
        return bool((sfail[n][row] & (sidx[n][row] == j)).any())

    def d1_by_j(e, d, j):
        na = nArb[off[e] + d]
        for di, mi, sh in zip(pr["dsaIdx"][e], pr["muIdx"][e], pr["nShared"][e]):
            if di == d and mi == j and na > 0 and sh / na > 0.49:
                return True
        return False

    def nshared(n, row, j):
        ii, nn = slot_n[n]
        h = np.flatnonzero(ii[row] == j)
        return float(nn[row][h[0]]) if len(h) else 0.0

    def good(e, i):
        return (mu["looseId"][e][i] > 0 and mu["pt"][e][i] > 5 and abs(mu["eta"][e][i]) < 2.4
                and mu["trkNumDTHits"][e][i] + mu["trkNumCSCHits"][e][i] > 3)

    def closest_dsa(e, i, ptmin):
        best, bd = -1, 0.2
        for d in range(nd[e]):
            if dsa["pt"][e][d] > ptmin and abs(dsa["eta"][e][d]) < 2.4 and dsa["displacedID"][e][d] > 0:
                x = dr(dsa["eta"][e][d], dsa["phi"][e][d], mu["eta"][e][i], mu["phi"][e][i])
                if x < bd:
                    best, bd = d, x
        return best, bd

    zrows, zseg, jrows = [], [], []
    for e in range(len(X)):
        nm = len(mu["pt"][e])
        key = dict(run=int(ev["run"][e]), lumi=int(ev["luminosityBlock"][e]), event=int(ev["event"][e]))
        if ev["HLT_IsoMu24"][e]:
            for ti in range(nm):
                if not (mu["tightId"][e][ti] and mu["pt"][e][ti] > 26 and abs(mu["eta"][e][ti]) < 2.4 and mu["pfRelIso04_all"][e][ti] < 0.15):
                    continue
                if not any(trg["id"][e][o] == 13 and (trg["filterBits"][e][o] & 2) and (trg["filterBits"][e][o] & 8)
                           and dr(trg["eta"][e][o], trg["phi"][e][o], mu["eta"][e][ti], mu["phi"][e][ti]) < 0.1 for o in range(len(trg["id"][e]))):
                    continue
                for pi in range(nm):
                    if pi == ti or not good(e, pi) or mu["pt"][e][pi] <= 20 or mu["charge"][e][pi] == mu["charge"][e][ti]:
                        continue
                    m = mass(mu["pt"][e][ti], mu["eta"][e][ti], mu["phi"][e][ti], mu["pt"][e][pi], mu["eta"][e][pi], mu["phi"][e][pi])
                    if not 70 < m < 111:
                        continue
                    d, ddr = closest_dsa(e, pi, 10)
                    row = dict(key, tag=ti, probe=pi, mass=m, probe_pt=mu["pt"][e][pi], probe_eta=mu["eta"][e][pi], dsa=d,
                               dr_dsa_probe=ddr if d >= 0 else np.nan, probe_in_first5=pi < 5)
                    if d >= 0:
                        r = off[e] + d
                        row.update(dsa_pt=dsa["pt"][e][d], dsa_eta=dsa["eta"][e][d], nseg=nseg[r])
                        for n in ("Ours", "Wnoy", "Wcms", "prod", "D1"):
                            row["removed_" + n] = bool(~keep[n][r])
                        for n in ("Ours", "Wnoy", "Wcms", "prod"):
                            row["removed_by_probe_" + n] = by_j(n, r, pi)
                        row["removed_by_probe_D1"] = d1_by_j(e, d, pi)
                        for n in ("Ours", "Wnoy", "Wcms"):
                            row["n_probe_" + n] = nshared(n, r, pi)
                        oe, op = dsa_outer[0][r], dsa_outer[1][r]
                        pe, pp = mu["gOuterEta"][e][pi], mu["gOuterPhi"][e][pi]
                        row["dr_outer"] = dr(oe, op, pe, pp) if (oe > -900 and pe > -900 and not (pe == -5 and pp == -5)) else np.nan
                        for s in range(len(seg["dsaIdx"][e])):
                            if seg["dsaIdx"][e][s] == d and seg["muIdx"][e][s] == pi:
                                zseg.append(dict(key, tag=ti, probe=pi, mass=m, dsa_pt=dsa["pt"][e][d], dsa_eta=dsa["eta"][e][d],
                                                 **{c: seg[c][e][s] for c in SEG if c not in ("dsaIdx", "muIdx")}))
                    zrows.append(row)
        if ev["HLT_Dimuon25_Jpsi"][e]:
            for i in range(nm):
                for j in range(nm):
                    if i == j or not (good(e, i) and good(e, j)) or mu["charge"][e][i] == mu["charge"][e][j]:
                        continue
                    m = mass(mu["pt"][e][i], mu["eta"][e][i], mu["phi"][e][i], mu["pt"][e][j], mu["eta"][e][j], mu["phi"][e][j])
                    if not 2.5 < m < 3.7:
                        continue
                    d, ddr = closest_dsa(e, i, 5)
                    lo, hi = min(i, j), max(i, j)
                    dist, sub, st = np.nan, 0, 0
                    for a_, b_, x_, s_, t_ in zip(mp["j"][e], mp["k"][e], mp["dist"][e], mp["subdet"][e], mp["station"][e]):
                        if a_ == lo and b_ == hi:
                            dist, sub, st = (x_ if x_ >= 0 else np.nan), s_, t_
                    row = dict(key, i=i, j=j, mass=m, pt_i=mu["pt"][e][i], pt_j=mu["pt"][e][j], eta_i=mu["eta"][e][i],
                               dr_vtx=dr(mu["eta"][e][i], mu["phi"][e][i], mu["eta"][e][j], mu["phi"][e][j]),
                               station_dist=dist, station_subdet=sub, station=st, j_in_first5=j < 5, dsa=d,
                               dr_dsa_i=ddr if d >= 0 else np.nan)
                    if d >= 0:
                        r = off[e] + d
                        row.update(dsa_pt=dsa["pt"][e][d], dsa_eta=dsa["eta"][e][d],
                                   dr_dsa_j=dr(dsa["eta"][e][d], dsa["phi"][e][d], mu["eta"][e][j], mu["phi"][e][j]))
                        for n in ("Ours", "Wnoy", "Wcms", "prod"):
                            row["removed_by_j_" + n] = by_j(n, r, j)
                            row["removed_" + n] = bool(~keep[n][r])
                        row["removed_by_j_D1"] = d1_by_j(e, d, j)
                        row["removed_D1"] = bool(~keep["D1"][r])
                        for n in ("Ours", "Wnoy", "Wcms"):
                            row["n_j_" + n] = nshared(n, r, j)
                    jrows.append(row)
    for name, rows in (("z", zrows), ("zseg", zseg), ("jpsi", jrows)):
        df = pd.DataFrame(rows)
        df.insert(0, "sample", args.sample)
        df.to_parquet(os.path.join(args.out, f"{args.sample}_{name}.parquet"), index=False)
        info[f"rows_{name}"] = len(df)
    json.dump(info, open(os.path.join(args.out, f"{args.sample}_r3info.json"), "w"), indent=1)
    print(json.dumps(info))


if __name__ == "__main__":
    main()
