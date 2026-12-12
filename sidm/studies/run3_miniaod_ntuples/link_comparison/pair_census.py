#!/usr/bin/env python
"""Census per generated dark photon, without the DSA charge.

For every generated dark photon (pdgId 32) with exactly two final-state muons, both with |eta| < 2.4 and pT > PT_GEN GeV,
on the five collimated signal files of the frozen test and on the 52 chunks of the eight 2024 points
(frozen_test/out_of_sample): reconstructed muons are assigned to the nearest dark photon (smallest dR, at the vertex, to
either of its two generated muons; no charge requirement), counted once, when that dR is below 0.3.
  n_pf    good PF muons (looseId, pT > 5 GeV, |eta| < 2.4, DT + CSC hits > 3) assigned to the pair
  n_dsa   selected DSA muons (pT > 10 GeV, |eta| < 2.4, displaced ID, on the reference and the rebuilt side, kinematics
          within 1e-3: the population of the frozen test) assigned to the pair, before the cross-cleaning
  n_kept  of those, the ones method m keeps: reference (the EXONanoAOD columns, segment count corrected), ours (the scaled
          windows of the frozen test's g2 file), D0 (the stored segment matches of the diagnostic file), and on the five
          files D1, D2pp (D1 or position dR < 0.1) and D3 (methods_eval.py tables)
Ideal outcomes of the classes (n_pf, n_dsa): (2, k >= 1) -> 0 kept; (1, 2) -> 1; (0, k) -> k; (1, 1) undetermined.
Every DSA muon on which the reference and ours differ is listed with its class and whether our decision moves the pair
toward or away from the ideal outcome. Per DSA muon the table also holds the good PF muons whose slot removes it, for the
reference and for ours (index in that side's Muon table, shared segments, assigned dark photon, dR to the nearest
generated muon and that muon's dark photon), and the nearest generated muon's pT and production Lxy.

Oracle: per file the class counts sum to the dark photons in acceptance; the number of DSA muons on which the reference
and ours differ equals the frozen test's (10 on the five files, 83 on the 52 chunks); the charge-based labels of
truth_g3d.py are cross-tabulated against the classes.

usage: python -I pair_census.py --methods DIR --out DIR      (environment: FROZEN_DIAG_DIR, FROZEN_G2_DIR)
"""
import argparse, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
FROZEN = os.path.join(os.path.dirname(HERE), "frozen_test")
sys.path.insert(0, os.path.join(FROZEN, "tools"))
import numpy as np, awkward as ak, uproot, pandas as pd
import g_vs_ref as gv
from frozen_test_eval import G5_OUT, G2_DIR, RB3, with_rb3, index_of
from export_segments import truth_class

PT_GEN = 5.0
SIGNAL = ["TP1", "TA1", "TB1", "TP2", "TA2"]
GEN = ["GenPart_pdgId", "GenPart_status", "GenPart_eta", "GenPart_phi", "GenPart_pt", "GenPart_vx", "GenPart_vy",
       "GenPart_genPartIdxMother", "DSAMuon_charge", "Muon_charge"]
LXY = [0, 1, 10, 30, 60, 110, 1e9]


def refs_of(tag):
    f = os.path.join(FROZEN, "out_of_sample", "oos_refs.txt") if tag.startswith("O") else os.path.join(FROZEN, "samples", "refs.txt")
    toks = [l.split() for l in open(f) if l.split() and l.split()[0] == tag][-1][1:]
    refs = []
    i = toks.index("--ref") + 1
    while i < len(toks) and not toks[i].startswith("--"):
        refs.append(toks[i]); i += 1
    return refs, "--ref-nseg-ceil6" in toks


def mzd_of(path):
    m = re.search(r"MDp-([0-9p]+)_", path)
    return m.group(1).replace("p", ".") if m else "?"


def slot_fails(a):
    """per DSA row, the slots of cut 'all' (no veto, as g_vs_ref.decide) that remove it: lists of (PF muon index, shared
    segment count). The DSA muon is removed when the list is not empty."""
    nmu = ak.num(a.Muon_pt)
    good = (a.Muon_looseId > 0) & (a.Muon_pt > 5) & (abs(a.Muon_eta) < 2.4) & (a.Muon_trkNumDTHits + a.Muon_trkNumCSCHits > 3)
    pad = lambda x: ak.fill_none(ak.pad_none(x, 1, clip=False), 0)
    idxs, fails, nms = [], [], []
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
        idxs.append(ak.to_list(idx)); fails.append(ak.to_list(valid & g & ~ok)); nms.append(ak.to_list(nm))
    return [[[(int(idxs[k][e][i]), int(nms[k][e][i])) for k in range(5) if fails[k][e][i]] for i in range(len(idxs[0][e]))]
            for e in range(len(idxs[0]))]


def census(tag, methods_dir):
    refs, ceil6 = refs_of(tag)
    R = gv.load(refs, "DSAMuon", "", "Muon", ("outerEta", "outerPhi"), ceil6)
    O = gv.load([f"{G2_DIR}/{tag}_g2.root"], "DSAMuon", "G2_", "Muon", ("g2OuterEta", "g2OuterPhi"))
    Gd = gv.load([f"{G5_OUT}/{tag}_diag.root"], "DSAMuon", "G_", "Muon", ("gOuterEta", "gOuterPhi"))
    Xd = uproot.open(f"{G5_OUT}/{tag}_diag.root")["Events"].arrays(RB3)
    X = ak.concatenate([uproot.open(f)["Events"].arrays(GEN) for f in refs])
    k = {n: gv.keyrec(x) for n, x in (("R", R), ("O", O), ("D", Gd))}
    common = np.intersect1d(np.intersect1d(k["R"], k["O"]), k["D"])
    R, X, O = R[index_of(k["R"], common)], X[index_of(k["R"], common)], O[index_of(k["O"], common)]
    Gd, Xd = Gd[index_of(k["D"], common)], Xd[index_of(k["D"], common)]
    same = ak.to_numpy((ak.num(R.DSAMuon_pt) == ak.num(O.DSAMuon_pt)) & (ak.num(Gd.DSAMuon_pt) == ak.num(O.DSAMuon_pt)))
    R, X, O, Gd, Xd = R[same], X[same], O[same], Gd[same], Xd[same]
    dR_, dO, d0 = gv.decide(R), gv.decide(O), gv.decide(with_rb3(Gd, Xd))
    close = ((abs(R.DSAMuon_pt - O.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - O.DSAMuon_eta) < 1e-3)
             & (abs(gv.dphi(R.DSAMuon_phi, O.DSAMuon_phi)) < 1e-3))
    base = dR_["sel"] & dO["sel"] & close
    keeps = {"ref": dR_["keep_nv"], "ours": dO["keep_nv"], "D0": d0["keep_nv"]}
    extra = None
    if tag in SIGNAL:
        mm = pd.read_parquet(os.path.join(methods_dir, f"{tag}_muons2.parquet"))
        extra = {(int(e), int(i)): (bool(a), bool(b), bool(c)) for e, i, a, b, c in zip(mm.event, mm.idx, mm.keep_D1, mm["keep_D2pp_0.1"], mm.keep_D3)}
    trig = {"ref": slot_fails(R), "ours": slot_fails(O)}
    for m in trig:
        rem = [[len(x) > 0 for x in ev_] for ev_ in trig[m]]
        if rem != ak.to_list(~keeps[m]):
            sys.exit(f"{tag}: the slots that remove a DSA muon disagree with g_vs_ref.decide ({m})")
    mu = {"ref": ak.to_list(R.Muon_eta), "ours": ak.to_list(O.Muon_eta)}
    muphi = {"ref": ak.to_list(R.Muon_phi), "ours": ak.to_list(O.Muon_phi)}
    tclass = truth_class(R, X, base)          # charge-based labels of truth_g3d.py (0 duplicate, 1 distinct, -1 unmatched)
    good = (R.Muon_looseId > 0) & (R.Muon_pt > 5) & (abs(R.Muon_eta) < 2.4) & (R.Muon_trkNumDTHits + R.Muon_trkNumCSCHits > 3)
    L = ak.to_list
    cols = {c: L(X[c]) for c in GEN}
    deta, dphi_, bl = L(R.DSAMuon_eta), L(R.DSAMuon_phi), L(base)
    meta, mphi, gl = L(R.Muon_eta), L(R.Muon_phi), L(good)
    kl = {m: L(v) for m, v in keeps.items()}
    ev = ak.to_numpy(R.event)
    pairs, dsas = [], []
    ti = 0
    for e in range(len(R)):
        pdg, st, mom = np.array(cols["GenPart_pdgId"][e]), np.array(cols["GenPart_status"][e]), np.array(cols["GenPart_genPartIdxMother"][e])
        geta, gphi, gpt = np.array(cols["GenPart_eta"][e]), np.array(cols["GenPart_phi"][e]), np.array(cols["GenPart_pt"][e])
        vx, vy = np.array(cols["GenPart_vx"][e]), np.array(cols["GenPart_vy"][e])
        mus = np.flatnonzero((abs(pdg) == 13) & (st == 1))
        anc = {}
        for g in mus:
            a = mom[g]
            while a >= 0 and pdg[a] == pdg[g]:
                a = mom[a]
            if a >= 0 and abs(pdg[a]) == 32:
                anc.setdefault(int(a), []).append(int(g))
        zds = [(a, gs) for a, gs in sorted(anc.items()) if len(gs) == 2]
        acc = [(a, gs) for a, gs in zds if all(abs(geta[g]) < 2.4 and gpt[g] > PT_GEN for g in gs)]
        allg = [g for _, gs in zds for g in gs]   # assignment over all two-muon dark photons of the event

        def nearest(eta, phi):
            """(dark photon of the nearest generated muon, its dR, its index) over all two-muon dark photons of the event"""
            if not allg:
                return -1, np.inf, -1
            d = [np.hypot(eta - geta[g], gv.dphi(phi, gphi[g])) for g in allg]
            j = int(np.argmin(d))
            return [a for a, gs in zds if allg[j] in gs][0], float(d[j]), allg[j]

        def assign(eta, phi):
            a, d, _ = nearest(eta, phi)
            return a if d < 0.3 else -1

        def trig_info(m, i):
            """the good PF muons whose slot removes DSA row i under method m: index, shared segments, assigned dark photon,
            dR to the nearest generated muon and that muon's dark photon"""
            res = []
            for j, nsh in trig[m][e][i]:
                a, d, _ = nearest(mu[m][e][j], muphi[m][e][j])
                res.append(dict(pf=j, nshared=nsh, zd=assign(mu[m][e][j], muphi[m][e][j]), gen_dr=round(d, 4), gen_zd=a))
            return res

        pf_a = [assign(meta[e][i], mphi[e][i]) for i in range(len(meta[e])) if gl[e][i]]
        ds = [(i, assign(deta[e][i], dphi_[e][i])) for i in range(len(deta[e])) if bl[e][i]]
        for a, gs in acc:
            row = dict(tag=tag, event=int(ev[e]), zd=a, lxy=float(np.hypot(vx[gs[0]], vy[gs[0]])), n_pf=sum(1 for x in pf_a if x == a),
                       n_dsa=sum(1 for _, x in ds if x == a))
            for m in keeps:
                row[f"n_kept_{m}"] = sum(1 for i, x in ds if x == a and kl[m][e][i])
            if extra is not None:
                for j, m in enumerate(("D1", "D2pp", "D3")):
                    row[f"n_kept_{m}"] = sum(1 for i, x in ds if x == a and extra[(int(ev[e]), i)][j])
            pairs.append(row)
        for i, x in ds:
            _, gd, gi = nearest(deta[e][i], dphi_[e][i])
            dsas.append(dict(tag=tag, event=int(ev[e]), idx=i, zd=x, in_acc=any(x == a for a, _ in acc), keep_ref=bool(kl["ref"][e][i]),
                             keep_ours=bool(kl["ours"][e][i]), charge_label=int(tclass[ti]),
                             gen_dr=gd, gen_pt=float(gpt[gi]) if gi >= 0 else np.nan,
                             gen_lxy=float(np.hypot(vx[gi], vy[gi])) if gi >= 0 else np.nan,
                             trig_ref=json.dumps(trig_info("ref", i)), trig_ours=json.dumps(trig_info("ours", i))))
            ti += 1
    if ti != len(tclass):
        sys.exit(f"{tag}: DSA rows and truth labels out of step")
    P, Dd = pd.DataFrame(pairs), pd.DataFrame(dsas)
    P["mzd"] = mzd_of(refs[0])
    return P, Dd, {"tag": tag, "events": len(R), "dark_photons_in_acceptance": len(P), "selected_dsa": int(ak.sum(base)),
                   "ref_ours_differ": int(ak.sum(base & (keeps["ref"] != keeps["ours"])))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--methods", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    oos = [l.split()[0] for l in open(os.path.join(FROZEN, "out_of_sample", "oos_refs.txt")) if l.strip()]
    Ps, Ds, info = [], [], []
    for t in SIGNAL + oos:
        P, Dd, i = census(t, args.methods)
        P["set"] = Dd["set"] = "five files" if t in SIGNAL else "52 chunks"
        Ps.append(P); Ds.append(Dd); info.append(i)
        print(json.dumps(i), flush=True)
    pd.concat(Ps, ignore_index=True).to_parquet(os.path.join(args.out, "census_pairs.parquet"), index=False)
    pd.concat(Ds, ignore_index=True).to_parquet(os.path.join(args.out, "census_dsa.parquet"), index=False)
    json.dump(info, open(os.path.join(args.out, "census_info.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
