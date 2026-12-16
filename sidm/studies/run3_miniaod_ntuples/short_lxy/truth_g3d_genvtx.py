#!/usr/bin/env python
"""Copy of ../frozen_test/tools/truth_g3d.py with one change: the generated Lxy is measured from the generated
primary vertex (GenVtx_x, GenVtx_y) instead of the detector origin. The generated vertex sits about 0.10 cm from the
origin in 2022EE and 0.03 cm in 2024, which matters for the bins below 1 cm. Everything else is unchanged.

Truth test of the DSA cross-cleaning decision (cut "all"): a reference ntuple and a second ntuple of the same
simulated events, both judged against the generator record.

duplicate = a selected DSA muon (pt > 10 GeV, |eta| < 2.4, displacedID) for which a PF muon passing the PF object cuts
            (looseId, pt > 5 GeV, |eta| < 2.4, DT + CSC hits > 3) is matched to the same generated muon;
distinct  = a selected DSA muon matched to a generated muon that no such PF muon is matched to.
Matching: nearest generated final-state muon within dR < 0.3 of the reconstructed momentum direction, same charge.

Prints P(removed | duplicate) and P(kept | distinct) for both ntuples, overall and per generated-Lxy bin, with
Clopper-Pearson 68% intervals, the 2x2 tables of the two decisions inside each class, and the number of reconstructed
muons (good PF + selected DSA kept) per pair of generated muons with a common mother. No eta-phi veto is applied.
Generator columns and charges are read from the reference files. Object-level counts on simulation only.

usage: python -I truth_g3d.py TAG --ref REF.root [...] --g G.root [...] [--ref-nseg-ceil6]
       [--ref-dsa-table T --ref-prefix P --ref-mu-table M --ref-mu-outer ETA PHI] [the same four with --g-]
Writes truth_g3d_<TAG>.json.
"""
import argparse, json, os, sys

sys.path.insert(0, os.environ.get("TOOLS") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "../frozen_test/tools"))
import numpy as np, awkward as ak, uproot
from scipy.stats import beta
import g_vs_ref as gv

LXY = [0.0, 0.1, 1.0, 10.0, 30.0, 60.0, 110.0, 300.0, 700.0, 1e9]
GEN = ["GenPart_pdgId", "GenPart_status", "GenPart_eta", "GenPart_phi", "GenPart_vx", "GenPart_vy",
       "GenPart_genPartIdxMother", "DSAMuon_charge", "Muon_charge", "GenVtx_x", "GenVtx_y"]


def cp(k, n, cl=0.6827):
    if n == 0:
        return None
    a = (1 - cl) / 2
    lo = 0.0 if k == 0 else float(beta.ppf(a, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k))
    return [round(k / n, 4), round(lo, 4), round(hi, 4)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tag")
    ap.add_argument("--ref", nargs="+", required=True)
    ap.add_argument("--g", nargs="+", required=True)
    for side in ("ref", "g"):
        ap.add_argument(f"--{side}-dsa-table", default="DSAMuon")
        ap.add_argument(f"--{side}-prefix", default="")
        ap.add_argument(f"--{side}-mu-table", default="Muon")
        ap.add_argument(f"--{side}-mu-outer", nargs=2, default=["outerEta", "outerPhi"])
    ap.add_argument("--ref-nseg-ceil6", action="store_true")
    ap.add_argument("--dr", type=float, default=0.3)
    args = ap.parse_args()

    R = gv.load(args.ref, args.ref_dsa_table, args.ref_prefix, args.ref_mu_table, args.ref_mu_outer, args.ref_nseg_ceil6)
    G = gv.load(args.g, args.g_dsa_table, args.g_prefix, args.g_mu_table, args.g_mu_outer)
    X = ak.concatenate([uproot.open(f)["Events"].arrays(GEN) for f in args.ref])
    _, iR, iG = np.intersect1d(gv.keyrec(R), gv.keyrec(G), return_indices=True)
    R, G, X = R[iR], G[iG], X[iR]
    same_n = ak.to_numpy(ak.num(R.DSAMuon_pt) == ak.num(G.DSAMuon_pt))
    R, G, X = R[same_n], G[same_n], X[same_n]
    close = (abs(R.DSAMuon_pt - G.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - G.DSAMuon_eta) < 1e-3) & (abs(gv.dphi(R.DSAMuon_phi, G.DSAMuon_phi)) < 1e-3)
    dR_, dG_ = gv.decide(R), gv.decide(G)
    base = dR_["sel"] & dG_["sel"] & close
    good = (R.Muon_looseId > 0) & (R.Muon_pt > 5) & (abs(R.Muon_eta) < 2.4) & (R.Muon_trkNumDTHits + R.Muon_trkNumCSCHits > 3)

    L = lambda x: ak.to_list(x)
    cols = dict(pdg=L(X.GenPart_pdgId), st=L(X.GenPart_status), geta=L(X.GenPart_eta), gphi=L(X.GenPart_phi),
                vx=L(X.GenPart_vx - X.GenVtx_x), vy=L(X.GenPart_vy - X.GenVtx_y), mom=L(X.GenPart_genPartIdxMother),
                deta=L(R.DSAMuon_eta), dphi=L(R.DSAMuon_phi), dq=L(X.DSAMuon_charge), base=L(base),
                kR=L(dR_["keep_nv"]), kG=L(dG_["keep_nv"]),
                meta=L(R.Muon_eta), mphi=L(R.Muon_phi), mq=L(X.Muon_charge), good=L(good))
    nb = len(LXY) - 1
    # class index 0 duplicate, 1 distinct; decision index [ref kept][g kept]
    tab = np.zeros((nb + 1, 2, 2, 2), dtype=int)
    unmatched = np.zeros((2, 2), dtype=int)
    mult = {"ref": np.zeros(6, dtype=int), "g": np.zeros(6, dtype=int)}
    pairs_seen = 0
    for ie in range(len(R)):
        pdg = np.array(cols["pdg"][ie]); st = np.array(cols["st"][ie])
        gi = np.flatnonzero((abs(pdg) == 13) & (st == 1))
        if len(gi) == 0:
            for i, b in enumerate(cols["base"][ie]):
                if b:
                    unmatched[int(cols["kR"][ie][i]), int(cols["kG"][ie][i])] += 1
            continue
        geta = np.array(cols["geta"][ie])[gi]; gphi = np.array(cols["gphi"][ie])[gi]
        gq = -np.sign(pdg[gi])
        lxy = np.hypot(np.array(cols["vx"][ie])[gi], np.array(cols["vy"][ie])[gi])
        mom = np.array(cols["mom"][ie])
        anc = []
        for g in gi:
            m = mom[g]
            while m >= 0 and pdg[m] == pdg[g]:
                m = mom[m]
            anc.append(m)
        anc = np.array(anc)

        def match(eta, phi, q):
            dr = np.hypot(eta - geta, gv.dphi(phi, gphi))
            dr = np.where(gq == q, dr, np.inf)
            j = int(np.argmin(dr))
            return j if dr[j] < args.dr else -1

        pf = [match(e, p, q) for e, p, q, ok in zip(cols["meta"][ie], cols["mphi"][ie], cols["mq"][ie], cols["good"][ie]) if ok]
        nR = np.zeros(len(gi), dtype=int); nG = np.zeros(len(gi), dtype=int); nP = np.zeros(len(gi), dtype=int)
        for j in pf:
            if j >= 0:
                nP[j] += 1
        for i, b in enumerate(cols["base"][ie]):
            if not b:
                continue
            kr, kg = int(cols["kR"][ie][i]), int(cols["kG"][ie][i])
            j = match(cols["deta"][ie][i], cols["dphi"][ie][i], cols["dq"][ie][i])
            if j < 0:
                unmatched[kr, kg] += 1
                continue
            cls = 0 if j in pf else 1
            ib = int(np.searchsorted(LXY, lxy[j], side="right") - 1)
            tab[ib, cls, kr, kg] += 1
            tab[nb, cls, kr, kg] += 1
            nR[j] += kr; nG[j] += kg
        for a in np.unique(anc[anc >= 0]):
            sib = np.flatnonzero(anc == a)
            if len(sib) != 2:
                continue
            pairs_seen += 1
            mult["ref"][min(5, int(nP[sib].sum() + nR[sib].sum()))] += 1
            mult["g"][min(5, int(nP[sib].sum() + nG[sib].sum()))] += 1

    res = {"tag": args.tag, "ref_files": args.ref, "g_files": args.g, "ref_nseg_ceil6": bool(args.ref_nseg_ceil6),
           "events": len(R), "selected_dsa": int(ak.sum(base)), "match_dr": args.dr,
           "unmatched_2x2_[refkept][gkept]": unmatched.tolist(), "generated_pairs": pairs_seen,
           "reco_muons_per_generated_pair_0..5+": {k: v.tolist() for k, v in mult.items()}, "bins": []}
    print(f"events {len(R)}  selected DSA {res['selected_dsa']}  unmatched {int(unmatched.sum())}  generated muon pairs {pairs_seen}")
    print("%-16s | %-44s | %-44s" % ("gen Lxy [cm]", "duplicates: n, removed ref, removed G, (ref rem & G kept), (ref kept & G rem)", "distinct: n, kept ref, kept G, (ref kept & G rem), (ref rem & G kept)"))
    for ib in range(nb + 1):
        d, s = tab[ib, 0], tab[ib, 1]
        nd, ns = int(d.sum()), int(s.sum())
        row = {"lxy": "all" if ib == nb else [LXY[ib], LXY[ib + 1]],
               "dup_n": nd, "dup_removed_ref": int(d[0].sum()), "dup_removed_g": int(d[:, 0].sum()),
               "dup_refrem_gkept": int(d[0, 1]), "dup_refkept_grem": int(d[1, 0]),
               "dist_n": ns, "dist_kept_ref": int(s[1].sum()), "dist_kept_g": int(s[:, 1].sum()),
               "dist_refkept_grem": int(s[1, 0]), "dist_refrem_gkept": int(s[0, 1])}
        row["P_removed_dup_ref"], row["P_removed_dup_g"] = cp(row["dup_removed_ref"], nd), cp(row["dup_removed_g"], nd)
        row["P_kept_dist_ref"], row["P_kept_dist_g"] = cp(row["dist_kept_ref"], ns), cp(row["dist_kept_g"], ns)
        res["bins"].append(row)
        if nd + ns == 0:
            continue
        lab = "all" if ib == nb else "%g-%g" % (LXY[ib], LXY[ib + 1])
        print("%-16s | n %5d  ref %5d  G %5d  (%d, %d)  P %s / %s | n %5d  ref %5d  G %5d  (%d, %d)  P %s / %s" % (
            lab, nd, row["dup_removed_ref"], row["dup_removed_g"], row["dup_refrem_gkept"], row["dup_refkept_grem"],
            row["P_removed_dup_ref"], row["P_removed_dup_g"],
            ns, row["dist_kept_ref"], row["dist_kept_g"], row["dist_refkept_grem"], row["dist_refrem_gkept"],
            row["P_kept_dist_ref"], row["P_kept_dist_g"]))
    print("reconstructed muons (good PF + selected DSA kept) per generated pair, 0..5+:  ref", mult["ref"].tolist(), " G", mult["g"].tolist())
    tot = tab[nb].sum(axis=0) + unmatched
    print("check: total 2x2 [ref kept][G kept] over classes + unmatched =", tot.tolist(), "(must equal the no-veto table of g_vs_ref.py)")
    res["total_2x2_[refkept][gkept]"] = tot.tolist()
    json.dump(res, open(f"truth_g3d_{args.tag}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
