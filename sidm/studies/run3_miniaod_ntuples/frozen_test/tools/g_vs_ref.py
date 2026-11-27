#!/usr/bin/env python
"""Per-muon comparison of the DSA cross-cleaning decision (cut "all") between a reference ntuple and a second ntuple of
the same events (for example a MiniAOD-made ntuple carrying the rebuilt columns under the standard names).

Object-level counts only: no event selection is applied and no event-level yield is printed.

usage: python -I g_vs_ref.py TAG --ref REF.root [REF.root ...] --g G.root [G.root ...] [--selftest] [--maxdump N]
       [--ref-dsa-table T --ref-prefix P --ref-mu-table M --ref-mu-outer ETA PHI] [the same four with --g-]

Both sides are read with the same code from the stored columns
  DSAMuon_{pt,eta,phi,displacedID,nSegments,outerEta,outerPhi,muonMatch1..5,muonMatch1idx..5idx}
  Muon_{pt,eta,phi,looseId,trkNumDTHits,trkNumCSCHits,outerEta,outerPhi}
Events are joined on (run, luminosityBlock, event); DSA rows are joined by position after checking that the row
count per event and pt, eta, phi agree. Writes g_vs_ref_<TAG>.json and g_vs_ref_<TAG>_discordant.txt.
"""
import argparse, json, sys
import numpy as np, awkward as ak, uproot

BR = ["run", "luminosityBlock", "event",
      "DSAMuon_pt", "DSAMuon_eta", "DSAMuon_phi", "DSAMuon_displacedID", "DSAMuon_nSegments",
      "DSAMuon_outerEta", "DSAMuon_outerPhi",
      "Muon_pt", "Muon_eta", "Muon_phi", "Muon_looseId", "Muon_trkNumDTHits", "Muon_trkNumCSCHits",
      "Muon_outerEta", "Muon_outerPhi"]
BR += [f"DSAMuon_muonMatch{k}" for k in range(1, 6)] + [f"DSAMuon_muonMatch{k}idx" for k in range(1, 6)]


def inreg(eta, phi):
    return (eta <= 1.4) & (eta >= -0.1) & (phi >= 0.4) & (phi <= 0.8)


def dphi(x, y):
    return (x - y + np.pi) % (2 * np.pi) - np.pi


DEC = ["nSegments", "outerEta", "outerPhi"] + [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
MUEXT = ["trkNumDTHits", "trkNumCSCHits", "outerEta", "outerPhi"]


def load(files, dsa_table="DSAMuon", prefix="", mu_table="Muon", mu_outer=("outerEta", "outerPhi"), nseg_ceil6=False):
    """Read one side and return it under the standard names. The decision columns are taken from
    <dsa_table>_<prefix><name>, the PF-muon extension columns from <mu_table>_<name>; kinematics, displacedID and
    looseId always come from DSAMuon_ and Muon_. With nseg_ceil6 the segment count is replaced by
    DSAMuon_nDTSegments + ceil(DSAMuon_trkNumCSCHits / 6): the correction for ntuples made by the central
    CMSSW_16_0_10 producer, whose stored count is 2 x nDTSegments."""
    src = {b: b for b in BR}
    for c in DEC:
        src["DSAMuon_" + c] = f"{dsa_table}_{prefix}{c}"
    for c in MUEXT:
        src["Muon_" + c] = f"{mu_table}_{c}"
    src["Muon_outerEta"], src["Muon_outerPhi"] = f"{mu_table}_{mu_outer[0]}", f"{mu_table}_{mu_outer[1]}"
    parts = []
    for f in files:
        t = uproot.open(f)["Events"]
        miss = [b for b in src.values() if b not in t.keys()]
        if miss:
            sys.exit(f"{f}: missing branches {miss}")
        a = t.arrays(list(dict.fromkeys(src.values())))
        rec = {std: a[real] for std, real in src.items()}
        if nseg_ceil6:
            x = t.arrays(["DSAMuon_nDTSegments", "DSAMuon_trkNumCSCHits"])
            rec["DSAMuon_nSegments"] = ak.values_astype(x.DSAMuon_nDTSegments + np.ceil(x.DSAMuon_trkNumCSCHits / 6.0), np.float32)
        parts.append(ak.zip(rec, depth_limit=1))
    return ak.concatenate(parts)


def decide(a):
    """Per DSA row: selection, cut decision with and without the 2018 eta-phi veto on the PF muons, and the presence
    of a good PF muon within dR < 0.4 (momentum direction at the vertex)."""
    nmu = ak.num(a.Muon_pt)
    good_nv = (a.Muon_looseId > 0) & (a.Muon_pt > 5) & (abs(a.Muon_eta) < 2.4) & (a.Muon_trkNumDTHits + a.Muon_trkNumCSCHits > 3)
    good_v = good_nv & ~inreg(a.Muon_eta, a.Muon_phi)
    out = {"sel": (a.DSAMuon_pt > 10) & (abs(a.DSAMuon_eta) < 2.4) & (a.DSAMuon_displacedID > 0),
           "reg": inreg(a.DSAMuon_eta, a.DSAMuon_phi),
           "ngood_nv": ak.sum(good_nv, axis=1)}
    pad = lambda x: ak.fill_none(ak.pad_none(x, 1, clip=False), 0)
    for lab, good in (("nv", good_nv), ("v", good_v)):
        keep = ak.ones_like(a.DSAMuon_pt) > 0
        for k in range(1, 6):
            idx = ak.values_astype(a[f"DSAMuon_muonMatch{k}idx"], np.int64)
            nm = a[f"DSAMuon_muonMatch{k}"]
            valid = (idx >= 0) & (idx < nmu)
            safe = ak.where(valid, idx, 0)
            g = ak.where(valid, pad(good)[safe] > 0, False)
            moe = pad(a.Muon_outerEta)[safe]
            mop = pad(a.Muon_outerPhi)[safe]
            miss = ((a.DSAMuon_outerEta == -5) & (a.DSAMuon_outerPhi == -5)) | ((moe == -5) & (mop == -5))
            dro = ak.where(miss, np.inf, np.sqrt((a.DSAMuon_outerEta - moe) ** 2 + dphi(a.DSAMuon_outerPhi, mop) ** 2))
            nseg = a.DSAMuon_nSegments
            fr = ak.where(nseg > 0, nm / ak.where(nseg > 0, nseg, 1), ak.where(nm > 0, np.inf, np.nan))
            ok = ((nm < 1) | (dro > 0.1) | (fr < 0.34)) & ((nm < 1) | (fr < 1))
            keep = keep & ak.where(valid & g, ok, True)
        pairs = ak.cartesian({"d": ak.zip({"eta": a.DSAMuon_eta, "phi": a.DSAMuon_phi}),
                              "m": ak.zip({"eta": a.Muon_eta, "phi": a.Muon_phi, "good": good})}, nested=True)
        dr = np.sqrt((pairs.d.eta - pairs.m.eta) ** 2 + dphi(pairs.d.phi, pairs.m.phi) ** 2)
        out["keep_" + lab] = keep
        out["near_" + lab] = ak.any((dr < 0.4) & pairs.m.good, axis=2)
    return out


def keyrec(a):
    return np.rec.fromarrays([ak.to_numpy(a.run).astype(np.int64), ak.to_numpy(a.luminosityBlock).astype(np.int64),
                              ak.to_numpy(a.event).astype(np.int64)], names="run,lumi,event")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tag")
    ap.add_argument("--ref", nargs="+", required=True)
    ap.add_argument("--g", nargs="+", required=True)
    ap.add_argument("--selftest", action="store_true", help="flip the second side's decision for every 50th selected muon; the reported discordance must equal the number flipped")
    ap.add_argument("--maxdump", type=int, default=60)
    for side in ("ref", "g"):
        ap.add_argument(f"--{side}-dsa-table", default="DSAMuon")
        ap.add_argument(f"--{side}-prefix", default="", help="prefix of the decision columns, e.g. ref_ or G_")
        ap.add_argument(f"--{side}-mu-table", default="Muon")
        ap.add_argument(f"--{side}-mu-outer", nargs=2, default=["outerEta", "outerPhi"], help="names of the PF-muon outer direction columns")
    ap.add_argument("--ref-nseg-ceil6", action="store_true", help="reference side: nSegments := nDTSegments + ceil(trkNumCSCHits / 6) (central CMSSW_16_0_10 ntuples)")
    args = ap.parse_args()

    R = load(args.ref, args.ref_dsa_table, args.ref_prefix, args.ref_mu_table, args.ref_mu_outer, args.ref_nseg_ceil6)
    G = load(args.g, args.g_dsa_table, args.g_prefix, args.g_mu_table, args.g_mu_outer)
    kR, kG = keyrec(R), keyrec(G)
    res = {"tag": args.tag, "ref_files": args.ref, "g_files": args.g, "ref_nseg_ceil6": bool(args.ref_nseg_ceil6),
           "ref_columns": [args.ref_dsa_table, args.ref_prefix, args.ref_mu_table], "g_columns": [args.g_dsa_table, args.g_prefix, args.g_mu_table], "ref_mu_outer": args.ref_mu_outer, "g_mu_outer": args.g_mu_outer, "events_ref": len(R), "events_g": len(G),
           "dup_keys_ref": int(len(kR) - len(np.unique(kR))), "dup_keys_g": int(len(kG) - len(np.unique(kG)))}
    _, iR, iG = np.intersect1d(kR, kG, return_indices=True)
    res["events_common"] = int(len(iR))
    R, G = R[iR], G[iG]
    same_n = ak.to_numpy(ak.num(R.DSAMuon_pt) == ak.num(G.DSAMuon_pt))
    res["events_dsa_count_differs"] = int((~same_n).sum())
    R, G = R[same_n], G[same_n]
    ident = (R.DSAMuon_pt == G.DSAMuon_pt) & (R.DSAMuon_eta == G.DSAMuon_eta) & (R.DSAMuon_phi == G.DSAMuon_phi)
    close = (abs(R.DSAMuon_pt - G.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - G.DSAMuon_eta) < 1e-3) & (abs(dphi(R.DSAMuon_phi, G.DSAMuon_phi)) < 1e-3)
    res["dsa_rows"] = int(ak.sum(ak.num(R.DSAMuon_pt)))
    res["dsa_rows_identical_pt_eta_phi"] = int(ak.sum(ident))
    res["dsa_rows_close_1e-3"] = int(ak.sum(close))
    dR_, dG_ = decide(R), decide(G)
    res["selection_differs_rows"] = int(ak.sum(dR_["sel"] != dG_["sel"]))
    res["good_pf_noveto_ref"] = int(ak.sum(dR_["ngood_nv"]))
    res["good_pf_noveto_g"] = int(ak.sum(dG_["ngood_nv"]))
    flipped = 0
    if args.selftest:
        selflat = ak.to_numpy(ak.flatten(dR_["sel"] & close))
        pos = np.flatnonzero(selflat)[::50]
        flip = np.zeros(len(selflat), dtype=bool)
        flip[pos] = True
        flip = ak.unflatten(flip, ak.num(R.DSAMuon_pt))
        for lab in ("nv", "v"):
            dG_["keep_" + lab] = dG_["keep_" + lab] ^ flip
        flipped = int(len(pos))
        res["selftest_flipped"] = flipped
    base = dR_["sel"] & dG_["sel"] & close
    pops = (("noveto_all_selected", "nv", base),
            ("veto_outside_dsa_region", "v", base & ~dR_["reg"]),
            ("veto_all_selected", "v", base))
    dump = []
    for name, lab, m in pops:
        kR_, kG_ = dR_["keep_" + lab], dG_["keep_" + lab]
        nR_, nG_ = dR_["near_" + lab], dG_["near_" + lab]
        c = lambda x: int(ak.sum(m & x))
        t = {"n": c(kR_ | ~kR_), "kept_both": c(kR_ & kG_), "kept_ref_removed_g": c(kR_ & ~kG_),
             "removed_ref_kept_g": c(~kR_ & kG_), "removed_both": c(~kR_ & ~kG_),
             "kept_ref": c(kR_), "kept_g": c(kG_),
             "kept_near_ref": c(kR_ & nR_), "kept_near_g": c(kG_ & nG_),
             "kept_near_ref_by_g_near": c(kR_ & nG_), "near_flag_differs": c(nR_ != nG_)}
        n = max(t["n"], 1)
        t["agreement"] = round((t["kept_both"] + t["removed_both"]) / n, 6)
        rem = t["removed_ref_kept_g"] + t["removed_both"]
        t["g3b_removed_also_removed"] = round(t["removed_both"] / rem, 6) if rem else None
        t["g3f_ratio"] = round(t["kept_near_g"] / t["kept_near_ref"], 4) if t["kept_near_ref"] else None
        res[name] = t
        if name == "noveto_all_selected":
            disc = m & (kR_ != kG_)
            ev = ak.to_numpy(ak.flatten(ak.broadcast_arrays(R.event, R.DSAMuon_pt)[0][disc]))
            run = ak.to_numpy(ak.flatten(ak.broadcast_arrays(R.run, R.DSAMuon_pt)[0][disc]))
            ls = ak.to_numpy(ak.flatten(ak.broadcast_arrays(R.luminosityBlock, R.DSAMuon_pt)[0][disc]))
            f = lambda arr: ak.to_numpy(ak.flatten(arr[disc]))
            cols = [run, ls, ev, f(R.DSAMuon_pt), f(R.DSAMuon_eta), f(R.DSAMuon_phi), f(kR_), f(kG_), f(nR_),
                    f(R.DSAMuon_nSegments), f(G.DSAMuon_nSegments), f(R.DSAMuon_muonMatch1), f(G.DSAMuon_muonMatch1),
                    f(R.DSAMuon_muonMatch1idx), f(G.DSAMuon_muonMatch1idx), f(R.DSAMuon_outerEta), f(G.DSAMuon_outerEta),
                    f(R.DSAMuon_outerPhi), f(G.DSAMuon_outerPhi)]
            for row in list(zip(*cols))[: args.maxdump]:
                dump.append("%d:%d:%d pt %.2f eta %.3f phi %.3f keep ref/g %d/%d near %d nSeg %s/%s m1 %s/%s idx1 %s/%s outerEta %.3f/%.3f outerPhi %.3f/%.3f" % row)
            res["discordant_listed"] = len(dump)
    json.dump(res, open(f"g_vs_ref_{args.tag}.json", "w"), indent=1)
    open(f"g_vs_ref_{args.tag}_discordant.txt", "w").write("\n".join(dump) + ("\n" if dump else ""))
    for k in ("events_ref", "events_g", "dup_keys_ref", "dup_keys_g", "events_common", "events_dsa_count_differs", "dsa_rows",
              "dsa_rows_identical_pt_eta_phi", "dsa_rows_close_1e-3", "selection_differs_rows", "good_pf_noveto_ref", "good_pf_noveto_g"):
        print("%-34s %s" % (k, res[k]))
    for name, _, _ in pops:
        print(name, res[name])
    if args.selftest:
        d = res["noveto_all_selected"]
        got = d["kept_ref_removed_g"] + d["removed_ref_kept_g"]
        print("SELFTEST flipped", flipped, "discordant reported", got, "->", "PASS" if got == flipped else "FAIL")
        sys.exit(0 if got == flipped else 1)


if __name__ == "__main__":
    main()
