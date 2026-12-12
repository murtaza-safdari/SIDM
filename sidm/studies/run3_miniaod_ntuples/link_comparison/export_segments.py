#!/usr/bin/env python
"""Per-segment and per-muon tables of the frozen-test files and the background pairs.

For each pair TAG (frozen-test samples from the rerun of their jobs with the window sets, background pairs), over the selected DSA
muons of methods_eval.py (same join, same population):
  <TAG>_seg.parquet   one row per segment match tested by the window sets (table DSAArbSeg of the job): keys, DSA index,
                      DSA pt and eta, PF index, chamber, dx, dy, the segment and propagated-track errors, the pull, the
                      pass flags of the four sets, and the effective x half-widths: ours 3 cm x s with
                      s = max(1, 20 GeV / pT), W-cms max(3 cm, 3 sqrt(segXErr^2 + trkXErr^2)) (trkXErr < 0: no track error);
  <TAG>_muons.parquet the per-muon table of methods_eval.py (decisions of every method) with, on simulation, the truth
                      class of truth_g3d.py: 0 duplicate, 1 distinct, -1 not matched to a generated muon.

usage: python -I export_segments.py --job-dir DIR --g2-dir DIR --pairs pairs.json --eval-dir DIR --out DIR TAG [TAG ...]
"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np, awkward as ak, uproot, pandas as pd
import frozen_test_eval as le
from frozen_test_eval import gv, index_of, ref_args

SEG = ["dsaIdx", "muIdx", "rawId", "subdet", "station", "hasPhi", "hasZed", "hitStation", "propOk", "dx", "dy", "segXErr",
       "segYErr", "trkXErr", "trkYErr", "pullX", "passWnoy", "passWcms", "passWnoyY", "passWcmsY"]
DATA = ("T22F", "T23D", "T24I")


def truth_class(R, X, base, dr_max=0.3):
    """Per selected (base) DSA row, flattened in event order: the class of truth_g3d.main (copied: nearest generated
    final-state muon of the same charge within dR < 0.3; duplicate when a good PF muon is matched to the same one)."""
    good = (R.Muon_looseId > 0) & (R.Muon_pt > 5) & (abs(R.Muon_eta) < 2.4) & (R.Muon_trkNumDTHits + R.Muon_trkNumCSCHits > 3)
    L = ak.to_list
    pdgA, stA, getaA, gphiA = L(X.GenPart_pdgId), L(X.GenPart_status), L(X.GenPart_eta), L(X.GenPart_phi)
    detaA, dphiA, dqA, baseA = L(R.DSAMuon_eta), L(R.DSAMuon_phi), L(X.DSAMuon_charge), L(base)
    metaA, mphiA, mqA, goodA = L(R.Muon_eta), L(R.Muon_phi), L(X.Muon_charge), L(good)
    out = []
    for ie in range(len(R)):
        pdg = np.array(pdgA[ie]); st = np.array(stA[ie])
        gi = np.flatnonzero((abs(pdg) == 13) & (st == 1))
        geta = np.array(getaA[ie])[gi]; gphi = np.array(gphiA[ie])[gi]; gq = -np.sign(pdg[gi])

        def match(eta, phi, q):
            if len(gi) == 0:
                return -1
            d = np.where(gq == q, np.hypot(eta - geta, gv.dphi(phi, gphi)), np.inf)
            j = int(np.argmin(d))
            return j if d[j] < dr_max else -1

        pf = [match(e, p, q) for e, p, q, ok in zip(metaA[ie], mphiA[ie], mqA[ie], goodA[ie]) if ok]
        for i, b in enumerate(baseA[ie]):
            if b:
                j = match(detaA[ie][i], dphiA[ie][i], dqA[ie][i])
                out.append(-1 if j < 0 else (0 if j in pf else 1))
    return np.array(out, int)


def main():
    ap = argparse.ArgumentParser()
    for a in ("--job-dir", "--g2-dir", "--pairs", "--eval-dir", "--out"):
        ap.add_argument(a, required=True)
    ap.add_argument("tags", nargs="+")
    args = ap.parse_args()
    pairs = json.load(open(args.pairs))
    root = os.path.dirname(os.path.dirname(os.path.abspath(args.pairs)))
    os.makedirs(args.out, exist_ok=True)
    for tag in args.tags:
        sample, _, i = tag.rpartition("_")
        if sample in pairs:
            refs = [os.path.normpath(os.path.join(root, pairs[sample]["files"][int(i)]["local"]))]
            a = {"ref": refs, "dsa_table": "DSAMuon", "prefix": "", "mu_table": "Muon", "mu_outer": ("outerEta", "outerPhi"), "nseg_ceil6": False}
            g2 = f"{args.g2_dir}/{tag}_g2.root"
        else:
            a = ref_args(tag)
            g2 = f"{le.G2_DIR}/{tag}_g2.root"
        job = f"{args.job_dir}/{tag}.root"
        R = gv.load(a["ref"], a["dsa_table"], a["prefix"], a["mu_table"], a["mu_outer"], a["nseg_ceil6"])
        Gj = gv.load([job], "DSAMuon", "G_", "Muon", ("gOuterEta", "gOuterPhi"))
        G2 = gv.load([g2], "DSAMuon", "G2_", "Muon", ("g2OuterEta", "g2OuterPhi"))
        S = uproot.open(job)["Events"].arrays([f"DSAArbSeg_{c}" for c in SEG])
        # the join of methods_eval.evaluate
        k = {n: gv.keyrec(x) for n, x in (("R", R), ("Gj", Gj), ("G2", G2))}
        common = np.intersect1d(np.intersect1d(k["R"], k["Gj"]), k["G2"])
        ix = {n: index_of(v, common) for n, v in k.items()}
        R, Gj, G2, S = R[ix["R"]], Gj[ix["Gj"]], G2[ix["G2"]], S[ix["Gj"]]
        nd = ak.num(Gj.DSAMuon_pt)
        same = ak.to_numpy((ak.num(R.DSAMuon_pt) == nd) & (ak.num(G2.DSAMuon_pt) == nd))
        R, Gj, G2, S = R[same], Gj[same], G2[same], S[same]
        dR_, dO = gv.decide(R), gv.decide(G2)
        close = ((abs(R.DSAMuon_pt - G2.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - G2.DSAMuon_eta) < 1e-3)
                 & (abs(gv.dphi(R.DSAMuon_phi, G2.DSAMuon_phi)) < 1e-3))
        base = dR_["sel"] & dO["sel"] & close
        m = pd.read_parquet(os.path.join(args.eval_dir, f"{tag}_muons2.parquet"))
        if len(m) != int(ak.sum(base)):
            sys.exit(f"{tag}: {len(m)} muons in the eval table, {int(ak.sum(base))} here")
        if sample not in pairs and tag in DATA:
            m["truth"] = -2
        else:
            kx = gv.keyrec(ak.concatenate([uproot.open(f)["Events"].arrays(["run", "luminosityBlock", "event"]) for f in a["ref"]]))
            Xg = ak.concatenate([uproot.open(f)["Events"].arrays(le.truth_g3d.GEN) for f in a["ref"]])[index_of(kx, gv.keyrec(R))]
            m["truth"] = truth_class(R, Xg, base)
        m.to_parquet(os.path.join(args.out, f"{tag}_muons.parquet"), index=False)
        # segment rows of the selected DSA muons
        ne = len(R)
        bl = ak.to_list(base)
        ev = np.repeat(np.arange(ne), ak.to_numpy(ak.num(S.DSAArbSeg_dsaIdx)))
        d = ak.to_numpy(ak.flatten(S.DSAArbSeg_dsaIdx))
        keep = np.array([bl[e][x] for e, x in zip(ev, d)], bool) if len(d) else np.zeros(0, bool)
        seg = pd.DataFrame({c: ak.to_numpy(ak.flatten(S[f"DSAArbSeg_{c}"]))[keep] for c in SEG})
        evk = ev[keep]
        seg.insert(0, "event", ak.to_numpy(R.event)[evk]); seg.insert(0, "lumi", ak.to_numpy(R.luminosityBlock)[evk])
        seg.insert(0, "run", ak.to_numpy(R.run)[evk]); seg.insert(0, "tag", tag)
        ptl, etal = ak.to_list(Gj.DSAMuon_pt), ak.to_list(Gj.DSAMuon_eta)
        seg["dsa_pt"] = [ptl[e][x] for e, x in zip(evk, seg.dsaIdx)]
        seg["dsa_eta"] = [etal[e][x] for e, x in zip(evk, seg.dsaIdx)]
        s = np.maximum(1.0, 20.0 / seg.dsa_pt.values)
        seg["win_x_ours"] = 3.0 * s
        terr = np.where(seg.trkXErr.values > 0, seg.trkXErr.values, 0.0)
        seg["win_x_cms"] = np.maximum(3.0, 3.0 * np.sqrt(seg.segXErr.values ** 2 + terr ** 2))
        seg.to_parquet(os.path.join(args.out, f"{tag}_seg.parquet"), index=False)
        print(tag, "muons", len(m), "truth classes", dict(zip(*np.unique(m.truth, return_counts=True))), "segment rows", len(seg))


if __name__ == "__main__":
    main()
