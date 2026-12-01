#!/usr/bin/env python3
"""Information only: how far the PF muon's outer direction of the MiniAOD route (global track propagated from the
vertex) lies from the reference's (measured direction of the outer track), for good PF muons, by pT.
usage: python -I pf_outer_medians.py TAG [TAG ...]   (reference: last line of g2/refs.txt; definition: g2/<TAG>_g2.root)
Read through the frozen g_vs_ref.load (imported unchanged). Object level: PF muons only, no event selection."""
import sys, argparse, numpy as np, awkward as ak
F = "/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen"
sys.path.insert(0, F)
import g_vs_ref as GV
allv = {"5-10": [], ">10": []}
HEADER = "tag | events | good PF muons with a direction on both sides | missing on one side | 5 to 10 GeV: n, median dR, fraction > 0.1 | above 10 GeV: n, median dR, fraction > 0.1"
def one(tag):
    line = [l for l in open(f"{F}/g2/refs.txt") if l.startswith(tag + " ")][-1].split()[1:]
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", nargs="+"); ap.add_argument("--ref-dsa-table", default="DSAMuon"); ap.add_argument("--ref-prefix", default="")
    ap.add_argument("--ref-mu-table", default="Muon"); ap.add_argument("--ref-mu-outer", nargs=2, default=["outerEta", "outerPhi"])
    ap.add_argument("--ref-nseg-ceil6", action="store_true")
    a = ap.parse_args(line)
    R = GV.load(a.ref, a.ref_dsa_table, a.ref_prefix, a.ref_mu_table, a.ref_mu_outer, a.ref_nseg_ceil6)
    D = GV.load([f"{F}/g2/{tag}_g2.root"], "DSAMuon", "G2_", "Muon", ("g2OuterEta", "g2OuterPhi"))
    _, iR, iD = np.intersect1d(GV.keyrec(R), GV.keyrec(D), return_indices=True)
    R, D = R[iR], D[iD]
    same = ak.num(R.Muon_pt) == ak.num(D.Muon_pt)
    R, D = R[same], D[same]
    pt = ak.to_numpy(ak.flatten(R.Muon_pt)); eta = ak.to_numpy(ak.flatten(R.Muon_eta))
    good = (ak.to_numpy(ak.flatten(R.Muon_looseId)) > 0) & (pt > 5) & (abs(eta) < 2.4) & (
        ak.to_numpy(ak.flatten(R.Muon_trkNumDTHits)) + ak.to_numpy(ak.flatten(R.Muon_trkNumCSCHits)) > 3)
    re_, rp = ak.to_numpy(ak.flatten(R.Muon_outerEta)), ak.to_numpy(ak.flatten(R.Muon_outerPhi))
    de, dp = ak.to_numpy(ak.flatten(D.Muon_outerEta)), ak.to_numpy(ak.flatten(D.Muon_outerPhi))
    okr = np.isfinite(re_) & (re_ > -4.9) & np.isfinite(rp) & (rp > -4.9)
    okd = np.isfinite(de) & (de > -4.9) & np.isfinite(dp) & (dp > -4.9)
    dphi = (rp - dp + np.pi) % (2 * np.pi) - np.pi
    dr = np.hypot(re_ - de, dphi)
    both = good & okr & okd
    out = []
    for lab, m in (("5-10", both & (pt < 10)), (">10", both & (pt >= 10))):
        v = dr[m]; allv[lab].append(v)
        out.append(f"{len(v)}, {np.median(v):.4f}, {np.mean(v > 0.1):.4f}" if len(v) else "0, -, -")
    print(f"{tag} | {len(R)} (events with unequal Muon tables dropped: {int(ak.sum(~same))}) | {int(both.sum())} | {int((good & (okr != okd)).sum())} | {out[0]} | {out[1]}")
    return pt[both], dr[both]
def summary():
    for lab in allv:
        v = np.concatenate(allv[lab]) if allv[lab] else np.array([])
        if len(v): print(f"all tags, {lab} GeV: n {len(v)}, median dR {np.median(v):.4f}, fraction > 0.1 {np.mean(v > 0.1):.4f}")
if __name__ == "__main__":
    print(HEADER)
    for tag in sys.argv[1:]:
        one(tag)
    summary()
