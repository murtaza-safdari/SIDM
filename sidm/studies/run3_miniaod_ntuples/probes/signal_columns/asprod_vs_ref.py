#!/usr/bin/env python3
"""Can the central-format ntuple AS PRODUCED (CMSSW_16_0_10, made from AOD in one PAT,NANO:@EXO step) be corrected in
the processor? Same file, two tables: the central DSAMuon/Muon columns as produced, and the reference columns
(central algorithm with the CSC segments counted) that the prototype writes beside them from the same AOD event.
Column by column: which decision inputs differ. Then cut 'all' recomputed from the as-produced columns with several
replacements of nSegments, against the reference decision.
Usage: asprod_vs_ref.py TAG FILE [FILE ...]      (files must hold both DSAMuon_* and DSAMuonMA_ref_*)"""
import json, os, sys
import numpy as np, awkward as ak, uproot
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "g_frozen"))
from g_vs_ref import load, decide  # noqa: E402

tag, files = sys.argv[1], sys.argv[2:]
R = load(files, "DSAMuonMA", "ref_", "MuonMA")
A = load(files, "DSAMuon", "", "Muon")
X = ak.concatenate([uproot.open(f)["Events"].arrays(
    ["DSAMuon_nDTSegments", "DSAMuon_nCSCSegments", "DSAMuon_trkNumCSCHits", "DSAMuon_trkNumDTHits", "DSAMuon_trkNumPlanes",
     "DSAMuonMA_ref_nDTSegments", "DSAMuonMA_ref_nCSCSegments"]) for f in files])
assert ak.all(ak.num(R.DSAMuon_pt) == ak.num(A.DSAMuon_pt)) and ak.all(R.DSAMuon_pt == A.DSAMuon_pt)
dR = decide(R)
sel = dR["sel"]
res = {"tag": tag, "files": files, "events": len(R), "dsa_rows": int(ak.sum(ak.num(R.DSAMuon_pt))), "selected": int(ak.sum(sel))}


def eq(x, y):
    both_nan = np.isnan(ak.values_astype(x, np.float64)) & np.isnan(ak.values_astype(y, np.float64))
    return (x == y) | both_nan


cols = {}
for c in ["nSegments", "outerEta", "outerPhi"] + [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]:
    e = eq(A["DSAMuon_" + c], R["DSAMuon_" + c])
    cols[c] = [int(ak.sum(~e)), int(ak.sum(~e & sel))]
cols["nDTSegments"] = [int(ak.sum(X.DSAMuon_nDTSegments != X.DSAMuonMA_ref_nDTSegments)), int(ak.sum((X.DSAMuon_nDTSegments != X.DSAMuonMA_ref_nDTSegments) & sel))]
cols["nCSCSegments"] = [int(ak.sum(X.DSAMuon_nCSCSegments != X.DSAMuonMA_ref_nCSCSegments)), int(ak.sum((X.DSAMuon_nCSCSegments != X.DSAMuonMA_ref_nCSCSegments) & sel))]
for c in ("outerEta", "outerPhi", "trkNumDTHits", "trkNumCSCHits"):
    e = eq(A["Muon_" + c], R["Muon_" + c])
    cols["Muon_" + c] = [int(ak.sum(~e)), int(ak.sum(ak.num(e)))]
res["columns_differing_rows__all_selected"] = cols
res["as_produced_nCSC_equals_nDT_rows"] = int(ak.sum(X.DSAMuon_nCSCSegments == X.DSAMuon_nDTSegments))

ncsc_ref = X.DSAMuonMA_ref_nCSCSegments
hits = X.DSAMuon_trkNumCSCHits
proxies = {
    "as_produced (2 x nDT)": A.DSAMuon_nSegments,
    "nDT only": X.DSAMuon_nDTSegments,
    "nDT + ceil(CSC hits / 6)": X.DSAMuon_nDTSegments + np.ceil(hits / 6.0),
    "nDT + ceil(CSC hits / 5)": X.DSAMuon_nDTSegments + np.ceil(hits / 5.0),
    "nDT + round(CSC hits / 5)": X.DSAMuon_nDTSegments + np.floor(hits / 5.0 + 0.5),
    "nDT + ceil(CSC hits / 4)": X.DSAMuon_nDTSegments + np.ceil(hits / 4.0),
    "reference nSegments (control)": R.DSAMuon_nSegments,
}
res["csc_hits_per_ref_segment"] = {str(int(k)): int(v) for k, v in zip(*np.unique(ak.to_numpy(ak.flatten(hits[(ncsc_ref == 1) & sel])), return_counts=True))}
out = {}
for name, nseg in proxies.items():
    B = ak.with_field(A, ak.values_astype(nseg, np.float32), "DSAMuon_nSegments")
    dB = decide(B)
    t = {"nSegments_equal_ref_all": int(ak.sum(nseg == R.DSAMuon_nSegments)), "nSegments_equal_ref_selected": int(ak.sum((nseg == R.DSAMuon_nSegments) & sel))}
    for lab in ("nv", "v"):
        kR, kB = dR["keep_" + lab], dB["keep_" + lab]
        c = lambda x: int(ak.sum(sel & x))
        t[lab] = {"kept_both": c(kR & kB), "kept_ref_removed_x": c(kR & ~kB), "removed_ref_kept_x": c(~kR & kB), "removed_both": c(~kR & ~kB)}
        n = max(res["selected"], 1)
        t[lab]["agreement"] = round((t[lab]["kept_both"] + t[lab]["removed_both"]) / n, 6)
    out[name] = t
res["decision_vs_reference"] = out
json.dump(res, open(f"asprod_vs_ref_{tag}.json", "w"), indent=1)
print("events", res["events"], "DSA rows", res["dsa_rows"], "selected", res["selected"], "| as-produced nCSC == nDT on", res["as_produced_nCSC_equals_nDT_rows"], "rows")
print("columns: rows differing from the reference [all, selected] (Muon_: [differing, total])")
for c, v in cols.items():
    print("  %-22s %s" % (c, v))
print("CSC hits of selected muons with exactly one reference CSC segment:", res["csc_hits_per_ref_segment"])
for name, t in out.items():
    print("%-30s nSeg==ref all %6d sel %5d | no veto: both kept %4d, ref kept/x removed %4d, ref removed/x kept %4d, both removed %4d, agreement %.4f | veto agreement %.4f" % (
        name, t["nSegments_equal_ref_all"], t["nSegments_equal_ref_selected"], t["nv"]["kept_both"], t["nv"]["kept_ref_removed_x"], t["nv"]["removed_ref_kept_x"], t["nv"]["removed_both"], t["nv"]["agreement"], t["v"]["agreement"]))
