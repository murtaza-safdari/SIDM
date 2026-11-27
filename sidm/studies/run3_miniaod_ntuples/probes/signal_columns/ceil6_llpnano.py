#!/usr/bin/env python3
"""On LLPNanoAOD (stored nSegments = DT + CSC segments of the DSA track): how well does a processor-level replacement
of the segment count, built only from columns the central CMSSW_16_0_10 ntuple also stores correctly
(nDTSegments, trkNumCSCHits), reproduce the stored count and the decision of cut 'all'? Also the decision the
uncorrected central columns would give (nSegments = 2 x nDTSegments).
Usage: ceil6_llpnano.py OUT.json LABEL=file[,file...] [LABEL=...]"""
import json, os, sys
from collections import Counter
import numpy as np, awkward as ak, uproot
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "g_frozen"))
from g_vs_ref import load, decide  # noqa: E402

out_path, specs = sys.argv[1], sys.argv[2:]
res = {}
tot = Counter()
for spec in specs:
    label, fl = spec.split("=", 1)
    files = fl.split(",")
    R = load(files)
    X = ak.concatenate([uproot.open(f)["Events"].arrays(["DSAMuon_nDTSegments", "DSAMuon_nCSCSegments", "DSAMuon_trkNumCSCHits"]) for f in files])
    dR = decide(R)
    sel = dR["sel"]
    nsel = int(ak.sum(sel))
    hits, ndt, ncsc = X.DSAMuon_trkNumCSCHits, X.DSAMuon_nDTSegments, X.DSAMuon_nCSCSegments
    r = {"files": len(files), "events": len(R), "dsa_rows": int(ak.sum(ak.num(sel))), "selected": nsel,
         "stored_nSegments_is_nDT_plus_nCSC_rows": int(ak.sum(R.DSAMuon_nSegments == ndt + ncsc)),
         "selected_with_csc_segments": int(ak.sum(sel & (ncsc > 0)))}
    proxies = {"uncorrected_2xnDT": 2 * ndt, "nDT_only": ndt, "nDT_plus_ceil_hits_over_6": ndt + np.ceil(hits / 6.0)}
    for name, nseg in proxies.items():
        B = ak.with_field(R, ak.values_astype(nseg, np.float32), "DSAMuon_nSegments")
        dB = decide(B)
        t = {"nseg_equal_selected": int(ak.sum((nseg == R.DSAMuon_nSegments) & sel))}
        for lab in ("nv", "v"):
            kR, kB = dR["keep_" + lab], dB["keep_" + lab]
            c = lambda x: int(ak.sum(sel & x))
            t[lab] = [c(kR & kB), c(kR & ~kB), c(~kR & kB), c(~kR & ~kB)]
            for i, key in enumerate(("kk", "kr", "rk", "rr")):
                tot[(name, lab, key)] += t[lab][i]
        tot[(name, "nseg_equal_selected")] += t["nseg_equal_selected"]
        r[name] = t
    bad = sel & (ncsc != np.ceil(hits / 6.0))
    r["mismatch_ncsc_hits_top"] = Counter(zip(ak.to_numpy(ak.flatten(ncsc[bad])).astype(int).tolist(), ak.to_numpy(ak.flatten(hits[bad])).astype(int).tolist())).most_common(8)
    tot["selected"] += nsel
    tot["dsa_rows"] += r["dsa_rows"]
    tot["sel_csc"] += r["selected_with_csc_segments"]
    res[label] = r
    v = r["nDT_plus_ceil_hits_over_6"]["v"]
    u = r["uncorrected_2xnDT"]["v"]
    print("%-34s ev %6d sel %6d (CSC %5d) | corrected: nSeg equal %6d, [kept both, ref kept/x rem, ref rem/x kept, both rem] %s agree %.4f | uncorrected %s agree %.4f" % (
        label, r["events"], nsel, r["selected_with_csc_segments"], r["nDT_plus_ceil_hits_over_6"]["nseg_equal_selected"], v, (v[0] + v[3]) / max(nsel, 1), u, (u[0] + u[3]) / max(nsel, 1)), flush=True)
summary = {"selected": tot["selected"], "dsa_rows": tot["dsa_rows"], "selected_with_csc_segments": tot["sel_csc"]}
for name in ("uncorrected_2xnDT", "nDT_only", "nDT_plus_ceil_hits_over_6"):
    s = {"nseg_equal_selected": tot[(name, "nseg_equal_selected")]}
    for lab in ("nv", "v"):
        a = [tot[(name, lab, k)] for k in ("kk", "kr", "rk", "rr")]
        s[lab] = {"kept_both": a[0], "kept_ref_removed_x": a[1], "removed_ref_kept_x": a[2], "removed_both": a[3],
                  "agreement": round((a[0] + a[3]) / max(tot["selected"], 1), 6),
                  "kept_x_over_kept_ref": round((a[0] + a[2]) / max(a[0] + a[1], 1), 5)}
    summary[name] = s
res["TOTAL"] = summary
json.dump(res, open(out_path, "w"), indent=1, default=str)
print("TOTAL", json.dumps(summary))
