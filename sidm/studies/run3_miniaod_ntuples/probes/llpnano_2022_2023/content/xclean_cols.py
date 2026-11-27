"""Object-level checks of the DSA cross-cleaning inputs (no event selection; allowed on blinded data).
Per file, over all DSAMuon rows and over the rows passing the DSA object preselection of the analysis
(pT > 10 GeV, |eta| < 2.4, displacedID > 0):
 - nSegments == nDTSegments + nCSCSegments, nSegments == 2 nDTSegments, nCSCSegments == nDTSegments, split by
   stored nCSCSegments >= 1 / == 0 and by hit-pattern trkNumCSCHits >= 1 / == 0
 - muonMatch1..5 > nSegments (any slot)
 - best-matched shared fraction muonMatch1 / nSegments for rows with muonMatch1 >= 1 (binned)
 - slots with numMatch >= 1 whose index is >= 5, >= nMuon (missing row) or < 0
 - outerEta/outerPhi of DSA rows and of Muon rows: exactly 0, -5, -999, non-finite
Usage: python -I xclean_cols.py OUT.json TAG=PATH [TAG=PATH ...]"""
import json, sys
import numpy as np
import awkward as ak
import uproot

S = [1, 2, 3, 4, 5]
BINS = [0, 0.34, 0.5, 0.75, 0.999, 1.001, 99]
LAB = ["[0,0.34)", "[0.34,0.5)", "[0.5,0.75)", "[0.75,1)", "=1", ">1"]
out = {}
for arg in sys.argv[2:]:
    tag, path = arg.split("=", 1)
    t = uproot.open(path)["Events"]
    br = ["nMuon", "Muon_outerEta", "Muon_outerPhi"] + ["DSAMuon_" + x for x in (
        "pt", "eta", "displacedID", "nSegments", "nDTSegments", "nCSCSegments", "trkNumCSCHits", "trkNumDTHits",
        "outerEta", "outerPhi")] + ["DSAMuon_muonMatch%d" % i for i in S] + ["DSAMuon_muonMatch%didx" % i for i in S]
    a = t.arrays([b for b in br if b in t])
    nmu = ak.broadcast_arrays(a["nMuon"], a["DSAMuon_pt"])[0]
    pre = (a.DSAMuon_pt > 10) & (abs(a.DSAMuon_eta) < 2.4) & (a.DSAMuon_displacedID > 0)
    rec = {"n_events": int(t.num_entries)}
    for popname, sel in (("all", ak.ones_like(pre, dtype=bool)), ("preselected", pre)):
        f = lambda x: ak.to_numpy(ak.flatten(x[sel]))
        ns, ndt, ncsc = f(a.DSAMuon_nSegments), f(a.DSAMuon_nDTSegments), f(a.DSAMuon_nCSCSegments)
        csch = f(a.DSAMuon_trkNumCSCHits)
        p = {"n_dsa": int(len(ns))}
        for split, m in (("nCSCSeg>=1", ncsc >= 1), ("nCSCSeg==0", ncsc == 0), ("trkNumCSCHits>=1", csch >= 1),
                         ("trkNumCSCHits==0", csch == 0), ("trkNumCSCHits>=1&nDTSeg==0", (csch >= 1) & (ndt == 0))):
            n = int(m.sum())
            p[split] = {"n": n,
                        "nSeg==nDT+nCSC": int((ns[m] == ndt[m] + ncsc[m]).sum()),
                        "nSeg==2nDT": int((ns[m] == 2 * ndt[m]).sum()),
                        "nCSC==nDT": int((ncsc[m] == ndt[m]).sum()),
                        "nSeg==0": int((ns[m] == 0).sum())}
        mm = np.stack([f(a["DSAMuon_muonMatch%d" % i]) for i in S], axis=1)
        ix = np.stack([f(a["DSAMuon_muonMatch%didx" % i]) for i in S], axis=1)
        nm = f(nmu)
        p["any_slot_numMatch>nSegments"] = int((mm > ns[:, None]).any(axis=1).sum())
        p["any_slot_numMatch>nSegments_with_nSeg>0"] = int(((mm > ns[:, None]) & (ns[:, None] > 0)).any(axis=1).sum())
        best = mm[:, 0]
        has = best >= 1
        p["rows_muonMatch1>=1"] = int(has.sum())
        with np.errstate(divide="ignore", invalid="ignore"):
            frac = np.where(ns > 0, best / np.where(ns > 0, ns, 1), np.inf)
        h, _ = np.histogram(np.clip(frac[has], 0, 98), BINS)
        p["best_shared_fraction_hist"] = dict(zip(LAB, map(int, h)))
        p["best_shared_fraction_nSeg0"] = int((has & (ns == 0)).sum())
        used = mm >= 1
        p["slots_numMatch>=1"] = int(used.sum())
        p["slots_idx>=5"] = int((used & (ix >= 5)).sum())
        p["slots_idx>=nMuon"] = int((used & (ix >= nm[:, None])).sum())
        p["slots_idx<0"] = int((used & (ix < 0)).sum())
        p["rows_with_a_slot_idx_out_of_range"] = int((used & ((ix >= 5) | (ix >= nm[:, None]) | (ix < 0))).any(axis=1).sum())
        p["rows_nMuon>5"] = int((nm > 5).sum())
        p["slot_values"] = sorted(set(np.unique(ix).tolist()))[:20]
        oe, op = f(a.DSAMuon_outerEta), f(a.DSAMuon_outerPhi)
        p["dsa_outer"] = {"both==0": int(((oe == 0) & (op == 0)).sum()), "eta==0": int((oe == 0).sum()),
                          "-5,-5": int(((oe == -5) & (op == -5)).sum()), "-999": int(((oe == -999) | (op == -999)).sum()),
                          "nonfinite": int((~np.isfinite(oe) | ~np.isfinite(op)).sum()),
                          "|eta|>10": int((np.abs(oe) > 10).sum())}
        rec[popname] = p
    if "Muon_outerEta" in t:
        me, mp = ak.to_numpy(ak.flatten(a.Muon_outerEta)), ak.to_numpy(ak.flatten(a.Muon_outerPhi))
        rec["muon_outer"] = {"n_muon": int(len(me)), "-5,-5": int(((me == -5) & (mp == -5)).sum()),
                             "both==0": int(((me == 0) & (mp == 0)).sum()), "-999": int(((me == -999) | (mp == -999)).sum()),
                             "nonfinite": int((~np.isfinite(me) | ~np.isfinite(mp)).sum())}
    else:
        rec["muon_outer"] = "Muon_outerEta absent"
    out[tag] = rec
    pa = rec["all"]
    print(tag, "dsa", pa["n_dsa"], "trkCSC>=1:", pa["trkNumCSCHits>=1"], "| >nSeg:", pa["any_slot_numMatch>nSegments"],
          "| idx oob rows:", pa["rows_with_a_slot_idx_out_of_range"], flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)
