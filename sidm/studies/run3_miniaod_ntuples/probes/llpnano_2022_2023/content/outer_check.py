"""PF-muon outer-position sentinel (-5,-5) by muon type, and where it enters the DSA cross-cleaning cut "all"
(object level; no event selection). Per file:
 - PF muons by type (global; standalone not global; tracker only): count and fraction with (outerEta, outerPhi) == (-5, -5)
 - "good" PF muons = the muon object cuts the processor applies to matched_muons in the base selections
   (looseId, pT > 5, |eta| < 2.4, eta-phi veto, trkNumDTHits + trkNumCSCHits > 3): same counts
 - DSA match slots (muonMatch1..5 >= 1, index < nMuon) pointing to a good PF muon: A; with PF outer (-5,-5): B;
   with 0.34 <= numMatch/nSegments < 1 (the band where dR_outer decides): C; C with PF outer (-5,-5): D
   (dR_outer = inf there, so the slot never vetoes the DSA through the dR term). Over all DSA rows and over the
   DSA rows passing pT > 10, |eta| < 2.4, displacedID > 0.
Usage: python -I outer_check.py OUT.json TAG=PATH [...]"""
import json, sys
import numpy as np
import awkward as ak
import uproot

out = {}
for arg in sys.argv[2:]:
    tag, path = arg.split("=", 1)
    t = uproot.open(path)["Events"]
    names = set(t.keys())
    mu_b = ["Muon_pt", "Muon_eta", "Muon_phi", "Muon_looseId", "Muon_isGlobal", "Muon_isStandalone", "Muon_isTracker",
            "Muon_outerEta", "Muon_outerPhi", "Muon_trkNumDTHits", "Muon_trkNumCSCHits"]
    ds_b = ["DSAMuon_pt", "DSAMuon_eta", "DSAMuon_displacedID", "DSAMuon_nSegments"] + \
           [f"DSAMuon_muonMatch{k}" for k in range(1, 6)] + [f"DSAMuon_muonMatch{k}idx" for k in range(1, 6)]
    miss = [b for b in mu_b + ds_b if b not in names]
    if miss:
        out[tag] = {"missing": miss}; print(tag, "missing", miss); continue
    a = t.arrays(mu_b + ds_b)
    m5 = (a.Muon_outerEta == -5) & (a.Muon_outerPhi == -5)
    glb = a.Muon_isGlobal; sa = a.Muon_isStandalone & ~glb; trk = ~a.Muon_isGlobal & ~a.Muon_isStandalone
    veto = (a.Muon_eta <= 1.4) & (a.Muon_eta >= -0.1) & (a.Muon_phi >= 0.4) & (a.Muon_phi <= 0.8)
    good = a.Muon_looseId & (a.Muon_pt > 5) & (abs(a.Muon_eta) < 2.4) & ~veto & \
           (a.Muon_trkNumDTHits + a.Muon_trkNumCSCHits > 3)
    r = {"n_events": len(a), "pf": {}, "pf_good": {}}
    for nm, sel in [("all", ak.ones_like(glb, dtype=bool)), ("global", glb), ("standalone_not_global", sa),
                    ("tracker_only", trk)]:
        r["pf"][nm] = [int(ak.sum(sel)), int(ak.sum(sel & m5))]
        r["pf_good"][nm] = [int(ak.sum(sel & good)), int(ak.sum(sel & good & m5))]
    nmu = ak.num(a.Muon_pt)
    pre = (a.DSAMuon_pt > 10) & (abs(a.DSAMuon_eta) < 2.4) & (a.DSAMuon_displacedID > 0)
    for pop, psel in [("dsa_all", ak.ones_like(pre, dtype=bool)), ("dsa_preselected", pre)]:
        A = B = C = D = 0
        for k in range(1, 6):
            nm = a[f"DSAMuon_muonMatch{k}"]; ix = a[f"DSAMuon_muonMatch{k}idx"]
            ok = psel & (nm >= 1) & (ix >= 0) & (ix < nmu[:, None])
            ixs = ak.values_astype(ak.where(ok, ix, 0), np.int64)
            safe = ak.where(nmu[:, None] > 0, ixs, 0)
            has = nmu[:, None] > 0
            g = ak.fill_none(ak.where(has, good[safe], False), False) if True else None
            s5 = ak.fill_none(ak.where(has, m5[safe], False), False)
            ok = ok & has
            frac = nm / ak.where(a.DSAMuon_nSegments > 0, a.DSAMuon_nSegments, np.nan)
            band = (frac >= 0.34) & (frac < 1)
            A += int(ak.sum(ok & g)); B += int(ak.sum(ok & g & s5))
            C += int(ak.sum(ok & g & band)); D += int(ak.sum(ok & g & band & s5))
        r[pop] = {"n_dsa": int(ak.sum(psel)), "A_good_slots": A, "B_with_pf_-5": B, "C_band": C, "D_band_with_pf_-5": D}
    out[tag] = r
    print(tag, r["pf"], r["pf_good"], r["dsa_all"], r["dsa_preselected"])
json.dump(out, open(sys.argv[1], "w"), indent=1)
