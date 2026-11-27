#!/usr/bin/env python3
"""Per-muon cross-cleaning reference from the stored columns of private LLPNanoAOD data files (no MiniAOD input).

Usage (SIDM notebook venv: source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate):
  ref_build.py --pair NAME --out ref/ref_NAME.parquet --json ref/ref_NAME.json NANO.root [NANO.root ...]

One row per DSAMuon row of every event of the input files:
  run, lumi, event, dsa_row, pt, eta, phi, charge, nSegments,
  selected       pT > 10 GeV, |eta| < 2.4, displaced ID (the DSA cuts before the cross-cleaning cut "all")
  in_veto        the DSA muon is inside the eta-phi veto region (-0.1 <= eta <= 1.4, 0.4 <= phi <= 0.8)
  kept_noveto    cut "all" with the PF-muon cuts without eta-phi_veto (primary configuration for Run 3)
  kept_veto      cut "all" with the PF-muon cuts including eta-phi_veto (the DSA veto itself is in_veto)
  near_noveto / near_veto   a good PF muon (PF cuts of that configuration) within dR < 0.4, vertex eta/phi
  five_noveto / five_veto   near, and every such PF muon sits at Muon row >= 5 (the producer tests rows 0-4 only)
Prints, per configuration, the 2 x 2 table kept/removed against near/far for the selected DSA muons (with veto:
selected DSA muons outside the veto region, the configuration the analysis uses), and the
placeholder values that occur in the columns the cut reads. Object-level counts only (blinded data).

Formulas copied from the SIDM repo, branch run3-miniaod-ntuples @ 27598a2d0980a2312b0f70319fe54a23df2e95a3
(git -C /uscms_data/d3/murtazas/SIDM show run3-miniaod-ntuples:<file>); lines cited at each use.
"""
import argparse
import json
import sys

import awkward as ak
import numpy as np
import pandas as pd
import uproot

SOURCE = "run3-miniaod-ntuples@27598a2d0980a2312b0f70319fe54a23df2e95a3"


# ---- sidm/tools/utilities.py:83-95 (verbatim body)
def delta_phi(phi1, phi2):
    difference = np.subtract(phi1, phi2, dtype=np.float64)
    wrapped = (difference + np.pi) % (2 * np.pi) - np.pi
    return wrapped - (wrapped == np.pi) * (2 * np.pi)


# ---- sidm/tools/utilities.py:97-107 (verbatim body)
def dR_outer(obj1, obj2):
    missing = ((obj1.outerEta == -5) & (obj1.outerPhi == -5)
               | (obj2.outerEta == -5) & (obj2.outerPhi == -5))
    distance = np.sqrt((obj1.outerEta - obj2.outerEta)**2
                       + delta_phi(obj1.outerPhi, obj2.outerPhi)**2)
    return ak.fill_none(ak.where(missing, np.inf, distance), np.inf)


# ---- sidm/definitions/cuts.py, "muons" (lines 209, 211, 213-216, 217, 227-228), order of
# sidm/configs/selections.yaml:16-21 (muons_ljsource_cuts)
PF_CUTS = {
    "looseID": lambda objs, muons: muons.looseId,
    "pT > 5 GeV": lambda objs, muons: muons.pt > 5,
    "|eta| < 2.4": lambda objs, muons: abs(muons.eta) < 2.4,
    "eta-phi_veto": lambda objs, muons: ~ ((muons.eta <= 1.4)
                                          & (muons.eta >= -0.1)
                                          & (muons.phi >= 0.4)
                                          & (muons.phi <=0.8)),
    "DT + CSC hits > 3": lambda objs, muons: (muons.trkNumDTHits
                                            + muons.trkNumCSCHits) > 3,
}
PF_NOVETO = ["looseID", "pT > 5 GeV", "|eta| < 2.4", "DT + CSC hits > 3"]
PF_VETO = ["looseID", "pT > 5 GeV", "|eta| < 2.4", "eta-phi_veto", "DT + CSC hits > 3"]

# ---- sidm/definitions/cuts.py, "dsaMuons" (lines 254, 256-259, 262, 265, 284-288), order of
# sidm/configs/selections.yaml:29-34 (dsaMuons_ljsource_cuts)
DSA_CUTS = {
    "pT > 10 GeV": lambda objs, dsa: dsa.pt > 10,
    "|eta| < 2.4": lambda objs, dsa: abs(dsa.eta) < 2.4,
    "displaced ID": lambda objs, dsa: dsa.displacedID > 0,
    "all": lambda objs, dsa: ak.all(
        ((dsa.good_matched_muons.numMatch < 1) | (dR_outer(dsa[:,:,None], dsa.good_matched_muons) > 0.1) | (dsa.good_matched_muons.numMatch/(dsa.nSegments[:,:,None]) < 0.34))
        & ((dsa.good_matched_muons.numMatch < 1) | (dsa.good_matched_muons.numMatch/(dsa.nSegments[:,:,None]) < 1)),
        axis=2,
    ),
    "eta-phi_veto": lambda objs, dsa: ~ ((dsa.eta <= 1.4)
                                        & (dsa.eta >= -0.1)
                                        & (dsa.phi >= 0.4)
                                        & (dsa.phi <=0.8)),
}

DSA_COLS = ["pt", "eta", "phi", "charge", "displacedID", "nSegments", "outerEta", "outerPhi"] + \
    [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
MU_COLS = ["pt", "eta", "phi", "looseId", "trkNumDTHits", "trkNumCSCHits", "outerEta", "outerPhi"]


def load(files):
    branches = ["run", "luminosityBlock", "event"] + [f"DSAMuon_{c}" for c in DSA_COLS] + \
        [f"Muon_{c}" for c in MU_COLS]
    parts = [uproot.open(f)["Events"].arrays(branches) for f in files]
    a = ak.concatenate(parts)
    dsa = ak.zip({c: a[f"DSAMuon_{c}"] for c in DSA_COLS})
    mu = ak.zip({c: a[f"Muon_{c}"] for c in MU_COLS})
    mu = ak.with_field(mu, ak.local_index(mu), "row")
    return a, dsa, mu


def apply(cuts, names, objs):
    """NestedSelection.apply_obj_cuts (sidm/tools/selection.py:200-): sequential masks on the nested collection."""
    for n in names:
        objs = objs[cuts[n](None, objs)]
    return objs


def matched_muons(dsa, mu):
    """llpnanoaodschema.py:62-75: Muon rows at muonMatch{1..5}idx with numMatch = muonMatch{1..5};
    an index of -1 (or outside the Muon collection) gives None, dropped as in sidm_processor.py:235."""
    mup = ak.pad_none(mu, 1, axis=1)
    per = []
    for k in range(1, 6):
        idx = ak.values_astype(dsa[f"muonMatch{k}idx"], np.int64)
        valid = (idx >= 0) & (idx < ak.num(mu, axis=1))
        pf = mup[ak.where(valid, idx, 0)]
        pf = ak.with_field(pf, dsa[f"muonMatch{k}"], "numMatch")
        per.append(ak.mask(pf, valid)[:, :, None])
    return ak.drop_none(ak.from_regular(ak.concatenate(per, axis=2), axis=2), axis=2)


def table(title, kept, near, five):
    k, n, f = (np.asarray(x, bool) for x in (kept, near, five))
    t = {"kept_near": int((k & n).sum()), "kept_far": int((k & ~n).sum()),
         "removed_near": int((~k & n).sum()), "removed_far": int((~k & ~n).sum()),
         "kept_near_five": int((k & f).sum()), "removed_near_five": int((~k & f).sum()), "n": int(len(k))}
    print(f"-- {title}: {t['n']} DSA muons")
    print(f"   {'':<10}{'near (dR<0.4)':>16}{'far':>10}{'total':>10}")
    print(f"   {'kept':<10}{t['kept_near']:>16}{t['kept_far']:>10}{t['kept_near'] + t['kept_far']:>10}")
    print(f"   {'removed':<10}{t['removed_near']:>16}{t['removed_far']:>10}{t['removed_near'] + t['removed_far']:>10}")
    print(f"   near and only PF partner(s) at Muon row >= 5: kept {t['kept_near_five']}, removed {t['removed_near_five']}")
    return t


def census(name, x, mask=None):
    x = ak.to_numpy(ak.flatten(x, axis=None)).astype(np.float64)
    if mask is not None:
        x = x[ak.to_numpy(ak.flatten(mask, axis=None))]
    vals = {"n": int(len(x)), "eq_-999": int((x == -999).sum()), "eq_-5": int((x == -5).sum()),
            "eq_-1": int((x == -1).sum()), "eq_0": int((x == 0).sum()), "nonfinite": int((~np.isfinite(x)).sum()),
            "abs_gt_10": int((np.abs(x[np.isfinite(x)]) > 10).sum())}
    print(f"   {name:<34}" + " ".join(f"{k}={v}" for k, v in vals.items()))
    return vals


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pair", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--json", required=True)
    ap.add_argument("files", nargs="+")
    args = ap.parse_args()
    a, dsa, mu = load(args.files)
    print(f"== {args.pair}: {len(a)} events, {int(ak.sum(ak.num(dsa)))} DSAMuon rows, "
          f"{int(ak.sum(ak.num(mu)))} Muon rows; source of the formulas {SOURCE}")
    sel = DSA_CUTS["pT > 10 GeV"](None, dsa) & DSA_CUTS["|eta| < 2.4"](None, dsa) & DSA_CUTS["displaced ID"](None, dsa)
    in_veto = ~DSA_CUTS["eta-phi_veto"](None, dsa)
    mm = matched_muons(dsa, mu)
    res = {"pair": args.pair, "files": args.files, "events": len(a), "source": SOURCE}
    cols = {}
    for tag, names in (("noveto", PF_NOVETO), ("veto", PF_VETO)):
        d = ak.with_field(dsa, apply(PF_CUTS, names, mm), "good_matched_muons")
        with np.errstate(divide="ignore", invalid="ignore"):
            cols[f"kept_{tag}"] = DSA_CUTS["all"](None, d)
        good = apply(PF_CUTS, names, mu)
        pairs = ak.cartesian([dsa, good], axis=1, nested=True)
        dr = np.sqrt((pairs["0"].eta - pairs["1"].eta) ** 2 + delta_phi(pairs["0"].phi, pairs["1"].phi) ** 2)
        close = dr < 0.4
        cols[f"near_{tag}"] = ak.fill_none(ak.any(close, axis=2), False)
        low = ak.fill_none(ak.any(close & (pairs["1"].row < 5), axis=2), False)
        cols[f"five_{tag}"] = cols[f"near_{tag}"] & ~low
        cols[f"nGoodMatched_{tag}"] = ak.sum(d.good_matched_muons.numMatch >= 1, axis=2)
    flat = lambda x: ak.to_numpy(ak.flatten(x))  # noqa: E731
    n = ak.num(dsa)
    df = pd.DataFrame({
        "run": np.repeat(ak.to_numpy(a.run), n).astype(np.int64),
        "lumi": np.repeat(ak.to_numpy(a.luminosityBlock), n).astype(np.int64),
        "event": np.repeat(ak.to_numpy(a.event), n).astype(np.int64),
        "dsa_row": flat(ak.local_index(dsa)).astype(np.int16),
        "pt": flat(dsa.pt), "eta": flat(dsa.eta), "phi": flat(dsa.phi),
        "charge": flat(dsa.charge).astype(np.int8), "nSegments": flat(dsa.nSegments).astype(np.int16),
        "selected": flat(sel), "in_veto": flat(in_veto),
        **{k: flat(v) for k, v in cols.items()},
    })
    df.to_parquet(args.out, index=False)
    s = df[df.selected]
    print(f"selected DSA muons (pT > 10, |eta| < 2.4, displaced ID): {len(s)}; inside the veto region {int(s.in_veto.sum())}")
    res["selected"] = int(len(s))
    res["selected_in_veto"] = int(s.in_veto.sum())
    res["noveto"] = table("cut 'all', PF cuts WITHOUT eta-phi_veto, all selected DSA muons (primary)",
                          s.kept_noveto, s.near_noveto, s.five_noveto)
    o = s[~s.in_veto]
    res["veto"] = table("cut 'all', PF cuts WITH eta-phi_veto, selected DSA muons outside the veto region",
                        o.kept_veto, o.near_veto, o.five_veto)
    iv = s[s.in_veto]
    res["veto_inside"] = table("same, selected DSA muons INSIDE the veto region (removed by the next cut)",
                               iv.kept_veto, iv.near_veto, iv.five_veto)
    # placeholder values that occur in the columns the cut reads (selected DSA muons; all Muon rows)
    print("-- placeholder census (values that occur)")
    selm = sel
    res["placeholders"] = {
        "DSA_outerEta": census("DSAMuon_outerEta (selected)", dsa.outerEta, selm),
        "DSA_outerPhi": census("DSAMuon_outerPhi (selected)", dsa.outerPhi, selm),
        "DSA_nSegments": census("DSAMuon_nSegments (selected)", dsa.nSegments, selm),
        "DSA_muonMatch1idx": census("DSAMuon_muonMatch1idx (selected)", dsa.muonMatch1idx, selm),
        "DSA_muonMatch5idx": census("DSAMuon_muonMatch5idx (selected)", dsa.muonMatch5idx, selm),
        "Muon_outerEta": census("Muon_outerEta (all rows)", mu.outerEta),
        "Muon_outerPhi": census("Muon_outerPhi (all rows)", mu.outerPhi),
        "Muon_eta": census("Muon_eta (all rows)", mu.eta),
    }
    nm = ak.to_numpy(ak.flatten(dsa.muonMatch1))[ak.to_numpy(ak.flatten(sel))]
    ns = ak.to_numpy(ak.flatten(dsa.nSegments))[ak.to_numpy(ak.flatten(sel))]
    res["numMatch_gt_nSegments"] = int((nm > ns).sum())
    res["nSegments0_numMatch_ge1"] = int(((ns == 0) & (nm >= 1)).sum())
    print(f"   selected DSA with muonMatch1 > nSegments: {res['numMatch_gt_nSegments']}; nSegments == 0 and "
          f"muonMatch1 >= 1: {res['nSegments0_numMatch_ge1']}")
    print(f"   events with more than 5 Muon rows: {int(ak.sum(ak.num(mu) > 5))}; selected DSA muons in them "
          f"{int(ak.sum(sel[ak.num(mu) > 5]))}")
    json.dump(res, open(args.json, "w"), indent=1)
    print(f"wrote {args.out} ({len(df)} rows) and {args.json}")


if __name__ == "__main__":
    sys.exit(main())
