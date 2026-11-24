#!/usr/bin/env python3
"""Same-event comparison of 2018 LLPNanoAOD data ntuples with the UL18 MiniAOD of the same events.

Usage (SIDM notebook venv, from the repo root):
  python3 sidm/studies/run3_miniaod_ntuples/y2018/compare_2018.py --config CONFIG.yaml [--json OUT.json]
CONFIG.yaml: {ntuples: [xrootd URL, ...], mini: [npz written by mini_dump.py, ...]}

Prints
  - event matching by (run, luminosity block, event)
  - DSA tracks: DSAMuon rows against MiniAOD displacedStandAloneMuons, per event and row by row
  - PF muons: Muon rows against slimmedMuons after the NanoAOD Muon selection
  - the stored cross-cleaning columns, the cut "all" (sidm/definitions/cuts.py) evaluated from them, and nSegments
    against station counts of the MiniAOD track
  - what the MiniAOD slimmedMuons carry for a segment-based definition (chamber/segment matches, track refs)
Exit code 0 when at least 20000 events are common to both inputs, 1 otherwise.
"""
import argparse
import json
import os
import sys

import awkward as ak
import numpy as np
import uproot
import yaml

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
sys.path.insert(0, REPO)
from sidm.definitions.cuts import obj_cut_defs  # noqa: E402
from sidm.tools.utilities import dR_outer  # noqa: E402,F401  (used by the "all" lambda)

MIN_COMMON = 20000
TOL = 1e-4  # matching tolerance on relative pT and on eta, phi (DSA rows)
PF_CUTS = ["looseID", "pT > 5 GeV", "|eta| < 2.4", "DT + CSC hits > 3"]  # ljsource "muons" cuts minus the veto
VETO = "eta-phi_veto"

DSA_INT = ["charge", "trkNumPlanes", "trkNumHits", "trkNumDTHits", "trkNumCSCHits", "ndof", "displacedID"]
DSA_FLT = ["pt", "eta", "phi", "ptErr", "normChi2", "chi2", "dxy", "dz", "vx", "vy", "vz"]
XCLEAN = ([f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
          + ["nSegments", "nDTSegments", "nCSCSegments", "outerEta", "outerPhi"])
MU_INT = ["charge", "looseId", "isGlobal", "isTracker", "isStandalone", "isPFcand",
          "trkNumDTHits", "trkNumCSCHits", "trkNumPlanes", "trkNumHits"]
MU_FLT = ["pt", "eta", "phi", "outerEta", "outerPhi"]
MINI_MU_NAME = {"isPFcand": "isPF"}  # ntuple name -> mini_dump name, where they differ


def dphi(a, b):
    return (a - b + np.pi) % (2 * np.pi) - np.pi


def pct(n, d):
    return f"{n}/{d} ({100.0 * n / d:.3f}%)" if d else f"{n}/0"


# ---------------------------------------------------------------- inputs
def load_ntuples(urls):
    branches = (["run", "luminosityBlock", "event"]
                + [f"DSAMuon_{c}" for c in DSA_INT + DSA_FLT + XCLEAN]
                + [f"Muon_{c}" for c in MU_INT + MU_FLT])
    parts, dtypes = [], {}
    for u in urls:
        t = uproot.open(u, timeout=300)["Events"]
        if not dtypes:
            dtypes = {b: t[b].typename for b in t.keys()
                      if b.startswith(("DSAMuon_", "Muon_"))
                      and any(s in b for s in ("Match", "Segments", "outer", "trkNum", "dsaMatch"))}
        parts.append(t.arrays(branches))
    a = ak.concatenate(parts)
    dsa = ak.zip({c: a[f"DSAMuon_{c}"] for c in DSA_INT + DSA_FLT + XCLEAN}, depth_limit=2)
    mu = ak.zip({c: a[f"Muon_{c}"] for c in MU_INT + MU_FLT}, depth_limit=2)
    keys = np.stack([ak.to_numpy(a.run), ak.to_numpy(a.luminosityBlock), ak.to_numpy(a.event)], axis=1)
    return keys.astype(np.int64), dsa, mu, dtypes


def load_mini(paths):
    ev, dsa, mu = {}, {}, {}
    for p in paths:
        d = np.load(p)
        for store, prefix in ((ev, "ev_"), (dsa, "dsa_"), (mu, "mu_")):
            for k in d.files:
                if k.startswith(prefix):
                    store.setdefault(k[len(prefix):], []).append(d[k])
    ev = {k: np.concatenate(v) for k, v in ev.items()}
    dsa = ak.unflatten(ak.zip({k: np.concatenate(v) for k, v in dsa.items()}), ev["ndsa"])
    mu = ak.unflatten(ak.zip({k: np.concatenate(v) for k, v in mu.items()}), ev["nmu"])
    keys = np.stack([ev["run"], ev["lumi"], ev["event"]], axis=1)
    return keys, dsa, mu


def match_events(k_nt, k_mi):
    def as_index(k):
        return {tuple(r): i for i, r in enumerate(k.tolist())}
    i_nt, i_mi = as_index(k_nt), as_index(k_mi)
    common = sorted(set(i_nt) & set(i_mi))
    print("== Events")
    print(f"ntuple events {len(k_nt)} (unique {len(i_nt)}), MiniAOD events read in the ntuple lumis {len(k_mi)} "
          f"(unique {len(i_mi)})")
    print(f"common {len(common)}; only in ntuple {len(set(i_nt) - set(i_mi))}; "
          f"only in MiniAOD {len(set(i_mi) - set(i_nt))}")
    return (np.array([i_nt[c] for c in common], dtype=np.int64),
            np.array([i_mi[c] for c in common], dtype=np.int64))


# ---------------------------------------------------------------- row comparison helpers
def column_table(title, nt_rows, mi_rows, ints, flts, mini_name=lambda c: c):
    """nt_rows, mi_rows: flat records of matched pairs."""
    n = len(nt_rows)
    print(f"-- {title}: {n} matched rows")
    print(f"   {'column':<16}{'identical':>22}{'within 1%':>22}{'max |diff|':>14}")
    out = {}
    for c in ints + flts:
        x = ak.to_numpy(nt_rows[c]).astype(np.float64)
        y = ak.to_numpy(mi_rows[mini_name(c)]).astype(np.float64)
        if c in ints:
            same = x == y
            near = same
        else:
            same = np.float32(y) == np.float32(x)
            near = np.abs(x - y) <= 0.01 * np.maximum(np.abs(y), 1e-9)
        d = np.abs(x - y)
        mx = float(np.nanmax(d)) if n else 0.0
        print(f"   {c:<16}{pct(int(same.sum()), n):>22}{pct(int(near.sum()), n):>22}{mx:>14.4g}")
        out[c] = {"identical": int(same.sum()), "within1pct": int(near.sum()), "n": n, "maxdiff": mx}
    return out


def kin_match(a, b, tol_eta_phi, tol_pt=TOL):
    return ((a.charge == b.charge) & (abs(a.pt - b.pt) <= tol_pt * b.pt)
            & (abs(a.eta - b.eta) <= tol_eta_phi) & (abs(dphi(a.phi, b.phi)) <= tol_eta_phi))


# ---------------------------------------------------------------- deliverable 2: DSA
def compare_dsa(dnt, dmi, res):
    print("\n== DSA tracks: DSAMuon (ntuple) vs displacedStandAloneMuons (MiniAOD)")
    n_nt, n_mi = ak.to_numpy(ak.num(dnt)), ak.to_numpy(ak.num(dmi))
    nev = len(n_nt)
    diff = n_nt - n_mi
    print(f"events with equal multiplicity {pct(int((diff == 0).sum()), nev)}; "
          f"DSA rows ntuple {n_nt.sum()}, MiniAOD {n_mi.sum()}")
    vals, cnts = np.unique(diff, return_counts=True)
    print("   n(ntuple) - n(MiniAOD): " + ", ".join(f"{v:+d}: {c}" for v, c in zip(vals, cnts)))
    # row i against row i, in events of equal multiplicity
    eq = diff == 0
    a, b = dnt[eq], dmi[eq]
    ok = kin_match(a, b, TOL)
    nrow = int(ak.sum(ak.num(a)))
    print(f"row-by-row in collection order (equal-multiplicity events): same charge, |dpT/pT|, |deta|, |dphi| "
          f"<= {TOL}: {pct(int(ak.sum(ok)), nrow)}")
    # any-row matching over all events, as a fallback measure
    pairs = ak.cartesian([dnt, dmi], axis=1, nested=True)
    any_match = ak.any(kin_match(pairs["0"], pairs["1"], TOL), axis=2)
    print(f"ntuple rows with a MiniAOD row matching in any position: "
          f"{pct(int(ak.sum(any_match)), int(n_nt.sum()))}")
    rows_nt = ak.flatten(a[ok])
    rows_mi = ak.flatten(b[ok])
    mi_disp = ((rows_mi.trkNumDTHits + rows_mi.trkNumCSCHits > 12)
               & ((rows_mi.trkNumCSCHits != 0) | (rows_mi.trkNumDTHits > 18))
               & (rows_mi.normChi2 < 2.5) & (rows_mi.ptErr / rows_mi.pt < 1))
    rows_mi = ak.with_field(rows_mi, mi_disp, "displacedID")
    res["dsa"] = {"events": nev, "equal_multiplicity": int(eq.sum()), "rows_nt": int(n_nt.sum()),
                  "rows_mi": int(n_mi.sum()), "rows_in_order_matched": int(ak.sum(ok)), "rows_eqmult": nrow,
                  "columns": column_table("DSA columns (displacedID recomputed from the MiniAOD track)",
                                          rows_nt, rows_mi, DSA_INT, DSA_FLT)}
    print(f"   MiniAOD DSA tracks with TrackExtra available: "
          f"{pct(int(ak.sum(dmi.hasExtra)), int(n_mi.sum()))}")
    # ntuple DSA outerEta: what it holds when the producer had the TrackExtra (AOD) vs not
    print(f"   ntuple DSAMuon_outerEta == -999 (no extra) {pct(int(ak.sum(dnt.outerEta == -999)), int(n_nt.sum()))}")
    return eq, ok


# ---------------------------------------------------------------- deliverable 2: PF muons
def compare_mu(mnt, mmi, res):
    print("\n== PF muons: Muon (ntuple) vs slimmedMuons (MiniAOD)")
    sel = mmi[mmi.nanoSel]
    n_nt, n_all, n_sel = (ak.to_numpy(ak.num(x)) for x in (mnt, mmi, sel))
    print(f"slimmedMuons {n_all.sum()}, of which pass the NanoAOD Muon selection "
          f"(pt > 15 || (pt > 3 && (loose|soft|softMva|highPt|trkHighPt))) {n_sel.sum()}; ntuple Muon rows {n_nt.sum()}")
    print(f"events with n(Muon) == n(selected slimmedMuons) {pct(int((n_nt == n_sel).sum()), len(n_nt))}; "
          f"== n(all slimmedMuons) {pct(int((n_nt == n_all).sum()), len(n_nt))}")
    # NanoAOD stores Muon eta and phi with 12 mantissa bits: relative precision 2^-12
    tol = lambda x: np.maximum(TOL, 2.0 ** -11 * abs(x))  # noqa: E731
    pairs = ak.cartesian([mnt, sel], axis=1, nested=True)
    a, b = pairs["0"], pairs["1"]
    m = ((a.charge == b.charge) & (abs(a.pt - b.pt) <= TOL * b.pt)
         & (abs(a.eta - b.eta) <= tol(b.eta)) & (abs(dphi(a.phi, b.phi)) <= tol(b.phi)))
    nmatch = ak.sum(m, axis=2)
    print(f"ntuple Muon rows with exactly one matching selected slimmedMuon (charge, |dpT/pT| <= {TOL}, "
          f"|deta|, |dphi| <= max({TOL}, 2^-11 |value|)): {pct(int(ak.sum(nmatch == 1)), int(n_nt.sum()))}; "
          f"none {int(ak.sum(nmatch == 0))}, several {int(ak.sum(nmatch > 1))}")
    first = ak.argmax(m, axis=2, keepdims=True)
    one = nmatch == 1
    rows_nt = ak.flatten(mnt[one])
    rows_mi = ak.flatten(ak.flatten(b[first], axis=2)[one])
    order = ak.local_index(mnt) == ak.flatten(first, axis=2)
    print(f"   matched rows in the same position as in the selected slimmedMuons: "
          f"{pct(int(ak.sum(order[one])), int(ak.sum(one)))}")
    res["mu"] = {"rows_nt": int(n_nt.sum()), "slimmed": int(n_all.sum()), "slimmed_sel": int(n_sel.sum()),
                 "matched_one": int(ak.sum(one)),
                 "columns": column_table("Muon columns (trkNum*: global track if global, else standalone, else "
                                         "tunePMuonBestTrack; outerEta/Phi -5 without TrackExtra)",
                                         rows_nt, rows_mi, MU_INT, MU_FLT,
                                         mini_name=lambda c: MINI_MU_NAME.get(c, c))}
    for c in ["outerEta"]:
        print(f"   ntuple Muon_{c} == -5: {pct(int(ak.sum(rows_nt[c] == -5)), len(rows_nt))}; "
              f"MiniAOD {c} == -5 (no TrackExtra in MiniAOD): {pct(int(ak.sum(rows_mi[c] == -5)), len(rows_mi))}")


# ---------------------------------------------------------------- deliverable 3: stored cross-cleaning inputs
def good_matched(dsa, mu, cuts):
    per = []
    mup = ak.pad_none(mu, 1, axis=1)
    for k in range(1, 6):
        idx = ak.values_astype(dsa[f"muonMatch{k}idx"], np.int64)
        valid = (idx >= 0) & (idx < ak.num(mu, axis=1))
        pf = mup[ak.where(valid, idx, 0)]
        pf = ak.with_field(pf, dsa[f"muonMatch{k}"], "numMatch")
        per.append(ak.mask(pf, valid)[:, :, None])
    nested = ak.drop_none(ak.concatenate(per, axis=2))
    for c in cuts:
        nested = nested[obj_cut_defs["muons"][c](None, nested)]
    return nested


def apply_cuts(mu, cuts):
    for c in cuts:
        mu = mu[obj_cut_defs["muons"][c](None, mu)]
    return mu


def crossclean(dnt, mnt, dmi, eq, ok, dtypes, res):
    print("\n== Stored cross-cleaning inputs (ntuple)")
    for b, t in sorted(dtypes.items()):
        print(f"   {b:<28}{t}")
    pre = (dnt.pt > 10) & (abs(dnt.eta) < 2.4) & (dnt.displacedID > 0)
    res["xclean"] = {}
    for label, cuts in (("PF cuts without eta-phi veto", PF_CUTS), ("PF cuts with eta-phi veto", PF_CUTS + [VETO])):
        gm = good_matched(dnt, mnt, cuts)
        d = ak.with_field(dnt, gm, "good_matched_muons")
        with np.errstate(divide="ignore", invalid="ignore"):
            keep = obj_cut_defs["dsaMuons"]["all"](None, d)
        good_pf = apply_cuts(mnt, cuts)
        pairs = ak.cartesian([dnt, good_pf], axis=1, nested=True)
        dr = np.sqrt((pairs["0"].eta - pairs["1"].eta) ** 2 + dphi(pairs["0"].phi, pairs["1"].phi) ** 2)
        near = ak.fill_none(ak.any(dr < 0.4, axis=2), False)
        nsel = int(ak.sum(pre))
        kept = int(ak.sum(pre & keep))
        nn = int(ak.sum(pre & near))
        nk = int(ak.sum(pre & near & keep))
        print(f"-- cut 'all' from the stored columns, {label}")
        print(f"   selected DSA (pT > 10, |eta| < 2.4, displaced ID): {nsel}; kept {pct(kept, nsel)}, "
              f"removed {nsel - kept}")
        print(f"   of which with a good PF muon within dR < 0.4 (vertex directions): {nn}; kept {pct(nk, nn)}, "
              f"removed {nn - nk}")
        print(f"   without such a PF muon: {nsel - nn}; kept {pct(kept - nk, nsel - nn)}, "
              f"removed {(nsel - nn) - (kept - nk)}")
        res["xclean"][label] = {"selected": nsel, "kept": kept, "near": nn, "near_kept": nk}
    # the producer computes segment matches for the first five Muon rows only
    many = ak.num(mnt) > 5
    print(f"   events with more than 5 Muon rows: {int(ak.sum(many))}; selected DSA muons in them "
          f"{int(ak.sum(pre[many]))}")
    # nSegments against station counts of the MiniAOD track (rows matched in order)
    a, b = ak.flatten(dnt[eq][ok]), ak.flatten(dmi[eq][ok])
    psel = (a.pt > 10) & (abs(a.eta) < 2.4) & (a.displacedID > 0)
    stations = b.dtStations + b.cscStations
    formula = a.nDTSegments + np.ceil(a.trkNumCSCHits / 6)
    for title, mask in (("all matched DSA rows", np.ones(len(a), bool)), ("selected DSA rows", ak.to_numpy(psel))):
        for yname, y in (("DT+CSC stations with valid hits (MiniAOD hitPattern)", stations),
                         ("nDTSegments + ceil(trkNumCSCHits/6) (ntuple)", formula)):
            table2d(f"nSegments (rows) vs {yname}, {title}", ak.to_numpy(a.nSegments)[mask],
                    ak.to_numpy(y)[mask].astype(int))
    nd = ak.to_numpy(a.nDTSegments)
    print(f"   nDTSegments == MiniAOD dtStationsWithValidHits: {pct(int((nd == ak.to_numpy(b.dtStations)).sum()), len(a))}; "
          f"nCSCSegments == cscStationsWithValidHits: "
          f"{pct(int((ak.to_numpy(a.nCSCSegments) == ak.to_numpy(b.cscStations)).sum()), len(a))}; "
          f"nSegments == nDTSegments + nCSCSegments: "
          f"{pct(int((ak.to_numpy(a.nSegments) == nd + ak.to_numpy(a.nCSCSegments)).sum()), len(a))}")


def table2d(title, x, y, cap=12):
    x = np.minimum(x.astype(int), cap)
    y = np.minimum(y.astype(int), cap)
    xs, ys = np.unique(x), np.unique(y)
    print(f"-- {title} (values >= {cap} in the last bin); {len(x)} rows; diagonal {pct(int((x == y).sum()), len(x))}")
    print("   " + f"{'':>6}" + "".join(f"{v:>8}" for v in ys))
    for xv in xs:
        print("   " + f"{xv:>6}" + "".join(f"{int(((x == xv) & (y == yv)).sum()):>8}" for yv in ys))


# ---------------------------------------------------------------- deliverable 4: MiniAOD contents for definition G
def mini_contents(mmi, dmi, res):
    print("\n== MiniAOD slimmedMuons: segment matches and track references (all MiniAOD events in the ntuple lumis "
          "of the common sample)")
    m = ak.flatten(mmi)
    cut = (m.looseId & (m.pt > 5) & (abs(m.eta) < 2.4) & (m.trkNumDTHits + m.trkNumCSCHits > 3))
    veto = ~((m.eta <= 1.4) & (m.eta >= -0.1) & (m.phi >= 0.4) & (m.phi <= 0.8))
    for label, sel in (("PF cuts without eta-phi veto", cut), ("PF cuts with eta-phi veto", cut & veto)):
        s = m[sel]
        n = len(s)
        withseg = (s.nDTChWithSeg + s.nCSCChWithSeg) > 0
        print(f"-- slimmedMuons passing {label}: {n}")
        print(f"   >= 1 DT or CSC chamber match holding a segment match: {pct(int(ak.sum(withseg)), n)} "
              f"(DT {int(ak.sum(s.nDTChWithSeg > 0))}, CSC {int(ak.sum(s.nCSCChWithSeg > 0))})")
        for f in ["saNonnull", "saAvail", "glbNonnull", "glbAvail", "innerAvail", "trkExtra", "saExtra", "glbExtra",
                  "innerExtra"]:
            print(f"   {f:<12}{pct(int(ak.sum(s[f])), n)}")
        sm = s[withseg]
        print(f"   first segment match of those muons: finite x,y,xErr,yErr,dXdZ,dYdZ "
              f"{pct(int(np.sum(np.isfinite(ak.to_numpy(sm.seg_x)) & np.isfinite(ak.to_numpy(sm.seg_dYdZ)))), len(sm))}; "
              f"xErr > 0 {int(ak.sum(sm.seg_xErr > 0))}; hasZed {int(ak.sum(sm.seg_hasZed == 1))}, "
              f"hasPhi {int(ak.sum(sm.seg_hasPhi == 1))}, mask != 0 {int(ak.sum(sm.seg_mask != 0))}")
        res.setdefault("mini", {})[label] = {"n": n, "with_segment_match": int(ak.sum(withseg))}
    print(f"-- all slimmedMuons {len(m)}: global {int(ak.sum(m.isGlobal))}, standalone {int(ak.sum(m.isStandalone))}; "
          f"standalone ref non-null {int(ak.sum(m.saNonnull))}, available {int(ak.sum(m.saAvail))}; "
          f"global ref non-null {int(ak.sum(m.glbNonnull))}, available {int(ak.sum(m.glbAvail))}; "
          f"LLPNano track with TrackExtra {int(ak.sum(m.trkExtra))}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--json", help="write the numbers here")
    args = ap.parse_args()
    cfg = yaml.safe_load(open(args.config))
    print(f"ntuples: {len(cfg['ntuples'])} files; MiniAOD dumps: {len(cfg['mini'])}")
    k_nt, dnt, mnt, dtypes = load_ntuples(cfg["ntuples"])
    k_mi, dmi, mmi = load_mini(cfg["mini"])
    i_nt, i_mi = match_events(k_nt, k_mi)
    res = {"events_ntuple": len(k_nt), "events_mini": len(k_mi), "common": len(i_nt)}
    dnt, mnt, dmi, mmi = dnt[i_nt], mnt[i_nt], dmi[i_mi], mmi[i_mi]
    eq, ok = compare_dsa(dnt, dmi, res)
    compare_mu(mnt, mmi, res)
    crossclean(dnt, mnt, dmi, eq, ok, dtypes, res)
    mini_contents(mmi, dmi, res)
    if args.json:
        json.dump(res, open(args.json, "w"), indent=1)
    passed = len(i_nt) >= MIN_COMMON
    print(f"\ncommon events {len(i_nt)} {'>=' if passed else '<'} {MIN_COMMON}")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
