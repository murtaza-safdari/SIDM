#!/usr/bin/env python3
"""Same-event comparison of 2018 LLPNanoAOD data ntuples with the UL18 MiniAOD of the same events.

Usage (SIDM notebook venv):
  python3 compare_2018.py --config CONFIG.yaml [--mini-dir DIR] [--json OUT.json]
CONFIG.yaml: {ntuples: [xrootd URL, ...], mini: [npz written by mini_dump.py, path relative to --mini-dir, ...]}
--mini-dir defaults to the current directory.

Prints
  - event matching by (run, luminosity block, event)
  - DSA tracks: DSAMuon rows against MiniAOD displacedStandAloneMuons, per event and row by row
  - PF muons: Muon rows against slimmedMuons after the NanoAOD Muon selection, row by row
  - the stored cross-cleaning columns, the cut "all" (sidm/definitions/cuts.py) evaluated from them, and nSegments
    against station counts of the MiniAOD track
  - what the MiniAOD slimmedMuons hold for a rebuilt cross-cleaning (chamber/segment matches, track references)
and ends with one PASS/FAIL line per condition and "RESULT: identical" or "RESULT: NOT identical".
Exit code 0 when every condition holds, 1 otherwise:
  1. event sets: no event only in the ntuples, none only in MiniAOD, no duplicated (run, lumi, event) key on either
     side
  2. every common event has the same number of DSA tracks on both sides
  3. every DSA row matches the MiniAOD row in the same position: same charge; |dpT|/pT(MiniAOD), |deta|, |dphi|
     <= TOL
  4. each of the 18 DSA columns (DSA_INT + DSA_FLT) is identical in every matched row: integers equal, floats equal
     in float32 (displacedID recomputed from the MiniAOD track)
  5. every common event has as many Muon rows as slimmedMuons passing the NanoAOD Muon selection
  6. in those events, Muon row i against the i-th selected slimmedMuon: charge, pt (float32) and the other 9
     columns of MU_INT identical
  7. in the same rows, eta and phi equal to float32(MiniAOD value) after the 12-bit mantissa reduction of NanoAOD
  8. at least MIN_COMMON common events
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
TOL = 1e-4  # DSA row match: |dpT|/pT(MiniAOD), |deta|, |dphi|
# ljsource "muons" cuts of selections.yaml without "eta-phi_veto"; the analysis applies the veto as well, so every
# count below is given with PF_CUTS and with PF_CUTS + [VETO]
PF_CUTS = ["looseID", "pT > 5 GeV", "|eta| < 2.4", "DT + CSC hits > 3"]
VETO = "eta-phi_veto"
N_MATCHED_ROWS = 5  # the producer computes segment matches against Muon rows 0 to 4 only
NANO_MU_BITS = 12  # mantissa bits of the NanoAOD Muon eta and phi columns

MATCH_VARS = ["charge", "pt", "eta", "phi"]  # the DSA row match uses these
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


def n_true(x):
    return int(ak.sum(x))


def reduce_mantissa(x, bits):
    """numpy version of MiniFloatConverter::ReduceMantissaToNbitsRounding (DataFormats/Math/interface/libminifloat.h).

    Rounds the float32 mantissa to `bits` bits, half up on the bit pattern. A mantissa at its two largest values
    (>= 2^bits - 2) is not incremented, so it never carries into the exponent: those values are truncated.
    """
    i = np.asarray(x, dtype=np.float32).view(np.uint32).astype(np.uint64)
    shift = 23 - bits
    mant = (i & 0x7FFFFF) >> shift
    mant = np.where(mant < (1 << bits) - 2, mant + 1, mant)
    rounded = (i & 0xFF800000) | (mant << shift)
    truncated = i & ((0xFFFFFFFF >> shift) << shift)
    return np.where(i & (1 << (shift - 1)), rounded, truncated).astype(np.uint32).view(np.float32)


class Checks:
    def __init__(self):
        self.items = []

    def add(self, name, passed, value, **numbers):
        self.items.append({"name": name, "pass": bool(passed), "value": value, **numbers})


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


def match_events(k_nt, k_mi, checks):
    def duplicates(k):
        return len(k) - len(np.unique(k, axis=0))

    dup_nt, dup_mi = duplicates(k_nt), duplicates(k_mi)
    i_nt = {tuple(r): i for i, r in enumerate(k_nt.tolist())}
    i_mi = {tuple(r): i for i, r in enumerate(k_mi.tolist())}
    common = sorted(set(i_nt) & set(i_mi))
    only_nt, only_mi = len(set(i_nt) - set(i_mi)), len(set(i_mi) - set(i_nt))
    print("== Events")
    print(f"ntuple events {len(k_nt)} (duplicated keys {dup_nt}), MiniAOD events read in the ntuple lumis "
          f"{len(k_mi)} (duplicated keys {dup_mi})")
    print(f"common {len(common)}; only in ntuple {only_nt}; only in MiniAOD {only_mi}")
    ck = np.array(common, dtype=np.int64).reshape(-1, 3)
    runs = sorted(set(ck[:, 0].tolist()))
    print(f"common events: runs {', '.join(map(str, runs))}; distinct (run, luminosity block) pairs "
          f"{len({(r, l) for r, l, _ in common})}")
    checks.add("event sets: only in ntuples, only in MiniAOD, duplicated keys ntuples, duplicated keys MiniAOD",
               only_nt == only_mi == dup_nt == dup_mi == 0, f"{only_nt}, {only_mi}, {dup_nt}, {dup_mi}",
               only_ntuple=only_nt, only_mini=only_mi, dup_ntuple=dup_nt, dup_mini=dup_mi)
    return (np.array([i_nt[c] for c in common], dtype=np.int64),
            np.array([i_mi[c] for c in common], dtype=np.int64))


# ---------------------------------------------------------------- row comparison helpers
def column_table(title, nt_rows, mi_rows, ints, flts, mini_name=lambda c: c, reduced=()):
    """nt_rows, mi_rows: flat records of paired rows. Integers count as identical when equal, floats when equal in
    float32, columns in `reduced` when equal to the NanoAOD mantissa reduction of the MiniAOD float32 value."""
    n = len(nt_rows)
    print(f"-- {title}: {n} rows")
    print(f"   identical: integers equal, floats equal in float32{', ' + ', '.join(reduced) if reduced else ''}"
          f"{' equal to the ' + str(NANO_MU_BITS) + '-bit reduction of float32(MiniAOD)' if reduced else ''}; "
          f"max |diff| in double precision before the float32 cast")
    print(f"   {'column':<16}{'identical':>22}{'within 1%':>22}{'max |diff|':>14}")
    out = {}
    for c in ints + flts:
        x = ak.to_numpy(nt_rows[c]).astype(np.float64)
        y = ak.to_numpy(mi_rows[mini_name(c)]).astype(np.float64)
        if c in ints:
            same = x == y
        elif c in reduced:
            same = reduce_mantissa(y, NANO_MU_BITS) == np.float32(x)
        else:
            same = np.float32(y) == np.float32(x)
        near = same if c in ints else np.abs(x - y) <= 0.01 * np.maximum(np.abs(y), 1e-9)
        d = np.abs(x - y)
        mx = float(np.nanmax(d)) if n else 0.0
        print(f"   {c:<16}{pct(int(same.sum()), n):>22}{pct(int(near.sum()), n):>22}{mx:>14.4g}")
        out[c] = {"identical": int(same.sum()), "within1pct": int(near.sum()), "n": n, "maxdiff": mx,
                  "abs_value_at_maxdiff": float(abs(y[np.nanargmax(d)])) if n else 0.0, "same": same}
    return out


def kin_match(a, b, tol_eta_phi, tol_pt=TOL):
    return ((a.charge == b.charge) & (abs(a.pt - b.pt) <= tol_pt * b.pt)
            & (abs(a.eta - b.eta) <= tol_eta_phi) & (abs(dphi(a.phi, b.phi)) <= tol_eta_phi))


def cut_mask(objs, collection, cuts):
    mask = ak.ones_like(objs.pt, dtype=bool)
    for c in cuts:
        mask = mask & obj_cut_defs[collection][c](None, objs)
    return mask


def strip(cols):
    return {c: {k: v for k, v in d.items() if k != "same"} for c, d in cols.items()}


# ---------------------------------------------------------------- DSA tracks
def compare_dsa(dnt, dmi, res, checks):
    print("\n== DSA tracks: DSAMuon (ntuple) vs displacedStandAloneMuons (MiniAOD)")
    n_nt, n_mi = ak.to_numpy(ak.num(dnt)), ak.to_numpy(ak.num(dmi))
    nev = len(n_nt)
    diff = n_nt - n_mi
    eq = diff == 0
    print(f"events with equal multiplicity {pct(int(eq.sum()), nev)}; "
          f"DSA rows ntuple {n_nt.sum()}, MiniAOD {n_mi.sum()}")
    vals, cnts = np.unique(diff, return_counts=True)
    print("   n(ntuple) - n(MiniAOD): " + ", ".join(f"{v:+d}: {c}" for v, c in zip(vals, cnts)))
    # row i against row i, in events of equal multiplicity
    a, b = dnt[eq], dmi[eq]
    ok = kin_match(a, b, TOL)
    nrow = int(ak.sum(ak.num(a)))
    n_ok = n_true(ok)
    print(f"row-by-row in collection order (equal-multiplicity events): same charge; |dpT|/pT(MiniAOD), |deta|, "
          f"|dphi| <= {TOL}: {pct(n_ok, nrow)}")
    pairs = ak.cartesian([dnt, dmi], axis=1, nested=True)
    any_match = ak.any(kin_match(pairs["0"], pairs["1"], TOL), axis=2)
    print(f"ntuple rows with a MiniAOD row matching in any position: {pct(n_true(any_match), int(n_nt.sum()))}")
    rows_nt = ak.flatten(a[ok])
    rows_mi = ak.flatten(b[ok])
    mi_disp = ((rows_mi.trkNumDTHits + rows_mi.trkNumCSCHits > 12)
               & ((rows_mi.trkNumCSCHits != 0) | (rows_mi.trkNumDTHits > 18))
               & (rows_mi.normChi2 < 2.5) & (rows_mi.ptErr / rows_mi.pt < 1))
    rows_mi = ak.with_field(rows_mi, mi_disp, "displacedID")
    print(f"   {', '.join(MATCH_VARS)} define the row match (tolerance above); float32 identity is stricter")
    cols = column_table("DSA columns of the matched rows (displacedID recomputed from the MiniAOD track)",
                        rows_nt, rows_mi, DSA_INT, DSA_FLT)
    res["dsa"] = {"events": nev, "equal_multiplicity": int(eq.sum()), "rows_nt": int(n_nt.sum()),
                  "rows_mi": int(n_mi.sum()), "rows_in_order_matched": n_ok, "rows_eqmult": nrow,
                  "columns": strip(cols)}
    print(f"   MiniAOD DSA tracks with TrackExtra available: {pct(n_true(dmi.hasExtra), int(n_mi.sum()))}")
    ntot = int(n_nt.sum())
    for c in ["outerEta", "outerPhi"]:
        x = dnt[c]
        print(f"   ntuple DSAMuon_{c}: == -5 {n_true(x == -5)}, non-finite {n_true(~np.isfinite(x))}, of {ntot}")
    checks.add("events with equal DSA multiplicity", eq.all(), f"{int(eq.sum())}/{nev}", n=int(eq.sum()), of=nev)
    n_rows = max(int(n_nt.sum()), int(n_mi.sum()))
    checks.add("DSA rows matching in order", n_ok == n_rows, f"{n_ok}/{n_rows}", n=n_ok, of=n_rows)
    bad = [c for c, d in cols.items() if d["identical"] != d["n"]]
    checks.add(f"DSA columns identical in every matched row ({n_ok} rows)", not bad,
               f"{len(cols) - len(bad)}/{len(cols)} columns" + (f"; not identical: {', '.join(bad)}" if bad else ""),
               n=len(cols) - len(bad), of=len(cols), failing=bad)
    return eq, ok


# ---------------------------------------------------------------- PF muons
def compare_mu(mnt, mmi, res, checks):
    print("\n== PF muons: Muon (ntuple) vs slimmedMuons (MiniAOD)")
    sel = mmi[mmi.nanoSel]
    n_nt, n_all, n_sel = (ak.to_numpy(ak.num(x)) for x in (mnt, mmi, sel))
    print(f"slimmedMuons {n_all.sum()}, of which pass the NanoAOD Muon selection "
          f"(pt > 15 || (pt > 3 && (loose|soft|softMva|highPt|trkHighPt))) {n_sel.sum()}; ntuple Muon rows {n_nt.sum()}")
    eqm = n_nt == n_sel
    print(f"events with n(Muon) == n(selected slimmedMuons) {pct(int(eqm.sum()), len(n_nt))}; "
          f"== n(all slimmedMuons) {pct(int((n_nt == n_all).sum()), len(n_nt))}")
    checks.add("events with equal Muon multiplicity (re-selected slimmedMuons)", eqm.all(),
               f"{int(eqm.sum())}/{len(n_nt)}", n=int(eqm.sum()), of=len(n_nt))
    # diagnostic: matching in any position; the eta and phi tolerance is two to four 12-bit steps
    tol = lambda x: np.maximum(TOL, 2.0 ** -11 * abs(x))  # noqa: E731
    pairs = ak.cartesian([mnt, sel], axis=1, nested=True)
    a, b = pairs["0"], pairs["1"]
    m = ((a.charge == b.charge) & (abs(a.pt - b.pt) <= TOL * b.pt)
         & (abs(a.eta - b.eta) <= tol(b.eta)) & (abs(dphi(a.phi, b.phi)) <= tol(b.phi)))
    nmatch = ak.sum(m, axis=2)
    print(f"diagnostic: ntuple Muon rows with exactly one matching selected slimmedMuon in any position (charge, "
          f"|dpT|/pT(MiniAOD) <= {TOL}, |deta|, |dphi| <= max({TOL}, 2^-11 |value|)): "
          f"{pct(n_true(nmatch == 1), int(n_nt.sum()))}; none {n_true(nmatch == 0)}, several {n_true(nmatch > 1)}")
    # row i against the i-th selected slimmedMuon, in events of equal multiplicity
    rows_nt = ak.flatten(mnt[eqm])
    rows_mi = ak.flatten(sel[eqm])
    cols = column_table("Muon row i vs the i-th selected slimmedMuon, events of equal multiplicity (trkNum*: global "
                        "track if global, else standalone, else tunePMuonBestTrack; outerEta/Phi -5 without "
                        "TrackExtra)", rows_nt, rows_mi, MU_INT, MU_FLT,
                        mini_name=lambda c: MINI_MU_NAME.get(c, c), reduced=("eta", "phi"))
    for c in ["eta", "phi"]:
        print(f"   largest |diff| of {c}: {cols[c]['maxdiff']:.4g} at |{c}(MiniAOD)| = "
              f"{cols[c]['abs_value_at_maxdiff']:.6g}")
    print("   outerEta and outerPhi are not part of the conditions: MiniAOD keeps no TrackExtra for most muons")
    print(f"   ntuple Muon_outerEta == -5: {pct(n_true(rows_nt.outerEta == -5), len(rows_nt))}; "
          f"MiniAOD outerEta == -5 (no TrackExtra in MiniAOD): {pct(n_true(rows_mi.outerEta == -5), len(rows_mi))}")
    has = rows_mi.outerEta != -5
    print(f"   rows where MiniAOD has the TrackExtra: {n_true(has)}; outerEta and outerPhi identical (float32) in "
          f"{n_true(has & cols['outerEta']['same'] & cols['outerPhi']['same'])} of them")
    nrow = len(rows_nt)
    exact = np.logical_and.reduce([cols[c]["same"] for c in MU_INT + ["pt"]])
    reduced = cols["eta"]["same"] & cols["phi"]["same"]
    checks.add(f"Muon rows: charge, pt (float32) and the other {len(MU_INT) - 1} MU_INT columns identical",
               int(exact.sum()) == nrow, f"{int(exact.sum())}/{nrow}", n=int(exact.sum()), of=nrow)
    checks.add(f"Muon rows: eta, phi equal to the {NANO_MU_BITS}-bit reduction of float32(MiniAOD)",
               int(reduced.sum()) == nrow, f"{int(reduced.sum())}/{nrow}", n=int(reduced.sum()), of=nrow)
    res["mu"] = {"rows_nt": int(n_nt.sum()), "slimmed": int(n_all.sum()), "slimmed_sel": int(n_sel.sum()),
                 "events_equal_multiplicity": int(eqm.sum()), "matched_one_any_position": n_true(nmatch == 1),
                 "matched_several_any_position": n_true(nmatch > 1), "rows_compared": nrow,
                 "columns": strip(cols)}
    good_pf_rounding(mnt, mmi, rows_nt, rows_mi, res)


def good_pf_rounding(mnt, mmi, rows_nt, rows_mi, res):
    """Good PF muons counted from the ntuple (eta rounded to 12 mantissa bits) and from MiniAOD."""
    print("-- good PF muons (PF cuts) from the ntuple and from MiniAOD; the ntuple stores eta with 12 mantissa bits")
    res["mu"]["good_pf"] = {}
    for label, cuts in (("without eta-phi veto", PF_CUTS), ("with eta-phi veto", PF_CUTS + [VETO])):
        n_nt = n_true(cut_mask(mnt, "muons", cuts))
        n_mi = n_true(cut_mask(mmi, "muons", cuts))
        g_nt = cut_mask(rows_nt, "muons", cuts)
        g_mi = cut_mask(rows_mi, "muons", cuts)
        cross = (abs(rows_nt.eta) < 2.4) != (abs(rows_mi.eta) < 2.4)
        print(f"   {label}: ntuple {n_nt}, MiniAOD {n_mi}; compared rows good on one side only "
              f"{n_true(g_nt != g_mi)}; compared rows crossing |eta| = 2.4 through the rounding {n_true(cross)} "
              f"(of which good on one side only {n_true(cross & (g_nt != g_mi))})")
        res["mu"]["good_pf"][label] = {"ntuple": n_nt, "mini": n_mi, "one_side": n_true(g_nt != g_mi),
                                       "eta_cross": n_true(cross)}


# ---------------------------------------------------------------- stored cross-cleaning columns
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


def crossclean(dnt, mnt, dmi, eq, ok, dtypes, res):
    print("\n== Stored cross-cleaning columns (ntuple)")
    for b, t in sorted(dtypes.items()):
        print(f"   {b:<28}{t}")
    pre = (dnt.pt > 10) & (abs(dnt.eta) < 2.4) & (dnt.displacedID > 0)
    outside = obj_cut_defs["dsaMuons"][VETO](None, dnt)  # True outside the DSA eta-phi veto region
    row = ak.local_index(mnt)
    print("-- cut 'all' from the stored columns on selected DSA muons (pT > 10, |eta| < 2.4, displaced ID), split by "
          "the DSA eta-phi veto region; 'near' = with a good PF muon (same PF cuts) within dR < 0.4 at the vertex")
    res["xclean"] = {}
    for pf_label, cuts in (("PF cuts without eta-phi veto", PF_CUTS), ("PF cuts with eta-phi veto", PF_CUTS + [VETO])):
        gm = good_matched(dnt, mnt, cuts)
        d = ak.with_field(dnt, gm, "good_matched_muons")
        with np.errstate(divide="ignore", invalid="ignore"):
            keep = obj_cut_defs["dsaMuons"]["all"](None, d)
        good = cut_mask(mnt, "muons", cuts)
        pairs = ak.cartesian({"d": dnt, "m": ak.zip({"eta": mnt.eta, "phi": mnt.phi, "good": good, "row": row})},
                             axis=1, nested=True)
        near_pf = (pairs.m.good & (np.sqrt((pairs.d.eta - pairs.m.eta) ** 2
                                           + dphi(pairs.d.phi, pairs.m.phi) ** 2) < 0.4))
        near = ak.fill_none(ak.any(near_pf, axis=2), False)
        near_low = ak.fill_none(ak.any(near_pf & (pairs.m.row < N_MATCHED_ROWS), axis=2), False)
        only_high = near & ~near_low
        res["xclean"][pf_label] = {}
        for reg_label, reg in (("outside the DSA veto region", outside), ("inside the DSA veto region", ~outside)):
            s = pre & reg
            label = (f"{pf_label}, DSA {reg_label}"
                     + (" (analysis configuration)" if cuts[-1] == VETO and reg is outside else ""))
            c = {"selected": n_true(s), "kept": n_true(s & keep), "near": n_true(s & near),
                 "kept_near": n_true(s & keep & near), "kept_near_only_row5plus": n_true(s & keep & only_high)}
            print(f"   {label}: selected {c['selected']}, kept {c['kept']}, near {c['near']}, kept and near "
                  f"{c['kept_near']}")
            res["xclean"][pf_label][reg_label] = c
        # the producer computes segment matches against Muon rows 0 to 4 only
        many = ak.num(mnt) > N_MATCHED_ROWS
        print(f"   {pf_label}: events with more than {N_MATCHED_ROWS} Muon rows {n_true(many)}, selected DSA muons in "
              f"them {n_true(pre[many])}; selected DSA muons kept whose good PF muons within dR < 0.4 all sit at "
              f"Muon row {N_MATCHED_ROWS} or later: {n_true(pre & keep & only_high)} "
              f"(outside the DSA veto region {n_true(pre & outside & keep & only_high)})")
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


# ---------------------------------------------------------------- what MiniAOD holds for a rebuilt cross-cleaning
def mini_contents(mmi, res):
    print("\n== MiniAOD slimmedMuons of the common events: segment matches and track references")
    m = ak.flatten(mmi)
    seg_cols = ["seg_x", "seg_y", "seg_xErr", "seg_yErr", "seg_dXdZ", "seg_dYdZ"]
    for label, cuts in (("PF cuts without eta-phi veto", PF_CUTS), ("PF cuts with eta-phi veto", PF_CUTS + [VETO])):
        s = m[cut_mask(m, "muons", cuts)]
        n = len(s)
        withseg = (s.nDTChWithSeg + s.nCSCChWithSeg) > 0
        print(f"-- slimmedMuons passing {label}: {n}")
        print(f"   >= 1 DT or CSC chamber match holding a segment match: {pct(n_true(withseg), n)} "
              f"(DT {n_true(s.nDTChWithSeg > 0)}, CSC {n_true(s.nCSCChWithSeg > 0)})")
        for f in ["saNonnull", "saAvail", "glbNonnull", "glbAvail", "innerAvail", "trkExtra", "saExtra", "glbExtra",
                  "innerExtra"]:
            print(f"   {f:<12}{pct(n_true(s[f]), n)}")
        sm = s[withseg]
        finite = np.logical_and.reduce([np.isfinite(ak.to_numpy(sm[c])) for c in seg_cols])
        nozed = ak.to_numpy(sm.seg_hasZed) == 0
        zero_y = np.logical_and.reduce([ak.to_numpy(sm[c]) == 0 for c in ["seg_y", "seg_yErr", "seg_dYdZ"]])
        print(f"   first segment match of those muons: all of x, y, xErr, yErr, dXdZ, dYdZ finite "
              f"{pct(int(finite.sum()), len(sm))}; xErr > 0 {n_true(sm.seg_xErr > 0)}; hasPhi "
              f"{n_true(sm.seg_hasPhi == 1)}; mask != 0 {n_true(sm.seg_mask != 0)}; hasZed false {int(nozed.sum())} "
              f"(of which y, yErr, dYdZ all 0: {int((nozed & zero_y).sum())})")
        res.setdefault("mini", {})[label] = {"n": n, "with_segment_match": n_true(withseg),
                                             "seg_all_finite": int(finite.sum()), "hasZed_false": int(nozed.sum())}
    print(f"-- all slimmedMuons {len(m)}: global {n_true(m.isGlobal)}, standalone {n_true(m.isStandalone)}; "
          f"standalone ref non-null {n_true(m.saNonnull)}, available {n_true(m.saAvail)}; "
          f"global ref non-null {n_true(m.glbNonnull)}, available {n_true(m.glbAvail)}; "
          f"LLPNano track with TrackExtra {n_true(m.trkExtra)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--mini-dir", default=".", help="directory the mini: entries of the configuration are relative to")
    ap.add_argument("--json", help="write the numbers here")
    args = ap.parse_args()
    cfg = yaml.safe_load(open(args.config))
    mini = [os.path.join(args.mini_dir, p) for p in cfg["mini"]]
    print(f"ntuples: {', '.join(os.path.basename(u) for u in cfg['ntuples'])}")
    print(f"MiniAOD dumps: {', '.join(os.path.basename(p) for p in cfg['mini'])}")
    checks = Checks()
    k_nt, dnt, mnt, dtypes = load_ntuples(cfg["ntuples"])
    k_mi, dmi, mmi = load_mini(mini)
    i_nt, i_mi = match_events(k_nt, k_mi, checks)
    res = {"events_ntuple": len(k_nt), "events_mini": len(k_mi), "common": len(i_nt)}
    dnt, mnt, dmi, mmi = dnt[i_nt], mnt[i_nt], dmi[i_mi], mmi[i_mi]
    eq, ok = compare_dsa(dnt, dmi, res, checks)
    compare_mu(mnt, mmi, res, checks)
    crossclean(dnt, mnt, dmi, eq, ok, dtypes, res)
    mini_contents(mmi, res)
    checks.add(f"common events >= {MIN_COMMON}", len(i_nt) >= MIN_COMMON, str(len(i_nt)),
               n=len(i_nt), threshold=MIN_COMMON)

    print("\n== Identity conditions")
    for c in checks.items:
        print(f"{'PASS' if c['pass'] else 'FAIL'}  {c['name']}: {c['value']}")
    identical = all(c["pass"] for c in checks.items)
    res["checks"] = checks.items
    res["result"] = "identical" if identical else "NOT identical"
    if args.json:
        json.dump(res, open(args.json, "w"), indent=1)
    print(f"RESULT: {res['result']}")
    return 0 if identical else 1


if __name__ == "__main__":
    sys.exit(main())
