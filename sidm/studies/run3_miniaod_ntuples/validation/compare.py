#!/usr/bin/env python3
"""Validate the MiniAOD-able DSA muon table (DSAMuonMA, definition G) and PF muon table (MuonMA) on one sample.

usage: python3 compare.py <aod_job_nano.root[,more]> <miniaod_job_nano.root[,more]> [--label=NAME]

The AOD job runs PAT,NANO:@EXO from AOD(SIM) with the central EXO tables and ours side by side; the MiniAOD job runs
NANO:@EXO on the MiniAOD of the same events. For DSA muons with pt > 10 GeV, |eta| < 2.4 and displacedID:

Checks (exit 1 if any fails):
  1. class S: ex_ equals ref_;
  2. ref_ equals the central DSAMuon table (nDTSegments, muonMatch*, outerEta/Phi), all DSA muons;
  3. every column a MiniAOD job can fill (G_*, the auxiliary table except isRef, rb3_*, rb_outer*, ex_*, cls, and the
     MuonMA rebuilt outer values) is equal between the two jobs, and every event of the AOD job is found in the
     MiniAOD job.
Results (printed, not checked):
  a. decision of "all" from G and from rb3 against ref_: overall, per class, generated Lxy (MC), DSA pt, |eta| region;
     muons the reference removes that G keeps, and the reverse;
  b. (MC) truth scoring: P(removed | duplicate), P(kept | distinct) for ref_, G, rb3, overall and per Lxy bin;
  o. outer directions against the central outerEta/outerPhi (AOD job) and the decisions they change;
  e. every Muon_*, DSAMuon_*, PV_*, HLT_* and GenPart_* branch present in both jobs: differing values per branch.
"""
import sys

import awkward as ak
import numpy as np
import uproot

from g_lib import CLASSES, ETA_REGIONS, LXY_EDGES, PT_EDGES, Sample, clopper_pearson, table_2x2

SETS = ["nDTSegments", "nCSCSegments", "nSegments"] + [f"muonMatch{k}{s}" for k in range(1, 6) for s in ("", "idx")]
OUTER = ["outerEta", "outerPhi"]
MINI_COLUMNS = (["cls"] + [f"ex_{c}" for c in SETS + OUTER] + [f"rb3_{c}" for c in SETS] + ["rb_outerEta", "rb_outerPhi"]
                + [f"G_{c}" for c in SETS + OUTER]
                + ["G_nCSCStations", "G_nCSCStationRings", "G_nCSCCeil6", "G_outerSubdet", "G_outerStation"])
AUX_COLUMNS = ["dsaIdx", "muIdx", "rawId", "subdet", "station", "seg", "dx", "dy", "sigX", "sigY", "segXErr", "segYErr",
               "dDXDZ", "dDYDZ", "hasPhi", "hasZed", "mask", "hitStation", "propOk", "shared"]
PF_COLUMNS = ["rbOuterEta", "rbOuterPhi", "gOuterEta", "gOuterPhi", "gOuterSubdet"]
BRANCH_PREFIXES = ("Muon_", "DSAMuon_", "PV_", "HLT_", "GenPart_", "nMuon", "nDSAMuon", "nGenPart")


def edges_label(edges, i, unit):
    lo, hi = edges[i], edges[i + 1]
    return f"{lo:g}-{hi:g} {unit}" if np.isfinite(hi) else f">{lo:g} {unit}"


def rate(k, n):
    lo, hi = clopper_pearson(k, n)
    return f"{k:5d}/{n:5d} = {k / n:6.1%} [{lo:5.1%}, {hi:5.1%}]" if n else f"{k:5d}/{n:5d}"


def event_order(a_events, b_events):
    key = lambda e: list(zip(e.run.to_list(), e.luminosityBlock.to_list(), e.event.to_list()))
    pos = {k: i for i, k in enumerate(key(b_events))}
    return np.array([pos.get(k, -1) for k in key(a_events)])


def count_diff(a, b):
    """Number of differing values between two awkward arrays of the same structure (NaN == NaN); -1 if the
    structures differ."""
    if a.ndim > 1 and not ak.all(ak.num(a) == ak.num(b)):
        return -1
    fa, fb = ak.flatten(a, axis=None).to_numpy(), ak.flatten(b, axis=None).to_numpy()
    if len(fa) != len(fb):
        return -1
    if fa.dtype.kind == "f":
        return int(np.sum((fa != fb) & ~(np.isnan(fa) & np.isnan(fb))))
    return int(np.sum(fa != fb))


def main(aod_path, mini_path, label):
    failures = []
    s = Sample(aod_path)
    sel = s.sel
    print(f"=== {label}: AOD job {aod_path}\n    MiniAOD job {mini_path}")
    print(f"events {len(s.ev)}, DSA muons {s.n}, selected (pt > 10, |eta| < 2.4, displacedID) {int(sel.sum())}")

    # ---- check 1: class S, ex_ against ref_ ----
    is_s = (s.cls == 1)
    nb = sum(int(np.sum(s.col(f"ex_{c}")[is_s] != s.col(f"ref_{c}")[is_s])) for c in SETS + OUTER)
    print(f"\n[check 1] class S ({int(is_s.sum())} DSA muons, all): ex_ != ref_ in {nb} values;"
          f" ex_ filled outside class S: {int(np.sum(s.col('ex_nSegments')[~is_s] >= 0))}")
    if nb:
        failures.append("1")

    # ---- check 2: ref_ against the central table ----
    nc = 0
    for c in ["nDTSegments"] + [f"muonMatch{k}{x}" for k in range(1, 6) for x in ("", "idx")] + OUTER:
        nc += int(np.sum(ak.flatten(s.ev[f"DSAMuon_{c}"]).to_numpy() != s.col(f"ref_{c}")))
    print(f"[check 2] ref_ against the central DSAMuon table (all {s.n} DSA muons): {nc} differing values")
    if nc:
        failures.append("2")

    # ---- check 3: MiniAOD job against AOD job ----
    names_a = set(uproot.open(aod_path.split(",")[0])["Events"].keys())
    names_m = set(uproot.open(mini_path.split(",")[0])["Events"].keys())
    common = sorted(b for b in names_a & names_m if b.startswith(BRANCH_PREFIXES))
    ours = ["DSAMuonMA_*", "DSAMuonMASeg_*", "MuonMA_*", "nDSAMuonMASeg"]
    mi = uproot.concatenate([f"{p}:Events" for p in mini_path.split(",")],
                            filter_name=["run", "luminosityBlock", "event"] + ours + common)
    order = event_order(s.ev, mi)
    n_missing = int(np.sum(order < 0))
    print(f"[check 3] events: AOD job {len(s.ev)}, MiniAOD job {len(mi)}, AOD-job events not found in the MiniAOD job: {n_missing}")
    if n_missing:
        failures.append("3")
    m = mi[order[order >= 0]]
    a = s.ev[order >= 0]
    diffs = {}
    for c in MINI_COLUMNS:
        diffs[f"DSAMuonMA_{c}"] = count_diff(a[f"DSAMuonMA_{c}"], m[f"DSAMuonMA_{c}"])
    for c in AUX_COLUMNS:
        diffs[f"DSAMuonMASeg_{c}"] = count_diff(a[f"DSAMuonMASeg_{c}"], m[f"DSAMuonMASeg_{c}"])
    for c in PF_COLUMNS:
        diffs[f"MuonMA_{c}"] = count_diff(a[f"MuonMA_{c}"], m[f"MuonMA_{c}"])
    bad = {k: v for k, v in diffs.items() if v != 0}
    print(f"          {len(diffs)} columns compared; differing (-1: different structure): {bad if bad else 'none'}")
    print(f"          aux rows: AOD job {int(ak.sum(ak.num(a.DSAMuonMASeg_dx)))}, MiniAOD job {int(ak.sum(ak.num(m.DSAMuonMASeg_dx)))};"
          f" MiniAOD isRef values other than -1: {int(ak.sum(m.DSAMuonMASeg_isRef != -1))}")
    if bad:
        failures.append("3")

    # ---- a. decisions ----
    dec_ref = s.decision_ref()
    dec_g = s.decision_g()
    dec_rb = s.decision_rb3()
    lxy = None
    if s.is_mc:
        gen_idx, lxy = s.gen_match()
        dup = s.duplicate()
    slices = [("all", np.ones(s.n, bool))]
    slices += [(f"class {CLASSES[c]}", s.cls == c) for c in (1, 2, 0)]
    if lxy is not None:
        slices += [("Lxy " + edges_label(LXY_EDGES, i, "cm"), (lxy >= LXY_EDGES[i]) & (lxy < LXY_EDGES[i + 1]))
                   for i in range(len(LXY_EDGES) - 1)]
        slices += [("no gen match", lxy < 0)]
    slices += [("pt " + edges_label(PT_EDGES, i, "GeV"), (s.pt >= PT_EDGES[i]) & (s.pt < PT_EDGES[i + 1]))
               for i in range(len(PT_EDGES) - 1)]
    slices += [(f"|eta| {name} {lo:g}-{hi:g}", (np.abs(s.eta) >= lo) & (np.abs(s.eta) < hi)) for name, lo, hi in ETA_REGIONS]
    print('\n(a) decision of "all" against ref_ (rows ref_, columns G or rb3; pass = DSA muon kept), selected DSA muons')
    for name, dec in (("G", dec_g), ("rb3", dec_rb)):
        print(f"  --- {name} ---")
        for lab, msk in slices:
            mm = sel & msk
            if mm.sum():
                print(f"  {lab:<22s} {table_2x2(dec_ref[mm], dec[mm])}")
    for name, dec in (("G", dec_g), ("rb3", dec_rb)):
        removed = sel & ~dec_ref
        kept = sel & dec_ref
        print(f"  {name}: of {int(removed.sum())} muons the reference removes, {name} keeps {int(np.sum(removed & dec))}"
              f" ({np.sum(removed & dec) / max(removed.sum(), 1):.2%}); of {int(kept.sum())} it keeps, {name} removes"
              f" {int(np.sum(kept & ~dec))} ({np.sum(kept & ~dec) / max(kept.sum(), 1):.2%})")

    # ---- b. truth ----
    if s.is_mc:
        print("\n(b) truth: duplicate = a PF muon passing the PF object cuts matched (dR < 0.3, charge) to the same"
              " generated muon as the DSA muon; 68% Clopper-Pearson intervals")
        tslices = [("all", np.ones(s.n, bool))] + [("Lxy " + edges_label(LXY_EDGES, i, "cm"),
                                                    (lxy >= LXY_EDGES[i]) & (lxy < LXY_EDGES[i + 1]))
                                                   for i in range(len(LXY_EDGES) - 1)]
        print(f"  selected DSA muons: duplicate {int(np.sum(sel & (dup == 1)))}, distinct {int(np.sum(sel & (dup == 0)))},"
              f" no generated match {int(np.sum(sel & (dup < 0)))}")
        for lab, msk in tslices:
            d = sel & msk & (dup == 1)
            n = sel & msk & (dup == 0)
            if not (d.sum() or n.sum()):
                continue
            print(f"  {lab}")
            for name, dec in (("ref_", dec_ref), ("G", dec_g), ("rb3", dec_rb)):
                print(f"    {name:5s} P(removed | duplicate) {rate(int(np.sum(d & ~dec)), int(d.sum()))}"
                      f"   P(kept | distinct) {rate(int(np.sum(n & dec)), int(n.sum()))}")

    # ---- o. outer directions ----
    print("\n(o) outer directions against the central outerEta/outerPhi (AOD job)")
    ok = s.col("ref_outerEta") > -900
    eta, phi = s.col("G_outerEta"), s.col("G_outerPhi")
    mm = sel & ok & (eta > -900)
    de = eta[mm] - s.col("ref_outerEta")[mm]
    dp = (phi[mm] - s.col("ref_outerPhi")[mm] + np.pi) % (2 * np.pi) - np.pi
    print(f"  DSA, selected: N={int(mm.sum())} (no rebuilt direction: {int(np.sum(sel & ok & (eta <= -900)))});"
          f" |deta| q50/q90/q99 {np.quantile(abs(de), [0.5, 0.9, 0.99]).round(4).tolist()};"
          f" |dphi| q50/q90/q99 {np.quantile(abs(dp), [0.5, 0.9, 0.99]).round(4).tolist()}")
    ce, cp = ak.flatten(s.ev.Muon_outerEta).to_numpy(), ak.flatten(s.ev.Muon_outerPhi).to_numpy()
    ge, gp = ak.flatten(s.ev.MuonMA_gOuterEta).to_numpy(), ak.flatten(s.ev.MuonMA_gOuterPhi).to_numpy()
    gsub = ak.flatten(s.ev.MuonMA_gOuterSubdet).to_numpy()
    good = ak.flatten(s.ev.Muon_looseId & (s.ev.Muon_pt > 5) & (abs(s.ev.Muon_eta) < 2.4)
                      & ((s.ev.Muon_trkNumDTHits + s.ev.Muon_trkNumCSCHits) > 3)).to_numpy()
    for lab, mm in (("PF muons passing the PF object cuts", good), ("PF muons, tracker-layer outer surface", gsub >= 10),
                    ("PF muons, muon-station outer surface", (gsub > 0) & (gsub < 10))):
        mm = mm & (ce != -5) & (ge != -5)
        if mm.sum():
            de = ge[mm] - ce[mm]
            dp = (gp[mm] - cp[mm] + np.pi) % (2 * np.pi) - np.pi
            print(f"  {lab}: N={int(mm.sum())}; |deta| q50/q90/q99 {np.quantile(abs(de), [0.5, 0.9, 0.99]).round(4).tolist()};"
                  f" |dphi| q50/q90/q99 {np.quantile(abs(dp), [0.5, 0.9, 0.99]).round(4).tolist()}")
    print(f"  PF muons with a central outer value but no rebuilt direction: {int(np.sum((ce != -5) & (ge == -5)))};"
          f" rebuilt but no central: {int(np.sum((ce == -5) & (ge != -5)))} (of {len(ce)})")
    dec_ref_gouter = s.decision(s.counts_from_columns("ref_"), s.col("ref_nSegments"),
                                (s.col("G_outerEta"), s.col("G_outerPhi")), (s.ev.MuonMA_gOuterEta, s.ev.MuonMA_gOuterPhi))
    print(f"  ref_ segments with the rebuilt directions: decisions changed {int(np.sum(sel & (dec_ref_gouter != dec_ref)))}"
          f" of {int(sel.sum())}")
    dec_g_refouter = s.decision(s.counts_from_columns("G_"), s.col("G_nSegments"),
                                (s.col("ref_outerEta"), s.col("ref_outerPhi")), (s.ev.Muon_outerEta, s.ev.Muon_outerPhi))
    print(f"  G segments with the central directions instead: decisions changed {int(np.sum(sel & (dec_g_refouter != dec_g)))};"
          f" G against ref_ then: {table_2x2(dec_ref[sel], dec_g_refouter[sel])}")

    # ---- e. branches of both jobs ----
    print("\n(e) branches present in both jobs (Muon_*, DSAMuon_*, PV_*, HLT_*, GenPart_*): differing values")
    ea = uproot.concatenate([f"{p}:Events" for p in aod_path.split(",")], filter_name=common)[order >= 0]
    differing = [(b, count_diff(ea[b], m[b])) for b in common]
    differing = [(b, nd) for b, nd in differing if nd]
    only_a = sorted(b for b in names_a - names_m if b.startswith(BRANCH_PREFIXES))
    only_m = sorted(b for b in names_m - names_a if b.startswith(BRANCH_PREFIXES))
    print(f"  {len(common)} branches in both; {len(differing)} differ (-1: different structure):")
    for b, nd in differing:
        print(f"    {b}: {nd}")
    print(f"  only in the AOD job: {len(only_a)} {only_a[:30]}{' ...' if len(only_a) > 30 else ''}")
    print(f"  only in the MiniAOD job: {len(only_m)} {only_m[:30]}{' ...' if len(only_m) > 30 else ''}")

    print(f"\nRESULT {label}: " + ("checks failed: " + ", ".join(sorted(set(failures))) if failures else "checks 1, 2, 3 pass"))
    return 1 if failures else 0


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    label = next((x.split("=", 1)[1] for x in sys.argv[1:] if x.startswith("--label=")), "sample")
    if len(args) != 2:
        sys.exit(__doc__)
    sys.exit(main(args[0], args[1], label))
