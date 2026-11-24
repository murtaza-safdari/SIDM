#!/usr/bin/env python3
"""Validate the MiniAOD-able DSA muon table (DSAMuonMA) and PF muon table (MuonMA) against the AOD-based quantities.

usage: python3 compare.py <aod_job_nano.root> <miniaod_job_nano.root>

The AOD job runs PAT,NANO:@EXO from AODSIM with the central EXO tables and DSAMuonMA/MuonMA side by side; the MiniAOD
job runs NANO:@EXO on MiniAODSIM made from the same AODSIM. For DSA muons with pt > 10 GeV, |eta| < 2.4 and
displacedID it prints
  a. the fractions of the classes S, T, N, overall and in bins of generated Lxy and of DSA pt;
  b. class S: ex_ against ref_, column by column;
  c. ref_ against the central DSAMuon table (nDTSegments, muonMatch*);
  d. the decision of the cross-cleaning cut "all" (sidm/definitions/cuts.py) from ref_ and from each rebuilt variant;
  e. the ex_ and rebuilt columns of the MiniAOD job against those of the AOD job, event by event.
Exits 1 if b, c or e show differences.
"""
import sys

import awkward as ak
import numpy as np
import uproot

LXY_EDGES = [0, 1, 10, 30, 60, 110, 300, np.inf]
PT_EDGES = [10, 20, 30, 50, 100, np.inf]
CLASSES = {1: "S", 2: "T", 0: "N"}
SETS = ["nDTSegments", "nCSCSegments", "nSegments"] + [f"muonMatch{k}{s}" for k in range(1, 6) for s in ("", "idx")]
OUTER = ["outerEta", "outerPhi"]
VARIANTS = ["rb1", "rb2", "rb3"]


def load(path):
    tree = uproot.open(path)["Events"]
    names = ["run", "luminosityBlock", "event", "nDSAMuon"]
    patterns = ["DSAMuon_*", "DSAMuonMA_*", "Muon_*", "MuonMA_*", "GenPart_*"]
    return tree.arrays(filter_name=names + patterns)


def edges_label(edges, i, unit):
    lo, hi = edges[i], edges[i + 1]
    return f"{lo:g}-{hi:g} {unit}" if np.isfinite(hi) else f">{lo:g} {unit}"


def dsa_selection(ev):
    return (ev.DSAMuon_pt > 10) & (abs(ev.DSAMuon_eta) < 2.4) & (ev.DSAMuon_displacedID > 0)


def gen_lxy(ev):
    """Lxy (cm) of the dark-photon decay matched to each DSA muon (dR < 0.3 to a muon from a pdgId-32 decay); -1 if none."""
    pdg, mom = ev.GenPart_pdgId, ev.GenPart_genPartIdxMother
    safe_mom = ak.where(mom >= 0, mom, 0)
    mom_pdg = ak.where(mom >= 0, pdg[safe_mom], 0)
    is_mu = (abs(pdg) == 13) & (mom_pdg == 32)
    mu_eta, mu_phi = ev.GenPart_eta[is_mu], ev.GenPart_phi[is_mu]
    lxy = np.hypot(ev.GenPart_vx[is_mu] - ev.GenPart_vx[safe_mom][is_mu],
                   ev.GenPart_vy[is_mu] - ev.GenPart_vy[safe_mom][is_mu])
    pairs = ak.cartesian({"d": ak.zip({"eta": ev.DSAMuon_eta, "phi": ev.DSAMuon_phi}),
                          "g": ak.zip({"eta": mu_eta, "phi": mu_phi, "lxy": lxy})}, nested=True)
    dphi = (pairs.d.phi - pairs.g.phi + np.pi) % (2 * np.pi) - np.pi
    dr = np.hypot(pairs.d.eta - pairs.g.eta, dphi)
    best = ak.argmin(dr, axis=2, keepdims=True)
    best_dr = ak.fill_none(ak.firsts(dr[best], axis=2), np.inf)
    best_lxy = ak.fill_none(ak.firsts(pairs.g.lxy[best], axis=2), -1)
    return ak.where(best_dr < 0.3, best_lxy, -1)


def delta_phi(a, b):
    return (a - b + np.pi) % (2 * np.pi) - np.pi


def cut_all(ev, prefix, dsa_outer, pf_outer):
    """Decision of the cut "all" for every DSA muon, from the segment columns <prefix>* of DSAMuonMA.

    dsa_outer, pf_outer: (eta, phi) jagged arrays for the DSA muons and the PF muons. Matched PF muons are those with a
    valid index among muonMatch1..5idx that pass looseID, pt > 5, |eta| < 2.4 and DT+CSC hits > 3.
    """
    nseg = ev[f"DSAMuonMA_{prefix}nSegments"]
    good_mu = (ev.Muon_looseId & (ev.Muon_pt > 5) & (abs(ev.Muon_eta) < 2.4)
               & ((ev.Muon_trkNumDTHits + ev.Muon_trkNumCSCHits) > 3))
    # pad to one PF muon per event so that indexing with a masked index never runs out of range
    good_pad = ak.fill_none(ak.pad_none(good_mu, 1), False)
    eta_pad = ak.fill_none(ak.pad_none(pf_outer[0], 1), -5)
    phi_pad = ak.fill_none(ak.pad_none(pf_outer[1], 1), -5)
    ok_all = ak.ones_like(nseg, dtype=bool)
    with np.errstate(divide="ignore", invalid="ignore"):
        for k in range(1, 6):
            n = ev[f"DSAMuonMA_{prefix}muonMatch{k}"]
            idx = ak.values_astype(ev[f"DSAMuonMA_{prefix}muonMatch{k}idx"], np.int64)
            valid = idx >= 0
            safe = ak.where(valid, idx, 0)
            pf_good, pf_eta, pf_phi = good_pad[safe], eta_pad[safe], phi_pad[safe]
            missing = ((dsa_outer[0] == -5) & (dsa_outer[1] == -5)) | ((pf_eta == -5) & (pf_phi == -5))
            dr = ak.where(missing, np.inf, np.hypot(dsa_outer[0] - pf_eta, delta_phi(dsa_outer[1], pf_phi)))
            frac = n / nseg
            ok = (n < 1) | (((dr > 0.1) | (frac < 0.34)) & (frac < 1))
            ok_all = ok_all & ak.where(valid & pf_good, ok, True)
    return ok_all


def outer_flips(ev, sel, prefix, outer_a, outer_b):
    """Matched good PF muons (from <prefix> columns) for which the outer dR decides the cut (0.34 <= shared fraction < 1),
    and how many of them change side of dR = 0.1 between the outer positions a and b."""
    nseg = ev[f"DSAMuonMA_{prefix}nSegments"]
    good_mu = (ev.Muon_looseId & (ev.Muon_pt > 5) & (abs(ev.Muon_eta) < 2.4)
               & ((ev.Muon_trkNumDTHits + ev.Muon_trkNumCSCHits) > 3))
    good_pad = ak.fill_none(ak.pad_none(good_mu, 1), False)
    n_rel = n_flip = 0
    with np.errstate(divide="ignore", invalid="ignore"):
        for k in range(1, 6):
            n = ev[f"DSAMuonMA_{prefix}muonMatch{k}"]
            idx = ak.values_astype(ev[f"DSAMuonMA_{prefix}muonMatch{k}idx"], np.int64)
            valid = idx >= 0
            safe = ak.where(valid, idx, 0)
            frac = n / nseg
            rel = (valid & good_pad[safe] & (n >= 1) & (frac >= 0.34) & (frac < 1))[sel]
            sides = []
            for (d_eta, d_phi), (p_eta, p_phi) in (outer_a, outer_b):
                pe = ak.fill_none(ak.pad_none(p_eta, 1), -5)[safe]
                pp = ak.fill_none(ak.pad_none(p_phi, 1), -5)[safe]
                missing = ((d_eta == -5) & (d_phi == -5)) | ((pe == -5) & (pp == -5))
                sides.append(ak.where(missing, True, np.hypot(d_eta - pe, delta_phi(d_phi, pp)) > 0.1)[sel])
            n_rel += int(ak.sum(rel))
            n_flip += int(ak.sum(rel & (sides[0] != sides[1])))
    return n_rel, n_flip


def table_2x2(ref, alt):
    pp = int(np.sum(ref & alt)); pf = int(np.sum(ref & ~alt)); fp = int(np.sum(~ref & alt)); ff = int(np.sum(~ref & ~alt))
    n = pp + pf + fp + ff
    agree = (pp + ff) / n if n else float("nan")
    return f"N={n:5d}  pass/pass={pp:5d}  pass/fail={pf:4d}  fail/pass={fp:4d}  fail/fail={ff:4d}  agree={agree:7.2%}"


def main(aod_path, mini_path):
    failures = []
    ev = load(aod_path)
    sel = dsa_selection(ev)
    cls = ak.flatten(ev.DSAMuonMA_cls[sel]).to_numpy()
    lxy = ak.flatten(gen_lxy(ev)[sel]).to_numpy()
    pt = ak.flatten(ev.DSAMuon_pt[sel]).to_numpy()
    print(f"AOD job: {len(ev)} events, {ak.sum(ak.num(ev.DSAMuon_pt))} DSA muons, {len(cls)} pass pt > 10, |eta| < 2.4, displacedID")

    # ---- link of the DSA tracks to the displaced PAT muons ----
    ncand = ak.flatten(ev.DSAMuonMA_dispMuNCand[sel]).to_numpy()
    link = ak.flatten(ev.DSAMuonMA_dispMuIdx[sel]).to_numpy()
    link_ref = ak.flatten(ev.DSAMuonMA_dispMuIdxRef[sel]).to_numpy()
    print("\nLink (kinematic: identical pt, eta, phi, charge, chi2, ndof of the embedded standalone track)")
    print(f"  no displaced PAT muon: {np.sum(ncand == 0)}   one: {np.sum(ncand == 1)}   several: {np.sum(ncand > 1)}")
    print(f"  kinematic link != reference link (AOD): {np.sum(link != link_ref)}   reference unavailable: {np.sum(link_ref == -2)}")
    all_ncand = ak.flatten(ev.DSAMuonMA_dispMuNCand).to_numpy()
    all_diff = int(ak.sum(ev.DSAMuonMA_dispMuIdx != ev.DSAMuonMA_dispMuIdxRef))
    print(f"  all {len(all_ncand)} DSA muons: no displaced PAT muon {np.sum(all_ncand == 0)}, several {np.sum(all_ncand > 1)},"
          f" kinematic link != reference link {all_diff}")

    # ---- a. class fractions ----
    print("\n(a) class fractions")

    def fractions(mask, label):
        n = int(np.sum(mask))
        parts = "  ".join(f"{CLASSES[c]}={np.sum(cls[mask] == c) / n:6.1%} ({np.sum(cls[mask] == c):4d})" if n else f"{CLASSES[c]}=  -" for c in (1, 2, 0))
        print(f"  {label:<16s} N={n:5d}  {parts}")

    fractions(np.ones_like(cls, dtype=bool), "all")
    for i in range(len(LXY_EDGES) - 1):
        fractions((lxy >= LXY_EDGES[i]) & (lxy < LXY_EDGES[i + 1]), "Lxy " + edges_label(LXY_EDGES, i, "cm"))
    fractions(lxy < 0, "no gen match")
    for i in range(len(PT_EDGES) - 1):
        fractions((pt >= PT_EDGES[i]) & (pt < PT_EDGES[i + 1]), "pt " + edges_label(PT_EDGES, i, "GeV"))

    # ---- b. class S: ex_ against ref_ ----
    print("\n(b) class S: ex_ against ref_ (count of differing values)")
    is_s = cls == 1
    nb = 0
    for col in SETS + OUTER:
        ex = ak.flatten(ev[f"DSAMuonMA_ex_{col}"][sel]).to_numpy()[is_s]
        ref = ak.flatten(ev[f"DSAMuonMA_ref_{col}"][sel]).to_numpy()[is_s]
        nd = int(np.sum(ex != ref))
        nb += nd
        print(f"  {col:<16s} {nd}")
    print(f"  total over {int(np.sum(is_s))} class-S muons: {nb}")
    nonS_ex = ak.flatten(ev.DSAMuonMA_ex_nSegments[sel]).to_numpy()[~is_s]
    print(f"  ex_ filled outside class S: {int(np.sum(nonS_ex >= 0))}")
    if nb:
        failures.append("b")

    # ---- c. ref_ against the central table ----
    print("\n(c) ref_ against the central DSAMuon table, all DSA muons (count of differing values)")
    nc = 0
    for col in ["nDTSegments"] + [f"muonMatch{k}{s}" for k in range(1, 6) for s in ("", "idx")] + OUTER:
        cen = ak.flatten(ev[f"DSAMuon_{col}"]).to_numpy()
        ref = ak.flatten(ev[f"DSAMuonMA_ref_{col}"]).to_numpy()
        nd = int(np.sum(cen != ref))
        nc += nd
        print(f"  {col:<16s} {nd}")
    print(f"  total: {nc}")
    cen_csc = ak.flatten(ev.DSAMuon_nCSCSegments).to_numpy()
    ref_csc = ak.flatten(ev.DSAMuonMA_ref_nCSCSegments).to_numpy()
    print(f"  (info) central nCSCSegments != ref_nCSCSegments: {int(np.sum(cen_csc != ref_csc))} of {len(ref_csc)}"
          f" (central nCSCSegments == central nDTSegments: {int(np.sum(cen_csc == ak.flatten(ev.DSAMuon_nDTSegments).to_numpy()))})")
    if nc:
        failures.append("c")

    # ---- d. decision of the cut "all" ----
    print('\n(d) decision of the cut "all": ref_ (rows) against rebuilt (columns), pass = DSA muon kept')
    ref_outer = (ev.DSAMuonMA_ref_outerEta, ev.DSAMuonMA_ref_outerPhi)
    rb_outer = (ev.DSAMuonMA_rb_outerEta, ev.DSAMuonMA_rb_outerPhi)
    pf_ref_outer = (ev.Muon_outerEta, ev.Muon_outerPhi)
    pf_rb_outer = (ev.MuonMA_rbOuterEta, ev.MuonMA_rbOuterPhi)
    dec_ref = ak.flatten(cut_all(ev, "ref_", ref_outer, pf_ref_outer)[sel]).to_numpy()
    print("  slices: overall, per Lxy bin, per class. Rebuilt columns: rbN_ segments with the rebuilt DSA and PF outer positions")
    print("  (seg-only: rbN_ segments with the AOD outer positions, to separate the two effects)")
    slices = [("all", np.ones_like(cls, dtype=bool))]
    slices += [("Lxy " + edges_label(LXY_EDGES, i, "cm"), (lxy >= LXY_EDGES[i]) & (lxy < LXY_EDGES[i + 1])) for i in range(len(LXY_EDGES) - 1)]
    slices += [("no gen match", lxy < 0)]
    slices += [(f"class {CLASSES[c]}", cls == c) for c in (1, 2, 0)]
    for v in VARIANTS:
        dec = ak.flatten(cut_all(ev, f"{v}_", rb_outer, pf_rb_outer)[sel]).to_numpy()
        dec_seg = ak.flatten(cut_all(ev, f"{v}_", ref_outer, pf_ref_outer)[sel]).to_numpy()
        print(f"  --- {v} ---")
        for label, m in slices:
            print(f"  {label:<16s} {table_2x2(dec_ref[m], dec[m])}")
        print(f"  {'seg-only, all':<16s} {table_2x2(dec_ref, dec_seg)}")
        print(f"  {'':<16s} DSA muons whose decision the rebuilt outer positions change (seg-only against rebuilt): {int(np.sum(dec != dec_seg))}")
    print("  (info) agreement of the rebuilt segment columns with ref_, selected DSA muons:")
    for v in VARIANTS:
        parts = []
        for c in (1, 2):
            m = cls == c
            same_n = np.mean(ak.flatten(ev[f"DSAMuonMA_{v}_nSegments"][sel]).to_numpy()[m] == ak.flatten(ev.DSAMuonMA_ref_nSegments[sel]).to_numpy()[m])
            same_m = np.mean(ak.flatten(ev[f"DSAMuonMA_{v}_muonMatch1"][sel]).to_numpy()[m] == ak.flatten(ev.DSAMuonMA_ref_muonMatch1[sel]).to_numpy()[m])
            parts.append(f"class {CLASSES[c]}: nSegments {same_n:6.1%}, muonMatch1 {same_m:6.1%}")
        print(f"    {v}: " + ";  ".join(parts))
    n_rel, n_flip = outer_flips(ev, sel, "ref_", (ref_outer, pf_ref_outer), (rb_outer, pf_rb_outer))
    print(f"  (info) matched good PF muons for which the outer dR decides (0.34 <= shared/nSegments < 1, ref_): {n_rel};"
          f" side of dR = 0.1 changed by the rebuilt outer positions: {n_flip}")
    dec_ref_rbouter = ak.flatten(cut_all(ev, "ref_", rb_outer, pf_rb_outer)[sel]).to_numpy()
    print(f"  (info) ref_ segments with the rebuilt outer positions against ref_: {table_2x2(dec_ref, dec_ref_rbouter)}")
    dec_central = ak.flatten(cut_all(ev, "", (ev.DSAMuonMA_outerEta, ev.DSAMuonMA_outerPhi), pf_ref_outer)[sel]).to_numpy()
    print(f"  (info) central algorithm (nSegments = 2 x nDTSegments) against ref_: {table_2x2(dec_ref, dec_central)}")

    # outer positions: rebuilt position against the central direction
    m = (ak.flatten(ev.DSAMuonMA_rb_outerEta[sel]).to_numpy() > -900)
    deta = (ak.flatten(ev.DSAMuonMA_rb_outerEta[sel]).to_numpy() - ak.flatten(ev.DSAMuonMA_ref_outerEta[sel]).to_numpy())[m]
    dpos = (ak.flatten(ev.DSAMuonMA_ref_outerPosEta[sel]).to_numpy() - ak.flatten(ev.DSAMuonMA_ref_outerEta[sel]).to_numpy())[m]
    print(f"  (info) DSA |rb_outerEta - ref_outerEta|: median {np.median(abs(deta)):.4f}, 90% {np.quantile(abs(deta), 0.9):.4f};"
          f" |outer hit position eta - ref_outerEta|: median {np.median(abs(dpos)):.4f}, 90% {np.quantile(abs(dpos), 0.9):.4f}")
    pfm = ak.flatten((ev.Muon_outerEta != -5) & (ev.MuonMA_rbOuterEta != -5)).to_numpy()
    pfd = ak.flatten(ev.MuonMA_rbOuterEta - ev.Muon_outerEta).to_numpy()[pfm]
    print(f"  (info) PF |rbOuterEta - outerEta| ({len(pfd)} muons with both): median {np.median(abs(pfd)):.4f}, 90% {np.quantile(abs(pfd), 0.9):.4f}")

    # ---- e. MiniAOD job against AOD job ----
    print("\n(e) MiniAOD job against AOD job, events matched by (run, lumi, event)")
    mi = load(mini_path)
    key = lambda e: list(zip(e.run.to_list(), e.luminosityBlock.to_list(), e.event.to_list()))
    pos = {k: i for i, k in enumerate(key(mi))}
    order = np.array([pos.get(k, -1) for k in key(ev)])
    print(f"  events: AOD {len(ev)}, MiniAOD {len(mi)}, matched {int(np.sum(order >= 0))}")
    if np.any(order < 0):
        failures.append("e")
    mi = mi[order[order >= 0]]
    ea = ev[order >= 0]
    ne = 0
    same_tracks = ak.all(ak.flatten(ea.DSAMuon_pt) == ak.flatten(mi.DSAMuon_pt)) if ak.all(ak.num(ea.DSAMuon_pt) == ak.num(mi.DSAMuon_pt)) else False
    print(f"  same DSA tracks in the same order: {bool(same_tracks)}")
    if not same_tracks:
        failures.append("e")
    else:
        cols = ["cls"] + [f"ex_{c}" for c in SETS + OUTER] + [f"{v}_{c}" for v in VARIANTS for c in SETS] + ["rb_outerEta", "rb_outerPhi"]
        for scope, mask_a in (("all DSA", None), ("selected", sel[order >= 0])):
            tot = 0
            lines = []
            for c in cols:
                a = ea[f"DSAMuonMA_{c}"]
                b = mi[f"DSAMuonMA_{c}"]
                if mask_a is not None:
                    a, b = a[mask_a], b[mask_a]
                nd = int(np.sum(ak.flatten(a).to_numpy() != ak.flatten(b).to_numpy()))
                tot += nd
                if nd:
                    lines.append(f"{c}={nd}")
            print(f"  {scope}: differing values {tot}" + (f"  ({', '.join(lines)})" if lines else ""))
            if scope == "all DSA":
                ne = tot
        same_mu = ak.all(ak.num(ea.Muon_pt) == ak.num(mi.Muon_pt)) and ak.all(ak.flatten(ea.Muon_pt) == ak.flatten(mi.Muon_pt))
        print(f"  same PF muons in the same order: {bool(same_mu)}")
        if same_mu:
            for c in ("rbOuterEta", "rbOuterPhi"):
                nd = int(np.sum(ak.flatten(ea[f"MuonMA_{c}"]).to_numpy() != ak.flatten(mi[f"MuonMA_{c}"]).to_numpy()))
                ne += nd
                print(f"  MuonMA_{c}: differing values {nd}")
        else:
            failures.append("e")
        print(f"  MiniAOD job: ref_ filled for {int(ak.sum(mi.DSAMuonMA_ref_nSegments >= 0))} DSA muons;"
              f" central DSAMuon_nDTSegments non-zero for {int(ak.sum(mi.DSAMuon_nDTSegments != 0))};"
              f" central Muon_outerEta != -5 for {int(ak.sum(mi.Muon_outerEta != -5))} of {int(ak.sum(ak.num(mi.Muon_pt)))}")
    if ne:
        failures.append("e")

    print("\nRESULT: " + ("differences in " + ", ".join(sorted(set(failures))) if failures else "b, c, e without differences"))
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
