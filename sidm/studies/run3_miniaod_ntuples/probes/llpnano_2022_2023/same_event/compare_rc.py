#!/usr/bin/env python3
"""Same-event identity of private LLPNanoAOD data and central 22Sep2023 MiniAOD, and what MiniAOD offers a rebuild.

Usage (SIDM notebook venv):
  compare_rc.py --pair NAME --mini mini/NAME.npz --ref ref/ref_NAME.parquet --json OUT.json --discord OUT.txt NANO...
  compare_rc.py ... --selftest      # positive control: perturb the MiniAOD side, every assertion must fail
Adapted from sidm/studies/run3_miniaod_ntuples/y2018/compare_2018.py, with the
review's defects addressed: every identity claim is an assertion that can fail and sets a non-zero exit code;
PF-muon eta and phi are compared with a tolerance for the NanoAOD 12-bit mantissa, and cut decisions that differ
only because a value sits within that tolerance of a threshold are counted separately (threshold crossers);
placeholders are counted for the values that occur; per-muon results are 2 x 2 tables.

Assertions (all over the events common to both inputs, matched on run, lumi, event):
  A1  >= 20000 common events
  A2  the two event sets are equal (no event only in one input)
  A3  equal DSA multiplicity in every event
  A4  DSA rows equal in collection order: charge, |dpT|/pT <= 1e-4, |deta|, |dphi| <= 1e-4
  A5  DSA hit counts equal (DT, CSC, all valid muon hits, stations), and trkNumHits = DT + CSC + RPC + GEM (MiniAOD)
  A6  displacedID recomputed from the MiniAOD track equals the stored one
  A7  number of Muon rows = number of slimmedMuons passing the NanoAOD finalMuons cut, in every event
  A8  Muon row k = k-th selected slimmedMuon: charge, |dpT|/pT <= 1e-4, |deta|, |dphi| <= max(1e-4, 2^-11 |x|)
  A9  looseId, mediumId, tightId, softId, isGlobal, isTracker, isStandalone, isPFcand equal
  A10 Muon trkNumDTHits, trkNumCSCHits equal
  A11 good-PF-muon decision (with and without eta-phi_veto) from stored vs MiniAOD values differs only for threshold
      crossers
  A12 DSA selection decision (pT > 10, |eta| < 2.4, displaced ID) differs only for threshold crossers
Exit code: number of failed assertions (0 = all hold). With --selftest: 0 when every perturbation makes its assertion
fail and the unperturbed inputs pass, else 1.
"""
import argparse
import copy
import json
import sys

import awkward as ak
import numpy as np
import pandas as pd
import uproot

MIN_COMMON = 20000
TOL = 1e-4
MANT = 2.0 ** -11  # NanoAOD Muon eta/phi: 12 mantissa bits -> relative rounding error <= 2^-13; generous 2^-11

DSA_NT = ["pt", "eta", "phi", "charge", "ptErr", "normChi2", "chi2", "ndof", "dxy", "dz", "trkNumPlanes",
          "trkNumHits", "trkNumDTHits", "trkNumCSCHits", "displacedID"]
MU_NT = ["pt", "eta", "phi", "charge", "looseId", "mediumId", "tightId", "softId", "isGlobal", "isTracker",
         "isStandalone", "isPFcand", "trkNumDTHits", "trkNumCSCHits", "trkNumPlanes", "trkNumHits", "outerEta",
         "outerPhi"]
MU_BITS = {"looseId": "bit_CutBasedIdLoose", "mediumId": "bit_CutBasedIdMedium", "tightId": "bit_CutBasedIdTight",
           "softId": "bit_SoftCutBasedId", "isGlobal": "isGlobal", "isTracker": "isTracker",
           "isStandalone": "isStandalone", "isPFcand": "isPF"}


def dphi(a, b):
    return (a - b + np.pi) % (2 * np.pi) - np.pi


def pct(n, d):
    return f"{n}/{d} ({100.0 * n / d:.4f}%)" if d else f"{n}/0"


# ------------------------------------------------------------------ inputs
def load_nano(files):
    br = ["run", "luminosityBlock", "event"] + [f"DSAMuon_{c}" for c in DSA_NT] + [f"Muon_{c}" for c in MU_NT]
    a = ak.concatenate([uproot.open(f)["Events"].arrays(br) for f in files])
    keys = np.stack([ak.to_numpy(a[k]).astype(np.int64) for k in ("run", "luminosityBlock", "event")], axis=1)
    dsa = ak.zip({c: a[f"DSAMuon_{c}"] for c in DSA_NT})
    mu = ak.zip({c: a[f"Muon_{c}"] for c in MU_NT})
    return keys, dsa, mu


def load_mini_flat(path):
    d = np.load(path, allow_pickle=False)
    flat = {k: d[k] for k in d.files}
    return flat


def build_mini(flat):
    ev = {k[3:]: v for k, v in flat.items() if k.startswith("ev_")}
    out = {}
    for pre, cnt in (("dsa_", "ndsa"), ("mu_", "nmu"), ("sdm_", "nsdm")):
        cols = {k[len(pre):]: v for k, v in flat.items() if k.startswith(pre)}
        if cols:
            out[pre[:-1]] = ak.unflatten(ak.zip(cols), ev[cnt])
        else:  # no row in any event
            out[pre[:-1]] = ak.unflatten(ak.zip({"pt": np.zeros(0)}), ev[cnt])
    keys = np.stack([ev["run"], ev["lumi"], ev["event"]], axis=1)
    return keys, out["dsa"], out["mu"], out["sdm"], ev


def match_events(k_nt, k_mi):
    i_nt = {tuple(r): i for i, r in enumerate(k_nt.tolist())}
    i_mi = {tuple(r): i for i, r in enumerate(k_mi.tolist())}
    common = sorted(set(i_nt) & set(i_mi))
    only_nt = sorted(set(i_nt) - set(i_mi))
    only_mi = sorted(set(i_mi) - set(i_nt))
    return (np.array([i_nt[c] for c in common], dtype=np.int64), np.array([i_mi[c] for c in common], dtype=np.int64),
            only_nt, only_mi, len(i_nt) != len(k_nt), len(i_mi) != len(k_mi))


# ------------------------------------------------------------------ cut definitions (copied in ref_build.py)
def pf_good(m, veto, looseid="looseId", nsel=None):
    ok = m[looseid] & (m.pt > 5) & (abs(m.eta) < 2.4) & ((m.trkNumDTHits + m.trkNumCSCHits) > 3)
    if veto:
        ok = ok & ~((m.eta <= 1.4) & (m.eta >= -0.1) & (m.phi >= 0.4) & (m.phi <= 0.8))
    return ok


def near_threshold_pf(a, b):
    """a (stored) and b (MiniAOD) values straddle a threshold of the PF cuts within the rounding tolerance."""
    tol_eta = np.maximum(TOL, MANT * abs(b.eta))
    tol_phi = np.maximum(TOL, MANT * abs(b.phi))
    tol_pt = TOL * b.pt
    c = (abs(abs(b.eta) - 2.4) <= tol_eta) | (abs(b.eta - 1.4) <= tol_eta) | (abs(b.eta + 0.1) <= tol_eta)
    c = c | (abs(b.phi - 0.4) <= tol_phi) | (abs(b.phi - 0.8) <= tol_phi) | (abs(b.pt - 5) <= tol_pt)
    return c


def displaced_id(t):
    # LLPNanoAOD DSAMuonTableProducer displacedID, as reproduced in y2018/compare_2018.py (compare_dsa)
    return ((t.trkNumDTHits + t.trkNumCSCHits > 12) & ((t.trkNumCSCHits != 0) | (t.trkNumDTHits > 18))
            & (t.normChi2 < 2.5) & (t.ptErr / t.pt < 1))


# ------------------------------------------------------------------ assertions
class Checks:
    def __init__(self, quiet=False):
        self.results = {}
        self.quiet = quiet

    def check(self, name, passed, detail):
        self.results[name] = {"pass": bool(passed), "detail": detail}
        if not self.quiet:
            print(f"   [{'PASS' if passed else 'FAIL'}] {name}: {detail}")


def run_checks(k_nt, dnt, mnt, flat, quiet=False, discord=None):
    """Returns (Checks, context dict). flat: MiniAOD dump (dict of numpy arrays)."""
    C = Checks(quiet)
    say = (lambda *a: None) if quiet else print
    k_mi, dmi, mmi, smi, ev = build_mini(flat)
    i_nt, i_mi, only_nt, only_mi, dup_nt, dup_mi = match_events(k_nt, k_mi)
    say(f"== Events: stored {len(k_nt)}, MiniAOD (picked lumis) {len(k_mi)}, common {len(i_nt)}, only stored "
        f"{len(only_nt)}, only MiniAOD {len(only_mi)}, duplicate keys stored/MiniAOD {dup_nt}/{dup_mi}")
    C.check("A1 common events >= 20000", len(i_nt) >= MIN_COMMON, f"{len(i_nt)}")
    C.check("A2 event sets equal", not only_nt and not only_mi and not dup_nt and not dup_mi,
            f"only stored {len(only_nt)}, only MiniAOD {len(only_mi)}")
    if discord is not None:
        for k in only_nt[:50]:
            discord.write(f"A2 only_stored {k}\n")
        for k in only_mi[:50]:
            discord.write(f"A2 only_mini {k}\n")
    keys = k_nt[i_nt]
    dnt, mnt, dmi, mmi, smi = dnt[i_nt], mnt[i_nt], dmi[i_mi], mmi[i_mi], smi[i_mi]
    has_sdm = ev["has_sdm"][i_mi]

    # ---- DSA
    say("== DSA: DSAMuon (stored) vs displacedStandAloneMuons (MiniAOD)")
    n_nt, n_mi = ak.to_numpy(ak.num(dnt)), ak.to_numpy(ak.num(dmi))
    eq = n_nt == n_mi
    C.check("A3 equal DSA multiplicity per event", eq.all(),
            f"{pct(int(eq.sum()), len(eq))} events; rows stored {n_nt.sum()}, MiniAOD {n_mi.sum()}")
    if discord is not None:
        for j in np.nonzero(~eq)[0][:50]:
            discord.write(f"A3 {tuple(keys[j])} n_stored={n_nt[j]} n_mini={n_mi[j]}\n")
    a, b = ak.flatten(dnt[eq]), ak.flatten(dmi[eq])
    kin = ((a.charge == b.charge) & (abs(a.pt - b.pt) <= TOL * b.pt) & (abs(a.eta - b.eta) <= TOL)
           & (abs(dphi(a.phi, b.phi)) <= TOL))
    kin = ak.to_numpy(kin)
    exact = ak.to_numpy((a.pt == np.float32(b.pt)) & (a.eta == np.float32(b.eta)) & (a.phi == np.float32(b.phi)))
    C.check("A4 DSA rows identical in order (charge, pt, eta, phi)", kin.all(),
            f"{pct(int(kin.sum()), len(kin))}; float32-exact pt, eta, phi {pct(int(exact.sum()), len(exact))}")
    rowkeys = np.repeat(keys[eq], n_nt[eq], axis=0)
    rowidx = ak.to_numpy(ak.flatten(ak.local_index(dnt[eq])))
    if discord is not None:
        for j in np.nonzero(~kin)[0][:50]:
            discord.write(f"A4 {tuple(rowkeys[j])} row {rowidx[j]} stored pt/eta/phi/q "
                          f"{a.pt[j]:.5g}/{a.eta[j]:.5g}/{a.phi[j]:.5g}/{a.charge[j]} mini "
                          f"{b.pt[j]:.5g}/{b.eta[j]:.5g}/{b.phi[j]:.5g}/{b.charge[j]}\n")
    hits_same = ak.to_numpy((a.trkNumDTHits == b.trkNumDTHits) & (a.trkNumCSCHits == b.trkNumCSCHits)
                            & (a.trkNumHits == b.trkNumHits) & (a.trkNumPlanes == b.trkNumPlanes))
    sum_ok = ak.to_numpy(b.trkNumHits == b.trkNumDTHits + b.trkNumCSCHits + b.trkNumRPCHits + b.trkNumGEMHits)
    C.check("A5 DSA hit counts equal; MiniAOD trkNumHits = DT+CSC+RPC+GEM", hits_same.all() and sum_ok.all(),
            f"counts equal {pct(int(hits_same.sum()), len(hits_same))}; sum rule {pct(int(sum_ok.sum()), len(sum_ok))}")
    did_mi = ak.to_numpy(displaced_id(b))
    did_nt = ak.to_numpy(a.displacedID > 0)
    C.check("A6 displacedID recomputed from MiniAOD equals stored", (did_mi == did_nt).all(),
            f"{pct(int((did_mi == did_nt).sum()), len(did_mi))}")
    other = {}
    for c in ("ptErr", "normChi2", "chi2", "ndof", "dxy", "dz"):
        x, y = ak.to_numpy(a[c]).astype(np.float64), ak.to_numpy(b[c]).astype(np.float64)
        other[c] = {"float32_equal": int((np.float32(y) == np.float32(x)).sum()),
                    "rel_1e-4": int((np.abs(x - y) <= 1e-4 * np.maximum(np.abs(y), 1e-9)).sum()), "n": len(x)}
    say("   other DSA columns (not asserted): " + "; ".join(
        f"{c} float32-equal {v['float32_equal']}, within 1e-4 rel {v['rel_1e-4']}" for c, v in other.items()))
    # DSA selection decision on stored vs MiniAOD values
    sel_nt = ak.to_numpy((a.pt > 10) & (abs(a.eta) < 2.4) & (a.displacedID > 0))
    sel_mi = ak.to_numpy((b.pt > 10) & (abs(b.eta) < 2.4)) & did_mi
    cross = ak.to_numpy((abs(b.pt - 10) <= TOL * b.pt) | (abs(abs(b.eta) - 2.4) <= TOL))
    diff = sel_nt != sel_mi
    C.check("A12 DSA selection decision equal except threshold crossers", not (diff & ~cross).any(),
            f"differ {int(diff.sum())} of {len(diff)}, of which threshold crossers {int((diff & cross).sum())}")

    # ---- PF muons
    say("== PF muons: Muon (stored) vs slimmedMuons (MiniAOD) passing the NanoAOD finalMuons cut")
    msel = mmi[mmi.nanoSel]
    n_nt, n_all, n_sel = (ak.to_numpy(ak.num(x)) for x in (mnt, mmi, msel))
    meq = n_nt == n_sel
    C.check("A7 n(Muon) == n(selected slimmedMuons) per event", meq.all(),
            f"{pct(int(meq.sum()), len(meq))} events; Muon rows {n_nt.sum()}, slimmedMuons {n_all.sum()}, "
            f"selected {n_sel.sum()}")
    if discord is not None:
        for j in np.nonzero(~meq)[0][:50]:
            discord.write(f"A7 {tuple(keys[j])} n_stored={n_nt[j]} n_mini_sel={n_sel[j]} n_mini_all={n_all[j]}\n")
    a, b = ak.flatten(mnt[meq]), ak.flatten(msel[meq])
    tol_eta = np.maximum(TOL, MANT * abs(b.eta))
    tol_phi = np.maximum(TOL, MANT * abs(b.phi))
    mkin = ak.to_numpy((a.charge == b.charge) & (abs(a.pt - b.pt) <= TOL * b.pt) & (abs(a.eta - b.eta) <= tol_eta)
                       & (abs(dphi(a.phi, b.phi)) <= tol_phi))
    C.check("A8 Muon rows identical in order (charge, pt, eta, phi)", mkin.all(), f"{pct(int(mkin.sum()), len(mkin))}")
    prec = {c: (int(ak.sum(a[c] == np.float32(b[c]))), float(ak.max(abs(a[c] - b[c])) if len(a) else 0.0))
            for c in ("pt", "eta", "phi")}
    say("   Muon stored vs MiniAOD float32: " + "; ".join(f"{c} exact {v[0]}/{len(a)}, max |diff| {v[1]:.3g}"
                                                         for c, v in prec.items()))
    mrowkeys = np.repeat(keys[meq], n_nt[meq], axis=0)
    mrowidx = ak.to_numpy(ak.flatten(ak.local_index(mnt[meq])))
    if discord is not None:
        for j in np.nonzero(~mkin)[0][:50]:
            discord.write(f"A8 {tuple(mrowkeys[j])} row {mrowidx[j]} stored pt/eta/phi/q {a.pt[j]:.5g}/{a.eta[j]:.5g}/"
                          f"{a.phi[j]:.5g}/{a.charge[j]} mini {b.pt[j]:.5g}/{b.eta[j]:.5g}/{b.phi[j]:.5g}/{b.charge[j]}\n")
    # in any order (diagnostic for A8)
    pairs = ak.cartesian([mnt, msel], axis=1, nested=True)
    p0, p1 = pairs["0"], pairs["1"]
    anym = ak.any((p0.charge == p1.charge) & (abs(p0.pt - p1.pt) <= TOL * p1.pt)
                  & (abs(p0.eta - p1.eta) <= np.maximum(TOL, MANT * abs(p1.eta))), axis=2)
    say(f"   Muon rows with a partner in any position: {pct(int(ak.sum(anym)), int(n_nt.sum()))}")
    bits_ok = np.ones(len(a), bool)
    per_bit = {}
    for nt, mi in MU_BITS.items():
        same = ak.to_numpy(a[nt] == b[mi])
        per_bit[nt] = int(same.sum())
        bits_ok &= same
    C.check("A9 Muon ID bits and type flags equal", bits_ok.all(),
            f"{pct(int(bits_ok.sum()), len(bits_ok))}; per flag " + ", ".join(f"{k} {v}" for k, v in per_bit.items()))
    if discord is not None:
        for j in np.nonzero(~bits_ok)[0][:50]:
            discord.write(f"A9 {tuple(mrowkeys[j])} row {mrowidx[j]} " + " ".join(
                f"{nt}={int(a[nt][j])}/{int(b[mi][j])}" for nt, mi in MU_BITS.items()) + "\n")
    hit_ok = ak.to_numpy((a.trkNumDTHits == b.trkNumDTHits) & (a.trkNumCSCHits == b.trkNumCSCHits))
    C.check("A10 Muon trkNumDTHits, trkNumCSCHits equal", hit_ok.all(), f"{pct(int(hit_ok.sum()), len(hit_ok))}")
    oe = ak.to_numpy(abs(a.outerEta - b.outerEta) <= 1e-3)
    say(f"   Muon outerEta stored vs MiniAOD (not asserted; MiniAOD lacks most TrackExtras): within 1e-3 "
        f"{pct(int(oe.sum()), len(oe))}; MiniAOD outerEta = -5 (no TrackExtra) {int(ak.sum(b.outerEta == -5))}")
    cross = ak.to_numpy(near_threshold_pf(a, b))
    a11 = {}
    for veto in (False, True):
        g_nt = ak.to_numpy(pf_good(a, veto))
        g_mi = ak.to_numpy(pf_good(b, veto, looseid="bit_CutBasedIdLoose"))
        d = g_nt != g_mi
        a11[veto] = (int(d.sum()), int((d & cross).sum()), int(g_nt.sum()), int(g_mi.sum()))
    C.check("A11 good-PF decision equal except threshold crossers", all(v[0] == v[1] for v in a11.values()),
            "; ".join(f"{'with' if k else 'without'} veto: good stored {v[2]}, MiniAOD {v[3]}, differ {v[0]}, "
                      f"crossers {v[1]}" for k, v in a11.items()))
    ctx = {"keys": keys, "dnt": dnt, "dmi": dmi, "mnt": mnt, "mmi": mmi, "smi": smi, "eq": eq, "meq": meq,
           "has_sdm": has_sdm, "n_common": len(i_nt), "only_nt": len(only_nt), "only_mi": len(only_mi),
           "dsa_other": other}
    return C, ctx


# ------------------------------------------------------------------ task 5: what MiniAOD offers a rebuild
def classes(ctx, ref, res):
    print("\n== DSA classes in MiniAOD, selected DSA muons of the common events")
    print(f"   events with slimmedDisplacedMuons present: {pct(int(ctx['has_sdm'].sum()), len(ctx['has_sdm']))}")
    eq = ctx["eq"]
    b = ak.flatten(ctx["dmi"][eq])
    keys = np.repeat(ctx["keys"][eq], ak.to_numpy(ak.num(ctx["dmi"][eq])), axis=0)
    row = ak.to_numpy(ak.flatten(ak.local_index(ctx["dmi"][eq])))
    df = pd.DataFrame({"run": keys[:, 0], "lumi": keys[:, 1], "event": keys[:, 2], "dsa_row": row,
                       "sdmIdx": ak.to_numpy(b.sdmIdx), "nSdmSame": ak.to_numpy(b.nSdmSame),
                       "sdmGlobal": ak.to_numpy(b.sdmGlobal), "sdmTracker": ak.to_numpy(b.sdmTracker),
                       "sdmSAOnly": ak.to_numpy(b.sdmSAOnly), "sdmSAExtra": ak.to_numpy(b.sdmSAExtra),
                       "sdmSAKey": ak.to_numpy(b.sdmSAKey), "nMuSame": ak.to_numpy(b.nMuSame),
                       "hasExtra": ak.to_numpy(b.hasExtra), "mini_pt": ak.to_numpy(b.pt)})
    m = ref.merge(df, on=["run", "lumi", "event", "dsa_row"], how="inner", validate="one_to_one")
    print(f"   reference rows in events with equal DSA multiplicity: {len(m)} (of {len(ref)} in the common events)")
    cls = np.select([m.sdmIdx < 0, m.sdmSAOnly & m.sdmSAExtra, m.sdmSAOnly & ~m.sdmSAExtra,
                     m.sdmGlobal | m.sdmTracker], ["N", "S", "S0", "T"], "?")
    m["cls"] = cls
    out = {"dsa_rows_with_extra": int(m.hasExtra.sum()), "rows": int(len(m)),
           "dsa_same_as_slimmedMuon_SA": int((m.nMuSame > 0).sum()), "ambiguous_sdm": int((m.nSdmSame > 1).sum()),
           "sa_key_equals_dsa_row": int(((m.sdmIdx >= 0) & (m.sdmSAKey == m.dsa_row)).sum()),
           "with_sdm": int((m.sdmIdx >= 0).sum())}
    print(f"   MiniAOD DSA tracks with TrackExtra available: {out['dsa_rows_with_extra']} of {out['rows']}; equal to a "
          f"slimmedMuons standalone track: {out['dsa_same_as_slimmedMuon_SA']}; matching >1 sdm: {out['ambiguous_sdm']}; "
          f"sdm standalone ref key == DSA row: {out['sa_key_equals_dsa_row']} of {out['with_sdm']} linked")
    tabs = {}
    for label, pop in (("all DSA rows", np.ones(len(m), bool)), ("selected", m.selected.to_numpy()),
                       ("selected, near good PF (no veto)", (m.selected & m.near_noveto).to_numpy()),
                       ("selected, far (no veto)", (m.selected & ~m.near_noveto).to_numpy()),
                       ("selected, removed (no veto)", (m.selected & ~m.kept_noveto).to_numpy()),
                       ("selected, kept (no veto)", (m.selected & m.kept_noveto).to_numpy()),
                       ("selected, kept, near (no veto)", (m.selected & m.kept_noveto & m.near_noveto).to_numpy()),
                       ("selected, removed, near (no veto)", (m.selected & ~m.kept_noveto & m.near_noveto).to_numpy()),
                       ("selected outside veto, kept, near (veto)",
                        (m.selected & ~m.in_veto & m.kept_veto & m.near_veto).to_numpy())):
        s = m[pop]
        n = len(s)
        counts = {c: int((s.cls == c).sum()) for c in ("S", "S0", "T", "N", "?")}
        tabs[label] = {"n": n, **counts}
        print(f"   {label:<36} n={n:>6}  " + "  ".join(f"{c} {pct(v, n)}" for c, v in counts.items()))
    out["tables"] = tabs
    res["classes"] = out


def segment_matches(ctx, res):
    print("\n== slimmedMuons chamber and segment matches (common events)")
    m = ak.flatten(ctx["mmi"])
    out = {}
    for label, sel in (("all slimmedMuons", np.ones(len(m), bool)),
                       ("good PF muons (MiniAOD values, no veto)", ak.to_numpy(pf_good(m, False, "bit_CutBasedIdLoose")))):
        s = m[sel]
        n = len(s)
        nseg = int(ak.sum(s.nSegMatches))
        o = {"muons": n, "with_chamber_match": int(ak.sum(s.nChambers > 0)),
             "with_segment_match": int(ak.sum(s.nSegMatches > 0)),
             "chamber_matches": int(ak.sum(s.nChambers)), "segment_matches": nseg,
             "seg_pos_filled": int(ak.sum(s.nSegPosFilled)), "seg_dir_filled": int(ak.sum(s.nSegDirFilled)),
             "seg_hasZed": int(ak.sum(s.nSegHasZed)), "seg_hasPhi": int(ak.sum(s.nSegHasPhi)),
             "seg_dtref_nonnull": int(ak.sum(s.nSegDTRef)), "seg_cscref_nonnull": int(ak.sum(s.nSegCSCRef)),
             "seg_ref_available": int(ak.sum(s.nSegRefAvail)),
             "dt_seg": int(ak.sum(s.nDTSegMatches)), "csc_seg": int(ak.sum(s.nCSCSegMatches))}
        out[label] = o
        print(f"-- {label}: {n} muons; >= 1 chamber match {pct(o['with_chamber_match'], n)}; >= 1 segment match "
              f"{pct(o['with_segment_match'], n)}")
        print(f"   chamber matches {o['chamber_matches']} (mean {o['chamber_matches'] / max(n, 1):.2f}), segment matches "
              f"{nseg} (DT {o['dt_seg']}, CSC {o['csc_seg']}); with finite non-zero local x,y {pct(o['seg_pos_filled'], nseg)}, "
              f"dX/dZ,dY/dZ {pct(o['seg_dir_filled'], nseg)}; hasZed {o['seg_hasZed']}, hasPhi {o['seg_hasPhi']}; "
              f"segment ref non-null DT {o['seg_dtref_nonnull']} CSC {o['seg_cscref_nonnull']}, available "
              f"{o['seg_ref_available']}")
    s = ak.flatten(ctx["smi"])
    if len(s) and "nSegMatches" in ak.fields(s):
        out["slimmedDisplacedMuons"] = {"muons": len(s), "with_segment_match": int(ak.sum(s.nSegMatches > 0)),
                                        "segment_matches": int(ak.sum(s.nSegMatches)),
                                        "seg_pos_filled": int(ak.sum(s.nSegPosFilled))}
        print(f"-- slimmedDisplacedMuons: {len(s)}; >= 1 segment match {pct(out['slimmedDisplacedMuons']['with_segment_match'], len(s))}")
    res["segment_matches"] = out


# ------------------------------------------------------------------ positive control
def perturbations(flat):
    """Yield (assertion, description, perturbed flat dict); each perturbation must make its assertion fail."""
    ev = {k: flat[k] for k in flat if k.startswith("ev_")}
    nd, nm = ev["ev_ndsa"], ev["ev_nmu"]
    off_d = np.concatenate([[0], np.cumsum(nd)])
    off_m = np.concatenate([[0], np.cumsum(nm)])
    j = int(np.nonzero(nd >= 1)[0][0])
    row = off_d[j]

    def cp():
        return {k: v.copy() for k, v in flat.items()}
    f = cp(); f["ev_event"][0] += 10**12
    yield "A2 event sets equal", "event number of the first MiniAOD event changed", f
    j2 = int(np.nonzero((nd[:-1] >= 1))[0][0])
    f = cp(); f["ev_ndsa"][j2] -= 1; f["ev_ndsa"][j2 + 1] += 1
    yield "A3 equal DSA multiplicity per event", "one DSA track moved to the next event", f
    f = cp(); f["dsa_pt"][row] *= 1.001
    yield "A4 DSA rows identical in order (charge, pt, eta, phi)", "one DSA pt scaled by 1.001", f
    f = cp(); f["dsa_trkNumCSCHits"][row] += 1
    yield "A5 DSA hit counts equal; MiniAOD trkNumHits = DT+CSC+RPC+GEM", "one DSA CSC hit count +1", f
    k = int(np.nonzero(displaced_id_np(flat))[0][0])
    f = cp(); f["dsa_normChi2"][k] = 10.0
    yield "A6 displacedID recomputed from MiniAOD equals stored", "normChi2 of one displacedID track set to 10", f
    # muons: first event with >= 2 NanoAOD-selected slimmedMuons
    sel = flat["mu_nanoSel"].astype(bool)
    nsel = np.bincount(np.repeat(np.arange(len(nm)), nm), weights=sel.astype(float), minlength=len(nm))
    e2 = int(np.nonzero(nsel >= 2)[0][0])
    rows = off_m[e2] + np.nonzero(sel[off_m[e2]:off_m[e2 + 1]])[0]
    f = cp()
    f["mu_nanoSel"][rows[0]] = False
    yield "A7 n(Muon) == n(selected slimmedMuons) per event", "nanoSel of one slimmedMuon flipped", f
    f = cp()
    for key in [k for k in flat if k.startswith("mu_")]:
        f[key][rows[0]], f[key][rows[1]] = flat[key][rows[1]], flat[key][rows[0]]
    yield "A8 Muon rows identical in order (charge, pt, eta, phi)", "two selected slimmedMuons swapped", f
    f = cp(); f["mu_bit_CutBasedIdLoose"][rows[0]] = ~flat["mu_bit_CutBasedIdLoose"][rows[0]]
    yield "A9 Muon ID bits and type flags equal", "CutBasedIdLoose bit of one muon flipped", f
    f = cp(); f["mu_trkNumDTHits"][rows[0]] += 1
    yield "A10 Muon trkNumDTHits, trkNumCSCHits equal", "one muon DT hit count +1", f
    g = (flat["mu_bit_CutBasedIdLoose"] & sel & (flat["mu_pt"] > 6) & (np.abs(flat["mu_eta"]) < 2.0)
         & (flat["mu_trkNumDTHits"] + flat["mu_trkNumCSCHits"] > 3))
    r = int(np.nonzero(g)[0][0])
    f = cp(); f["mu_pt"][r] = 4.0
    yield "A11 good-PF decision equal except threshold crossers", "pt of one good PF muon set to 4 GeV", f
    s = int(np.nonzero(displaced_id_np(flat) & (flat["dsa_pt"] > 12) & (np.abs(flat["dsa_eta"]) < 2.0))[0][0])
    f = cp(); f["dsa_pt"][s] = 8.0
    yield "A12 DSA selection decision equal except threshold crossers", "pt of one selected DSA track set to 8 GeV", f


def displaced_id_np(fl):
    dt, csc = fl["dsa_trkNumDTHits"], fl["dsa_trkNumCSCHits"]
    return ((dt + csc > 12) & ((csc != 0) | (dt > 18)) & (fl["dsa_normChi2"] < 2.5) & (fl["dsa_ptErr"] / fl["dsa_pt"] < 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pair", required=True)
    ap.add_argument("--mini", required=True, nargs="+")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--json")
    ap.add_argument("--discord")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("files", nargs="+")
    args = ap.parse_args()
    k_nt, dnt, mnt = load_nano(args.files)
    flats = [load_mini_flat(p) for p in args.mini]
    flat = {k: np.concatenate([f[k] for f in flats]) for k in flats[0] if k not in ("files", "n_read", "cmssw")}
    print(f"== {args.pair}: stored files {args.files}; MiniAOD dumps {args.mini} "
          f"({', '.join(str(f['cmssw']) for f in flats)}; events read {sum(int(f['n_read']) for f in flats)})")
    if args.selftest:
        C0, _ = run_checks(k_nt, dnt, mnt, flat, quiet=True)
        base_ok = all(v["pass"] for v in C0.results.values())
        print(f"unperturbed: {'all assertions pass' if base_ok else 'FAILURES: ' + str([k for k, v in C0.results.items() if not v['pass']])}")
        ok = True
        for name, desc, f in perturbations(flat):
            C, _ = run_checks(k_nt, dnt, mnt, f, quiet=True)
            failed = not C.results[name]["pass"]
            ok &= failed
            print(f"   {'OK  ' if failed else 'MISS'} {desc:<52} -> {name}: {'fails' if failed else 'still passes'} "
                  f"({C.results[name]['detail']})")
        print(f"selftest {'PASSED' if ok else 'FAILED'} (every perturbation must make its assertion fail)")
        return 0 if ok else 1
    discord = open(args.discord, "w") if args.discord else None
    C, ctx = run_checks(k_nt, dnt, mnt, flat, discord=discord)
    ref = pd.read_parquet(args.ref)
    keyset = pd.DataFrame(ctx["keys"], columns=["run", "lumi", "event"])
    ref_c = ref.merge(keyset, on=["run", "lumi", "event"], how="inner")
    res = {"pair": args.pair, "common": ctx["n_common"], "only_stored": ctx["only_nt"], "only_mini": ctx["only_mi"],
           "assertions": C.results, "dsa_other_columns": ctx["dsa_other"],
           "ref_rows_common": int(len(ref_c)), "ref_selected_common": int(ref_c.selected.sum())}
    classes(ctx, ref_c, res)
    segment_matches(ctx, res)
    if args.json:
        json.dump(res, open(args.json, "w"), indent=1, default=int)
    if discord:
        discord.close()
    nfail = sum(not v["pass"] for v in C.results.values())
    print(f"\n{nfail} assertion(s) failed: {[k for k, v in C.results.items() if not v['pass']]}")
    return min(nfail, 100)


if __name__ == "__main__":
    sys.exit(main())
