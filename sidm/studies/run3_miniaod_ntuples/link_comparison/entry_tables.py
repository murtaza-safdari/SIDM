#!/usr/bin/env python
"""Per-entry tables of the control samples, the frozen-test files and the background pairs, from the stored job files
(no new reconstruction).

mode zj (Z and J/psi control samples, one job file):
  Z rows: every (tag, probe) pair of control_samples.py's selection with 70 < m < 111 GeV, opposite AND same charge (os flag).
    Per probe: whether its PF muon has any DT/CSC segment match (from the per-segment table: a row with muIdx = probe; NaN
    when the event has no DSA row to carry it), Muon_nStations, the outer direction; the DSA muons around it: the nearest
    DSA muon at the vertex (any, within 0.5) with its pT, eta, hit counts, normalized chi2, ptErr/pT and the four
    displaced-ID requirements recomputed, the nearest selected DSA muon within 0.2 / 0.3 / 0.5 at the vertex, and the
    nearest DSA muon (any / selected) in outer direction (propagated directions, G_outer of the DSA muon, gOuter of the
    probe). The probe DSA muon of the cut = nearest selected within 0.2 (control_samples.py). Event: PV_npvs, genWeight.
  J/psi rows: every ordered opposite-charge good PF muon pair (i, j) with 2.5 < m < 3.7 GeV (control_samples.py). The DSA muon of i
    as in control_samples.py (nearest DSA, pT > 5 GeV, displaced ID, within 0.2) plus: dR to i and j at the vertex, outer-direction
    dR to i and j, pT(DSA) / pT(i), the number of selected DSA muons within 0.2 of i, the arbitrated shared counts of the
    DSA's displaced PAT muon with i and with j and its nArb (DSAArbPair), and the distance at the first station both
    cross between the DSA track propagated to the chamber and PF muon j's segment there: the lowest station (DT before CSC)
    holding a segment match of j in a chamber the propagation reached and where the DSA track has valid hits, the
    smallest sqrt(dx^2 + dy^2) over j's segments in that station (dy only where the segment measures y). The PF-PF
    distance between i and j (DSAArbMuPair) is kept as station_dist.
  D1 and D2pp from the per-DSA table (maxF > 0.49; D2pp: D1 or minDRpp < 0.1).
mode sib (frozen-test simulation, one pair of job and reference files): per selected DSA muon of the methods_eval.py population
  (export_segments.py muon table) that is a truth duplicate or truth distinct: the generated muon it matches (truth_g3d.py
  matching), its generated Lxy, and the good PF muon j of interest: for a distinct muon, the good PF muon matched to its
  generated sibling (same mother after following same-flavour copies), for a duplicate the good PF muon matched to the
  same generated muon; j's segment matches (any), the distance defined above, dR(DSA, j) at the vertex.

usage: python -I entry_tables.py zj --sample NAME --job JOB.root --out DIR
       python -I entry_tables.py sib --sample TAG --job JOB.root --ref REF.root [...] --muons MUONS.parquet --out DIR
"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "frozen_test", "tools"))
import numpy as np, awkward as ak, uproot, pandas as pd
import g_vs_ref as gv
from control_samples import mass, dr

MU = ["pt", "eta", "phi", "charge", "tightId", "looseId", "pfRelIso04_all", "trkNumDTHits", "trkNumCSCHits", "gOuterEta",
      "gOuterPhi", "nStations"]
DSA = ["pt", "eta", "phi", "displacedID", "trkNumDTHits", "trkNumCSCHits", "normChi2", "ptErr", "G_outerEta", "G_outerPhi"]
SEG = ["dsaIdx", "muIdx", "subdet", "station", "hasPhi", "hasZed", "hitStation", "propOk", "dx", "dy"]
TRG = ["id", "eta", "phi", "filterBits"]


def did_parts(dt, csc, chi2, pterr, pt):
    """The four requirements of passesDisplacedID (MiniAODDSAMuonTableProducer), from the NanoAOD columns."""
    hits = dt + csc > 12
    dtonly = (csc != 0) | (dt > 18)
    return hits, dtonly, chi2 < 2.5, pterr / pt < 1


class Event:
    def __init__(self, A, e, ismc):
        self.A, self.e = A, e
        self.mu = {c: A[f"Muon_{c}"][e] for c in MU}
        self.d = {c: A[f"DSAMuon_{c}"][e] for c in DSA}
        self.seg = {c: A[f"DSAArbSeg_{c}"][e] for c in SEG}
        self.nm, self.nd = len(self.mu["pt"]), len(self.d["pt"])

    def good(self, i):
        m = self.mu
        return m["looseId"][i] > 0 and m["pt"][i] > 5 and abs(m["eta"][i]) < 2.4 and m["trkNumDTHits"][i] + m["trkNumCSCHits"][i] > 3

    def selected(self, d, ptmin=10):
        return self.d["pt"][d] > ptmin and abs(self.d["eta"][d]) < 2.4 and self.d["displacedID"][d] > 0

    def drv(self, d, i):
        return dr(self.d["eta"][d], self.d["phi"][d], self.mu["eta"][i], self.mu["phi"][i])

    def dro(self, d, i):
        oe, op, pe, pp = self.d["G_outerEta"][d], self.d["G_outerPhi"][d], self.mu["gOuterEta"][i], self.mu["gOuterPhi"][i]
        return dr(oe, op, pe, pp) if (oe > -900 and pe > -900 and not (pe == -5 and pp == -5)) else np.nan

    def nearest(self, i, metric, maxd, sel=None):
        best, bd = -1, maxd
        for d in range(self.nd):
            if sel is not None and not self.selected(d, sel):
                continue
            x = metric(d, i)
            if x == x and x < bd:
                best, bd = d, x
        return best, (bd if best >= 0 else np.nan)

    def has_segmatch(self, i):
        if self.nd == 0:
            return np.nan
        return float(any(m == i for m in self.seg["muIdx"]))

    def first_station_distance(self, d, j):
        best = None
        for s in range(len(self.seg["dsaIdx"])):
            g = self.seg
            if g["dsaIdx"][s] != d or g["muIdx"][s] != j or not (g["hitStation"][s] and g["propOk"][s]):
                continue
            key = (g["station"][s], g["subdet"][s])
            yt = g["subdet"][s] == 2 or g["hasZed"][s]
            xt = g["subdet"][s] == 2 or g["hasPhi"][s]
            dist = np.hypot(g["dx"][s] if xt else 0.0, g["dy"][s] if yt else 0.0)
            if best is None or key < best[0] or (key == best[0] and dist < best[1]):
                best = (key, dist)
        return (np.nan, 0, 0) if best is None else (best[1], best[0][1], best[0][0])


def zj(args):
    t = uproot.open(args.job)["Events"]
    ismc = "genWeight" in t.keys()
    cols = (["run", "luminosityBlock", "event", "HLT_IsoMu24", "HLT_Dimuon25_Jpsi", "PV_npvs"] + (["genWeight"] if ismc else [])
            + [f"Muon_{c}" for c in MU] + [f"DSAMuon_{c}" for c in DSA] + [f"TrigObj_{c}" for c in TRG]
            + [f"DSAArbSeg_{c}" for c in SEG] + ["DSAArb_maxF", "DSAArb_minDRpp", "DSAArb_nArb", "DSAArbPair_dsaIdx",
                                                 "DSAArbPair_muIdx", "DSAArbPair_nShared"])
    # the muon-pair table is absent in the frozen-test jobs (written before it existed)
    mupair = "DSAArbMuPair_j" in t.keys()
    cols += ["DSAArbMuPair_j", "DSAArbMuPair_k", "DSAArbMuPair_dist"] if mupair else []
    A = ak.to_list(t.arrays(cols))
    zrows, jrows = [], []
    for e, ev in enumerate(A):
        E = Event({k: [ev[k]] for k in cols}, 0, ismc)
        key = dict(run=ev["run"], lumi=ev["luminosityBlock"], event=ev["event"], npv=ev["PV_npvs"],
                   genWeight=ev["genWeight"] if ismc else 1.0)
        mu = E.mu
        if ev["HLT_IsoMu24"]:
            for ti in range(E.nm):
                if not (mu["tightId"][ti] and mu["pt"][ti] > 26 and abs(mu["eta"][ti]) < 2.4 and mu["pfRelIso04_all"][ti] < 0.15):
                    continue
                if not any(ev["TrigObj_id"][o] == 13 and (ev["TrigObj_filterBits"][o] & 2) and (ev["TrigObj_filterBits"][o] & 8)
                           and dr(ev["TrigObj_eta"][o], ev["TrigObj_phi"][o], mu["eta"][ti], mu["phi"][ti]) < 0.1
                           for o in range(len(ev["TrigObj_id"]))):
                    continue
                for pi in range(E.nm):
                    if pi == ti or not E.good(pi) or mu["pt"][pi] <= 20:
                        continue
                    m = mass(mu["pt"][ti], mu["eta"][ti], mu["phi"][ti], mu["pt"][pi], mu["eta"][pi], mu["phi"][pi])
                    if not 70 < m < 111:
                        continue
                    row = dict(key, tag=ti, probe=pi, os=mu["charge"][pi] != mu["charge"][ti], mass=m, probe_pt=mu["pt"][pi],
                               probe_eta=mu["eta"][pi], probe_phi=mu["phi"][pi], probe_in_first5=pi < 5,
                               probe_has_segmatch=E.has_segmatch(pi) if pi < 5 else np.nan, probe_nStations=mu["nStations"][pi])
                    d, x = E.nearest(pi, E.drv, 0.5)
                    row.update(any_dsa=d, any_dr=x)
                    if d >= 0:
                        dd = E.d
                        h, o, c, p = did_parts(dd["trkNumDTHits"][d], dd["trkNumCSCHits"][d], dd["normChi2"][d], dd["ptErr"][d], dd["pt"][d])
                        row.update(any_pt=dd["pt"][d], any_eta=dd["eta"][d], any_dt=dd["trkNumDTHits"][d], any_csc=dd["trkNumCSCHits"][d],
                                   any_normChi2=dd["normChi2"][d], any_ptErrRel=dd["ptErr"][d] / dd["pt"][d], any_displacedID=dd["displacedID"][d],
                                   any_req_hits=h, any_req_dtonly=o, any_req_chi2=c, any_req_pterr=p, any_dro=E.dro(d, pi))
                    for lab, mx in (("02", 0.2), ("03", 0.3), ("05", 0.5)):
                        d2, x2 = E.nearest(pi, E.drv, mx, sel=10)
                        row[f"sel{lab}_dsa"], row[f"sel{lab}_dr"] = d2, x2
                    d3, x3 = E.nearest(pi, E.dro, 0.2)
                    d4, x4 = E.nearest(pi, E.dro, 0.2, sel=10)
                    row.update(anyout_dsa=d3, anyout_dro=x3, selout_dsa=d4, selout_dro=x4)
                    d = row["sel02_dsa"]
                    row["dsa"] = d
                    if d >= 0:
                        row.update(dsa_pt=E.d["pt"][d], dsa_eta=E.d["eta"][d], dsa_dr=row["sel02_dr"], dsa_dro=E.dro(d, pi),
                                   dsa_ptratio=E.d["pt"][d] / mu["pt"][pi], removed_D1=ev["DSAArb_maxF"][d] > 0.49,
                                   removed_D2pp=(ev["DSAArb_maxF"][d] > 0.49) or (ev["DSAArb_minDRpp"][d] < 0.1))
                    zrows.append(row)
        if ev["HLT_Dimuon25_Jpsi"]:
            for i in range(E.nm):
                for j in range(E.nm):
                    if i == j or not (E.good(i) and E.good(j)) or mu["charge"][i] == mu["charge"][j]:
                        continue
                    m = mass(mu["pt"][i], mu["eta"][i], mu["phi"][i], mu["pt"][j], mu["eta"][j], mu["phi"][j])
                    if not 2.5 < m < 3.7:
                        continue
                    d, x = E.nearest(i, E.drv, 0.2, sel=5)
                    lo, hi = min(i, j), max(i, j)
                    sd = np.nan
                    for a_, b_, x_ in (zip(ev["DSAArbMuPair_j"], ev["DSAArbMuPair_k"], ev["DSAArbMuPair_dist"]) if mupair else []):
                        if a_ == lo and b_ == hi:
                            sd = x_ if x_ >= 0 else np.nan
                    row = dict(key, i=i, j=j, mass=m, pt_i=mu["pt"][i], pt_j=mu["pt"][j], eta_i=mu["eta"][i],
                               dr_vtx=dr(mu["eta"][i], mu["phi"][i], mu["eta"][j], mu["phi"][j]), station_dist=sd,
                               dsa=d, n_sel_dsa_i=sum(1 for dd in range(E.nd) if E.selected(dd) and E.drv(dd, i) < 0.2))
                    if d >= 0:
                        sh = {mi: s_ for di, mi, s_ in zip(ev["DSAArbPair_dsaIdx"], ev["DSAArbPair_muIdx"], ev["DSAArbPair_nShared"]) if di == d}
                        dist, sub, st = E.first_station_distance(d, j)
                        row.update(dsa_pt=E.d["pt"][d], dsa_eta=E.d["eta"][d], dr_dsa_i=x, dr_dsa_j=E.drv(d, j),
                                   dro_dsa_i=E.dro(d, i), dro_dsa_j=E.dro(d, j), ptratio=E.d["pt"][d] / mu["pt"][i],
                                   nArb=ev["DSAArb_nArb"][d], arb_shared_i=sh.get(i, -1), arb_shared_j=sh.get(j, -1),
                                   dist_dsa_j=dist, dist_subdet=sub, dist_station=st,
                                   removed_D1=ev["DSAArb_maxF"][d] > 0.49,
                                   removed_D2pp=(ev["DSAArb_maxF"][d] > 0.49) or (ev["DSAArb_minDRpp"][d] < 0.1))
                    jrows.append(row)
    for name, rows in (("z5", zrows), ("jpsi5", jrows)):
        df = pd.DataFrame(rows)
        df.insert(0, "sample", args.sample)
        df.to_parquet(os.path.join(args.out, f"{args.sample}_{name}.parquet"), index=False)
    print(args.sample, "z rows", len(zrows), "jpsi rows", len(jrows))


GEN = ["GenPart_pdgId", "GenPart_status", "GenPart_eta", "GenPart_phi", "GenPart_vx", "GenPart_vy", "GenPart_genPartIdxMother",
       "DSAMuon_charge", "Muon_charge", "Muon_eta", "Muon_phi", "Muon_pt", "Muon_looseId", "DSAMuon_eta", "DSAMuon_phi",
       "run", "luminosityBlock", "event"]


def sib(args):
    m = pd.read_parquet(args.muons)
    ref = ak.concatenate([uproot.open(f)["Events"].arrays(GEN) for f in args.ref])
    t = uproot.open(args.job)["Events"]
    J = t.arrays(["run", "luminosityBlock", "event", "Muon_trkNumDTHits", "Muon_trkNumCSCHits", "Muon_pt", "DSAMuon_pt"] + [f"DSAArbSeg_{c}" for c in SEG])
    kj = {(int(r), int(l), int(e)): i for i, (r, l, e) in enumerate(zip(J.run, J.luminosityBlock, J.event))}
    kr = {(int(r), int(l), int(e)): i for i, (r, l, e) in enumerate(zip(ref.run, ref.luminosityBlock, ref.event))}
    rows = []
    for (r_, l_, e_), grp in m[m.truth >= 0].groupby(["run", "lumi", "event"]):
        ie, je = kr[(r_, l_, e_)], kj[(r_, l_, e_)]
        R = ref[ie]
        pdg = np.array(R.GenPart_pdgId); st = np.array(R.GenPart_status); mom = np.array(R.GenPart_genPartIdxMother)
        gi = np.flatnonzero((abs(pdg) == 13) & (st == 1))
        geta, gphi = np.array(R.GenPart_eta)[gi], np.array(R.GenPart_phi)[gi]
        gq = -np.sign(pdg[gi])
        lxy = np.hypot(np.array(R.GenPart_vx)[gi], np.array(R.GenPart_vy)[gi])
        anc = []
        for g in gi:
            a = mom[g]
            while a >= 0 and pdg[a] == pdg[g]:
                a = mom[a]
            anc.append(a)
        anc = np.array(anc)
        Jj = J[je]
        good = [(Jj.Muon_pt[k] > 5 and abs(R.Muon_eta[k]) < 2.4 and R.Muon_looseId[k] > 0 and Jj.Muon_trkNumDTHits[k] + Jj.Muon_trkNumCSCHits[k] > 3)
                for k in range(len(R.Muon_eta))]

        def match(eta, phi, q):
            if len(gi) == 0:
                return -1
            d = np.where(gq == q, np.hypot(eta - geta, gv.dphi(phi, gphi)), np.inf)
            k = int(np.argmin(d))
            return k if d[k] < 0.3 else -1

        pfm = {k: match(R.Muon_eta[k], R.Muon_phi[k], R.Muon_charge[k]) for k in range(len(R.Muon_eta)) if good[k]}
        E = Event({**{f"Muon_{c}": [[0] * len(R.Muon_eta)] for c in MU}, **{f"DSAMuon_{c}": [[0] * len(J.DSAMuon_pt[je])] for c in DSA},
                   **{f"DSAArbSeg_{c}": [ak.to_list(Jj[f"DSAArbSeg_{c}"])] for c in SEG}}, 0, True)
        segmu = set(ak.to_list(Jj.DSAArbSeg_muIdx))
        for _, mrow in grp.iterrows():
            d = int(mrow.idx)
            g = match(R.DSAMuon_eta[d], R.DSAMuon_phi[d], R.DSAMuon_charge[d])
            if g < 0:
                continue
            if mrow.truth == 0:
                js = [k for k, gg in pfm.items() if gg == g]
            else:
                sibs = [k2 for k2 in range(len(gi)) if k2 != g and anc[k2] == anc[g] and anc[g] >= 0]
                js = [k for k, gg in pfm.items() if gg in sibs]
            for j in js:
                dist, sub, stn = E.first_station_distance(d, j)
                rows.append(dict(tag=args.sample, run=r_, lumi=l_, event=e_, idx=d, truth=int(mrow.truth), gen_lxy=float(lxy[g]),
                                 j=j, j_in_first5=j < 5, j_has_segmatch=float(j in segmu) if j < 5 else np.nan,
                                 dr_vtx=float(dr(R.DSAMuon_eta[d], R.DSAMuon_phi[d], R.Muon_eta[j], R.Muon_phi[j])),
                                 dist_dsa_j=dist, dist_subdet=sub, dist_station=stn, dsa_pt=float(J.DSAMuon_pt[je][d]),
                                 dsa_eta=float(R.DSAMuon_eta[d])))
    df = pd.DataFrame(rows)
    df.to_parquet(os.path.join(args.out, f"{args.sample}_sib5.parquet"), index=False)
    print(args.sample, "rows", len(df), "distinct", int((df.truth == 1).sum()) if len(df) else 0, "duplicates", int((df.truth == 0).sum()) if len(df) else 0)


def truthd1(args):
    """Truth class of every selected DSA muon of the methods_eval.py population with "distinct" defined against D1's candidate
    set instead of good PF muons: the prompt candidates of ArbitratedLinkTableProducer that are rows of the Muon table
    (muIdx >= 0 in DSAArbPair; candidates outside the Muon table have no kinematics stored and are counted, not used).
    Matching as truth_g3d.py (nearest generated final-state muon of the same charge within dR < 0.3)."""
    m = pd.read_parquet(args.muons)
    ref = ak.concatenate([uproot.open(f)["Events"].arrays(GEN) for f in args.ref])
    t = uproot.open(args.job)["Events"]
    J = t.arrays(["run", "luminosityBlock", "event", "DSAArbPair_muIdx"])
    kj = {(int(r), int(l), int(e)): i for i, (r, l, e) in enumerate(zip(J.run, J.luminosityBlock, J.event))}
    kr = {(int(r), int(l), int(e)): i for i, (r, l, e) in enumerate(zip(ref.run, ref.luminosityBlock, ref.event))}
    cls, n_out = [], 0
    for _, row in m.iterrows():
        k = (int(row.run), int(row.lumi), int(row.event))
        R, mi = ref[kr[k]], ak.to_list(J.DSAArbPair_muIdx[kj[k]])
        n_out += sum(1 for x in mi if x < 0)
        cand = sorted({x for x in mi if x >= 0})
        pdg = np.asarray(ak.to_numpy(R.GenPart_pdgId)); st = np.asarray(ak.to_numpy(R.GenPart_status))
        gi = np.flatnonzero((abs(pdg) == 13) & (st == 1))
        geta, gphi = np.asarray(ak.to_numpy(R.GenPart_eta))[gi], np.asarray(ak.to_numpy(R.GenPart_phi))[gi]
        gq = -np.sign(pdg[gi])

        def match(eta, phi, q):
            if len(gi) == 0:
                return -1
            d = np.where(gq == q, np.hypot(eta - geta, gv.dphi(phi, gphi)), np.inf)
            j = int(np.argmin(d))
            return j if d[j] < 0.3 else -1

        g = match(R.DSAMuon_eta[int(row.idx)], R.DSAMuon_phi[int(row.idx)], R.DSAMuon_charge[int(row.idx)])
        pf = [match(R.Muon_eta[c], R.Muon_phi[c], R.Muon_charge[c]) for c in cand]
        cls.append(-1 if g < 0 else (0 if g in pf else 1))
    m["truth_d1set"] = cls
    m.to_parquet(os.path.join(args.out, f"{args.sample}_truthd1.parquet"), index=False)
    print(args.sample, "muons", len(m), "candidate pairs outside the Muon table (all rows of the events)", n_out,
          "classes", dict(zip(*np.unique(cls, return_counts=True))))


def refprobe(args):
    """Part B5: for each Z probe of a data file (its entry_tables.py z5 table, --muons), the selected DSA muon within 0.2
    at the vertex found in the reference ntuple's own stored columns (--ref), next to ours; one row per probe."""
    z = pd.read_parquet(args.muons)
    R = ak.concatenate([uproot.open(f)["Events"].arrays(["run", "luminosityBlock", "event", "DSAMuon_pt", "DSAMuon_eta", "DSAMuon_phi",
                                                          "DSAMuon_displacedID", "Muon_eta", "Muon_phi"]) for f in args.ref])
    kr = {(int(r), int(l), int(e)): i for i, (r, l, e) in enumerate(zip(R.run, R.luminosityBlock, R.event))}
    ref_dsa, found = [], []
    for _, r in z.iterrows():
        k = (int(r.run), int(r.lumi), int(r.event))
        if k not in kr:
            ref_dsa.append(-2); found.append(False)
            continue
        e = R[kr[k]]
        me, mp = e.Muon_eta[int(r.probe)], e.Muon_phi[int(r.probe)]
        best, bd = -1, 0.2
        for d in range(len(e.DSAMuon_pt)):
            if e.DSAMuon_pt[d] > 10 and abs(e.DSAMuon_eta[d]) < 2.4 and e.DSAMuon_displacedID[d] > 0:
                x = float(np.hypot(e.DSAMuon_eta[d] - me, gv.dphi(e.DSAMuon_phi[d], mp)))
                if x < bd:
                    best, bd = d, x
        ref_dsa.append(best); found.append(True)
    o = z[["sample", "run", "lumi", "event", "tag", "probe", "os", "mass", "sel02_dsa"]].copy()
    o["ref_sel02_dsa"], o["event_in_ref"] = ref_dsa, found
    o.to_parquet(os.path.join(args.out, f"{args.sample}_refprobe.parquet"), index=False)
    print(args.sample, "probes", len(o), "same", int((o.ref_sel02_dsa == o.sel02_dsa).sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["zj", "sib", "truthd1", "refprobe"])
    ap.add_argument("--sample", required=True)
    ap.add_argument("--job", required=True)
    ap.add_argument("--ref", nargs="+")
    ap.add_argument("--muons")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    {"zj": zj, "sib": sib, "truthd1": truthd1, "refprobe": refprobe}[args.mode](args)


if __name__ == "__main__":
    main()
