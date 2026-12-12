#!/usr/bin/env python
"""The signal events of the 52 chunks of frozen_test/out_of_sample whose 4mu or 4mu_sr decision differs between the
reference's cross-cleaning columns and ours (scaled windows, G2), with the DSA muons whose decision differs.

Input: the event lists of jobs/oos_events/run_oos_events.sh (per package NAME: <runs>/<NAME>/<TAG>_{ref,G2}_events.parquet
and _cutflow.txt) and the census (pair_census.py, pair_census_table.py: census_dsa.parquet, census_disagreements.parquet).
The ref run reads the EXONanoAOD of the chunk and the G2 run our diagnostic NANO with the scaled-window friend, so the two
runs can also differ in objects other than the DSA cross-cleaning columns; an event in which no DSA decision differs is
kept with the lepton-jet content of both runs.

Per event and channel: the package, whether ours loses or gains it, every DSA muon of the event on which the reference
and ours differ (census population: selected on both sides), with its census class, direction, count-only direction,
removing PF muons, charge label, generated pT and Lxy, and the lepton jets of both runs; from the EXONanoAOD of the
chunk (truth_details): the DSA muon's pT, pT error and charge, the PF muons of its dark photon, the dark photon's two
generated muons (pT, charge, dR to the DSA muon), pT(DSA) / pT of the charge label's generated muon, and the dR difference.

usage: python -I census_events.py --runs DIR --census DIR --out census_events.parquet
"""
import argparse, glob, json, os, re, sys

import numpy as np, pandas as pd, awkward as ak, uproot

CHANNELS = ["4mu", "4mu_sr"]
FROZEN = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "frozen_test")
TRUTH_BR = ["event", "DSAMuon_pt", "DSAMuon_ptErr", "DSAMuon_eta", "DSAMuon_phi", "DSAMuon_charge", "Muon_pt", "Muon_eta", "Muon_phi",
            "Muon_charge", "Muon_looseId", "Muon_trkNumDTHits", "Muon_trkNumCSCHits", "GenPart_pdgId", "GenPart_status", "GenPart_pt",
            "GenPart_eta", "GenPart_phi", "GenPart_genPartIdxMother"]
_REF = {}


def dphi(x, y):
    return (x - y + np.pi) % (2 * np.pi) - np.pi


def ref_events(tag):
    """the EXONanoAOD of the chunk (the reference line of oos_refs.txt, as pair_census.py reads it): event -> row"""
    if tag not in _REF:
        toks = [l.split() for l in open(os.path.join(FROZEN, "out_of_sample", "oos_refs.txt")) if l.split() and l.split()[0] == tag][-1]
        refs = toks[toks.index("--ref") + 1:]
        refs = refs[:next((i for i, t in enumerate(refs) if t.startswith("--")), len(refs))]
        a = ak.concatenate([uproot.open(f)["Events"].arrays(TRUTH_BR) for f in refs])
        _REF[tag] = (a, {int(e): i for i, e in enumerate(ak.to_numpy(a.event))})
    return _REF[tag]


def truth_details(tag, event, idx, zd):
    """the DSA muon (pT, pT error, charge), the good PF muons assigned to its dark photon (as pair_census.py assigns them:
    nearest generated muon of any two-muon dark photon, dR < 0.3), the dark photon's two generated muons (pT, charge, dR to
    the DSA muon), and the generated muon of the charge label (truth_g3d.py: nearest final-state muon of the DSA muon's
    charge within dR < 0.3) with pT(DSA) / its pT; dR_diff = dR to the dark photon's muon of the other charge minus dR to
    the one of the same charge."""
    a, ix = ref_events(tag)
    r = a[ix[event]]
    pdg, st, mom = (ak.to_numpy(r[c]) for c in ("GenPart_pdgId", "GenPart_status", "GenPart_genPartIdxMother"))
    gpt, geta, gphi = (ak.to_numpy(r[c]) for c in ("GenPart_pt", "GenPart_eta", "GenPart_phi"))
    mus = np.flatnonzero((abs(pdg) == 13) & (st == 1))
    anc = {}
    for g in mus:
        m = mom[g]
        while m >= 0 and pdg[m] == pdg[g]:
            m = mom[m]
        if m >= 0 and abs(pdg[m]) == 32:
            anc.setdefault(int(m), []).append(int(g))
    zds = {k: v for k, v in anc.items() if len(v) == 2}
    allg = [g for v in zds.values() for g in v]
    q = lambda g: int(-np.sign(pdg[g]))
    de, dp, dq, dpt = float(r.DSAMuon_eta[idx]), float(r.DSAMuon_phi[idx]), int(r.DSAMuon_charge[idx]), float(r.DSAMuon_pt[idx])
    dr = lambda g, e, p: float(np.hypot(e - geta[g], dphi(p, gphi[g])))
    gens = [dict(pt=round(float(gpt[g]), 2), charge=q(g), dR=round(dr(g, de, dp), 4)) for g in zds.get(zd, [])]
    pfs = []
    for i in range(len(r.Muon_pt)):
        if not (r.Muon_looseId[i] > 0 and r.Muon_pt[i] > 5 and abs(r.Muon_eta[i]) < 2.4 and r.Muon_trkNumDTHits[i] + r.Muon_trkNumCSCHits[i] > 3):
            continue
        if not allg:
            continue
        d = [dr(g, float(r.Muon_eta[i]), float(r.Muon_phi[i])) for g in allg]
        j = int(np.argmin(d))
        if d[j] < 0.3 and allg[j] in zds.get(zd, []):
            pfs.append(dict(idx=i, pt=round(float(r.Muon_pt[i]), 2), charge=int(r.Muon_charge[i])))
    cands = [(dr(g, de, dp), g) for g in mus if q(g) == dq]
    lab = min(cands)[1] if cands and min(cands)[0] < 0.3 else -1
    same = [x for x in gens if x["charge"] == dq]
    other = [x for x in gens if x["charge"] != dq]
    return dict(dsa_pt=round(dpt, 2), dsa_ptErr=round(float(r.DSAMuon_ptErr[idx]), 2), dsa_charge=dq, pf_same_zd=pfs, gen=gens,
                label_gen_pt=round(float(gpt[lab]), 2) if lab >= 0 else None, label_gen_in_zd=bool(lab in zds.get(zd, [])),
                pt_ratio=round(dpt / float(gpt[lab]), 3) if lab >= 0 else None,
                dR_diff=round(other[0]["dR"] - same[0]["dR"], 4) if len(same) == 1 and len(other) == 1 else None)


def last_raw(path, ch):
    rows, cur = {}, None
    for l in open(path):
        if l.startswith("== "):
            cur = l[3:].strip(); rows[cur] = []
        elif l.strip():
            rows[cur].append(int(re.search(r"raw (\d+)", l).group(1)))
    return rows[ch][-1]


def main():
    ap = argparse.ArgumentParser()
    for x in ("--runs", "--census", "--out"):
        ap.add_argument(x, required=True)
    a = ap.parse_args()
    D = pd.read_parquet(os.path.join(a.census, "census_dsa.parquet"))
    Dd = pd.read_parquet(os.path.join(a.census, "census_disagreements.parquet"))
    D = D[D.tag.str.startswith("O")]
    Dd = Dd[Dd.set == "52 chunks"]
    rows, totals = [], []
    for pkg in sorted(d for d in os.listdir(a.runs) if os.path.isdir(os.path.join(a.runs, d))):
        tags = sorted({os.path.basename(f)[:-len("_ref_events.parquet")] for f in glob.glob(os.path.join(a.runs, pkg, "*_ref_events.parquet"))})
        if len(tags) != 52:
            sys.exit(f"{pkg}: {len(tags)} chunks with event lists, expected 52")
        for t in tags:
            E = {}
            for fl in ("ref", "G2"):
                p = os.path.join(a.runs, pkg, f"{t}_{fl}")
                if "RESULT: OK" not in open(p + ".log").read():
                    sys.exit(f"{pkg} {t} {fl}: no RESULT: OK")
                E[fl] = pd.read_parquet(p + "_events.parquet")
                for ch in ("base", "4mu", "2mu2e", "base_sr", "4mu_sr", "2mu2e_sr"):
                    n, c = int((E[fl].channel == ch).sum()), last_raw(p + "_cutflow.txt", ch)
                    if n != c:
                        sys.exit(f"{pkg} {t} {fl} {ch}: {n} listed events, cutflow {c}")
                    totals.append(dict(package=pkg, tag=t, flavour=fl, channel=ch, events=n))
            for ch in CHANNELS:
                ev = {fl: E[fl][E[fl].channel == ch].set_index("event") for fl in E}
                for e in sorted(set(ev["ref"].index) ^ set(ev["G2"].index)):
                    move = "ours loses it" if e in ev["ref"].index else "ours gains it"
                    lj = {}
                    for fl in ("ref", "G2"):
                        if e in ev[fl].index:
                            r = ev[fl].loc[e]
                            lj[fl] = json.dumps([[int(p_), int(d_), int(el), int(ph)] for p_, d_, el, ph in
                                                 zip(r.lj_pfMu_n, r.lj_dsaMu_n, r.lj_electron_n, r.lj_photon_n)])
                            lj[fl + "_dsa_pt"] = json.dumps([[round(float(x), 2) for x in y] for y in r.lj_dsa_pt])
                        else:
                            lj[fl], lj[fl + "_dsa_pt"] = "", ""
                    dm = Dd[(Dd.tag == t) & (Dd.event == e)]
                    muons = [dict(idx=int(m.idx), ours_decision=m.ours_decision, cls=m["class"], direction=m.direction,
                                  count_direction=m.count_direction, trigger_case=m.trigger_case, charge_label=int(m.charge_label),
                                  gen_pt=round(float(m.gen_pt), 2), gen_lxy=round(float(m.gen_lxy), 3), zd=int(m.zd),
                                  removing=json.loads(m.trig_ours if not m.keep_ours else m.trig_ref),
                                  truth=truth_details(t, int(e), int(m.idx), int(m.zd))) for _, m in dm.iterrows()]
                    rows.append(dict(package=pkg, channel=ch, tag=t, event=int(e), move=move, n_dsa_differ=len(muons),
                                     dsa=json.dumps(muons), lj_ref=lj["ref"], lj_ours=lj["G2"], lj_ref_dsa_pt=lj["ref_dsa_pt"],
                                     lj_ours_dsa_pt=lj["G2_dsa_pt"], event_dsa_in_census=int(((D.tag == t) & (D.event == e)).sum())))
    out = pd.DataFrame(rows)
    out.to_parquet(a.out, index=False)
    T = pd.DataFrame(totals)
    T.to_parquet(a.out.replace(".parquet", "_totals.parquet"), index=False)
    s = T.groupby(["package", "channel", "flavour"]).events.sum().unstack()
    print(s.to_string())
    print(out.groupby(["package", "channel", "move"]).size().to_string())


if __name__ == "__main__":
    main()
