#!/usr/bin/env python3
"""Same-event comparison of displaced standalone (DSA) muon tracks across tiers of one central sample.

Reference rows: EXONanoAOD DSAMuon (one row per AOD displacedStandAloneMuons track, if claim 3 holds).
Compared against, per row, in the same event (run, lumi, event):
  AOD   : recoTracks displacedStandAloneMuons                       (C0 positive control)
  MINI  : recoTracks displacedStandAloneMuons kept in MiniAOD       (the reco::Track collection itself)
  MINI  : patMuons slimmedDisplacedMuons -> standAloneMuon() track, or the muon p4
Identity: same charge, |dpT|/pT < 1e-4, |deta| < 1e-4, |dphi| < 1e-4. Loose: same charge, dR < 0.05.
Losses (DSA rows with no slimmedDisplacedMuons identity match) are classified with the AOD displacedMuons
collection and an emulation of pat::DisplacedMuonFilterProducer (CMSSW_15_0_20,
PhysicsTools/PatAlgos/plugins/DisplacedMuonFilterProducer.cc, minPtSTA = minPtTK = 3.5, minMatches = 2).

Usage (inside a CMSSW >= 15_0 environment, FWLite + uproot):
  python3 compare_dsa.py --nano <file|url> --mini <url> [--aod <url>] --lumis 838,843,844 --out <prefix>
Writes <prefix>.json and <prefix>.md and prints the markdown.
"""
import argparse, json, math, sys, time
from collections import defaultdict
import numpy as np
import uproot, awkward as ak
import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.gSystem.Load("libFWCoreFWLite.so"); ROOT.FWLiteEnabler.enable()
ROOT.gSystem.Load("libDataFormatsFWLite.so")
from DataFormats.FWLite import Events, Handle

ap = argparse.ArgumentParser()
ap.add_argument("--nano", required=True); ap.add_argument("--mini", required=True); ap.add_argument("--aod")
ap.add_argument("--lumis", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--maxevents", type=int, default=-1)
args = ap.parse_args()
LUMIS = set(int(x) for x in args.lumis.split(","))
TOL = 1e-4; LOOSE_DR = 0.05

def dphi(a, b):
    d = a - b
    while d > math.pi: d -= 2 * math.pi
    while d < -math.pi: d += 2 * math.pi
    return d
def ident(a, b):
    return a["q"] == b["q"] and abs(a["pt"] - b["pt"]) / max(a["pt"], 1e-9) < TOL and abs(a["eta"] - b["eta"]) < TOL and abs(dphi(a["phi"], b["phi"])) < TOL
def dr(a, b):
    return math.hypot(a["eta"] - b["eta"], dphi(a["phi"], b["phi"]))
def trk(t):
    hp = t.hitPattern()
    return {"pt": t.pt(), "eta": t.eta(), "phi": t.phi(), "q": t.charge(), "ptErr": t.ptError(), "normChi2": t.normalizedChi2(),
            "dxy": t.dxy(), "dz": t.dz(), "trkNumPlanes": hp.muonStationsWithValidHits(), "trkNumHits": hp.numberOfValidMuonHits(),
            "trkNumDTHits": hp.numberOfValidMuonDTHits(), "trkNumCSCHits": hp.numberOfValidMuonCSCHits(),
            "extra_avail": bool(t.extra().isNonnull() and t.extra().isAvailable())}
def openfile(u):
    if u.startswith("root://"):
        return uproot.open(u, handler=uproot.source.xrootd.XRootDSource, timeout=300)
    return uproot.open(u)

t0 = time.time()
# ---------------- EXONanoAOD ----------------
nt = openfile(args.nano)["Events"]
ids = nt.arrays(["run", "luminosityBlock", "event"], library="np")
sel = np.isin(ids["luminosityBlock"], list(LUMIS))
idx = np.nonzero(sel)[0]
cols = ["pt", "eta", "phi", "charge", "muonMatch1", "nDTSegments", "nCSCSegments", "nSegments", "trkNumCSCHits", "trkNumDTHits",
        "trkNumHits", "trkNumPlanes", "ptErr", "normChi2", "dxy", "dz", "displacedID"]
br = ["DSAMuon_" + c for c in cols] + ["GenPart_pdgId", "GenPart_genPartIdxMother", "GenPart_status", "GenPart_vx", "GenPart_vy",
                                       "GenPart_eta", "GenPart_phi", "GenPart_pt"]
# read contiguous blocks of selected entries
blocks = np.split(idx, np.nonzero(np.diff(idx) != 1)[0] + 1) if len(idx) else []
parts = [nt.arrays(br, entry_start=int(b[0]), entry_stop=int(b[-1]) + 1) for b in blocks]
na = ak.concatenate(parts) if parts else None
nano = {}
for i, ev in enumerate(idx):
    key = (int(ids["run"][ev]), int(ids["luminosityBlock"][ev]), int(ids["event"][ev]))
    rows = []
    n = len(na["DSAMuon_pt"][i])
    for j in range(n):
        r = {c: float(na["DSAMuon_" + c][i][j]) for c in cols}
        r["q"] = int(round(r.pop("charge")))
        rows.append(r)
    # gen muons from the ALP (pdgId 54): first muon below the ALP gives the decay vertex; final state muon gives direction
    pid = ak.to_numpy(na["GenPart_pdgId"][i]); mo = ak.to_numpy(na["GenPart_genPartIdxMother"][i]); st = ak.to_numpy(na["GenPart_status"][i])
    vx = ak.to_numpy(na["GenPart_vx"][i]); vy = ak.to_numpy(na["GenPart_vy"][i])
    geta = ak.to_numpy(na["GenPart_eta"][i]); gphi = ak.to_numpy(na["GenPart_phi"][i])
    gens = []
    for k in range(len(pid)):
        if abs(pid[k]) != 13 or st[k] != 1: continue
        m = k; first = k
        while mo[m] >= 0 and abs(pid[mo[m]]) == 13:
            m = mo[m]; first = m
        if mo[first] >= 0 and abs(pid[mo[first]]) == 54:
            gens.append({"eta": float(geta[k]), "phi": float(gphi[k]), "lxy": float(math.hypot(vx[first], vy[first]))})
    for r in rows:
        best = min(gens, key=lambda g: dr(r, g), default=None)
        r["gen_lxy"] = best["lxy"] if best is not None and dr(r, best) < 0.3 else None
    nano[key] = rows
print(f"nano: {len(nano)} events in lumis {sorted(LUMIS)}, {sum(len(v) for v in nano.values())} DSAMuon rows ({time.time()-t0:.0f}s)", file=sys.stderr)

# ---------------- MiniAOD ----------------
hT = Handle("std::vector<reco::Track>"); hM = Handle("std::vector<pat::Muon>")
mini = {}
nread = 0
for e in Events(args.mini):
    a = e.eventAuxiliary()
    if a.luminosityBlock() not in LUMIS: continue
    key = (a.run(), a.luminosityBlock(), a.event())
    e.getByLabel("displacedStandAloneMuons", hT)
    dsa = [trk(t) for t in hT.product()] if hT.isValid() else None
    e.getByLabel("slimmedDisplacedMuons", hM)
    mus = []
    for m in hM.product():
        sa = m.standAloneMuon()
        avail = bool(sa.isNonnull() and sa.isAvailable())
        mu = {"pt": m.pt(), "eta": m.eta(), "phi": m.phi(), "q": m.charge(), "glb": m.isGlobalMuon(), "trk": m.isTrackerMuon(),
              "sta": m.isStandAloneMuon(), "sa_nonnull": bool(sa.isNonnull()), "sa_avail": avail, "sa": trk(sa.get()) if avail else None}
        mus.append(mu)
    mini[key] = {"dsa": dsa, "mus": mus}
    nread += 1
    if args.maxevents > 0 and nread >= args.maxevents: break
print(f"mini: {len(mini)} events ({time.time()-t0:.0f}s)", file=sys.stderr)

# ---------------- AOD ----------------
aod = {}
if args.aod:
    hR = Handle("std::vector<reco::Muon>")
    nread = 0
    for e in Events(args.aod):
        a = e.eventAuxiliary()
        if a.luminosityBlock() not in LUMIS: continue
        key = (a.run(), a.luminosityBlock(), a.event())
        e.getByLabel("displacedStandAloneMuons", hT)
        dsa = [trk(t) for t in hT.product()]
        e.getByLabel("displacedMuons", hR)
        dmu = []
        for m in hR.product():
            sa = m.standAloneMuon(); it = m.innerTrack()
            d = {"glb": m.isGlobalMuon(), "trk": m.isTrackerMuon(), "sta": m.isStandAloneMuon(), "pt": m.pt(), "eta": m.eta(), "phi": m.phi(), "q": m.charge()}
            d["sa"] = trk(sa.get()) if sa.isNonnull() else None
            d["in_pt"] = it.pt() if it.isNonnull() else None
            nseg = None
            if sa.isNonnull() and not it.isNonnull():
                nseg = 0
                t = sa.get()
                for ih in range(t.recHitsSize()):
                    h = t.recHit(ih)
                    if not h.isValid(): continue
                    did = h.geographicalId()
                    if did.det() == 2 and did.subdetId() in (1, 2): nseg += 1   # DetId::Muon; MuonSubdetId DT=1, CSC=2
            d["nseg"] = nseg
            # emulate pat::DisplacedMuonFilterProducer
            if m.isStandAloneMuon():
                if it.isNonnull(): keep, why = not (it.pt() < 3.5 and sa.pt() < 3.5), "STA+inner, both pT<3.5"
                elif sa.pt() < 3.5: keep, why = False, "STA-only pT<3.5"
                elif nseg < 2: keep, why = False, "STA-only <2 DT/CSC segments"
                else: keep, why = True, ""
            else:
                keep, why = (it.isNonnull() and it.pt() >= 3.5 and m.isTrackerMuon()), "tracker muon cut"
            d["keep"] = keep; d["why"] = "" if keep else why
            dmu.append(d)
        aod[key] = {"dsa": dsa, "dmu": dmu}
        nread += 1
        if args.maxevents > 0 and nread >= args.maxevents: break
    print(f"aod: {len(aod)} events ({time.time()-t0:.0f}s)", file=sys.stderr)

# ---------------- matching ----------------
common = sorted(set(nano) & set(mini) & (set(aod) if args.aod else set(mini)))
print(f"common events: {len(common)}", file=sys.stderr)

def cp(k, n):
    if n == 0: return (None, None, None)
    lo = ROOT.TEfficiency.ClopperPearson(n, k, 0.682689, False); hi = ROOT.TEfficiency.ClopperPearson(n, k, 0.682689, True)
    return (k / n, k / n - lo, hi - k / n)

PT_EDGES = [0, 5, 10, 20, 30, 50, 100, float("inf")]; ETA_EDGES = [0, 0.9, 1.2, 2.4, float("inf")]
LXY_EDGES = [0, 1, 10, 100, 300, 700, float("inf")]
def binlab(v, edges, unit=""):
    for lo, hi in zip(edges[:-1], edges[1:]):
        if lo <= v < hi: return f"[{lo:g},{hi:g}){unit}"
def presel(r):
    # DSA cuts of sidm/configs/selections.yaml (ljsource) without the PF cross-cleaning and the eta-phi veto
    if not (r["pt"] > 10 and abs(r["eta"]) < 2.4 and r["displacedID"] > 0): return "fail (pT>10, |eta|<2.4, displacedID>0)"
    return "pass, muonMatch1==0" if r["muonMatch1"] == 0 else "pass, muonMatch1!=0"
def bins_of(r):
    b = {"all": "all", "pt": binlab(r["pt"], PT_EDGES), "abseta": binlab(abs(r["eta"]), ETA_EDGES)}
    mm = r["muonMatch1"]; frac = mm / max(r["nDTSegments"] + math.ceil(r["trkNumCSCHits"] / 6.0), 1)
    b["muonMatch1"] = "==0" if mm == 0 else ">0"
    b["muonMatch1_frac>2/3"] = "yes" if frac > 2 / 3 else "no"
    b["gen_lxy_cm"] = "no ALP-muon match" if r["gen_lxy"] is None else binlab(r["gen_lxy"], LXY_EDGES)
    b["SIDM_presel"] = presel(r)
    if r["gen_lxy"] is not None and presel(r).startswith("pass"): b["gen_lxy_cm, SIDM presel pass"] = binlab(r["gen_lxy"], LXY_EDGES)
    return b

comparisons = ["aod_dsa", "mini_dsa", "mini_sdm_sa", "mini_sdm_p4", "mini_sdm_any"]
tally = {c: defaultdict(lambda: [0, 0, 0]) for c in comparisons}   # (variable, bin) -> [n, identity, loose-only]
loss_class = defaultdict(int); loss_examples = []
colcheck = defaultdict(lambda: [0, 0, 0.0])   # column -> [n, exactly equal (float32), max |rel diff|]
reverse = defaultdict(int)
nano_rows = 0
for key in common:
    rows = nano[key]; mm = mini[key]; aa = aod.get(key)
    mdsa = mm["dsa"] or []
    sdm_sa = [m["sa"] for m in mm["mus"] if m["sa"] is not None]
    sdm_p4 = mm["mus"]
    for r in rows:
        nano_rows += 1
        res = {}
        def m_of(cands):
            if any(ident(r, c) for c in cands): return 1
            if any(c["q"] == r["q"] and dr(r, c) < LOOSE_DR for c in cands): return 2
            return 0
        if aa is not None: res["aod_dsa"] = m_of(aa["dsa"])
        res["mini_dsa"] = m_of(mdsa)
        res["mini_sdm_sa"] = m_of(sdm_sa)
        res["mini_sdm_p4"] = m_of(sdm_p4)
        res["mini_sdm_any"] = 1 if 1 in (res["mini_sdm_sa"], res["mini_sdm_p4"]) else (2 if 2 in (res["mini_sdm_sa"], res["mini_sdm_p4"]) else 0)
        for var, b in bins_of(r).items():
            for c, v in res.items():
                t = tally[c][(var, b)]; t[0] += 1
                if v == 1: t[1] += 1
                elif v == 2: t[2] += 1
        # column check against the MiniAOD reco::Track with identity
        for c in mdsa:
            if ident(r, c):
                for col in ("pt", "eta", "phi", "ptErr", "normChi2", "dxy", "dz", "trkNumPlanes", "trkNumHits", "trkNumDTHits", "trkNumCSCHits"):
                    x = r[col]; y = float(np.float32(c[col])); cc = colcheck[col]
                    cc[0] += 1; cc[1] += (x == y); cc[2] = max(cc[2], abs(x - c[col]) / max(abs(c[col]), 1e-6))
                break
        # classify the losses of slimmedDisplacedMuons
        if res["mini_sdm_any"] != 1:
            if aa is None: cls = "no AOD"
            else:
                owners = [d for d in aa["dmu"] if d["sa"] is not None and ident(r, d["sa"])]
                if not owners: cls = "DSA track not used by any AOD displacedMuons entry"
                elif any(d["keep"] for d in owners): cls = "in AOD displacedMuons and passes the PAT filter emulation, yet absent"
                else: cls = "removed by PAT DisplacedMuonFilter: " + owners[0]["why"]
            if res["mini_sdm_any"] == 2: cls += " (loose dR match exists)"
            loss_class[cls] += 1
            loss_class[f"{cls} | SIDM presel {presel(r).split(' (')[0]}"] += 1
            if len(loss_examples) < 15:
                loss_examples.append({"event": key, "pt": round(r["pt"], 3), "eta": round(r["eta"], 3), "muonMatch1": r["muonMatch1"],
                                      "nDTSegments": r["nDTSegments"], "trkNumCSCHits": r["trkNumCSCHits"], "trkNumDTHits": r["trkNumDTHits"], "class": cls})
    # reverse: MiniAOD objects without an identity partner among the nano rows
    for c in mdsa:
        reverse["MINI displacedStandAloneMuons track: total"] += 1
        reverse["MINI displacedStandAloneMuons track: TrackExtra available"] += c["extra_avail"]
        if not any(ident(r, c) for r in rows): reverse["MINI displacedStandAloneMuons track: no nano DSAMuon identity match"] += 1
    for m in mm["mus"]:
        typ = "global" if m["glb"] else ("tracker (no global)" if m["trk"] and not m["sta"] else ("standalone-only" if m["sta"] and not m["trk"] else "tracker+standalone (not global)"))
        reverse[f"slimmedDisplacedMuons {typ}: total"] += 1
        if m["sa_nonnull"]: reverse[f"slimmedDisplacedMuons {typ}: standAloneMuon non-null"] += 1
        if m["sa_avail"]: reverse[f"slimmedDisplacedMuons {typ}: standAloneMuon available"] += 1
        if m["sa"] is not None: reverse[f"slimmedDisplacedMuons {typ}: standAloneMuon TrackExtra available"] += m["sa"]["extra_avail"]
        hit = (m["sa"] is not None and any(ident(r, m["sa"]) for r in rows)) or any(ident(r, m) for r in rows)
        if not hit:
            reverse[f"slimmedDisplacedMuons {typ}: no nano DSAMuon identity match"] += 1
            if aa is not None and m["sa"] is not None and any(ident(m["sa"], d) for d in aa["dsa"]):
                reverse[f"slimmedDisplacedMuons {typ}: no nano match but its SA track is an AOD DSA track"] += 1
    if aa is not None:
        for c in aa["dsa"]:
            reverse["AOD displacedStandAloneMuons track: total"] += 1
            if not any(ident(r, c) for r in rows): reverse["AOD displacedStandAloneMuons track: no nano DSAMuon identity match"] += 1
        for d in aa["dmu"]:
            reverse["AOD displacedMuons: total"] += 1
            reverse[f"AOD displacedMuons: PAT filter emulation keeps={d['keep']}"] += 1
    # per-event count check: slimmedDisplacedMuons vs AOD displacedMuons passing the filter emulation
    if aa is not None:
        nk = sum(d["keep"] for d in aa["dmu"]); ns = len(mm["mus"])
        reverse["events where N(slimmedDisplacedMuons) == N(AOD displacedMuons kept by emulation)"] += (nk == ns)
        reverse["events compared"] += 1
    reverse["events where N(MINI DSA tracks) == nDSAMuon"] += (len(mdsa) == len(rows))
    if aa is not None: reverse["events where N(AOD DSA tracks) == nDSAMuon"] += (len(aa["dsa"]) == len(rows))

# ---------------- output ----------------
out = {"inputs": vars(args), "criterion": {"identity_tol": TOL, "loose_dR": LOOSE_DR}, "n_events": len(common), "n_nano_rows": nano_rows,
       "tally": {c: {f"{v}|{b}": {"n": t[0], "identity": t[1], "loose_only": t[2], "frac": cp(t[1], t[0])} for (v, b), t in sorted(tally[c].items())} for c in comparisons},
       "loss_class": dict(loss_class), "loss_examples": loss_examples, "reverse": dict(sorted(reverse.items())),
       "column_check_mini_track_vs_nano": {k: {"n": v[0], "equal_after_float32": v[1], "max_rel_diff": v[2]} for k, v in colcheck.items()}}
json.dump(out, open(args.out + ".json", "w"), indent=1, default=str)
L = []
L.append(f"# DSA retrieval, {len(common)} events (lumis {sorted(LUMIS)}), {nano_rows} EXONanoAOD DSAMuon rows\n")
L.append("Identity: same charge, |dpT|/pT, |deta|, |dphi| < 1e-4. Fractions are identity matches / nano rows, 68% Clopper-Pearson; 'loose' = extra rows matched only with dR < 0.05.\n")
names = {"aod_dsa": "AOD displacedStandAloneMuons (C0)", "mini_dsa": "MiniAOD displacedStandAloneMuons tracks", "mini_sdm_sa": "slimmedDisplacedMuons SA track",
         "mini_sdm_p4": "slimmedDisplacedMuons p4", "mini_sdm_any": "slimmedDisplacedMuons (SA track or p4)"}
for var in ["all", "pt", "abseta", "muonMatch1", "muonMatch1_frac>2/3", "gen_lxy_cm", "SIDM_presel", "gen_lxy_cm, SIDM presel pass"]:
    L.append(f"\n## {var}\n")
    L.append("| bin | n rows | " + " | ".join(names[c] for c in comparisons if tally[c]) + " |")
    L.append("|---|---|" + "---|" * len([c for c in comparisons if tally[c]]))
    bins = sorted({b for (v, b) in tally["mini_dsa"] if v == var}, key=lambda s: (len(s), s))
    for b in bins:
        cells = []
        for c in comparisons:
            if not tally[c]: continue
            n, k, lo = tally[c][(var, b)]
            f, el, eh = cp(k, n)
            cells.append(f"{f:.4f} +{eh:.4f}/-{el:.4f} (loose +{lo})" if f is not None else "-")
        L.append(f"| {b} | {tally['mini_dsa'][(var, b)][0]} | " + " | ".join(cells) + " |")
L.append("\n## Classification of rows not retrieved by slimmedDisplacedMuons\n")
for k, v in sorted(loss_class.items(), key=lambda x: -x[1]): L.append(f"- {k}: {v}")
L.append("\n## Reverse direction and counts\n")
for k, v in sorted(reverse.items()): L.append(f"- {k}: {v}")
L.append("\n## Columns of the MiniAOD reco::Track vs the nano row (identity-matched pairs)\n")
for k, v in out["column_check_mini_track_vs_nano"].items(): L.append(f"- {k}: n={v['n']}, equal after float32 cast={v['equal_after_float32']}, max rel diff={v['max_rel_diff']:.2e}")
open(args.out + ".md", "w").write("\n".join(L) + "\n")
print("\n".join(L))
print(f"done in {time.time()-t0:.0f}s", file=sys.stderr)
