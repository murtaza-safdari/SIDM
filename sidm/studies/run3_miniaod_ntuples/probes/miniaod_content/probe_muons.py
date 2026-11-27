#!/usr/bin/env python3
"""Part B: per-object probe of the displaced-muon products and of slimmedMuons in one MiniAOD file (FWLite).

Usage (inside a CMSSW_15_0_22 environment):
    python3 probe_muons.py <file.root> <out_prefix> [--nevents 2000] [--examples 6]
Writes <out_prefix>.json (counters and pT/eta samples) and <out_prefix>_examples.txt (per-muon dumps of
recHits and chamber/segment matches for standalone-type displaced muons and the nearest slimmedMuons entry).

Collections probed when present: pat::Muon slimmedMuons, slimmedDisplacedMuons; reco::Track
displacedStandAloneMuons, displacedGlobalMuons, displacedTracks, standAloneMuons; reco::TrackExtra and
TrackingRecHit collections slimmedMuonTrackExtras, slimmedDisplacedMuonTrackExtras; DT/CSC segment
RangeMaps under the labels slimmedMuons and slimmedDisplacedMuons; offlineSlimmedPrimaryVertices.
"""
import argparse, json, math, sys
import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.gSystem.Load("libFWCoreFWLite.so")
ROOT.FWLiteEnabler.enable()
from DataFormats.FWLite import Events, Handle

DT, CSC, RPC, GEM = 1, 2, 3, 4
SUBDET = {1: "DT", 2: "CSC", 3: "RPC", 4: "GEM", 5: "ME0"}
PT_EDGES = [0, 3.5, 5, 10, 20, 30, 50, 100, 1e9]

ap = argparse.ArgumentParser()
ap.add_argument("file"); ap.add_argument("out")
ap.add_argument("--nevents", type=int, default=2000)
ap.add_argument("--examples", type=int, default=6)
args = ap.parse_args()

def mkh(t):
    return Handle(t)

H = {
    "slimmedMuons": ("std::vector<pat::Muon>", mkh("std::vector<pat::Muon>")),
    "slimmedDisplacedMuons": ("std::vector<pat::Muon>", mkh("std::vector<pat::Muon>")),
    "displacedStandAloneMuons": ("std::vector<reco::Track>", mkh("std::vector<reco::Track>")),
    "displacedGlobalMuons": ("std::vector<reco::Track>", mkh("std::vector<reco::Track>")),
    "displacedTracks": ("std::vector<reco::Track>", mkh("std::vector<reco::Track>")),
    "standAloneMuons": ("std::vector<reco::Track>", mkh("std::vector<reco::Track>")),
    "extras:slimmedMuonTrackExtras": ("std::vector<reco::TrackExtra>", mkh("std::vector<reco::TrackExtra>")),
    "extras:slimmedDisplacedMuonTrackExtras": ("std::vector<reco::TrackExtra>", mkh("std::vector<reco::TrackExtra>")),
    "hits:slimmedMuonTrackExtras": ("edm::OwnVector<TrackingRecHit>", mkh("edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit> >")),
    "hits:slimmedDisplacedMuonTrackExtras": ("edm::OwnVector<TrackingRecHit>", mkh("edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit> >")),
    "dtseg:slimmedMuons": ("DTRecSegment4DCollection", mkh("edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D> >,edm::ClonePolicy<DTRecSegment4D> >")),
    "dtseg:slimmedDisplacedMuons": ("DTRecSegment4DCollection", mkh("edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D> >,edm::ClonePolicy<DTRecSegment4D> >")),
    "cscseg:slimmedMuons": ("CSCSegmentCollection", mkh("edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment> >,edm::ClonePolicy<CSCSegment> >")),
    "cscseg:slimmedDisplacedMuons": ("CSCSegmentCollection", mkh("edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment> >,edm::ClonePolicy<CSCSegment> >")),
    "pv": ("std::vector<reco::Vertex>", mkh("std::vector<reco::Vertex>")),
}
LABEL = {"pv": "offlineSlimmedPrimaryVertices"}

def get(ev, key):
    lab = LABEL.get(key, key.split(":")[-1])
    h = H[key][1]
    try:
        ev.getByLabel(lab, h)
        if h.isValid():
            return h.product()
    except Exception:
        pass
    return None

def ref_state(r):
    try:
        nn = bool(r.isNonnull())
    except Exception:
        return "error"
    if not nn:
        return "null"
    try:
        return "available" if r.isAvailable() else "nonnull_unavailable"
    except Exception:
        return "nonnull_unavailable"

def hp_counts(t):
    hp = t.hitPattern()
    d = dict(dt=hp.numberOfValidMuonDTHits(), csc=hp.numberOfValidMuonCSCHits(),
             rpc=hp.numberOfValidMuonRPCHits(), mu=hp.numberOfValidMuonHits(),
             stations=hp.muonStationsWithValidHits(), dtst=hp.dtStationsWithValidHits(),
             cscst=hp.cscStationsWithValidHits(), pix=hp.numberOfValidPixelHits(), trk=hp.numberOfValidTrackerHits())
    try:
        d["gem"] = hp.numberOfValidMuonGEMHits()
    except Exception:
        d["gem"] = None
    return d

def cov_ok(t):
    try:
        c = [t.covariance(i, i) for i in range(5)]
        return all(x > 0 and math.isfinite(x) for x in c)
    except Exception:
        return False

def extra_info(t):
    """State of the TrackExtra and, if reachable, the valid muon recHits (subdet, rawId, local x, y)."""
    st = ref_state(t.extra())
    hits = None
    if st == "available":
        hits = []
        try:
            n = t.recHitsSize()
            for i in range(n):
                r = t.recHit(i)
                if not r.isAvailable():
                    hits.append(("unavailable", 0, 0, 0.0, 0.0)); continue
                h = r.get()
                did = h.geographicalId()
                valid = h.isValid()
                if did.det() == 2 and valid:
                    lp = h.localPosition()
                    hits.append(("mu", did.subdetId(), did.rawId(), lp.x(), lp.y()))
                else:
                    hits.append(("other" if valid else "invalid", did.subdetId(), did.rawId(), 0.0, 0.0))
        except Exception as e:
            hits = [("error:" + str(e)[:60], 0, 0, 0.0, 0.0)]
    return st, hits

def seg_counts(hits):
    nd = sum(1 for h in hits if h[0] == "mu" and h[1] == DT)
    nc = sum(1 for h in hits if h[0] == "mu" and h[1] == CSC)
    return nd, nc

def shared_segments(hits, mu):
    """DSAMuonTableProducer::getMatches rule: a valid DT/CSC recHit of the DSA track counts when the PAT muon
    has a chamber match with the same rawId and a segment match within 1e-6 cm in local x and y."""
    nd = nc = 0
    if hits is None:
        return None
    for h in hits:
        if h[0] != "mu" or h[1] not in (DT, CSC):
            continue
        for cm in mu.matches():
            if cm.id.rawId() != h[2]:
                continue
            for sm in cm.segmentMatches:
                if abs(sm.x - h[3]) < 1e-6 and abs(sm.y - h[4]) < 1e-6:
                    if h[1] == DT: nd += 1
                    else: nc += 1
                    break
    return nd, nc

ARB = None
def shared_from_matches(dmu, mu, arbitrated=False):
    """Approximation without recHits: segment matches of the displaced muon (chamber rawId, local x, y) that
    the PAT muon also lists, within 1e-6 cm in x and y. Each displaced-muon segment match counted once.
    arbitrated=True keeps only the displaced muon's segment matches flagged BestInChamberByDR and
    BelongsToTrackByDR (the segments the muon identification assigns to this muon)."""
    global ARB
    if ARB is None:
        ARB = (ROOT.reco.MuonSegmentMatch.BestInChamberByDR, ROOT.reco.MuonSegmentMatch.BelongsToTrackByDR)
    nd = nc = 0
    for dcm in dmu.matches():
        sub = ROOT.DetId(dcm.id.rawId()).subdetId()
        if sub not in (DT, CSC):
            continue
        for dsm in dcm.segmentMatches:
            if arbitrated and not (dsm.isMask(ARB[0]) and dsm.isMask(ARB[1])):
                continue
            hit = False
            for cm in mu.matches():
                if cm.id.rawId() != dcm.id.rawId():
                    continue
                for sm in cm.segmentMatches:
                    if abs(sm.x - dsm.x) < 1e-6 and abs(sm.y - dsm.y) < 1e-6:
                        hit = True; break
                if hit: break
            if hit:
                if sub == DT: nd += 1
                else: nc += 1
    return nd, nc

def passes_displaced_id(t):
    """DSAMuonTableProducer::passesDisplacedID (Muon POG displaced ID), from hit pattern, chi2 and pT error."""
    hp = t.hitPattern()
    v = hp.numberOfValidMuonCSCHits() + hp.numberOfValidMuonDTHits()
    if v <= 12:
        return False
    if not (hp.numberOfValidMuonCSCHits() != 0 or hp.numberOfValidMuonDTHits() > 18):
        return False
    return t.normalizedChi2() < 2.5 and t.ptError() / t.pt() < 1

def chamber_name(raw):
    d = ROOT.DetId(raw)
    if d.det() != 2:
        return "det%d" % d.det()
    s = d.subdetId()
    if s == DT:
        c = ROOT.DTChamberId(raw)
        return "DT W%+d MB%d S%02d" % (c.wheel(), c.station(), c.sector())
    if s == CSC:
        c = ROOT.CSCDetId(raw)
        return "CSC ME%s%d/%d ch%02d L%d" % ("+" if c.endcap() == 1 else "-", c.station(), c.ring(), c.chamber(), c.layer())
    if s == RPC:
        return "RPC %d" % raw
    if s == GEM:
        return "GEM %d" % raw
    return "mu%d %d" % (s, raw)

def mtype(mu):
    if mu.isGlobalMuon():
        return "global"
    if mu.isTrackerMuon():
        return "tracker_not_global"
    if mu.isStandAloneMuon():
        return "standalone_only"
    return "other"

def dR(e1, p1, e2, p2):
    dp = abs(p1 - p2)
    if dp > math.pi: dp = 2 * math.pi - dp
    return math.hypot(e1 - e2, dp)

def same_track(a, b):
    return (a.charge() == b.charge() and abs(a.pt() - b.pt()) / max(a.pt(), 1e-9) < 1e-4
            and abs(a.eta() - b.eta()) < 1e-4 and abs(a.phi() - b.phi()) < 1e-4)

def ptbin(pt):
    for lo, hi in zip(PT_EDGES[:-1], PT_EDGES[1:]):
        if lo <= pt < hi:
            return "%g-%g" % (lo, hi) if hi < 1e8 else ">%g" % lo
    return "?"

def inc(d, *keys, by=1):
    for k in keys[:-1]:
        d = d.setdefault(k, {})
    d[keys[-1]] = d.get(keys[-1], 0) + by

S = {"file": args.file, "nevents": 0, "present": {}, "per_event_counts": {}, "pat": {}, "tracks": {},
     "dsa_link": {}, "segments": {}, "pt": {}, "abseta_max": {}}
examples = []
events = Events(args.file)
for iev, ev in enumerate(events):
    if iev >= args.nevents:
        break
    S["nevents"] += 1
    prod = {k: get(ev, k) for k in H}
    for k, v in prod.items():
        inc(S["present"], k, 1 if v is not None else 0)
        if v is not None and not k.startswith(("dtseg", "cscseg", "hits")):
            inc(S["per_event_counts"], k, "sum", by=v.size())
            inc(S["per_event_counts"], k, "events_with_any", 1 if v.size() > 0 else 0)
    for k in ("dtseg:slimmedMuons", "dtseg:slimmedDisplacedMuons", "cscseg:slimmedMuons", "cscseg:slimmedDisplacedMuons", "hits:slimmedMuonTrackExtras", "hits:slimmedDisplacedMuonTrackExtras"):
        v = prod[k]
        if v is not None:
            inc(S["segments"], k, "sum", by=v.size())
    # ---------- pat::Muon collections
    for coll in ("slimmedMuons", "slimmedDisplacedMuons"):
        mus = prod[coll]
        if mus is None:
            continue
        for mu in mus:
            ty = mtype(mu)
            P = S["pat"].setdefault(coll, {}).setdefault(ty, {})
            inc(P, "n")
            S["pt"].setdefault(coll + ":" + ty, []).append(round(mu.pt(), 3))
            k = coll + ":" + ty
            S["abseta_max"][k] = max(S["abseta_max"].get(k, 0), abs(mu.eta()))
            for acc in ("innerTrack", "outerTrack", "globalTrack", "standAloneMuon", "muonBestTrack"):
                try:
                    r = getattr(mu, acc)()
                    stt = ref_state(r)
                except Exception:
                    stt = "error"
                inc(P, "ref", acc, stt)
            inc(P, "matches_valid", str(bool(mu.isMatchesValid())))
            for acc in ("innerTrack", "globalTrack"):
                r = getattr(mu, acc)()
                if ref_state(r) == "available":
                    inc(P, "extra_of_" + acc, ref_state(r.get().extra()))
            nch = mu.matches().size()
            nseg = sum(cm.segmentMatches.size() for cm in mu.matches())
            inc(P, "n_chamber_matches_sum", by=nch); inc(P, "n_segment_matches_sum", by=nseg)
            inc(P, "has_segment_match", str(nseg > 0))
            inc(P, "numberOfMatchedStations_sum", by=mu.numberOfMatchedStations())
            segref = {"dt_nonnull": 0, "dt_available": 0, "csc_nonnull": 0, "csc_available": 0}
            for cm in mu.matches():
                for sm in cm.segmentMatches:
                    if sm.dtSegmentRef.isNonnull():
                        segref["dt_nonnull"] += 1
                        if sm.dtSegmentRef.isAvailable(): segref["dt_available"] += 1
                    if sm.cscSegmentRef.isNonnull():
                        segref["csc_nonnull"] += 1
                        if sm.cscSegmentRef.isAvailable(): segref["csc_available"] += 1
            for kk, vv in segref.items():
                inc(P, "segment_refs", kk, by=vv)
            # standalone track of the muon
            sa = None
            for acc in ("standAloneMuon", "outerTrack"):
                r = getattr(mu, acc)()
                if ref_state(r) == "available":
                    sa = r.get(); break
            if sa is None:
                continue
            inc(P, "sa", "reachable")
            inc(P, "sa", "cov_ok", 1 if cov_ok(sa) else 0)
            hc = hp_counts(sa)
            for kk in ("dt", "csc", "rpc", "gem", "mu", "stations"):
                if hc[kk] is not None:
                    inc(P, "sa_hitpattern_sum", kk, by=hc[kk])
            inc(P, "sa", "hitpattern_has_muon_hits", 1 if hc["mu"] > 0 else 0)
            est, hits = extra_info(sa)
            inc(P, "sa_extra", est)
            if est == "available":
                for lab in ("slimmedDisplacedMuonTrackExtras", "slimmedMuonTrackExtras"):
                    ex, hh = prod["extras:" + lab], prod["hits:" + lab]
                    k = sa.extra().key()
                    try:
                        same_ex = ex is not None and k < ex.size() and ex[k].outerPosition() == sa.outerPosition() and ex[k].innerPosition() == sa.innerPosition()
                    except Exception:
                        same_ex = False
                    same_hit = False
                    try:
                        if hh is not None and sa.recHitsSize() > 0:
                            r0 = sa.recHit(0); kk = r0.key()
                            same_hit = kk < hh.size() and hh[kk].geographicalId().rawId() == r0.get().geographicalId().rawId() and hh[kk].localPosition() == r0.get().localPosition()
                    except Exception:
                        same_hit = False
                    inc(P, "sa_extra_held_in", lab, 1 if same_ex else 0)
                    inc(P, "sa_rechits_held_in", lab, 1 if same_hit else 0)
            if hits is not None:
                inc(P, "sa", "with_rechits", 1 if len(hits) > 0 else 0)
                for h in hits:
                    inc(P, "sa_rechit_kinds", h[0] + ":" + SUBDET.get(h[1], str(h[1])))
                nd, nc = seg_counts(hits)
                # compare with hit pattern stations
                inc(P, "segcount_vs_hitpattern", "dtseg==dtStations", 1 if nd == hc["dtst"] else 0)
                inc(P, "segcount_vs_hitpattern", "cscseg==cscStations", 1 if nc == hc["cscst"] else 0)
                inc(P, "segcount_vs_hitpattern", "compared", 1)
                inc(P, "segcount_sum", "dt", by=nd); inc(P, "segcount_sum", "csc", by=nc)
                inc(P, "segcount_sum", "dtStations", by=hc["dtst"]); inc(P, "segcount_sum", "cscStations", by=hc["cscst"])
            inc(P, "sa_extra_by_pt", ptbin(mu.pt()), est)
            # examples: standalone-type displaced muons with reachable recHits, next to the nearest slimmedMuons entry
            if coll == "slimmedDisplacedMuons" and ty == "standalone_only" and hits and len(examples) < args.examples and prod["slimmedMuons"] is not None:
                best = None
                for j, pm in enumerate(prod["slimmedMuons"]):
                    d = dR(sa.eta(), sa.phi(), pm.eta(), pm.phi())
                    if best is None or d < best[0]:
                        best = (d, j, pm)
                if best is not None and best[0] < 0.5:
                    pm = best[2]
                    lines = ["event %d:%d:%d  displaced SA-only muon pt=%.2f eta=%.3f phi=%.3f q=%d; standalone track pt=%.2f; hitPattern DT=%d CSC=%d RPC=%d stations=%d; extra=%s"
                             % (ev.object().id().run(), ev.object().id().luminosityBlock(), ev.object().id().event(), mu.pt(), mu.eta(), mu.phi(), mu.charge(), sa.pt(), hc["dt"], hc["csc"], hc["rpc"], hc["stations"], est)]
                    lines.append("  recHits of the displaced standalone track (valid muon hits):")
                    for h in hits:
                        if h[0] == "mu":
                            lines.append("    %-8s rawId=%d  %-26s local x=%9.4f y=%9.4f" % (SUBDET.get(h[1]), h[2], chamber_name(h[2]), h[3], h[4]))
                    lines.append("  nearest slimmedMuons[%d] dR=%.3f pt=%.2f eta=%.3f phi=%.3f type=%s matchesValid=%s nMatchedStations=%d" % (best[1], best[0], pm.pt(), pm.eta(), pm.phi(), mtype(pm), pm.isMatchesValid(), pm.numberOfMatchedStations()))
                    for cm in pm.matches():
                        segs = ", ".join("(x=%.4f y=%.4f %s)" % (sm.x, sm.y, "segRef" if (sm.dtSegmentRef.isNonnull() or sm.cscSegmentRef.isNonnull()) else "noRef") for sm in cm.segmentMatches)
                        lines.append("    match rawId=%d %-26s track x=%9.4f y=%9.4f  segments: %s" % (cm.id.rawId(), chamber_name(cm.id.rawId()), cm.x, cm.y, segs or "none"))
                    sh = shared_segments(hits, pm)
                    nd, nc = seg_counts(hits)
                    lines.append("  -> DSA segments from recHits: DT=%d CSC=%d; shared with slimmedMuons[%d] by the DSAMuonTableProducer rule: DT=%d CSC=%d" % (nd, nc, best[1], sh[0], sh[1]))
                    # the displaced muon's own matches for comparison
                    own = []
                    for cm in mu.matches():
                        own.append("%s(%d seg)" % (chamber_name(cm.id.rawId()), cm.segmentMatches.size()))
                    lines.append("  displaced muon's own chamber matches: " + ("; ".join(own) if own else "none"))
                    examples.append("\n".join(lines))
    # ---------- reco::Track collections
    for coll in ("displacedStandAloneMuons", "displacedGlobalMuons", "displacedTracks", "standAloneMuons"):
        trks = prod[coll]
        if trks is None:
            continue
        T = S["tracks"].setdefault(coll, {})
        for t in trks:
            inc(T, "n")
            S["pt"].setdefault(coll, []).append(round(t.pt(), 3))
            S["abseta_max"][coll] = max(S["abseta_max"].get(coll, 0), abs(t.eta()))
            inc(T, "cov_ok", 1 if cov_ok(t) else 0)
            hc = hp_counts(t)
            inc(T, "hitpattern_has_muon_hits", 1 if hc["mu"] > 0 else 0)
            inc(T, "hitpattern_has_tracker_hits", 1 if hc["trk"] > 0 else 0)
            for kk in ("dt", "csc", "rpc", "gem", "mu", "stations", "dtst", "cscst"):
                if hc[kk] is not None:
                    inc(T, "hitpattern_sum", kk, by=hc[kk])
            if coll == "displacedStandAloneMuons" and hc["mu"] == 0 and T.get("zero_mu_examples", 0) < 5:
                inc(T, "zero_mu_examples")
                T.setdefault("zero_mu_list", []).append(dict(pt=round(t.pt(), 2), eta=round(t.eta(), 3), ndof=t.ndof(), chi2n=round(t.normalizedChi2(), 2),
                    all_hits=t.hitPattern().numberOfAllHits(0), lost_mu=t.hitPattern().numberOfLostMuonHits(), bad_mu=t.hitPattern().numberOfBadMuonHits()))
            inc(T, "extra", ref_state(t.extra()))
    # ---------- link: displacedStandAloneMuons tracks -> standalone track of a slimmedDisplacedMuons / slimmedMuons entry
    dsa = prod["displacedStandAloneMuons"]
    if dsa is not None:
        for t in dsa:
            L = S["dsa_link"]
            b = ptbin(t.pt())
            inc(L, "n", b)
            sel = t.pt() > 10 and abs(t.eta()) < 2.4 and passes_displaced_id(t)
            if sel:
                inc(L, "sel_n", b)
            pms0 = prod["slimmedMuons"]
            ndr = min([dR(m.eta(), m.phi(), t.eta(), t.phi()) for m in pms0] or [9.9]) if pms0 is not None else 9.9
            drb = "<0.1" if ndr < 0.1 else ("0.1-0.3" if ndr < 0.3 else ">0.3")
            found = None
            for coll in ("slimmedDisplacedMuons", "slimmedMuons"):
                mus = prod[coll]
                if mus is None:
                    continue
                for mu in mus:
                    for acc in ("standAloneMuon", "outerTrack"):
                        r = getattr(mu, acc)()
                        if ref_state(r) != "available":
                            continue
                        if same_track(r.get(), t):
                            found = (coll, mtype(mu), ref_state(r.get().extra()), mu, r.get())
                            break
                    if found: break
                if found: break
            if found:
                inc(L, "identical_in", found[0], b)
                inc(L, "identical_in_by_type", found[0] + ":" + found[1], 1)
                inc(L, "identical_extra", found[0] + ":" + found[2], b)
                if sel:
                    inc(L, "sel_identical", b)
                    if found[2] == "available":
                        inc(L, "sel_reachable", b)
                pms = prod["slimmedMuons"]
                if found[0] == "slimmedDisplacedMuons" and pms is not None:
                    dmu, satrk = found[3], found[4]
                    approx = [sum(shared_from_matches(dmu, pms[j])) for j in range(min(5, pms.size()))]
                    am1 = max(approx) if approx else -1
                    inc(L, "approx_muonMatch1_gt0", b, 1 if am1 > 0 else 0)
                    if found[2] == "available":
                        est, hits = extra_info(satrk)
                        exact = [sum(shared_segments(hits, pms[j])) for j in range(min(5, pms.size()))]
                        em1 = max(exact) if exact else -1
                        nd, nc = seg_counts(hits)
                        hc = hp_counts(satrk)
                        inc(L, "exact_gt0_by_nearest_slimmedMuon_dR", drb, 1 if em1 > 0 else 0)
                        if sel:
                            inc(L, "sel_exact_gt0_by_nearest_slimmedMuon_dR", drb, 1 if em1 > 0 else 0)
                        inc(L, "exact_vs_approx", "n", 1)
                        inc(L, "exact_vs_approx", "equal", 1 if em1 == am1 else 0)
                        inc(L, "exact_vs_approx", "exact_gt0", 1 if em1 > 0 else 0)
                        inc(L, "exact_vs_approx", "approx_gt0", 1 if am1 > 0 else 0)
                        inc(L, "exact_vs_approx", "both_gt0", 1 if (em1 > 0 and am1 > 0) else 0)
                        inc(L, "exact_vs_approx", "diff_" + str(am1 - em1), 1)
                        arb = [sum(shared_from_matches(dmu, pms[j], True)) for j in range(min(5, pms.size()))]
                        bm1 = max(arb) if arb else -1
                        inc(L, "exact_vs_arbitrated", "n", 1)
                        inc(L, "exact_vs_arbitrated", "equal", 1 if em1 == bm1 else 0)
                        inc(L, "exact_vs_arbitrated", "exact_gt0", 1 if em1 > 0 else 0)
                        inc(L, "exact_vs_arbitrated", "arb_gt0", 1 if bm1 > 0 else 0)
                        inc(L, "exact_vs_arbitrated", "both_gt0", 1 if (em1 > 0 and bm1 > 0) else 0)
                        inc(L, "exact_vs_arbitrated", "diff_" + str(bm1 - em1), 1)
                        # the muonMatch1 > 2/3 criterion with segments from recHits (CSC counted correctly)
                        den = max(nd + nc, 1)
                        inc(L, "exact_frac_gt_2_3", 1 if em1 / den > 2.0 / 3.0 else 0)
                        inc(L, "arb_frac_gt_2_3_same", 1 if ((em1 / den > 2.0 / 3.0) == (bm1 / den > 2.0 / 3.0)) else 0)
                        # thresholds of the sidm "all" cross-cleaning on muonMatch1 / nSegments (0.34 and 1), for the
                        # exact count and for the arbitrated count over (a) the recHit segment count and (b) the
                        # station count from the hit pattern, the route that needs no recHits
                        dst = max(hc["dtst"] + hc["cscst"], 1)
                        for thr, key in ((0.34, "f034"), (1.0, "f1")):
                            ref = em1 > 0 and em1 / den >= thr
                            a_den = bm1 > 0 and bm1 / den >= thr
                            a_st = bm1 > 0 and bm1 / dst >= thr
                            for grp in (("all", "sel") if sel else ("all",)):
                                inc(L, "xclean_" + key, grp, "n", 1)
                                inc(L, "xclean_" + key, grp, "exact_pass", 1 if ref else 0)
                                inc(L, "xclean_" + key, grp, "arb_recHitDen_same", 1 if a_den == ref else 0)
                                inc(L, "xclean_" + key, grp, "arb_stationDen_same", 1 if a_st == ref else 0)
                        inc(L, "segcount", "n", 1)
                        inc(L, "segcount", "dt==dtStations", 1 if nd == hc["dtst"] else 0)
                        inc(L, "segcount", "csc==cscStations", 1 if nc == hc["cscst"] else 0)
                        inc(L, "segcount", "dtdiff_" + str(hc["dtst"] - nd), 1)
                        inc(L, "segcount", "cscdiff_" + str(hc["cscst"] - nc), 1)
            else:
                # loose: any standalone track of a displaced muon within dR < 0.05
                loose = False
                mus = prod["slimmedDisplacedMuons"]
                if mus is not None:
                    for mu in mus:
                        r = mu.standAloneMuon()
                        if ref_state(r) == "available" and dR(r.get().eta(), r.get().phi(), t.eta(), t.phi()) < 0.05:
                            loose = True; break
                inc(L, "not_identical_loose_dR005_displaced", b, 1 if loose else 0)
                near_prompt = False
                pms = prod["slimmedMuons"]
                if pms is not None:
                    for mu in pms:
                        if dR(mu.eta(), mu.phi(), t.eta(), t.phi()) < 0.1:
                            near_prompt = True; break
                inc(L, "not_identical_slimmedMuon_within_dR01", b, 1 if near_prompt else 0)
                hc = hp_counts(t)
                inc(L, "not_identical_has_muon_hits", b, 1 if hc["mu"] > 0 else 0)
                inc(L, "not_identical", b)
                inc(L, "not_identical_nearest_slimmedMuon_dR", drb)
                if sel:
                    inc(L, "sel_not_identical_nearest_slimmedMuon_dR", drb)
json.dump(S, open(args.out + ".json", "w"))
open(args.out + "_examples.txt", "w").write(("\n\n".join(examples) if examples else "no standalone-only displaced muon with reachable recHits near a slimmedMuons entry") + "\n")
print("done", args.file, S["nevents"], "events;", len(examples), "examples")
