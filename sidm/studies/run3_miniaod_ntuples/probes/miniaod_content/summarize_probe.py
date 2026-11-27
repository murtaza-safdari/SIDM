#!/usr/bin/env python3
"""Part B tables from the probe outputs. Usage: python3 summarize_probe.py <probe_dir> > probe_summary.md
Reads <probe_dir>/<era>_<tag>.json written by probe_muons.py. Fractions are k/n with the 68% Wilson
score interval (binomial)."""
import json, math, os, sys

D = sys.argv[1] if len(sys.argv) > 1 else "probe"
ORDER = ["2024_data", "2024_data_prompt", "2024_data_prompt_run383033", "2024_mc", "2023_data", "2023_mc", "2022_data", "2022_mc", "2018_data", "2018_mc"]
PTB = ["0-3.5", "3.5-5", "5-10", "10-20", "20-30", "30-50", "50-100", ">100"]

def wilson(k, n, z=1.0):
    if n == 0:
        return float("nan"), float("nan"), float("nan")
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return p, c - h, c + h

def F(k, n):
    if n == 0:
        return "-"
    p, lo, hi = wilson(k, n)
    return "%.3f [%.3f, %.3f] (%d/%d)" % (p, lo, hi, k, n)

def g(d, *keys, default=0):
    for k in keys:
        if not isinstance(d, dict) or k not in d:
            return default
        d = d[k]
    return d

def yes(d):  # counter dict {"1": a, "0": b} -> (a, a+b)
    if not isinstance(d, dict):
        return 0, 0
    return d.get("1", 0), d.get("1", 0) + d.get("0", 0)

def q(v, f):
    if not v:
        return float("nan")
    v = sorted(v)
    return v[min(len(v) - 1, int(f * len(v)))]

S = {}
for k in ORDER:
    fn = os.path.join(D, k + ".json")
    if os.path.exists(fn):
        S[k] = json.load(open(fn))

out = []
P = out.append
P("# Part B: per-object probe of the muon products in central MiniAOD\n")
P("Produced by `probe_muons.py` (FWLite, CMSSW_15_0_22) on the first 2000 events of each file listed in "
  "`files_selected.txt`; tables by `summarize_probe.py`. Fractions: k/n with the 68% Wilson interval.\n")

P("## B1. Products present and multiplicities (mean per event)\n")
cols = ["slimmedMuons", "slimmedDisplacedMuons", "displacedStandAloneMuons", "displacedGlobalMuons", "displacedTracks", "extras:slimmedDisplacedMuonTrackExtras"]
P("| file | events | " + " | ".join(cols) + " |")
P("|---|---|" + "---|" * len(cols))
for k, s in S.items():
    n = s["nevents"]
    row = []
    for c in cols:
        if g(s, "present", c, "1") == 0:
            row.append("absent")
        else:
            row.append("%.2f" % (g(s, "per_event_counts", c, "sum") / n))
    P("| %s | %d | %s |" % (k, n, " | ".join(row)))
P("\nSegment collections stored with the muons (DT 4D / CSC segments, sum over events): ")
for k, s in S.items():
    P("- %s: %s" % (k, ", ".join("%s %d" % (c, g(s, "segments", c, "sum")) for c in sorted(s["segments"]))))

P("\n## B2. pT and |eta| by muon type (to read off thresholds)\n")
P("| file | collection:type | n | min pT | 1% | 50% | frac pT<3.5 | frac pT<5 | max abs(eta) |")
P("|---|---|---|---|---|---|---|---|---|")
for k, s in S.items():
    for c in sorted(s["pt"]):
        v = s["pt"][c]
        P("| %s | %s | %d | %.2f | %.2f | %.1f | %.3f | %.3f | %.2f |" % (k, c, len(v), min(v), q(v, 0.01), q(v, 0.5),
          sum(1 for x in v if x < 3.5) / len(v), sum(1 for x in v if x < 5) / len(v), s["abseta_max"].get(c, float("nan"))))

P("\n## B3. Standalone track of pat::Muon entries: reachability, covariance, hit pattern, TrackExtra\n")
P("`reachable` = standAloneMuon() (else outerTrack()) non-null and available; `cov` = all five diagonal covariance "
  "elements positive; `muon hits` = hitPattern().numberOfValidMuonHits() > 0; `extra` = TrackExtra available, so that "
  "recHits can be read; `held in` = the TrackExtra found at the same key in that collection.\n")
P("| file | collection:type | n | reachable | cov | muon hits | extra available | extra held in slimmedDisplacedMuonTrackExtras | extra held in slimmedMuonTrackExtras | innerTrack extra | globalTrack extra |")
P("|---|---|---|---|---|---|---|---|---|---|---|")
for k, s in S.items():
    for coll, types in s["pat"].items():
        for ty, d in types.items():
            n = d["n"]
            r = g(d, "sa", "reachable")
            cv = g(d, "sa", "cov_ok", "1")
            mh = g(d, "sa", "hitpattern_has_muon_hits", "1")
            ex = g(d, "sa_extra", "available")
            h1 = g(d, "sa_extra_held_in", "slimmedDisplacedMuonTrackExtras", "1")
            h2 = g(d, "sa_extra_held_in", "slimmedMuonTrackExtras", "1")
            ie = g(d, "extra_of_innerTrack", default={})
            ge = g(d, "extra_of_globalTrack", default={})
            P("| %s | %s:%s | %d | %s | %s | %s | %s | %s | %s | %s | %s |" % (k, coll, ty, n, F(r, n), F(cv, r), F(mh, r), F(ex, r), F(h1, ex), F(h2, ex),
              F(ie.get("available", 0), sum(ie.values())), F(ge.get("available", 0), sum(ge.values()))))

P("\n### B3b. TrackExtra of the standalone track by muon pT, standalone-only displaced muons\n")
P("| file | " + " | ".join(PTB) + " |")
P("|---|" + "---|" * len(PTB))
for k, s in S.items():
    d = g(s, "pat", "slimmedDisplacedMuons", "standalone_only", "sa_extra_by_pt", default=None)
    if not d:
        continue
    P("| %s | %s |" % (k, " | ".join("%d/%d" % (d.get(b, {}).get("available", 0), sum(d.get(b, {}).values())) for b in PTB)))

P("\n### B3c. Valid recHits of standalone tracks with an available TrackExtra (sum over tracks)\n")
for k, s in S.items():
    for coll, types in s["pat"].items():
        for ty, d in types.items():
            if "sa_rechit_kinds" in d:
                P("- %s %s:%s: %s" % (k, coll, ty, ", ".join("%s %d" % (a, b) for a, b in sorted(d["sa_rechit_kinds"].items()))))

P("\n## B4. Chamber and segment matches stored on pat::Muon\n")
P("`segment refs available` = segment matches whose DT/CSC segment Ref resolves in this file (segments are stored only "
  "for muons above the slimmer's `segmentsMuonSelection`); the local x, y of every segment match are stored regardless.\n")
P("| file | collection:type | n | matches valid | >=1 segment match | mean matched stations | segment refs non-null | segment refs available |")
P("|---|---|---|---|---|---|---|---|")
for k, s in S.items():
    for coll, types in s["pat"].items():
        for ty, d in types.items():
            n = d["n"]
            sr = d.get("segment_refs", {})
            nn = sr.get("dt_nonnull", 0) + sr.get("csc_nonnull", 0)
            av = sr.get("dt_available", 0) + sr.get("csc_available", 0)
            P("| %s | %s:%s | %d | %s | %s | %.2f | %d | %s |" % (k, coll, ty, n, F(g(d, "matches_valid", "True"), n), F(g(d, "has_segment_match", "True"), n),
              d.get("numberOfMatchedStations_sum", 0) / max(n, 1), nn, F(av, nn)))

P("\n## B5. displacedStandAloneMuons (reco::Track) and its link to slimmedDisplacedMuons\n")
P("`identical` = the track equals the standalone track (standAloneMuon() or outerTrack()) of a slimmedDisplacedMuons "
  "entry in charge and in pT (relative 1e-4), eta and phi (1e-4). `recHits reachable` = that standalone track has an "
  "available TrackExtra.\n")
P("| file | n | cov | extra available | muon hits | identical to a displaced muon's standalone track | recHits reachable (of all) | not identical, slimmedMuons within dR<0.1 | not identical, displaced standalone track within dR<0.05 |")
P("|---|---|---|---|---|---|---|---|---|")
for k, s in S.items():
    t = g(s, "tracks", "displacedStandAloneMuons", default=None)
    if not t:
        continue
    n = t["n"]
    L = s["dsa_link"]
    idn = sum(sum(v.values()) for v in L.get("identical_in", {}).values())
    rh = sum(v for kk, dd in L.get("identical_extra", {}).items() if kk.endswith(":available") for v in dd.values())
    ni = sum(L.get("not_identical", {}).values())
    npr = sum(v.get("1", 0) for v in L.get("not_identical_slimmedMuon_within_dR01", {}).values())
    nld = sum(v.get("1", 0) for v in L.get("not_identical_loose_dR005_displaced", {}).values())
    P("| %s | %d | %s | %s | %s | %s | %s | %s | %s |" % (k, n, F(g(t, "cov_ok", "1"), n), F(g(t, "extra", "available"), n), F(g(t, "hitpattern_has_muon_hits", "1"), n),
      F(idn, n), F(rh, n), F(npr, ni), F(nld, ni)))
P("\n### B5b. By DSA pT: identical to a displaced muon's standalone track / recHits reachable / total\n")
P("| file | " + " | ".join(PTB) + " |")
P("|---|" + "---|" * len(PTB))
for k, s in S.items():
    L = s.get("dsa_link", {})
    if not L:
        continue
    cells = []
    for b in PTB:
        n = L.get("n", {}).get(b, 0)
        i = sum(L.get("identical_in", {}).get(c, {}).get(b, 0) for c in L.get("identical_in", {}))
        r = sum(dd.get(b, 0) for kk, dd in L.get("identical_extra", {}).items() if kk.endswith(":available"))
        cells.append("%d / %d / %d" % (i, r, n))
    P("| %s | %s |" % (k, " | ".join(cells)))
P("\n### B5c. DSA tracks passing the analysis object cuts that need no cross-cleaning (pT > 10 GeV, abs(eta) < 2.4, displaced ID)\n")
P("| file | n | identical to a displaced muon's standalone track | recHits reachable | not identical: nearest slimmedMuons dR < 0.1 / 0.1-0.3 / > 0.3 |")
P("|---|---|---|---|---|")
for k, s in S.items():
    L = s.get("dsa_link", {})
    n = sum(L.get("sel_n", {}).values())
    if not n:
        continue
    i = sum(L.get("sel_identical", {}).values()); r = sum(L.get("sel_reachable", {}).values())
    nd = L.get("sel_not_identical_nearest_slimmedMuon_dR", {})
    P("| %s | %d | %s | %s | %d / %d / %d |" % (k, n, F(i, n), F(r, n), nd.get("<0.1", 0), nd.get("0.1-0.3", 0), nd.get(">0.3", 0)))
P("\nBy pT (identical / recHits reachable / n):\n")
P("| file | " + " | ".join(PTB[3:]) + " |")
P("|---|" + "---|" * len(PTB[3:]))
for k, s in S.items():
    L = s.get("dsa_link", {})
    if not L.get("sel_n"):
        continue
    P("| %s | %s |" % (k, " | ".join("%d / %d / %d" % (L.get("sel_identical", {}).get(b, 0), L.get("sel_reachable", {}).get(b, 0), L["sel_n"].get(b, 0)) for b in PTB[3:])))

P("\n### B5d. Is a DSA track far from every slimmedMuons entry free of shared segments? (tracks with recHits, exact muonMatch1)\n")
P("Fraction with exact muonMatch1 > 0, by the distance (at the reference point) to the nearest slimmedMuons entry.\n")
P("| file | all: dR<0.1 | 0.1-0.3 | >0.3 | analysis cuts: dR<0.1 | 0.1-0.3 | >0.3 |")
P("|---|---|---|---|---|---|---|")
for k, s in S.items():
    L = s.get("dsa_link", {})
    a = L.get("exact_gt0_by_nearest_slimmedMuon_dR")
    if not a:
        continue
    b = L.get("sel_exact_gt0_by_nearest_slimmedMuon_dR", {})
    P("| %s | %s | %s | %s | %s | %s | %s |" % (k, F(*yes(a.get("<0.1"))), F(*yes(a.get("0.1-0.3"))), F(*yes(a.get(">0.3"))), F(*yes(b.get("<0.1"))), F(*yes(b.get("0.1-0.3"))), F(*yes(b.get(">0.3")))))

P("\nType of the displaced muon whose standalone track is identical: ")
for k, s in S.items():
    L = s.get("dsa_link", {})
    if L.get("identical_in_by_type"):
        P("- %s: %s" % (k, ", ".join("%s %d" % (a, b.get("1", 0)) for a, b in L["identical_in_by_type"].items())))
P("\nDSA tracks with no valid muon hit in the hit pattern, examples (pt, eta, ndof, normalized chi2, all hits): ")
for k, s in S.items():
    t = g(s, "tracks", "displacedStandAloneMuons", default=None)
    if t and t.get("zero_mu_list"):
        P("- %s: %s" % (k, "; ".join("%(pt)s, %(eta)s, %(ndof)s, %(chi2n)s, %(all_hits)s" % z for z in t["zero_mu_list"][:3])))

P("\n## B6. Segment counts and the DSA-to-PF-muon shared-segment count from stored information\n")
P("On DSA tracks identical to a displaced muon's standalone track with recHits reachable:\n"
  "- `nDT == dtStations`: number of valid DT recHits (segments) equals hitPattern().dtStationsWithValidHits(); same for CSC.\n"
  "- `muonMatch1 exact`: the DSAMuonTableProducer::getMatches rule applied to the stored recHits and to the segment matches of the first five slimmedMuons.\n"
  "- `all matches`: the same count formed from the displaced muon's own chamber/segment matches instead of its recHits (no recHits needed); "
  "`arbitrated`: only its segment matches flagged BestInChamberByDR and BelongsToTrackByDR.\n")
P("| file | n | nDT == dtStations | nCSC == cscStations | muonMatch1: all matches == exact | arbitrated == exact | (exact>0) == (arbitrated>0) | exact/nSeg > 2/3 agrees with arbitrated |")
P("|---|---|---|---|---|---|---|---|")
for k, s in S.items():
    L = s.get("dsa_link", {})
    sc = L.get("segcount")
    if not sc:
        continue
    n = g(sc, "n", "1")
    ea = L.get("exact_vs_approx", {}); eb = L.get("exact_vs_arbitrated", {})
    nb = g(eb, "n", "1")
    agree_gt0 = nb - (g(eb, "exact_gt0", "1") - g(eb, "both_gt0", "1")) - (g(eb, "arb_gt0", "1") - g(eb, "both_gt0", "1"))
    P("| %s | %d | %s | %s | %s | %s | %s | %s |" % (k, n, F(g(sc, "dt==dtStations", "1"), n), F(g(sc, "csc==cscStations", "1"), n),
      F(g(ea, "equal", "1"), g(ea, "n", "1")), F(g(eb, "equal", "1"), nb), F(agree_gt0, nb), F(*yes(L.get("arb_frac_gt_2_3_same")))))
P("\n### B6b. The cross-cleaning thresholds of the analysis on muonMatch1 / nSegments\n")
P("Same tracks as B6. `exact` = fraction with muonMatch1 >= 1 and muonMatch1 / nSegments at or above the threshold, both from recHits "
  "(CSC segments counted correctly). Agreement of that decision when muonMatch1 is replaced by the arbitrated count, "
  "with nSegments from recHits (`recHit den.`) or from hitPattern dtStationsWithValidHits + cscStationsWithValidHits (`station den.`, needs no recHits). "
  "`analysis cuts` = the subset with pT > 10 GeV, abs(eta) < 2.4, displaced ID.\n")
P("| file | group | n | frac >= 0.34: exact | agree, recHit den. | agree, station den. | frac >= 1: exact | agree, recHit den. | agree, station den. |")
P("|---|---|---|---|---|---|---|---|---|")
for k, s in S.items():
    L = s.get("dsa_link", {})
    if "xclean_f034" not in L:
        continue
    for grp in ("all", "sel"):
        a = g(L, "xclean_f034", grp, default=None); b = g(L, "xclean_f1", grp, default=None)
        if not a:
            continue
        n = g(a, "n", "1")
        P("| %s | %s | %d | %s | %s | %s | %s | %s | %s |" % (k, "all with recHits" if grp == "all" else "analysis cuts", n,
          F(g(a, "exact_pass", "1"), n), F(g(a, "arb_recHitDen_same", "1"), n), F(g(a, "arb_stationDen_same", "1"), n),
          F(g(b, "exact_pass", "1"), n), F(g(b, "arb_recHitDen_same", "1"), n), F(g(b, "arb_stationDen_same", "1"), n)))
P("\nDifference (arbitrated - exact) of muonMatch1: ")
for k, s in S.items():
    eb = s.get("dsa_link", {}).get("exact_vs_arbitrated")
    if eb:
        P("- %s: %s" % (k, ", ".join("%s: %d" % (a[5:], b["1"]) for a, b in sorted(eb.items(), key=lambda x: (len(x[0]), x[0])) if a.startswith("diff_"))))
print("\n".join(out))
