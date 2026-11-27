#!/usr/bin/env python3
"""Hit-pattern entries of displacedStandAloneMuons tracks that report no valid muon hit.
Usage: python3 zero_hit_pattern.py <file.root> [nevents]. Prints, for the first such tracks, each entry's
(det: 1 tracker / 2 muon, subdet, hit type: 0 valid, 1 missing, 2 inactive, 3 bad) and a tally over the events."""
import sys, collections
import ROOT
ROOT.gROOT.SetBatch(True); ROOT.gSystem.Load("libFWCoreFWLite.so"); ROOT.FWLiteEnabler.enable()
from DataFormats.FWLite import Events, Handle
HP = ROOT.reco.HitPattern
h = Handle("std::vector<reco::Track>")
tally = collections.Counter(); ntr = nzero = 0; shown = 0
for i, ev in enumerate(Events(sys.argv[1])):
    if i >= (int(sys.argv[2]) if len(sys.argv) > 2 else 2000):
        break
    ev.getByLabel("displacedStandAloneMuons", h)
    for t in h.product():
        ntr += 1
        hp = t.hitPattern()
        if hp.numberOfValidMuonHits() > 0:
            continue
        nzero += 1
        ent = []
        for k in range(hp.numberOfAllHits(HP.TRACK_HITS)):
            p = hp.getHitPattern(HP.TRACK_HITS, k)
            e = ("mu" if HP.muonHitFilter(p) else ("trk" if HP.trackerHitFilter(p) else "other"), HP.getSubStructure(p), HP.getHitType(p))
            ent.append(e); tally[e] += 1
        if shown < 3:
            shown += 1
            print("pt %.2f eta %.2f ndof %.0f chi2/ndof %.1f entries:" % (t.pt(), t.eta(), t.ndof(), t.normalizedChi2()), ent)
print("tracks", ntr, "with no valid muon hit", nzero)
print("tally (kind, subdetector, hit type: 0 valid 1 missing 2 inactive 3 bad):", dict(tally))
