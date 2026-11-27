#!/usr/bin/env python3
"""For MiniAOD recoTracks displacedStandAloneMuons identical to an EXONanoAOD DSAMuon row of the same event:
is the TrackExtra reachable, and do the hit-pattern and track-parameter columns agree with the nano?

  python3 dsa_track_content.py --nano NANO.root --mini MINI.root
"""
import argparse, collections, math
import ROOT
from DataFormats.FWLite import Events, Handle
from compare_dsa import read_nano, key, same, trk

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--nano', required=True); ap.add_argument('--mini', required=True); a = ap.parse_args()
    nano = read_nano(a.nano)
    f = ROOT.TFile.Open(a.nano); t = f.Get("Events")
    extra = {}  # columns not read by read_nano
    cols = ['trkNumHits', 'trkNumDTHits', 'trkNumPlanes', 'dxy', 'dz', 'ptErr', 'normChi2', 'outerEta']
    for ev in t:
        extra[(ev.run, ev.luminosityBlock, ev.event)] = [{c: float(getattr(ev, 'DSAMuon_' + c)[j]) for c in cols} for j in range(ev.nDSAMuon)]
    h = Handle("std::vector<reco::Track>"); c = collections.Counter(); diffs = collections.defaultdict(list)
    for e in Events(a.mini):
        k = key(e); e.getByLabel("displacedStandAloneMuons", h)
        for tt in h.product():
            d = trk(tt)
            js = [j for j, r in enumerate(nano.get(k, [])) if same(d, r)]
            if not js: c['no_nano_row'] += 1; continue
            j = js[0]; r = nano[k][j]; x = extra[k][j]; hp = tt.hitPattern(); c['tracks'] += 1
            c['extra_nonnull'] += tt.extra().isNonnull(); c['extra_available'] += (tt.extra().isNonnull() and tt.extra().isAvailable())
            vals = dict(trkNumHits=hp.numberOfValidMuonHits(), trkNumDTHits=hp.numberOfValidMuonDTHits(),
                        trkNumCSCHits=hp.numberOfValidMuonCSCHits(), trkNumPlanes=hp.muonStationsWithValidHits(),
                        dxy=tt.dxy(), dz=tt.dz(), ptErr=tt.ptError(), normChi2=tt.normalizedChi2())
            for col, v in vals.items():
                ref = r[col] if col in r else x[col]
                ok = (v == ref) if col.startswith('trkNum') else (abs(v - ref) <= 1e-5 * max(1.0, abs(ref)))
                c[f'equal_{col}'] += ok
                if not ok and len(diffs[col]) < 5: diffs[col].append((v, ref))
            c['nano_outerEta_is_-999'] += (x['outerEta'] == -999)
    for kk in sorted(c): print(f"{kk}: {c[kk]}")
    for col, l in diffs.items(): print('first differences', col, l)

if __name__ == '__main__':
    main()
