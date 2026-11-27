#!/usr/bin/env python3
"""Count recoTracks displacedStandAloneMuons and slimmedDisplacedMuons in the first N events of a MiniAOD file.
  python3 central_dsa_count.py FILE [N]"""
import sys
from DataFormats.FWLite import Events, Handle
ht = Handle("std::vector<reco::Track>"); hp = Handle("std::vector<pat::Muon>")
n = int(sys.argv[2]) if len(sys.argv) > 2 else 200
ne = nt = npat = nextra = 0
for i, e in enumerate(Events(sys.argv[1])):
    if i >= n: break
    e.getByLabel("displacedStandAloneMuons", ht); e.getByLabel("slimmedDisplacedMuons", hp)
    ne += 1; nt += ht.product().size(); npat += hp.product().size()
    nextra += sum(1 for t in ht.product() if t.extra().isNonnull() and t.extra().isAvailable())
print(f"events {ne}  DSA tracks {nt}  slimmedDisplacedMuons {npat}  DSA tracks with available TrackExtra {nextra}")
