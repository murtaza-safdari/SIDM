"""Values of the muon pixel-hit and tracker-layer columns in the first events of a NanoAOD-format file.
usage (in a CMSSW environment, for the ROOT with xrootd): python3 column_values.py FILE [N_EVENTS]"""
import sys
import ROOT

ROOT.gROOT.SetBatch(True)
f = ROOT.TFile.Open(sys.argv[1])
n_events = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
t = f.Get("Events")
print("events in the file", t.GetEntries(), "; read", min(n_events, t.GetEntries()))
for b in ("Muon_trkNumPixelHits", "Muon_trkNumTrkLayers", "Muon_numberOfValidPixelHits"):
    if not t.GetBranch(b):
        print(b, "absent")
        continue
    h = ROOT.TH1D("h_" + b, "", 12, -1.5, 10.5)
    n = t.Draw(b + ">>h_" + b, "", "goff", n_events)
    print(b, "muons", int(n), "; counts for -1, 0, 1, ..., 7:", [int(h.GetBinContent(i)) for i in range(1, 10)])
