"""Muon_trkNumPixelHits of an LLPNanoAOD file against Muon_numberOfValidPixelHits of the ntuple made from the
MiniAOD of the same events, muon by muon. usage: python -I pixel_columns_same_event.py LLPNANO OURS"""
import sys
import numpy as np
import awkward as ak
import uproot

ref, ours = sys.argv[1], sys.argv[2]
tr, to = uproot.open(ref)["Events"], uproot.open(ours)["Events"]
ID = ["run", "luminosityBlock", "event"]
r = tr.arrays(ID + ["Muon_pt", "Muon_eta", "Muon_trkNumPixelHits", "Muon_trkNumTrkLayers", "Muon_isGlobal", "Muon_isTracker"])
o = to.arrays(ID + ["Muon_pt", "Muon_eta", "Muon_numberOfValidPixelHits", "Muon_trkNumPixelHits", "Muon_isGlobal", "Muon_isTracker"])
key = lambda a: (ak.to_numpy(a.run).astype(np.int64) << 44) | (ak.to_numpy(a.luminosityBlock).astype(np.int64) << 32) | (ak.to_numpy(a.event).astype(np.int64) & 0xFFFFFFFF)
kr, ko = key(r), key(o)
print("events: LLPNanoAOD %d, ours %d, unique keys %d / %d" % (len(kr), len(ko), len(np.unique(kr)), len(np.unique(ko))))
common, ir, io = np.intersect1d(kr, ko, return_indices=True)
r, o = r[ir], o[io]
same_n = ak.num(r.Muon_pt) == ak.num(o.Muon_pt)
print("common events %d, with the same number of muons %d" % (len(common), int(ak.sum(same_n))))
r, o = r[same_n], o[same_n]
dpt = ak.to_numpy(ak.flatten(abs(r.Muon_pt - o.Muon_pt) / r.Muon_pt))
print("muons compared %d; relative pT difference: max %.2e, above 1e-3: %d" % (len(dpt), dpt.max() if len(dpt) else 0, int((dpt > 1e-3).sum())))
a = ak.to_numpy(ak.flatten(r.Muon_trkNumPixelHits)).astype(int)
b = ak.to_numpy(ak.flatten(o.Muon_numberOfValidPixelHits)).astype(int)
stored = ak.to_numpy(ak.flatten(o.Muon_trkNumPixelHits)).astype(int)
inner = ak.to_numpy(ak.flatten(o.Muon_isGlobal | o.Muon_isTracker))
print("ours, stored Muon_trkNumPixelHits: values", dict(zip(*[x.tolist() for x in np.unique(stored, return_counts=True)])))
print("equal: %d of %d" % (int((a == b).sum()), len(a)))
print("LLPNanoAOD -1: %d, of which ours 0: %d; of which global or tracker in ours: %d" % (int((a == -1).sum()), int(((a == -1) & (b == 0)).sum()), int(((a == -1) & inner).sum())))
other = (a != b) & ~((a == -1) & (b == 0))
print("other differences: %d" % int(other.sum()))
if other.sum():
    u, c = np.unique(np.stack([a[other], b[other]], 1), axis=0, return_counts=True)
    print("  (LLPNanoAOD, ours): count ->", [(tuple(x), int(n)) for x, n in zip(u.tolist(), c)][:12])
# the three cuts that read the column, per muon
for name, f in (("<= 2", lambda x: x <= 2), ("> 2", lambda x: x > 2)):
    print("cut %-5s same decision for %d of %d muons" % (name, int((f(a) == f(b)).sum()), len(a)))
