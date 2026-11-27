"""Gen-level transverse decay length of the muons from the ALP and DSAMuon multiplicity, first N events of an EXONano file.
Usage: python3 gen_lxy.py <root:// url> [N]"""
import sys, uproot, awkward as ak, numpy as np
url = sys.argv[1]; N = int(sys.argv[2]) if len(sys.argv) > 2 else 10000
t = uproot.open(url, handler=uproot.source.xrootd.XRootDSource, timeout=120)["Events"]
a = t.arrays(["GenPart_pdgId", "GenPart_vx", "GenPart_vy", "GenPart_genPartIdxMother", "GenPart_pt", "GenPart_eta", "nDSAMuon"], entry_stop=N)
pid, mi = a.GenPart_pdgId, a.GenPart_genPartIdxMother
mpid = ak.where(mi >= 0, pid[ak.where(mi >= 0, mi, 0)], 0)
mu = (abs(pid) == 13) & (abs(mpid) != 13)
ux, cnt = np.unique(ak.to_numpy(ak.flatten(abs(mpid[mu]))), return_counts=True)
print("mother |pdgId| of muons (not from a muon):", dict(zip(ux.tolist(), cnt.tolist())))
alp = 54  # ALP pdgId in these samples (dominant muon mother)
sel = mu & (abs(mpid) == alp)
lxy = ak.to_numpy(ak.flatten(np.hypot(a.GenPart_vx, a.GenPart_vy)[sel]))
eta = ak.to_numpy(ak.flatten(a.GenPart_eta[sel])); pt = ak.to_numpy(ak.flatten(a.GenPart_pt[sel]))
print(f"ALP pdgId {alp}: {len(lxy)} muons in {N} events; lxy quantiles [cm] 10/25/50/75/90%:", np.round(np.quantile(lxy, [.1, .25, .5, .75, .9]), 2))
acc = (abs(eta) < 2.4) & (pt > 5)
for lo, hi in ((0, 1), (1, 10), (10, 100), (100, 300), (300, 1e9)):
    print(f"  lxy {lo}-{hi} cm: {np.sum((lxy >= lo) & (lxy < hi) & acc)} muons with pt>5, |eta|<2.4")
print("mean nDSAMuon per event:", float(ak.mean(a.nDSAMuon)))
