# Generator production vertices in a MiniAOD-made ntuple (simulation): are GenPart_vx/vy/vz filled and displaced
# for the dark-photon daughters? Compared with the as-produced central-format ntuple of the same signal point.
import sys, numpy as np, awkward as ak, uproot
for path in sys.argv[1:]:
    t = uproot.open(path)["Events"]
    need = ["GenPart_pdgId", "GenPart_status", "GenPart_genPartIdxMother", "GenPart_vx", "GenPart_vy", "GenPart_vz"]
    miss = [b for b in need if b not in t.keys()]
    print("==", path.split("/")[-1], "events", t.num_entries, "missing", miss)
    if miss: continue
    a = t.arrays(need)
    n = int(ak.sum(ak.num(a.GenPart_pdgId)))
    zero = (a.GenPart_vx == 0) & (a.GenPart_vy == 0) & (a.GenPart_vz == 0)
    print("   GenPart rows", n, "all-zero vertex", int(ak.sum(zero)))
    mom = a.GenPart_genPartIdxMother
    mpid = ak.where(mom >= 0, a.GenPart_pdgId[ak.where(mom >= 0, mom, 0)], 0)
    for lab, sel in (("status-1 muons from pdgId 32", (abs(a.GenPart_pdgId) == 13) & (a.GenPart_status == 1) & (mpid == 32)),
                     ("status-1 muons, any mother", (abs(a.GenPart_pdgId) == 13) & (a.GenPart_status == 1)),
                     ("pdgId 32", a.GenPart_pdgId == 32)):
        lxy = ak.to_numpy(ak.flatten(np.hypot(a.GenPart_vx, a.GenPart_vy)[sel]))
        if len(lxy) == 0: print("   %-32s n 0" % lab); continue
        q = np.quantile(lxy, [0.1, 0.5, 0.9])
        print("   %-32s n %5d  lxy cm q10 %.4f q50 %.4f q90 %.4f  frac > 0.1 cm %.3f" % (lab, len(lxy), q[0], q[1], q[2], float(np.mean(lxy > 0.1))))
    print("   pdgId counts of mothers of status-1 muons:", dict(zip(*[x.tolist() for x in np.unique(ak.to_numpy(ak.flatten(mpid[(abs(a.GenPart_pdgId) == 13) & (a.GenPart_status == 1)])), return_counts=True)])))
