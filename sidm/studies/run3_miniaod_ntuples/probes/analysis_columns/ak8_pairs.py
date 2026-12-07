"""Are the AK8 jet-candidate pairs the same after SaveAK4JetConstituents, up to the order of PFCand?
usage: ak8_pairs.py OLD.root NEW.root"""
import sys, collections
import uproot
def pairs(fn):
    t = uproot.open(fn)["Events"]
    a = t.arrays(["FatJetPFCand_jetIdx", "FatJetPFCand_pfCandIdx", "PFCand_pt", "PFCand_eta", "PFCand_phi", "PFCand_pdgId"], library="np")
    out = []
    for j, c, pt, eta, phi, pid in zip(*(a[k] for k in ("FatJetPFCand_jetIdx", "FatJetPFCand_pfCandIdx", "PFCand_pt", "PFCand_eta", "PFCand_phi", "PFCand_pdgId"))):
        out.append(collections.Counter((int(jj), round(float(pt[cc]), 2), round(float(eta[cc]), 3), round(float(phi[cc]), 3), int(pid[cc])) for jj, cc in zip(j, c)))
    return out
o, n = pairs(sys.argv[1]), pairs(sys.argv[2])
same = sum(x == y for x, y in zip(o, n))
no, nn = sum(sum(x.values()) for x in o), sum(sum(y.values()) for y in n)
print(f"events {len(o)}: AK8 pair sets equal in {same}; pairs old {no}, new {nn}")
print("pairs only in old, all events:", sum(sum((x - y).values()) for x, y in zip(o, n)))
for i, (x, y) in enumerate(zip(o, n)):
    if x != y:
        print(f"  first differing event {i}: only old {sum((x - y).values())}, only new {sum((y - x).values())}; e.g. {list((y - x).items())[:2]} {list((x - y).items())[:2]}")
        break
