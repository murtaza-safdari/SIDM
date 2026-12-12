"""The custom photon identification ('Custom Cutbased') on a Run 3 bitmap: decision with the bit positions the
processor uses (those of the 2018 Fall17V2 bitmap) against the positions of the Run 3 bitmap.
usage: python -I photon_id_bits.py FILE [FILE ...]   (EXONanoAOD or the ntuples made from MiniAOD)

Two bits per cut; a cut passes the loose point when its value is >= 1 (check_variablePhoton).
2018 (Fall17V2):          MinPt 0, SC eta 2, H/E 4, sigma_ietaieta 6, charged iso 8, neutral iso 10, photon iso 12
Run 3 (RunIIIWinter22V1): MinPt 0, SC eta 2, sigma_ietaieta 4, H/E 6, charged iso 8, ECAL-cluster iso 10, HCAL-cluster iso 12
The 2018 selection leaves out sigma_ietaieta and the photon isolation, i.e. the pairs at bits 6 and 12."""
import sys
import numpy as np
import awkward as ak
import uproot

def passes(bitmap, skip):
    ok = np.ones(len(bitmap), dtype=bool)
    for start in (0, 2, 4, 6, 8, 10, 12):
        if start not in skip:
            ok &= ((bitmap >> start) & 0b11) >= 1
    return ok

tot = {}
title = set()
for f in sys.argv[1:]:
    t = uproot.open(f)["Events"]
    title.add(t["Photon_vidNestedWPBitmap"].title)
    a = t.arrays(["Photon_pt", "Photon_eta", "Photon_pixelSeed", "Photon_vidNestedWPBitmap"])
    sel = (a.Photon_pt > 20) & (abs(a.Photon_eta) < 2.5) & ~a.Photon_pixelSeed
    b = ak.to_numpy(ak.flatten(a.Photon_vidNestedWPBitmap[sel])).astype(np.int64)
    as_coded = passes(b, skip=(6, 12))    # the 2018 positions on a Run 3 bitmap: leaves out H/E and HCAL-cluster iso
    run3 = passes(b, skip=(4, 10))        # the Run 3 positions: leaves out sigma_ietaieta and ECAL-cluster iso
    name = f.split("/")[-1]
    key = "m(Zd) 0.25 GeV" if "MDp-0p25" in name else ("m(Zd) 1.2 GeV" if "MDp-1p2" in name else "other")
    for k in (key, "all"):
        d = tot.setdefault(k, np.zeros(4, dtype=int))
        d += np.array([len(b), as_coded.sum(), run3.sum(), (as_coded != run3).sum()])
for ti in title:
    print("bitmap:", ti)
print("%-16s %8s %22s %22s %18s" % ("files", "photons", "pass, 2018 positions", "pass, Run 3 positions", "decision differs"))
for k, d in sorted(tot.items()):
    print("%-16s %8d %14d (%5.1f%%) %14d (%5.1f%%) %10d (%4.1f%%)" % (k, d[0], d[1], 100 * d[1] / d[0], d[2], 100 * d[2] / d[0], d[3], 100 * d[3] / d[0]))
