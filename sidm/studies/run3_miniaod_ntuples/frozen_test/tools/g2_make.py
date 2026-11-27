#!/usr/bin/env python
"""Write the columns of the successor of definition G ("G2") for files of the diagnostic build.

usage: python -I g2_make.py OUT.root DIAG.root [DIAG.root ...]

The definition is the three constants below, evaluated by g2lib.py: the window in which a segment match of a PAT
muon counts as shared with the DSA muon, the outer direction of the PF muon, and the outer direction of the DSA
muon. Everything else is definition G as frozen in commit 2da1fcd0 (stations with DSA hits only, one count per
chamber, nSegments = DT stations + sum of ceil(CSC hits / 6), first five PAT muons, order of the match columns).
The constants are not options: a different value is a different definition, with a different sha256 of this file.

OUT.root has one tree, Events, with the keys, the kinematic and ID columns the comparison scripts read, and two
sets of decision columns, so that both definitions are judged from the same file by the same scripts:
    DSAMuon_G2_*, Muon_g2OuterEta/Phi   the successor
    DSAMuon_G_*,  Muon_gOuterEta/Phi    frozen G, copied from the diagnostic file (not rebuilt)
e.g.  g_vs_ref.py TAG --ref REF.root --g OUT.root --g-prefix G2_ --g-mu-outer g2OuterEta g2OuterPhi
The script refuses a file whose stored frozen columns it cannot rebuild exactly from the auxiliary table, and
after writing it reads OUT.root back through g_vs_ref.load() and compares the decisions with those in memory.
"""
import os
import sys

import awkward as ak
import numpy as np
import uproot

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I does not add the script directory
import g2lib  # noqa: E402
import g_vs_ref as gv  # noqa: E402

G2_WINDOW = "(3 x 5) * max(1, 20/pT)"   # half-widths 3 cm (x) and 5 cm (y), both times max(1, 20 GeV / pT of the DSA muon)
G2_PFDIR = "prop"                       # as in frozen G: the global track's vertex state propagated to the outermost station
G2_DSADIR = "G"                         # as in frozen G
DEC = ["nSegments", "outerEta", "outerPhi"] + g2lib.MATCH


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out, files = sys.argv[1], sys.argv[2:]
    D = g2lib.Diag(files)
    c = D.control()
    print(f"definition: window {G2_WINDOW!r}, PF outer direction {G2_PFDIR!r}, DSA outer direction {G2_DSADIR!r}")
    print(f"events {len(D)} | control (frozen columns rebuilt from the auxiliary table): {c}")
    if c["rows_window_flag_differs"] or c["match_values_differ"]:
        sys.exit("the stored frozen columns are not reproduced from the auxiliary table: nothing written")
    R = D.record(g2lib.WINDOWS[G2_WINDOW], G2_PFDIR, G2_DSADIR)
    S = D.record(stored=True)
    f32 = lambda x: ak.values_astype(x, np.float32)
    dsa = {k: R["DSAMuon_" + k] for k in g2lib.DSA_KIN}
    for k in DEC:
        dsa["G2_" + k] = f32(R["DSAMuon_" + k])
        dsa["G_" + k] = f32(S["DSAMuon_" + k])
    mu = {k: R["Muon_" + k] for k in g2lib.MU_KIN}
    mu["g2OuterEta"], mu["g2OuterPhi"] = f32(R.Muon_outerEta), f32(R.Muon_outerPhi)
    mu["gOuterEta"], mu["gOuterPhi"] = f32(S.Muon_outerEta), f32(S.Muon_outerPhi)
    tree = {k: ak.to_numpy(R[k]) for k in g2lib.KEYS}
    tree["DSAMuon"] = ak.zip(dsa)
    tree["Muon"] = ak.zip(mu)
    with uproot.recreate(out) as f:
        # a TTree with nDSAMuon / DSAMuon_<name> branches (plain assignment writes an RNTuple in this uproot version)
        f.mktree("Events", {k: (v.dtype if isinstance(v, np.ndarray) else v.type) for k, v in tree.items()})
        f["Events"].extend(tree)
    # read back through the loader of the comparison scripts
    bad = 0
    for pre, outer, rec in (("G2_", ("g2OuterEta", "g2OuterPhi"), R), ("G_", ("gOuterEta", "gOuterPhi"), S)):
        back = gv.decide(gv.load([out], prefix=pre, mu_outer=outer))
        mem = gv.decide(rec)
        for key in ("sel", "keep_nv", "keep_v", "near_nv"):
            bad += int(ak.sum(back[key] != mem[key]))
        d = gv.decide(rec)
        print(f"{pre:4s} selected {int(ak.sum(d['sel']))} kept (no veto) {int(ak.sum(d['sel'] & d['keep_nv']))} "
              f"kept with a good PF muon within 0.4 {int(ak.sum(d['sel'] & d['keep_nv'] & d['near_nv']))}")
    print(f"written {out}: decisions read back from the file differ from those in memory in {bad} places (must be 0)")
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
