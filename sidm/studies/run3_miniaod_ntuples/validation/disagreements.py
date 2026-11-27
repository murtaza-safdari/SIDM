#!/usr/bin/env python3
"""Print DSA muons on which the decision of "all" from G and from ref_ disagree, chosen at random, in full.

usage: python3 disagreements.py <aod_nano.root[,more]> <n> [--seed=S] [--label=NAME]

Per muon: event; the DSA muon (kinematics, class, segment counts from ref_ and G, outer directions); each of the first
five PF muons (kinematics, PF object cuts, central and rebuilt outer directions, shared counts from ref_ and G, outer
dR); and every auxiliary row of the DSA muon (PF muon, chamber, residuals, isRef, inside the frozen window or not).
"""
import sys

import awkward as ak
import numpy as np

from g_lib import CLASSES, Sample


def main(path, n, seed, label):
    s = Sample(path)
    ref, g = s.decision_ref(), s.decision_g()
    cand = np.nonzero(s.sel & (ref != g))[0]
    rng = np.random.default_rng(seed)
    pick = np.sort(rng.choice(cand, size=min(n, len(cand)), replace=False)) if len(cand) else []
    print(f"=== {label}: {len(cand)} disagreements among {int(s.sel.sum())} selected DSA muons; printing {len(pick)} (seed {seed})")
    cref, cg = s.counts_from_columns("ref_"), s.counts_from_columns("G_")
    ev = s.ev
    for i in pick:
        e = s.evt_of_dsa[i]
        j = i - s.offsets[e]
        E = ev[e]
        print(f"\n--- run {E.run} lumi {E.luminosityBlock} event {E.event}, DSA muon {j}: ref_ {'keeps' if ref[i] else 'removes'},"
              f" G {'keeps' if g[i] else 'removes'}")
        print(f"  DSA pt {s.pt[i]:.1f} eta {s.eta[i]:.3f} phi {s.phi[i]:.3f} q {s.charge[i]:+.0f} class {CLASSES[s.cls[i]]}"
              f" | nSegments ref_ {s.col('ref_nSegments')[i]:.0f} (DT {s.col('ref_nDTSegments')[i]:.0f}, CSC {s.col('ref_nCSCSegments')[i]:.0f})"
              f"  G {s.col('G_nSegments')[i]:.0f} (DT {s.col('G_nDTSegments')[i]:.0f}, CSC {s.col('G_nCSCSegments')[i]:.0f})")
        print(f"  outer ref_ ({s.col('ref_outerEta')[i]:.3f}, {s.col('ref_outerPhi')[i]:.3f})"
              f"  G ({s.col('G_outerEta')[i]:.3f}, {s.col('G_outerPhi')[i]:.3f}) surface {s.col('G_outerSubdet')[i]}/{s.col('G_outerStation')[i]}")
        good = s.pf_good[e]
        for k in range(min(5, s.n_mu[e])):
            ce, cp = E.Muon_outerEta[k], E.Muon_outerPhi[k]
            ge, gp = E.MuonMA_gOuterEta[k], E.MuonMA_gOuterPhi[k]
            dr = lambda a, b, c, d: np.hypot(a - c, (b - d + np.pi) % (2 * np.pi) - np.pi)
            print(f"  PF {k}: pt {E.Muon_pt[k]:.1f} eta {E.Muon_eta[k]:.3f} phi {E.Muon_phi[k]:.3f} q {E.Muon_charge[k]:+d}"
                  f" good {bool(good[k])} hits DT+CSC {E.Muon_trkNumDTHits[k] + E.Muon_trkNumCSCHits[k]:.0f}"
                  f" | shared ref_ {cref[i, k]:.0f} G {cg[i, k]:.0f}"
                  f" | dR_outer ref_ {dr(s.col('ref_outerEta')[i], s.col('ref_outerPhi')[i], ce, cp):.3f}"
                  f" G {dr(s.col('G_outerEta')[i], s.col('G_outerPhi')[i], ge, gp):.3f}")
        rows = E.DSAMuonMASeg_dsaIdx == j
        seg = {f: ak.to_numpy(E[f"DSAMuonMASeg_{f}"][rows]) for f in
               ("muIdx", "rawId", "subdet", "station", "seg", "dx", "dy", "sigX", "sigY", "hasPhi", "hasZed",
                "hitStation", "isRef", "propOk", "shared", "mask")}
        print(f"  aux rows ({len(seg['dx'])}): PF chamber(rawId) sub st seg | dx dy (cm) | sigX sigY | phi zed | hitSt isRef prop shared mask")
        for r in range(len(seg["dx"])):
            print(f"    {seg['muIdx'][r]} {seg['rawId'][r]:10d} {'DT ' if seg['subdet'][r] == 1 else 'CSC'} {seg['station'][r]} {seg['seg'][r]}"
                  f" | {seg['dx'][r]:8.2f} {seg['dy'][r]:8.2f} | {seg['sigX'][r]:6.2f} {seg['sigY'][r]:6.2f}"
                  f" | {seg['hasPhi'][r]} {seg['hasZed'][r]} | {seg['hitStation'][r]} {seg['isRef'][r]:+d} {seg['propOk'][r]} {seg['shared'][r]}"
                  f" {seg['mask'][r]:#x}")
    return 0


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    seed = int(next((x.split("=", 1)[1] for x in sys.argv[1:] if x.startswith("--seed=")), "1"))
    label = next((x.split("=", 1)[1] for x in sys.argv[1:] if x.startswith("--label=")), "sample")
    if len(args) != 2:
        sys.exit(__doc__)
    sys.exit(main(args[0], int(args[1]), seed, label))
