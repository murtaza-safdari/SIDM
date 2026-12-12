"""Pixel hits of PF muons against the generated decay radius of their dark photon (signal simulation).

For every PF muon of the selection (loose ID, pT > 5 GeV, |eta| < 2.4) matched by NANO to a generated muon
whose mother is a dark photon (pdgId 32), the transverse radius of the decay is the production vertex of the
generated muon. The table gives, in bins of that radius, the number of muons and the share with at most two
pixel hits in Muon_numberOfValidPixelHits, the requirement of the lepton-jet cut `displaced`, for the barrel
and the endcaps, and the same per dark photon with both muons matched (the cut takes the largest value of
the lepton jet). A last table takes the muons from decays within 1 cm of the beam line and gives the same
share by dark-photon mass and muon pT, with the muon type and the tracker layers of those with at most two
pixel hits.

usage: python -I pixel_hits_vs_decay_radius.py LIST [LIST ...]   (lines: tag sample year path)
"""
import sys
from collections import defaultdict

import awkward as ak
import numpy as np
import uproot

# barrel pixel layers at 2.9, 6.8, 10.9 and 16.0 cm
EDGES = [0.0, 1.0, 2.5, 3.3, 6.4, 7.2, 10.5, 11.3, 15.6, 16.4, 30.0, 60.0, 1.0e9]
BRANCHES = ["GenPart_pdgId", "GenPart_status", "GenPart_genPartIdxMother", "GenPart_vx", "GenPart_vy",
            "Muon_pt", "Muon_eta", "Muon_looseId", "Muon_genPartIdx", "Muon_numberOfValidPixelHits",
            "Muon_trkNumPixelHits", "Muon_isGlobal", "Muon_isTracker", "Muon_nTrackerLayers"]
PT_EDGES = [5.0, 10.0, 30.0, 100.0, 1.0e9]


def main(lists):
    files = []
    for name in lists:
        for line in open(name):
            parts = line.split()
            if len(parts) >= 4:
                files.append((parts[1].split("_")[2], parts[3]))   # (dark-photon mass tag of the sample, path)
    mu = defaultdict(lambda: np.zeros((len(EDGES) - 1, 3), dtype=np.int64))  # region -> [n, n(<=2), sum hits]
    pair = np.zeros((len(EDGES) - 1, 2), dtype=np.int64)                      # [n, n(max <= 2)]
    stored = defaultdict(int)
    prompt = defaultdict(lambda: np.zeros((len(PT_EDGES) - 1, 2), dtype=np.int64))   # mass -> [n, n(<=2)] per pT bin
    prompt_few = defaultdict(lambda: [0, 0, []])   # mass -> [n(<=2), of them global or tracker muon, tracker layers]
    n_events = 0
    for mass, path in files:
        a = uproot.open(path)["Events"].arrays(BRANCHES)
        n_events += len(a)
        sel = (a.Muon_looseId) & (a.Muon_pt > 5) & (abs(a.Muon_eta) < 2.4) & (a.Muon_genPartIdx >= 0)
        gidx = a.Muon_genPartIdx[sel]
        mother = a.GenPart_genPartIdxMother[gidx]
        from_zd = (abs(a.GenPart_pdgId[gidx]) == 13) & (mother >= 0)
        from_zd = from_zd & (a.GenPart_pdgId[ak.where(mother >= 0, mother, 0)] == 32)
        rho = np.hypot(a.GenPart_vx[gidx], a.GenPart_vy[gidx])[from_zd]
        hits = a.Muon_numberOfValidPixelHits[sel][from_zd]
        eta = abs(a.Muon_eta[sel][from_zd])
        zd = mother[from_zd]
        for v in ak.to_numpy(ak.flatten(a.Muon_trkNumPixelHits[sel][from_zd])):
            stored[int(v)] += 1
        r, h, e = (ak.to_numpy(ak.flatten(x)) for x in (rho, hits, eta))
        h = h.astype(np.int64)
        pt, has_trk, layers = (ak.to_numpy(ak.flatten(x[sel][from_zd])) for x in
                               (a.Muon_pt, a.Muon_isGlobal | a.Muon_isTracker, a.Muon_nTrackerLayers))
        near = r < 1.0
        pb = np.digitize(pt, PT_EDGES) - 1
        for i in range(len(PT_EDGES) - 1):
            k = near & (pb == i)
            prompt[mass][i] += (k.sum(), (h[k] <= 2).sum())
        few = near & (h <= 2)
        prompt_few[mass][0] += int(few.sum())
        prompt_few[mass][1] += int((few & has_trk).sum())
        prompt_few[mass][2].extend(layers[few].astype(int).tolist())
        b = np.digitize(r, EDGES) - 1
        for region, m in (("barrel, |eta| < 1.2", e < 1.2), ("endcap, 1.2 < |eta| < 2.4", e >= 1.2)):
            for i in range(len(EDGES) - 1):
                k = m & (b == i)
                mu[region][i] += (k.sum(), (h[k] <= 2).sum(), h[k].sum())
        # per dark photon with exactly two matched PF muons
        for ev_zd, ev_h, ev_r in zip(ak.to_list(zd), ak.to_list(hits), ak.to_list(rho)):
            by = defaultdict(list)
            for z, hh, rr in zip(ev_zd, ev_h, ev_r):
                by[z].append((hh, rr))
            for lst in by.values():
                if len(lst) == 2:
                    i = int(np.digitize(lst[0][1], EDGES)) - 1
                    pair[i] += (1, int(max(lst[0][0], lst[1][0]) <= 2))
    print(f"files {len(files)}, events {n_events}")
    print("Muon_trkNumPixelHits of the same muons (value: count):", dict(sorted(stored.items())))

    def label(i):
        return f"{EDGES[i]:g} to {EDGES[i + 1]:g}" if EDGES[i + 1] < 1e8 else f"above {EDGES[i]:g}"

    for region in sorted(mu):
        print(f"\n{region}")
        print(f"{'decay radius [cm]':<20}{'muons':>8}{'<= 2 hits':>11}{'share':>8}{'mean hits':>11}")
        for i in range(len(EDGES) - 1):
            n, p, s = mu[region][i]
            if n:
                print(f"{label(i):<20}{n:>8}{p:>11}{100.0 * p / n:>7.1f}%{s / n:>11.2f}")
    print("\ndark photons with both muons matched (largest value of the two)")
    print(f"{'decay radius [cm]':<20}{'pairs':>8}{'<= 2 hits':>11}{'share':>8}")
    for i in range(len(EDGES) - 1):
        n, p = pair[i]
        if n:
            print(f"{label(i):<20}{n:>8}{p:>11}{100.0 * p / n:>7.1f}%")
    print("\nmuons from decays within 1 cm of the beam line, by dark-photon mass and muon pT")
    print(f"{'m(Zd)':<10}{'pT [GeV]':<14}{'muons':>8}{'<= 2 hits':>11}{'share':>8}")
    for mass in sorted(prompt):
        for i in range(len(PT_EDGES) - 1):
            n, p = prompt[mass][i]
            lab = f"{PT_EDGES[i]:g} to {PT_EDGES[i + 1]:g}" if PT_EDGES[i + 1] < 1e8 else f"above {PT_EDGES[i]:g}"
            if n:
                print(f"{mass:<10}{lab:<14}{n:>8}{p:>11}{100.0 * p / n:>7.1f}%")
        n, p = prompt[mass].sum(axis=0)
        print(f"{mass:<10}{'all':<14}{n:>8}{p:>11}{100.0 * p / n:>7.1f}%")
        nf, ntrk, lay = prompt_few[mass]
        print(f"{'':<10}of the {nf} with <= 2 hits: {ntrk} are global or tracker muons; "
              f"tracker layers median {int(np.median(lay))}, {sum(1 for x in lay if x >= 8)} with 8 or more")


if __name__ == "__main__":
    main(sys.argv[1:])
