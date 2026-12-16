#!/usr/bin/env python
"""Mean lab transverse decay length of the dark photons of every point of one era of the signal grid, and the points
of each (channel, m(Bs), m(Zd)) cell whose mean is nearest to 0.3 cm and to 3 cm.

Decay length of a dark photon (pdgId 32): transverse distance between its production vertex and that of its
fermion daughter (the lepton with positive pdgId among its direct daughters), from the GenPart columns of the
EXONanoAOD of the first jobs of the point. Each dark photon must have exactly one such daughter; the script
stops otherwise.

usage: python lxy_map.py ERA [--jobs N] [--out points_<ERA>.txt]
Writes one line per selected point: NAME LABEL MEAN_LXY_CM, LABEL 0.3cm or 3cm, and prints the five points of every
cell with their means.
"""
import argparse
import os
import sys

import awkward as ak
import numpy as np
import uproot

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid

TARGETS = (("0.3cm", 0.3), ("3cm", 3.0))
BR = ["GenPart_pdgId", "GenPart_genPartIdxMother", "GenPart_vx", "GenPart_vy"]


def lxy_of(files):
    vals = []
    for f in files:
        a = uproot.open(f)["Events"].arrays(BR)
        pdg, mom = a.GenPart_pdgId, a.GenPart_genPartIdxMother
        safe = ak.where(mom >= 0, mom, 0)
        mpdg = ak.where(mom >= 0, pdg[safe], 0)
        is_zd = pdg == 32
        dau = (mpdg == 32) & (pdg > 0) & ((pdg == 11) | (pdg == 13))
        nlast = ak.sum(is_zd, axis=1) - ak.sum(is_zd & (mpdg == 32), axis=1)
        ndau = ak.sum(dau, axis=1)
        if not ak.all(nlast == ndau):
            bad = int(ak.sum(nlast != ndau))
            raise RuntimeError(f"{f}: {bad} events where the number of last-copy dark photons differs from the number of daughters")
        dx = a.GenPart_vx - a.GenPart_vx[safe]
        dy = a.GenPart_vy - a.GenPart_vy[safe]
        vals.append(ak.to_numpy(ak.flatten(np.hypot(dx, dy)[dau])))
    return np.concatenate(vals)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("era")
    ap.add_argument("--jobs", type=int, default=4, help="read the EXONanoAOD of the first N jobs of each point")
    ap.add_argument("--out")
    a = ap.parse_args()
    out = a.out or f"points_{a.era}.txt"
    cells = {}
    for p in grid.points(a.era):
        js = sorted(j for j, t in grid.jobs(a.era, p["name"]).items() if "ref" in t)[: a.jobs]
        v = lxy_of([grid.url(a.era, p["name"], j, "ref") for j in js])
        p.update(n_zd=len(v), mean=float(v.mean()), sem=float(v.std(ddof=1) / np.sqrt(len(v))), jobs_read=len(js))
        cells.setdefault((p["channel"], p["mbs"], p["mzd"]), []).append(p)
    lines = []
    print(f"era {a.era}: {sum(map(len, cells.values()))} points in {len(cells)} cells; mean generated Lxy of the dark photons [cm]")
    for key in sorted(cells):
        ps = sorted(cells[key], key=lambda p: p["ctau_label"])
        chosen = {}
        for lab, t in TARGETS:
            best = min(ps, key=lambda p: abs(np.log(p["mean"] / t)))
            chosen[best["name"]] = lab
            lines.append(f"{best['name']} {lab} {best['mean']:.4g}")
        cols = " | ".join("ctau %s: %.3g +- %.2g%s" % (("%g" % p["ctau_label"]), p["mean"], p["sem"],
                                                    (" <- " + chosen[p["name"]]) if p["name"] in chosen else "") for p in ps)
        rank = [i for i, p in enumerate(ps) if p["name"] in chosen]
        note = "" if rank == [0, 1] and chosen[ps[0]["name"]] == "0.3cm" else "  (NOT the two smallest ctau values in order)"
        print(f"{key[0]:5s} m(Bs) {key[1]:4d} m(Zd) {key[2]:4g} | {cols}{note}")
    open(out, "w").write("\n".join(lines) + "\n")
    print(f"wrote {out} ({len(lines)} points)")


if __name__ == "__main__":
    main()
