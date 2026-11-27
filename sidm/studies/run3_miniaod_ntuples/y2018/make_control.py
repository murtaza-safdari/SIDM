#!/usr/bin/env python3
"""Negative controls for compare_2018.py: a copy of a mini_dump.py npz with one thing changed.

Usage: make_control.py MODE IN.npz OUT.npz
MODE
  dsa_shifted  per-event DSA multiplicities rotated by one: event i receives the DSA rows of event i-1 (the first
               event those of the last); event keys and slimmedMuons unchanged
  dsa_pt       pt of the first DSA row times 1.01
  dsa_pterr    ptErr of the first DSA row times 1.01
  mu_flag      isGlobal flipped on the first slimmedMuon that passes the NanoAOD Muon selection
  drop_event   the first event removed, with its DSA rows and slimmedMuons
compare_2018.py must report NOT identical on each.
"""
import sys

import numpy as np


def main():
    mode, src, dst = sys.argv[1:4]
    d = dict(np.load(src))
    if mode == "dsa_shifted":
        # rows of the last event move to the front, so the flat DSA arrays follow the rotated counts
        last = int(d["ev_ndsa"][-1])
        d["ev_ndsa"] = np.roll(d["ev_ndsa"], 1)
        for k in [k for k in d if k.startswith("dsa_")]:
            d[k] = np.roll(d[k], last)
        what = "DSA rows of each event moved to the next event"
    elif mode in ("dsa_pt", "dsa_pterr"):
        col = {"dsa_pt": "dsa_pt", "dsa_pterr": "dsa_ptErr"}[mode]
        d[col] = d[col].copy()
        d[col][0] *= 1.01
        what = f"{col[4:]} of DSA row 0 times 1.01"
    elif mode == "mu_flag":
        i = int(np.flatnonzero(d["mu_nanoSel"])[0])
        d["mu_isGlobal"] = d["mu_isGlobal"].copy()
        d["mu_isGlobal"][i] = ~d["mu_isGlobal"][i]
        what = f"isGlobal flipped on slimmedMuon row {i} (first passing the NanoAOD selection)"
    elif mode == "drop_event":
        nd, nm = int(d["ev_ndsa"][0]), int(d["ev_nmu"][0])
        key = (int(d["ev_run"][0]), int(d["ev_lumi"][0]), int(d["ev_event"][0]))
        for k in list(d):
            if k.startswith("ev_"):
                d[k] = d[k][1:]
            elif k.startswith("dsa_"):
                d[k] = d[k][nd:]
            elif k.startswith("mu_"):
                d[k] = d[k][nm:]
        what = f"event {key} removed ({nd} DSA rows, {nm} slimmedMuons)"
    else:
        sys.exit(f"unknown mode {mode}")
    np.savez_compressed(dst, **d)
    print(f"{dst}: {len(d['ev_ndsa'])} events; {what}")


if __name__ == "__main__":
    main()
