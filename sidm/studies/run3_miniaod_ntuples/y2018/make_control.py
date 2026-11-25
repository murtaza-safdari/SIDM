#!/usr/bin/env python3
"""Negative control for compare_2018.py: a mini_dump.py npz whose DSA rows are shifted by one event.

Usage: make_control.py IN.npz OUT.npz
The event keys and the slimmedMuons stay; the per-event DSA multiplicities are rotated by one, so event i receives
the DSA rows of event i-1 (the first event those of the last). compare_2018.py must report NOT identical on it.
"""
import sys

import numpy as np


def main():
    src, dst = sys.argv[1:3]
    d = dict(np.load(src))
    # rows of the last event move to the front, so the flat DSA arrays follow the rotated counts
    last = int(d["ev_ndsa"][-1])
    d["ev_ndsa"] = np.roll(d["ev_ndsa"], 1)
    for k in [k for k in d if k.startswith("dsa_")]:
        d[k] = np.roll(d[k], last)
    np.savez_compressed(dst, **d)
    print(f"{dst}: {len(d['ev_ndsa'])} events, DSA rows of each event moved to the next event")


if __name__ == "__main__":
    main()
