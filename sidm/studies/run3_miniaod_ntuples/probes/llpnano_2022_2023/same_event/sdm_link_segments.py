#!/usr/bin/env python3
"""Segment matches that MiniAOD offers for each selected DSA muon, through the slimmedDisplacedMuon (sdm) carrying it.

Usage (SIDM notebook venv, from the probe directory): sdm_link_segments.py PAIR [PAIR ...]
Joins dumps/<pair>.npz (mini_dump_rc.py; DSA rows linked to an sdm by identical standalone-track kinematics) with
ref/ref_<pair>.parquet (ref_build.py) on run, lumi, event, DSA row. Per 2 x 2 cell of the no-veto configuration
(kept/removed x near/far): selected DSA muons, how many have a linked sdm with >= 1 segment match (all segment matches
of sdm.matches(), not only arbitrated ones), and how often the sdm segment-match count equals the stored DSAMuon
nSegments. Object-level counts only.
"""
import sys

import numpy as np
import pandas as pd

for p in sys.argv[1:]:
    d = np.load(f"dumps/{p}.npz", allow_pickle=True)
    nd, ns = d["ev_ndsa"].astype(int), d["ev_nsdm"].astype(int)
    ev = np.repeat(np.arange(len(nd)), nd)
    row = np.arange(len(ev)) - np.repeat(np.cumsum(nd) - nd, nd)
    sdm_off = np.repeat(np.cumsum(ns) - ns, nd)
    idx = d["dsa_sdmIdx"].astype(int)
    linked = idx >= 0
    nseg = np.full(len(ev), -1)
    nseg[linked] = d["sdm_nSegMatches"][(sdm_off + idx)[linked]]
    m = pd.DataFrame({"run": d["ev_run"][ev].astype(np.int64), "lumi": d["ev_lumi"][ev].astype(np.int64),
                      "event": d["ev_event"][ev].astype(np.int64), "dsa_row": row.astype(np.int64),
                      "linked": linked, "sdm_nseg": nseg})
    ref = pd.read_parquet(f"ref/ref_{p}.parquet")
    for c in ("run", "lumi", "event", "dsa_row"):
        ref[c] = ref[c].astype(np.int64)
    j = ref.merge(m, on=["run", "lumi", "event", "dsa_row"], how="left", validate="one_to_one")
    assert j.linked.notna().all(), "reference rows without a MiniAOD row"
    s = j[j.selected]
    print(f"== {p}: selected DSA muons {len(s)}")
    for name, cell in (("kept, near", s.kept_noveto & s.near_noveto), ("kept, far", s.kept_noveto & ~s.near_noveto),
                       ("removed, near", ~s.kept_noveto & s.near_noveto),
                       ("removed, far", ~s.kept_noveto & ~s.near_noveto), ("all selected", s.selected)):
        c = s[cell]
        has = int((c.linked & (c.sdm_nseg >= 1)).sum())
        eq = int((c.linked & (c.sdm_nseg == c.nSegments)).sum())
        print(f"   {name:<14} n={len(c):>6}  linked sdm {int(c.linked.sum()):>6}  sdm >= 1 segment match {has:>6} "
              f"({100 * has / max(len(c), 1):.2f}%)  sdm segment matches == stored nSegments {eq:>6} "
              f"({100 * eq / max(len(c), 1):.2f}%)  mean sdm / stored {c.sdm_nseg[c.linked].mean():.2f} / "
              f"{c.nSegments.mean():.2f}")
