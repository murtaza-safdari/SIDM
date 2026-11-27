#!/usr/bin/env python3
"""Counts of the ten MET-filter flags of the cut "pass flags" (sidm/definitions/cuts.py) in the reference files of
the list lines, per group (test samples, condor chunks): events failing each flag, and failing that flag alone.
usage: flag_counts.py LIST...   list lines: TAG SAMPLE YEAR REFP (lines without SAMPLE are skipped)"""
import sys, uproot, numpy as np
FL = ["goodVertices", "globalSuperTightHalo2016Filter", "HBHENoiseFilter", "HBHENoiseIsoFilter",
      "EcalDeadCellTriggerPrimitiveFilter", "BadPFMuonFilter", "BadPFMuonDzFilter", "eeBadScFilter",
      "ecalBadCalibFilter", "hfNoisyHitsFilter"]
tot = {}
for lst in sys.argv[1:]:
    for l in open(lst):
        p = l.split()
        if len(p) < 4 or p[0].startswith("#"): continue
        tag, refp = p[0], p[3]
        g = "test" if tag.startswith("T") else "chunks"
        a = uproot.open(refp)["Events"].arrays(["Flag_" + f for f in FL], library="np")
        m = np.array([a["Flag_" + f].astype(bool) for f in FL])
        allp = m.all(axis=0)
        d = tot.setdefault(g, {"n": 0, "pass": 0, "fail": np.zeros(len(FL), int), "only": np.zeros(len(FL), int), "tags": 0})
        d["n"] += m.shape[1]; d["pass"] += int(allp.sum()); d["tags"] += 1
        d["fail"] += (~m).sum(axis=1)
        nf = (~m).sum(axis=0)
        d["only"] += ((~m) & (nf == 1)).sum(axis=1)
for g, d in tot.items():
    print("== %s: %d tags, %d events, pass all ten %d (%.2f%%)" % (g, d["tags"], d["n"], d["pass"], 100.0 * d["pass"] / d["n"]))
    for i, f in enumerate(FL):
        print("  %-36s fail %5d (%.2f%%)   fail this one only %5d" % (f, d["fail"][i], 100.0 * d["fail"][i] / d["n"], d["only"][i]))
