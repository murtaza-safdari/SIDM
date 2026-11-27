#!/usr/bin/env python3
"""Counts, in an EXONanoAOD file as produced, the DSAMuon rows in which nSegments is the sum of the DT and CSC
segment counts, in which the two counts are equal, and in which nSegments is twice the DT count.

usage: nseg_as_produced.py FILE [FILE ...]
"""
import sys
import awkward as ak
import uproot

for path in sys.argv[1:]:
    t = uproot.open(path)["Events"]
    a = t.arrays(["DSAMuon_nSegments", "DSAMuon_nDTSegments", "DSAMuon_nCSCSegments"])
    n, d, c = a.DSAMuon_nSegments, a.DSAMuon_nDTSegments, a.DSAMuon_nCSCSegments
    print(path.split("/")[-1])
    print("  events", t.num_entries, "DSAMuon rows", int(ak.sum(ak.num(n))))
    print("  rows with nSegments == nDTSegments + nCSCSegments:", int(ak.sum(n == d + c)))
    print("  rows with nCSCSegments == nDTSegments:", int(ak.sum(c == d)))
    print("  rows with nSegments == 2 * nDTSegments:", int(ak.sum(n == 2 * d)))
    print("  rows with nDTSegments > 0:", int(ak.sum(d > 0)), "| rows with nCSCSegments > 0:", int(ak.sum(c > 0)))
