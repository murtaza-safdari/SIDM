#!/usr/bin/env python3
"""Write the branch list of the Events tree of a NanoAOD file as CSV: name,type,compressed_bytes,uncompressed_bytes,entries.
usage: python3 dump_branches.py <file or root:// URL> <out.csv>"""
import sys, csv
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
f = ROOT.TFile.Open(sys.argv[1])
t = f.Get("Events")
n = t.GetEntries()
rows = []
for b in t.GetListOfBranches():
    leaf = b.GetListOfLeaves().At(0)
    rows.append((b.GetName(), leaf.GetTypeName(), b.GetZipBytes("*"), b.GetTotBytes("*"), n))
with open(sys.argv[2], "w", newline="") as fo:
    w = csv.writer(fo)
    w.writerow(["branch", "type", "zip_bytes", "tot_bytes", "entries"])
    w.writerows(sorted(rows))
print(f"{sys.argv[1]}: {len(rows)} branches, {n} entries, file size {f.GetSize()} bytes")
