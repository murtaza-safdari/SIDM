#!/usr/bin/env python3
"""Pooled lines of the report of the out-of-sample read, one block per signal point, copied as printed by
g2_report.py, plus the number of events per point. usage: python3 oos_pooled.py report_oos.txt"""
import re, sys

grp = sec = None
ev = 0
for l in open(sys.argv[1]):
    l = l.rstrip("\n")
    if l.startswith("===== group"):
        grp, ev = l, 0
        print(l)
        continue
    if l.startswith("---"):
        sec = l
        print(l)
        continue
    f = [x.strip() for x in l.split("|")]
    if sec.startswith("--- decisions"):
        if l.startswith("sample |"):
            print(l)
        elif re.match(r"O\w+ \|", l) and f[2] == "successor":
            a = [int(x) for x in f[1].split(",")]
            assert a[0] == a[1] == a[2], l
            ev += a[2]
    if l.startswith("POOLED") and not l.startswith("POOLED over") and l.strip() != "POOLED":
        print(l)
    elif "G3d on the pooled sample" in l or "pooled, with intervals" in l:
        print(l)
    elif l.startswith("POOLED over"):
        print(l)
        print(f"events in the files of this group: {ev}")
