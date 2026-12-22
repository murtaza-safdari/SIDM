#!/usr/bin/env python3
"""Job list of the grid scan: production, era, part and the points of each job. The 24 column points (120 files) are
spread evenly over the parts. usage: make_args.py > job_args.txt   (no arguments; ../miniaod_census/production/rows.txt)"""
import collections, os

S = os.path.dirname(os.path.abspath(__file__))
PARTS, PARTS_2018 = 8, 4
n = collections.Counter(line.split()[6] for line in open(os.path.join(S, "..", "miniaod_census", "production", "rows.txt"))
                        if line.strip() and not line.startswith("#"))
names = sorted(n, key=lambda k: (-n[k], k))               # the column points first
for production, eras, parts in (("miniaod", ("2022", "2022EE", "2023", "2023BPix", "2024"), PARTS),
                                ("v2", ("2022", "2022EE", "2023", "2023BPix", "2024"), PARTS),
                                ("2018", ("2018",), PARTS_2018)):
    for era in eras:
        for p in range(parts):
            print(production, era, p, ",".join(names[p::parts]))
