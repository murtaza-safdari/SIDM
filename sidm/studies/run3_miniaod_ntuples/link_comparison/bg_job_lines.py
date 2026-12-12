#!/usr/bin/env python3
"""Job lines (the format of frozen_test/samples/jobs_*.txt) for the background pairs of pick_bg_pairs.py: one job per
LLPNanoAOD file, its MiniAOD file(s) read with xrootd, restricted to its lumi sections. Era and global tag: the
central-MiniAODv4 settings of cmssw/make_nano_job.py (mc2022_central, mc2023_central).

usage: bg_job_lines.py pairs.json > jobs_bg.txt
"""
import json, sys

KIND = {"22": ("Run3,run3_nanoAOD_pre142X", "150X_mcRun3_2022_realistic_v1"),
        "23": ("Run3_2023,run3_nanoAOD_pre142X", "150X_mcRun3_2023_realistic_v1")}
P = json.load(open(sys.argv[1]))
for tag, s in P.items():
    era, gt = KIND[tag[-2:]]
    for i, f in enumerate(s["files"]):
        inp = ",".join("root://cmsxrootd.fnal.gov/" + m for m in f["mini"])
        lumis = ",".join(f"{r}:{l}-{r}:{l}" for r, l in f["lumis"])
        print(f"{tag}_{i} mc {era} {gt} 2 {inp} - {lumis}")
