#!/usr/bin/env python3
"""Largest Muon row that DSAMuon_muonMatch{1..5}idx points to in the private LLPNanoAOD files of each pair.

Usage (SIDM notebook venv, from the probe directory): matchidx_max.py
Positive control: events with more than 5 Muon rows exist, so an index >= 5 could occur.
"""
import glob

import awkward as ak
import uproot

for p in ["Muon_2022D", "Muon_2022F", "Muon0_2023C", "Muon0_2023D"]:
    mx, nmu5, past = -9, 0, 0
    for f in sorted(glob.glob(f"nano/{p}__*.root")):
        a = uproot.open(f)["Events"].arrays([f"DSAMuon_muonMatch{k}idx" for k in range(1, 6)] + ["nMuon"])
        for k in range(1, 6):
            x = a[f"DSAMuon_muonMatch{k}idx"]
            mx = max(mx, int(ak.max(ak.flatten(x))))
            past += int(ak.sum(x >= a.nMuon))
        nmu5 += int(ak.sum(a.nMuon > 5))
    print(f"{p}: max muonMatch{{1..5}}idx = {mx}; events with nMuon > 5: {nmu5}; indices >= nMuon: {past}")
