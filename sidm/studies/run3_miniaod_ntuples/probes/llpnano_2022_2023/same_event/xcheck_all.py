#!/usr/bin/env python3
"""Check the transcription in ref_build.py against the SIDM code itself.

Usage (SIDM notebook venv): xcheck_all.py SIDM_SRC REF.parquet NANO.root [NANO.root ...]
SIDM_SRC: a `git archive run3-miniaod-ntuples sidm` export (holds sidm/definitions/cuts.py, sidm/tools/utilities.py).
Evaluates obj_cut_defs["dsaMuons"]["all"] and the PF cuts obj_cut_defs["muons"][...] imported from SIDM_SRC on the
records ref_build.py builds, and compares the per-muon decisions with the kept_noveto / kept_veto columns of REF.
Positive control: the variant "old_all" (cuts.py, the cut without the numMatch/nSegments >= 1 clause) must differ
from "all" on some muons, or the comparison could not tell two definitions apart.
Exit 0 when both configurations agree on every DSA muon and the control differs.
"""
import os
import sys

import awkward as ak
import numpy as np
import pandas as pd

src, ref_path, files = sys.argv[1], sys.argv[2], sys.argv[3:]
sys.path.insert(0, os.path.abspath(src))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sidm.definitions.cuts import obj_cut_defs  # noqa: E402
import ref_build as rb  # noqa: E402

a, dsa, mu = rb.load(files)
mm = rb.matched_muons(dsa, mu)
ref = pd.read_parquet(ref_path)
ok = True
for tag, names in (("noveto", rb.PF_NOVETO), ("veto", rb.PF_VETO)):
    g = mm
    for n in names:
        g = g[obj_cut_defs["muons"][n](None, g)]
    d = ak.with_field(dsa, g, "good_matched_muons")
    with np.errstate(divide="ignore", invalid="ignore"):
        keep = ak.to_numpy(ak.flatten(obj_cut_defs["dsaMuons"]["all"](None, d)))
        old = ak.to_numpy(ak.flatten(obj_cut_defs["dsaMuons"]["old_all"](None, d)))
    same = keep == ref[f"kept_{tag}"].to_numpy()
    sel = ref.selected.to_numpy()
    ctrl = int((old != keep)[sel].sum())
    print(f"{tag}: repo 'all' == ref kept_{tag} for {same.sum()}/{len(same)} DSA rows "
          f"({same[sel].sum()}/{sel.sum()} selected); control: repo 'old_all' != 'all' on {ctrl} selected rows")
    ok &= bool(same.all()) and ctrl > 0
print("xcheck", "PASSED" if ok else "FAILED")
sys.exit(0 if ok else 1)
