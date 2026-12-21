#!/usr/bin/env python3
"""One census row per SIDM ntuple of the MiniAOD route: every column of ../v2_census/census_files.py (checksum,
decompression of every Events basket, Runs tree, branch list, process history, HLT menu, comEnergy, beam-spot
parameters), the release and global tag of the ntuple step (SIDMNANO), and from the Events branches
  pu_n, pu_sum, pu_sum2       Pileup_nTrueInt: count, sum, sum of squares
  vtx_x_sum, vtx_y_sum        GenVtx_x, _y (cm): sums over the events
  vtx_z_sum, vtx_z_sum2       GenVtx_z (cm): sum and sum of squares
  sqrt_s_median               median of m(first pdgId 35) / sqrt(Generator_x1 Generator_x2), GeV
  dsa_n, dsa_nseg_differs     displaced standalone muons; those with nSegments != nDTSegments + nCSCSegments
Usage: as census_files.py. On condor: condor/census.sub.
"""
import os, sys
import awkward as ak, numpy as np

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [_DIR, os.path.join(_DIR, "..", "v2_census")]      # flat condor scratch directory, or the repository
import census_files as C  # pylint: disable=import-error,wrong-import-position

EXTRA = ["pu_n", "pu_sum", "pu_sum2", "vtx_x_sum", "vtx_y_sum", "vtx_z_sum", "vtx_z_sum2", "sqrt_s_median",
         "dsa_n", "dsa_nseg_differs"]
C.COLS = C.COLS + ["SIDMNANO_release", "SIDMNANO_gt"] + EXTRA


def extra(ev):
    a = ev.arrays(["Pileup_nTrueInt", "GenVtx_x", "GenVtx_y", "GenVtx_z", "Generator_x1", "Generator_x2",
                   "GenPart_pdgId", "GenPart_mass", "DSAMuon_nSegments", "DSAMuon_nDTSegments",
                   "DSAMuon_nCSCSegments"])
    pu, x, y, z, x1, x2 = (ak.to_numpy(a[b]).astype(np.float64) for b in
                           ("Pileup_nTrueInt", "GenVtx_x", "GenVtx_y", "GenVtx_z", "Generator_x1", "Generator_x2"))
    m35 = ak.to_numpy(ak.fill_none(ak.firsts(a["GenPart_mass"][a["GenPart_pdgId"] == 35]), np.nan)).astype(np.float64)
    ns, nd, nc = (ak.to_numpy(ak.flatten(a[f"DSAMuon_{b}"])).astype(np.int64)
                  for b in ("nSegments", "nDTSegments", "nCSCSegments"))
    return dict(pu_n=len(pu), pu_sum=repr(float(pu.sum())), pu_sum2=repr(float((pu ** 2).sum())),
                vtx_x_sum=repr(float(x.sum())), vtx_y_sum=repr(float(y.sum())),
                vtx_z_sum=repr(float(z.sum())), vtx_z_sum2=repr(float((z ** 2).sum())),
                sqrt_s_median=round(float(np.median(m35 / np.sqrt(x1 * x2))), 2),
                dsa_n=len(ns), dsa_nseg_differs=int((ns != nd + nc).sum()))


if __name__ == "__main__":
    C.main(extra)
