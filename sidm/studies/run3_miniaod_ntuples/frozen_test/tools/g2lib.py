#!/usr/bin/env python
"""Offline evaluation of definition G and of candidate successors from files of the diagnostic build of the
MiniAOD maker (lean configuration with writeAux = True and writeDiagnosticsV2 = True).

What the producer decides is rebuilt from the auxiliary segment table (one row per DSA muon, PAT muon among the
first five of the event, chamber, segment match of that PAT muon) and from the per-muon direction columns:

  shared(DSA, PAT muon) = number of distinct chambers with a row inside the window, counted only where the DSA
      track has hits in the station and the propagation reached the chamber (hitStation, propOk); for a DT segment
      without a phi (z) projection the x (y) distance is not tested;
  nSegments and the DSA outer direction: the frozen columns G_nSegments, G_outerEta, G_outerPhi, unchanged;
  PF outer direction: one of the candidates of the diagnostic build, the propagated direction (gOuterEta,
      gOuterPhi) where the candidate is missing;
  match columns: (count, index) pairs of the first five PAT muons sorted downwards, (-1, -1) where the event has
      fewer PAT muons, as the producer's fillCounts() does.

With the window (3 cm, 5 cm) and the propagated PF direction this reproduces the stored frozen columns; every
script that uses the library prints that control.
"""
import os
import sys

import awkward as ak
import numpy as np
import uproot

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I does not add the script directory
from g_vs_ref import keyrec  # noqa: E402

NPAT = 5   # the producers (central and MiniAOD) match a DSA muon against the first five PAT muons only
KEYS = ["run", "luminosityBlock", "event"]
AUXC = ["dsaIdx", "muIdx", "rawId", "subdet", "station", "dx", "dy", "hasPhi", "hasZed", "hitStation", "propOk", "shared"]
DSA_KIN = ["pt", "eta", "phi", "displacedID"]
MU_KIN = ["pt", "eta", "phi", "looseId", "trkNumDTHits", "trkNumCSCHits"]
MATCH = [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
DSA_DIAG = ["G2try_outerEta", "G2try_outerPhi", "outerStatus", "nPropFailHitSt"]
PFDIRS = {"prop": ("gOuterEta", "gOuterPhi"), "sa": ("sa_eta", "sa_phi"), "prop1": ("prop1_eta", "prop1_phi"),
          "segA": ("segA_eta", "segA_phi"), "segB": ("segB_eta", "segB_phi")}

# window variants, with the names win_study.py prints
WINDOWS = {
    "3 x 5 (frozen)": ("fixed", 3, 5), "4 x 8": ("fixed", 4, 8), "5 x 10": ("fixed", 5, 10), "6 x 15": ("fixed", 6, 15),
    "10 x 20": ("fixed", 10, 20), "20 x 40": ("fixed", 20, 40),
    "(3 x 5) * max(1, 20/pT)": ("ptscale", 20, 1), "(3 x 5) * max(1, 30/pT)": ("ptscale", 30, 1),
    "(3 x 5) * max(1, 40/pT)": ("ptscale", 40, 1), "(3 x 5) * max(1, 60/pT)": ("ptscale", 60, 1),
    "(3 x 5) * max(1, (20/pT)^2)": ("ptscale", 20, 2), "(3 x 5) * max(1, (30/pT)^2)": ("ptscale", 30, 2),
    "3 x 5*max(1, 40/pT)  (y only)": ("yscale", 40), "3*max(1, 40/pT) x 5  (x only)": ("xscale", 40),
}
FROZEN = "3 x 5 (frozen)"


def window_xy(spec, pt):
    """Half-widths (cm) in local x and y for rows of DSA muons with transverse momentum pt (GeV)."""
    one = np.ones(pt.shape)
    if spec[0] == "fixed":
        return spec[1] * one, spec[2] * one
    if spec[0] == "ptscale":
        s = np.maximum(1.0, (spec[1] / pt) ** spec[2])
        return 3.0 * s, 5.0 * s
    if spec[0] == "yscale":
        return 3.0 * one, 5.0 * np.maximum(1.0, spec[1] / pt)
    if spec[0] == "xscale":
        return 3.0 * np.maximum(1.0, spec[1] / pt), 5.0 * one
    raise ValueError(spec)


class Diag:
    """Events of one or more diagnostic-build files."""

    def __init__(self, files=None, dsa="DSAMuon", mu="Muon", aux="DSAMuonSeg", gprefix="G_", arrays=None):
        self.names = (dsa, mu, aux, gprefix)
        if arrays is None:
            need = (KEYS + [f"{dsa}_{c}" for c in DSA_KIN] + [f"{dsa}_{gprefix}{c}" for c in ["nSegments", "outerEta", "outerPhi"] + MATCH]
                    + [f"{dsa}_{c}" for c in DSA_DIAG] + [f"{mu}_{c}" for c in MU_KIN + ["dirStatus"]]
                    + [f"{mu}_{c}" for v in PFDIRS.values() for c in v] + [f"{aux}_{c}" for c in AUXC])
            parts = []
            for f in files:
                t = uproot.open(f)["Events"]
                miss = [b for b in need if b not in t.keys()]
                if miss:
                    sys.exit(f"{f}: missing branches {miss}")
                parts.append(t.arrays(need))
            arrays = ak.concatenate(parts)
        self.A = arrays
        self._flat = None

    def __len__(self):
        return len(self.A)

    def keys(self):
        return keyrec(self.A)

    def take(self, index):
        return Diag(dsa=self.names[0], mu=self.names[1], aux=self.names[2], gprefix=self.names[3], arrays=self.A[index])

    def flat(self):
        if self._flat is not None:
            return self._flat
        A = self.A
        dsa, mu, aux, gp = self.names
        fl = lambda x: ak.to_numpy(ak.flatten(x))
        nd = ak.to_numpy(ak.num(A[f"{dsa}_pt"]))
        nm = ak.to_numpy(ak.num(A[f"{mu}_pt"]))
        nx = ak.to_numpy(ak.num(A[f"{aux}_dsaIdx"]))
        nD = int(nd.sum())
        dsa_off = np.concatenate([[0], np.cumsum(nd)[:-1]]).astype(np.int64)
        g = lambda c: fl(A[f"{aux}_{c}"])
        rd = np.repeat(dsa_off, nx) + g("dsaIdx").astype(np.int64)
        rmu = g("muIdx").astype(np.int64)
        if len(rmu) and (rmu.min() < 0 or rmu.max() >= NPAT):
            sys.exit(f"auxiliary rows with a PAT muon index outside 0-{NPAT - 1}")
        sub = g("subdet").astype(np.int64)
        isdt = sub == 1
        F = dict(nd=nd, nm=nm, nD=nD, rd=rd, slot=rd * NPAT + rmu, raw=g("rawId").astype(np.int64) & 0xffffffff,
                 sub=sub, st=g("station").astype(np.int64), dx=g("dx").astype(float), dy=g("dy").astype(float),
                 live=(g("hitStation") > 0) & (g("propOk") > 0), xt=~isdt | (g("hasPhi") > 0), yt=~isdt | (g("hasZed") > 0),
                 shared=g("shared") > 0, pt=fl(A[f"{dsa}_pt"]).astype(float), nm_dsa=np.repeat(nm, nd))
        F["rpt"] = F["pt"][rd]
        for name, (e, p) in PFDIRS.items():
            F["pf_" + name] = (fl(A[f"{mu}_{e}"]).astype(np.float32), fl(A[f"{mu}_{p}"]).astype(np.float32))
        self._flat = F
        return F

    def passrow(self, spec):
        F = self.flat()
        wx, wy = window_xy(spec, F["rpt"])
        return F["live"] & (~F["xt"] | (np.abs(F["dx"]) < wx)) & (~F["yt"] | (np.abs(F["dy"]) < wy))

    def counts(self, spec):
        """Shared chambers per (DSA row, PAT muon 0-4), flattened to nD x 5."""
        F = self.flat()
        p = self.passrow(spec)
        u = np.unique(F["slot"][p] * (1 << 32) + F["raw"][p])
        n = np.zeros(F["nD"] * NPAT, np.int32)
        np.add.at(n, u >> 32, 1)
        return n

    def match_columns(self, n):
        """(count, index) of the five match slots per DSA row, as the producer orders them."""
        F = self.flat()
        cnt = n.reshape(F["nD"], NPAT).astype(np.float32)
        idx = np.tile(np.arange(NPAT, dtype=np.float32), (F["nD"], 1))
        absent = idx >= F["nm_dsa"][:, None]
        cnt[absent] = -1
        idx[absent] = -1
        order = np.argsort(-(cnt * 16 + idx), axis=1, kind="stable")
        return np.take_along_axis(cnt, order, 1), np.take_along_axis(idx, order, 1)

    def pf_direction(self, name):
        """Outer direction of every PAT muon: the candidate, the propagated direction where it is missing."""
        F = self.flat()
        e0, p0 = F["pf_prop"]
        if name == "prop":
            return e0, p0
        e, p = F["pf_" + name]
        miss = (e == -5) & (p == -5)
        return np.where(miss, e0, e), np.where(miss, p0, p)

    def record(self, spec=None, pfdir="prop", dsadir="G", stored=False):
        """The events under the standard names of g_vs_ref.load(), with the match columns of the window `spec` and the
        PF outer direction `pfdir`. stored=True: the file's own frozen columns instead (control)."""
        A = self.A
        dsa, mu, aux, gp = self.names
        F = self.flat()
        ud = lambda x: ak.unflatten(x, F["nd"])
        um = lambda x: ak.unflatten(x, F["nm"])
        rec = {k: A[k] for k in KEYS}
        for c in DSA_KIN:
            rec["DSAMuon_" + c] = A[f"{dsa}_{c}"]
        rec["DSAMuon_nSegments"] = A[f"{dsa}_{gp}nSegments"]
        if dsadir == "G":
            rec["DSAMuon_outerEta"], rec["DSAMuon_outerPhi"] = A[f"{dsa}_{gp}outerEta"], A[f"{dsa}_{gp}outerPhi"]
        elif dsadir == "G2try":
            rec["DSAMuon_outerEta"], rec["DSAMuon_outerPhi"] = A[f"{dsa}_G2try_outerEta"], A[f"{dsa}_G2try_outerPhi"]
        else:
            raise ValueError(dsadir)
        if stored:
            for c in MATCH:
                rec["DSAMuon_" + c] = A[f"{dsa}_{gp}{c}"]
        else:
            cnt, idx = self.match_columns(self.counts(spec))
            for k in range(5):
                rec[f"DSAMuon_muonMatch{k + 1}"] = ud(cnt[:, k])
                rec[f"DSAMuon_muonMatch{k + 1}idx"] = ud(idx[:, k])
        for c in MU_KIN:
            rec["Muon_" + c] = A[f"{mu}_{c}"]
        e, p = self.pf_direction(pfdir)
        rec["Muon_outerEta"], rec["Muon_outerPhi"] = um(e), um(p)
        return ak.zip(rec, depth_limit=1)

    def control(self):
        """Differences between the rebuilt frozen definition and the stored frozen columns (all must be 0)."""
        A = self.A
        dsa, mu, aux, gp = self.names
        F = self.flat()
        fl = lambda x: ak.to_numpy(ak.flatten(x))
        cnt, idx = self.match_columns(self.counts(WINDOWS[FROZEN]))
        out = {"aux_rows": int(len(F["rd"])),
               "rows_window_flag_differs": int((self.passrow(WINDOWS[FROZEN]) != F["shared"]).sum()),
               "match_values_differ": 0}
        for k in range(5):
            out["match_values_differ"] += int((fl(A[f"{dsa}_{gp}muonMatch{k + 1}"]) != cnt[:, k]).sum())
            out["match_values_differ"] += int((fl(A[f"{dsa}_{gp}muonMatch{k + 1}idx"]) != idx[:, k]).sum())
        return out
