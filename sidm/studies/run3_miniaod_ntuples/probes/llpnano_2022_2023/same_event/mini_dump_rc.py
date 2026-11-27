#!/usr/bin/env python3
"""Dump DSA tracks, slimmedMuons and slimmedDisplacedMuons of 22Sep2023 MiniAOD files to one .npz (FWLite).

Run after cmsenv in a CMSSW area (written for CMSSW_16_0_10, el9_amd64_gcc13):
  mini_dump_rc.py OUT.npz LUMIS.json FILE [FILE ...]
LUMIS.json: [[run, lumi], ...]; only events in these luminosity blocks are dumped.
Adapted from sidm/studies/run3_miniaod_ntuples/y2018/mini_dump.py.

Per event: run, lumi, event; numbers of DSA tracks, slimmedMuons, slimmedDisplacedMuons (offsets into flat arrays);
whether slimmedDisplacedMuons exists in the event.
Per DSA track (displacedStandAloneMuons, reco::Track): kinematics, ptError, chi2, ndof, dxy, dz, numbers of valid
DT, CSC, RPC, GEM hits and of stations; TrackExtra availability; the slimmedDisplacedMuon (sdm) whose
standAloneMuon() is the same track (charge, pt, eta, phi equal to relative/absolute 1e-6), its type and whether that
standalone track's TrackExtra is available (classes S, T, N: displaced PAT muon standalone-only with hits kept, tracker-linked without hits, no PAT muon); the same test against the
slimmedMuons' standalone tracks.
Per slimmedMuon: kinematics, ID selector bits, isPF/isGlobal/isTracker/isStandAlone, the NanoAOD finalMuons cut
(CMSSW_13_0_20 PhysicsTools/NanoAOD/python/muons_cff.py:79-82), the hit counts of the track LLPNanoAOD's
MuonExtendedTableProducer uses (global if global, else standalone, else tunePMuonBestTrack), the chamber and segment
matches (counts, how many segment matches carry finite and non-zero local position and direction, hasZed/hasPhi,
non-null segment refs) and the fields of the first segment match.
Per sdm: kinematics, type, standalone track availability/extra, chamber and segment-match counts.
"""
import json
import math
import sys

import numpy as np
import ROOT
from DataFormats.FWLite import Events, Handle

ROOT.gROOT.SetBatch(True)
DT, CSC = 1, 2  # MuonSubdetId
NANO_IDS = ["CutBasedIdLoose", "SoftCutBasedId", "SoftMvaId", "CutBasedIdGlobalHighPt", "CutBasedIdTrkHighPt"]
BITS = ["CutBasedIdLoose", "CutBasedIdMedium", "CutBasedIdMediumPrompt", "CutBasedIdTight", "SoftCutBasedId",
        "SoftMvaId", "CutBasedIdGlobalHighPt", "CutBasedIdTrkHighPt"]
EPS = 1e-6


def usable(ref):
    return bool(ref.isNonnull() and ref.isAvailable())


def same_track(a, b):
    """a, b: (charge, pt, eta, phi)"""
    return (a[0] == b[0] and abs(a[1] - b[1]) <= EPS * max(abs(b[1]), 1e-9) and abs(a[2] - b[2]) <= EPS
            and abs(math.remainder(a[3] - b[3], 2 * math.pi)) <= EPS)


def dsa_row(t):
    hp = t.hitPattern()
    return {
        "pt": t.pt(), "eta": t.eta(), "phi": t.phi(), "charge": t.charge(), "ptErr": t.ptError(),
        "dxy": t.dxy(), "dz": t.dz(), "chi2": t.chi2(), "ndof": t.ndof(), "normChi2": t.normalizedChi2(),
        "trkNumPlanes": hp.muonStationsWithValidHits(), "trkNumHits": hp.numberOfValidMuonHits(),
        "trkNumDTHits": hp.numberOfValidMuonDTHits(), "trkNumCSCHits": hp.numberOfValidMuonCSCHits(),
        "trkNumRPCHits": hp.numberOfValidMuonRPCHits(), "trkNumGEMHits": hp.numberOfValidMuonGEMHits(),
        "dtStations": hp.dtStationsWithValidHits(), "cscStations": hp.cscStationsWithValidHits(),
        "rpcStations": hp.rpcStationsWithValidHits(),
        "hasExtra": usable(t.extra()), "extraNonnull": bool(t.extra().isNonnull()),
    }


def seg_summary(m):
    n_ch = n_dt_ch = n_csc_ch = n_seg = n_dt_seg = n_csc_seg = 0
    n_pos = n_dir = n_zed = n_phi = n_dtref = n_cscref = n_refavail = 0
    first = None
    for ch in m.matches():
        n_ch += 1
        sub = ch.detector()
        n_dt_ch += sub == DT
        n_csc_ch += sub == CSC
        segs = ch.segmentMatches
        for s in segs:
            n_seg += 1
            n_dt_seg += sub == DT
            n_csc_seg += sub == CSC
            pos_ok = math.isfinite(s.x) and math.isfinite(s.y) and (s.x != 0 or s.y != 0)
            dir_ok = math.isfinite(s.dXdZ) and math.isfinite(s.dYdZ) and (s.dXdZ != 0 or s.dYdZ != 0)
            n_pos += pos_ok
            n_dir += dir_ok
            n_zed += bool(s.hasZed())
            n_phi += bool(s.hasPhi())
            dtref, cscref = s.dtSegmentRef.isNonnull(), s.cscSegmentRef.isNonnull()
            n_dtref += dtref
            n_cscref += cscref
            n_refavail += (dtref and s.dtSegmentRef.isAvailable()) or (cscref and s.cscSegmentRef.isAvailable())
            if first is None:
                first = (s.x, s.y, s.xErr, s.yErr, s.dXdZ, s.dYdZ, s.mask, s.hasZed(), s.hasPhi(), sub)
    r = {"nChambers": n_ch, "nDTChambers": n_dt_ch, "nCSCChambers": n_csc_ch, "nSegMatches": n_seg,
         "nDTSegMatches": n_dt_seg, "nCSCSegMatches": n_csc_seg, "nSegPosFilled": n_pos, "nSegDirFilled": n_dir,
         "nSegHasZed": n_zed, "nSegHasPhi": n_phi, "nSegDTRef": n_dtref, "nSegCSCRef": n_cscref,
         "nSegRefAvail": n_refavail}
    names = ["seg_x", "seg_y", "seg_xErr", "seg_yErr", "seg_dXdZ", "seg_dYdZ", "seg_mask", "seg_hasZed",
             "seg_hasPhi", "seg_det"]
    for k, v in zip(names, first if first else [np.nan] * 6 + [0, -1, -1, -1]):
        r[k] = v
    return r


def mu_row(m, bits, nano_ids):
    if m.isGlobalMuon():
        tr, which = m.globalTrack(), 1
    elif m.isStandAloneMuon():
        tr, which = m.standAloneMuon(), 2
    else:
        tr, which = m.tunePMuonBestTrack(), 3
    ok = usable(tr)
    hp = tr.hitPattern() if ok else None
    extra = ok and usable(tr.extra())
    outer = extra and tr.outerOk()
    sel = m.selectors()
    r = {"pt": m.pt(), "eta": m.eta(), "phi": m.phi(), "charge": m.charge(),
         "isLooseMuon": m.isLooseMuon(), "isGlobal": m.isGlobalMuon(), "isTracker": m.isTrackerMuon(),
         "isStandalone": m.isStandAloneMuon(), "isPF": m.isPFMuon(),
         "nanoSel": m.pt() > 15 or (m.pt() > 3 and any(sel & b for b in nano_ids)),
         "trkWhich": which, "trkOk": ok,
         "trkNumDTHits": hp.numberOfValidMuonDTHits() if ok else -1,
         "trkNumCSCHits": hp.numberOfValidMuonCSCHits() if ok else -1,
         "trkNumPlanes": hp.muonStationsWithValidHits() if ok else -1,
         "trkNumHits": hp.numberOfValidMuonHits() if ok else -1,
         "trkExtra": extra,
         "outerEta": tr.outerEta() if outer else -5.0, "outerPhi": tr.outerPhi() if outer else -5.0,
         "saAvail": usable(m.standAloneMuon()),
         "saExtra": usable(m.standAloneMuon()) and usable(m.standAloneMuon().extra()),
         "glbAvail": usable(m.globalTrack()),
         "glbExtra": usable(m.globalTrack()) and usable(m.globalTrack().extra())}
    for name, b in bits.items():
        r["bit_" + name] = bool(sel & b)
    r.update(seg_summary(m))
    return r


def sa_key(m):
    sa = m.standAloneMuon()
    if not usable(sa):
        return None
    return (sa.charge(), sa.pt(), sa.eta(), sa.phi())


def main():
    out, lumi_file, files = sys.argv[1], sys.argv[2], sys.argv[3:]
    lumis = {tuple(x) for x in json.load(open(lumi_file))}
    # PyROOT maps the Selector names to bit positions (CutBasedIdLoose -> 0): test the bits of selectors()
    bits = {n: 1 << int(getattr(ROOT.reco.Muon, n)) for n in BITS}
    nano_ids = [bits[n] for n in NANO_IDS]
    h_dsa, h_mu, h_sdm = (Handle("std::vector<reco::Track>"), Handle("std::vector<pat::Muon>"),
                          Handle("std::vector<pat::Muon>"))
    ev_cols = {k: [] for k in ["run", "lumi", "event", "ndsa", "nmu", "nsdm", "has_sdm"]}
    dsa, mu, sdm = {}, {}, {}
    seen = 0
    for ev in Events(files):
        seen += 1
        aux = ev.eventAuxiliary()
        run, lumi = aux.run(), aux.luminosityBlock()
        if (run, lumi) not in lumis:
            continue
        ev.getByLabel("displacedStandAloneMuons", h_dsa)
        ev.getByLabel("slimmedMuons", h_mu)
        has_sdm = ev.getByLabel("slimmedDisplacedMuons", h_sdm) and h_sdm.isValid()
        tracks = list(h_dsa.product())
        muons = list(h_mu.product())
        sdms = list(h_sdm.product()) if has_sdm else []
        sdm_keys = [sa_key(m) for m in sdms]
        mu_keys = [sa_key(m) for m in muons]
        drows = []
        for t in tracks:
            r = dsa_row(t)
            key = (t.charge(), t.pt(), t.eta(), t.phi())
            hits = [j for j, k in enumerate(sdm_keys) if k is not None and same_track(key, k)]
            r["nSdmSame"] = len(hits)
            if hits:
                m = sdms[hits[0]]
                r["sdmIdx"] = hits[0]
                r["sdmGlobal"], r["sdmTracker"] = m.isGlobalMuon(), m.isTrackerMuon()
                r["sdmSAOnly"] = (not m.isGlobalMuon()) and (not m.isTrackerMuon())
                r["sdmSAExtra"] = usable(m.standAloneMuon().extra())
                r["sdmSAKey"] = m.standAloneMuon().key()
                r["sdmPt"] = m.pt()
            else:
                r.update({"sdmIdx": -1, "sdmGlobal": False, "sdmTracker": False, "sdmSAOnly": False,
                          "sdmSAExtra": False, "sdmSAKey": -1, "sdmPt": -1.0})
            r["nMuSame"] = sum(1 for k in mu_keys if k is not None and same_track(key, k))
            drows.append(r)
        mrows = [mu_row(m, bits, nano_ids) for m in muons]
        srows = []
        for m in sdms:
            s = {"pt": m.pt(), "eta": m.eta(), "phi": m.phi(), "charge": m.charge(),
                 "isGlobal": m.isGlobalMuon(), "isTracker": m.isTrackerMuon(), "isStandalone": m.isStandAloneMuon(),
                 "saAvail": usable(m.standAloneMuon()),
                 "saExtra": usable(m.standAloneMuon()) and usable(m.standAloneMuon().extra()),
                 "innerAvail": usable(m.innerTrack())}
            ss = seg_summary(m)
            s.update({k: ss[k] for k in ("nChambers", "nSegMatches", "nSegPosFilled", "nSegDirFilled")})
            srows.append(s)
        for k, v in zip(ev_cols, [run, lumi, aux.event(), len(drows), len(mrows), len(srows), int(has_sdm)]):
            ev_cols[k].append(v)
        for rows, store in ((drows, dsa), (mrows, mu), (srows, sdm)):
            for r in rows:
                for k, v in r.items():
                    store.setdefault(k, []).append(v)
        if len(ev_cols["run"]) % 5000 == 0:
            print(f"{len(ev_cols['run'])} events kept of {seen} read", flush=True)
    arrays = {f"ev_{k}": np.asarray(v, dtype=np.int64) for k, v in ev_cols.items()}
    arrays.update({f"dsa_{k}": np.asarray(v) for k, v in dsa.items()})
    arrays.update({f"mu_{k}": np.asarray(v) for k, v in mu.items()})
    arrays.update({f"sdm_{k}": np.asarray(v) for k, v in sdm.items()})
    np.savez_compressed(out, files=np.asarray(files), n_read=seen, cmssw=np.asarray(ROOT.gSystem.Getenv("CMSSW_VERSION")),
                        **arrays)
    print(f"done: {len(ev_cols['run'])} events kept of {seen} read -> {out}")


if __name__ == "__main__":
    main()
