#!/usr/bin/env python3
"""Dump the DSA tracks and slimmedMuons of UL18 MiniAOD files to one .npz, for compare_2018.py.

Run with FWLite (cmsenv in a CMSSW area; written for CMSSW_16_0_10):
  mini_dump.py OUT.npz LUMIS.json URL [URL ...]
LUMIS.json: [[run, lumi], ...]; only events in these luminosity blocks are written.

Per event: run, lumi, event, number of DSA tracks and of slimmedMuons (offsets into the flat arrays).
Per DSA track (displacedStandAloneMuons, reco::Track): the kinematics and hit-pattern quantities the LLPNanoAOD
DSAMuonTableProducer stores, the DT and CSC stations with valid hits, and whether its TrackExtra is available.
Per slimmedMuon: kinematics, IDs, the hit counts of the track LLPNanoAOD's MuonExtendedTableProducer uses (global
track if global, else standalone track, else tunePMuonBestTrack), whether the NanoAOD Muon selection keeps it, the
chamber/segment-match counts, the fields of its first segment match, and which track references are usable.
"""
import json
import sys

import numpy as np
import ROOT
from DataFormats.FWLite import Events, Handle

ROOT.gROOT.SetBatch(True)
DT, CSC = 1, 2  # MuonSubdetId
NANO_IDS = ["CutBasedIdLoose", "SoftCutBasedId", "SoftMvaId", "CutBasedIdGlobalHighPt", "CutBasedIdTrkHighPt"]


def usable(ref):
    return bool(ref.isNonnull() and ref.isAvailable())


def dsa_row(t):
    hp = t.hitPattern()
    has_extra = usable(t.extra())
    return {
        "pt": t.pt(), "eta": t.eta(), "phi": t.phi(), "charge": t.charge(), "ptErr": t.ptError(),
        "dxy": t.dxy(), "dz": t.dz(), "vx": t.vx(), "vy": t.vy(), "vz": t.vz(),
        "chi2": t.chi2(), "ndof": t.ndof(), "normChi2": t.normalizedChi2(),
        "trkNumPlanes": hp.muonStationsWithValidHits(), "trkNumHits": hp.numberOfValidMuonHits(),
        "trkNumDTHits": hp.numberOfValidMuonDTHits(), "trkNumCSCHits": hp.numberOfValidMuonCSCHits(),
        "dtStations": hp.dtStationsWithValidHits(), "cscStations": hp.cscStationsWithValidHits(),
        "hasExtra": has_extra,
    }


def mu_row(m, sel_ids):
    if m.isGlobalMuon():
        tr, which = m.combinedMuon(), 1
    elif m.isStandAloneMuon():
        tr, which = m.standAloneMuon(), 2
    else:
        tr, which = m.tunePMuonBestTrack(), 3
    ok = usable(tr)
    hp = tr.hitPattern() if ok else None
    extra = ok and usable(tr.extra())
    outer = extra and tr.outerOk()
    nano_id = any(m.selectors() & b for b in sel_ids)
    r = {
        "pt": m.pt(), "eta": m.eta(), "phi": m.phi(), "charge": m.charge(),
        "looseId": bool(m.selectors() & sel_ids[0]), "isLooseMuon": m.isLooseMuon(),
        "isGlobal": m.isGlobalMuon(), "isTracker": m.isTrackerMuon(), "isStandalone": m.isStandAloneMuon(),
        "isPF": m.isPFMuon(), "nanoSel": m.pt() > 15 or (m.pt() > 3 and nano_id),
        "trkWhich": which, "trkOk": ok,
        "trkNumDTHits": hp.numberOfValidMuonDTHits() if ok else -1,
        "trkNumCSCHits": hp.numberOfValidMuonCSCHits() if ok else -1,
        "trkNumPlanes": hp.muonStationsWithValidHits() if ok else -1,
        "trkNumHits": hp.numberOfValidMuonHits() if ok else -1,
        "trkExtra": extra,
        "outerEta": tr.outerEta() if outer else -5.0, "outerPhi": tr.outerPhi() if outer else -5.0,
        "saNonnull": m.standAloneMuon().isNonnull(), "saAvail": usable(m.standAloneMuon()),
        "glbNonnull": m.globalTrack().isNonnull(), "glbAvail": usable(m.globalTrack()),
        "innerAvail": usable(m.innerTrack()),
        "saExtra": usable(m.standAloneMuon()) and usable(m.standAloneMuon().extra()),
        "glbExtra": usable(m.globalTrack()) and usable(m.globalTrack().extra()),
        "innerExtra": usable(m.innerTrack()) and usable(m.innerTrack().extra()),
    }
    n_dt = n_csc = n_ch = n_seg = 0
    first = None
    for ch in m.matches():
        n_ch += 1
        segs = ch.segmentMatches
        if segs.size() == 0:
            continue
        n_seg += segs.size()
        sub = ch.detector()
        n_dt += sub == DT
        n_csc += sub == CSC
        if first is None:
            s = segs[0]
            first = (s.x, s.y, s.xErr, s.yErr, s.dXdZ, s.dYdZ, s.mask, s.hasZed(), s.hasPhi())
    r.update({"nChambers": n_ch, "nDTChWithSeg": n_dt, "nCSCChWithSeg": n_csc, "nSegMatches": n_seg})
    for k, v in zip(["seg_x", "seg_y", "seg_xErr", "seg_yErr", "seg_dXdZ", "seg_dYdZ", "seg_mask",
                     "seg_hasZed", "seg_hasPhi"], first if first else [np.nan] * 6 + [0, -1, -1]):
        r[k] = v
    return r


def main():
    out, lumi_file, urls = sys.argv[1], sys.argv[2], sys.argv[3:]
    lumis = {tuple(x) for x in json.load(open(lumi_file))}
    # PyROOT maps these Selector names to bit positions (CutBasedIdLoose -> 0), so pat::Muon::passed(name)
    # would test an empty mask; test the bits of selectors() instead
    sel_ids = [1 << int(getattr(ROOT.reco.Muon, n)) for n in NANO_IDS]
    h_dsa, h_mu = Handle("std::vector<reco::Track>"), Handle("std::vector<pat::Muon>")
    ev_cols = {k: [] for k in ["run", "lumi", "event", "ndsa", "nmu"]}
    dsa, mu = {}, {}
    seen = 0
    for ev in Events(urls):
        seen += 1
        aux = ev.eventAuxiliary()
        run, lumi = aux.run(), aux.luminosityBlock()
        if (run, lumi) not in lumis:
            continue
        ev.getByLabel("displacedStandAloneMuons", h_dsa)
        ev.getByLabel("slimmedMuons", h_mu)
        drows = [dsa_row(t) for t in h_dsa.product()]
        mrows = [mu_row(m, sel_ids) for m in h_mu.product()]
        for k, v in zip(ev_cols, [run, lumi, aux.event(), len(drows), len(mrows)]):
            ev_cols[k].append(v)
        for rows, store in ((drows, dsa), (mrows, mu)):
            for r in rows:
                for k, v in r.items():
                    store.setdefault(k, []).append(v)
        if len(ev_cols["run"]) % 10000 == 0:
            print(f"{len(ev_cols['run'])} events kept of {seen} read", flush=True)
    arrays = {f"ev_{k}": np.asarray(v, dtype=np.int64) for k, v in ev_cols.items()}
    arrays.update({f"dsa_{k}": np.asarray(v) for k, v in dsa.items()})
    arrays.update({f"mu_{k}": np.asarray(v) for k, v in mu.items()})
    np.savez_compressed(out, urls=np.asarray(urls), n_read=seen, **arrays)
    print(f"done: {len(ev_cols['run'])} events kept of {seen} read -> {out}")


if __name__ == "__main__":
    main()
