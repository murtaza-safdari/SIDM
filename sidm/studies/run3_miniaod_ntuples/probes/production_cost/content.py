#!/usr/bin/env python3
"""G5: technical content of lean outputs (no comparison with any reference; cost and content only).

usage (sidm_venv, from G5/): python3 scripts/content.py job [job ...]  -> results/content_<job>.json
Per job: compressed Events bytes per written event split by branch group; DSAMuon rows per event; for the columns the
maker rebuilds (definition G, prefix G_, and the unprefixed central-algorithm columns), the fraction of DSA rows left
at the producer's default (-1 for counts and indices, -999 for outer eta/phi) versus filled.
"""
import json
import sys

import numpy as np
import uproot

G5 = "/uscms_data/d3/murtazas/miniaod_probe/G5"
GROUPS = [("DSAMuonSeg_", "DSAMuonSeg (aux table, no rows in lean)"),
          ("DSAMuon_G_", "DSAMuon definition G"), ("DSAMuon_ex_", "DSAMuon ex_ (dev)"),
          ("DSAMuon_rb3_", "DSAMuon rb3_ (dev)"), ("DSAMuon_ref_", "DSAMuon ref_ (dev)"), ("DSAMuon_rb_", "DSAMuon rb_ (dev)"),
          ("DSAMuon_dispMu", "DSAMuon dispMu* (dev link)"), ("DSAMuon_", "DSAMuon other (central columns)"),
          ("nDSAMuon", "nDSAMuon"), ("Muon_", "Muon"), ("", "everything else")]
DEFAULTS = {"G_nSegments": -1, "G_nDTSegments": -1, "G_nCSCSegments": -1, "G_muonMatch1": -1, "G_muonMatch1idx": -1,
            "G_outerEta": -999, "nSegments": -1, "muonMatch1": -1, "outerEta": -999, "ex_nSegments": -1,
            "ref_nSegments": -1}

for job in sys.argv[1:]:
    res = {"job": job}
    with uproot.open(f"{G5}/out/{job}.root") as f:
        ev = f["Events"]
        n = ev.num_entries
        res["n_events"] = n
        by = {}
        for b in ev.branches:
            for pre, lab in GROUPS:
                if b.name.startswith(pre):
                    by.setdefault(lab, [0, 0])
                    by[lab][0] += b.compressed_bytes
                    by[lab][1] += 1
                    break
        res["bytes_per_event_by_group"] = {k: [round(v[0] / n, 1), v[1]] for k, v in by.items()} if n else {}
        if "nDSAMuon" in ev.keys() and n:
            nd = ev["nDSAMuon"].array(library="np")
            res["dsa_rows_per_event"] = float(nd.mean())
            res["dsa_rows_total"] = int(nd.sum())
            cols = {}
            for c, d in DEFAULTS.items():
                k = "DSAMuon_" + c
                if k in ev.keys():
                    a = np.asarray(ev[k].array(library="ak").layout.content if False else
                                   np.concatenate(ev[k].array(library="np")) if nd.sum() else np.array([]))
                    cols[c] = {"rows": int(a.size), "at_default": int((a == d).sum()),
                               "frac_filled": float((a != d).mean()) if a.size else None}
            res["rebuilt_columns"] = cols
            if "DSAMuon_cls" in ev.keys() and nd.sum():
                cl = np.concatenate(ev["DSAMuon_cls"].array(library="np"))
                res["cls_counts"] = {int(k): int(v) for k, v in zip(*np.unique(cl, return_counts=True))}
    json.dump(res, open(f"{G5}/results/content_{job}.json", "w"), indent=1)
    print(job, json.dumps(res)[:1500])
