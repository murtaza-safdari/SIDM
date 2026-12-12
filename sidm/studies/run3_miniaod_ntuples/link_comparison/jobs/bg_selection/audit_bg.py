"""SidmProcessor on simulation ntuples of the same events in different flavours, without touching analysis code:
the cross-cleaning inputs can be taken from differently named columns (aliases applied to the schema's input form),
and the segment count can be replaced by the processor-level correction nDTSegments + ceil(trkNumCSCHits / 6).
Presets (--flavour):
  asprod    central columns as they are in the file
  ref       DSAMuon_<c> <- DSAMuonMA_ref_<c>               (AOD-route file of the prototype: reference columns)
  g         DSAMuon_<c> <- DSAMuonMA_G_<c>, Muon_<m> <- MuonMA_<m'>   (MiniAOD-route file of the prototype)
  g_lean    DSAMuon_<c> <- DSAMuon_G_<c>,   Muon_outerEta/Phi <- Muon_gOuterEta/Phi   (lean file)
  ref_pix   ref, with Muon_outerEta/Phi <- MuonMA_refOuterEta/Phi and Muon_trkNumDTHits/CSCHits <- MuonMA_*, plus the
            pixel alias of asprod_pix (files of bg_selection_files.py, whose standard Muon outer directions are neither
            side's)
  g_pix     g plus the pixel alias of asprod_pix (files of bg_selection_files.py: DSAMuonMA_G_* hold the scaled-window
            columns)
With --event-lists the processor also returns, per channel, the run, lumi and event of every selected event and the
content of its lepton jets (PF muons, DSA muons, electrons, photons per lepton jet), written to PREFIX_events.parquet (one
row per selected event and channel). This uses the processor's debug output and an extra per-event object "evtid";
neither changes a cut or a count.
Usage: PYTHONPATH=<pkg> python run_proc_alias.py --flavour F [--nseg-correction] [--event-lists] --sample S --year Y --out PREFIX FILE..."""
import argparse, copy, json, sys, traceback
import numpy as np
import awkward as ak
import coffea.util
from coffea import processor
import sidm
from sidm.tools import sidm_processor, llpnanoaodschema

DEC = ["nSegments", "outerEta", "outerPhi"] + [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
PRESETS = {
    "asprod": {},
    "asprod_pix": {"Muon_trkNumPixelHits": "Muon_numberOfValidPixelHits"},
    "ref": {f"DSAMuon_{c}": f"DSAMuonMA_ref_{c}" for c in DEC},
    "g": {**{f"DSAMuon_{c}": f"DSAMuonMA_G_{c}" for c in DEC},
          "Muon_outerEta": "MuonMA_gOuterEta", "Muon_outerPhi": "MuonMA_gOuterPhi",
          "Muon_trkNumDTHits": "MuonMA_trkNumDTHits", "Muon_trkNumCSCHits": "MuonMA_trkNumCSCHits"},
    "g_lean": {**{f"DSAMuon_{c}": f"DSAMuon_G_{c}" for c in DEC},
               "Muon_outerEta": "Muon_gOuterEta", "Muon_outerPhi": "Muon_gOuterPhi"},
}
PIX = {"Muon_trkNumPixelHits": "Muon_numberOfValidPixelHits"}
PRESETS["ref_pix"] = {**PRESETS["ref"], "Muon_outerEta": "MuonMA_refOuterEta", "Muon_outerPhi": "MuonMA_refOuterPhi",
                      "Muon_trkNumDTHits": "MuonMA_trkNumDTHits", "Muon_trkNumCSCHits": "MuonMA_trkNumCSCHits", **PIX}
PRESETS["g_pix"] = {**PRESETS["g"], **PIX}
ap = argparse.ArgumentParser()
ap.add_argument("--flavour", required=True, choices=sorted(PRESETS))
ap.add_argument("--nseg-correction", action="store_true")
ap.add_argument("--phomap", default="2018", choices=["2018", "run3"])
ap.add_argument("--event-lists", action="store_true")
ap.add_argument("--sample", required=True)
ap.add_argument("--year", required=True)
ap.add_argument("--channels", default="base,4mu,2mu2e,base_sr,4mu_sr,2mu2e_sr")
ap.add_argument("--hist-collections", default="muon_base")
ap.add_argument("--out", required=True)
ap.add_argument("files", nargs="+")
a = ap.parse_args()
for f in a.files:
    if any(s in f for s in ("/Muon/", "/Muon0/", "/Muon1/", "/SingleMuon/", "/DoubleMuon/", "/SIDM/Data/", "pairs/")):
        sys.exit("refusing data file " + f)
ALIAS = PRESETS[a.flavour]
applied = []


class AliasSchema(llpnanoaodschema.LLPNanoAODSchema):
    def __init__(self, base_form, *args, **kwargs):
        fields, contents = base_form["fields"], base_form["contents"]
        for std, src in ALIAS.items():
            if src not in fields:
                raise RuntimeError(f"alias source {src} not in the file")
            form = copy.deepcopy(contents[fields.index(src)])
            if std in fields:
                contents[fields.index(std)] = form
            else:
                fields.append(std)
                contents.append(form)
            applied.append((std, src))
        super().__init__(base_form, *args, **kwargs)


EVT_BRANCHES = {
    "run": lambda so, ev: so["evtid"].run, "lumi": lambda so, ev: so["evtid"].lumi, "event": lambda so, ev: so["evtid"].event,
    "lj_pfMu_n": lambda so, ev: so["ljs"].pfMu_n, "lj_dsaMu_n": lambda so, ev: so["ljs"].dsaMu_n,
    "lj_electron_n": lambda so, ev: so["ljs"].electron_n, "lj_photon_n": lambda so, ev: so["ljs"].photon_n,
}


class Proc(sidm_processor.SidmProcessor):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        if a.event_lists:
            self.obj_defs = dict(self.obj_defs, evtid=lambda ev: ak.zip({"run": ev.run, "lumi": ev.luminosityBlock, "event": ev.event}))

    def process(self, events):
        if a.nseg_correction:
            d = events.DSAMuon
            events["DSAMuon", "nSegments"] = d.nDTSegments + np.ceil(d.trkNumCSCHits / 6.0)
        return super().process(events)



if a.phomap == "run3":
    from sidm.tools import utilities as _u
    _RUN3 = [("MinPtCut", 0), ("PhoSCEtaMultiRangeCut", 2), ("PhoFull5x5SigmaIEtaIEtaCut", 4), ("PhoSingleTowerHadOverEmCut", 6),
             ("ChHadIsoWithEALinScalingCut", 8), ("PhoIsoWithEALinScalingCut", 10), ("NeuHadIsoWithEAQuadScalingCut", 12)]
    def _sel(number, var1, var2):
        for var, start in _RUN3:
            if var != var1 and var != var2 and not _u.check_variablePhoton((number >> start) & 0b11):
                return False
        return True
    _u.select_numbersPhoton = _sel
    print("photon bitmap read with the Run 3 positions", flush=True)
print("sidm package:", sidm.__file__, "| flavour", a.flavour, "| nseg correction", a.nseg_correction, flush=True)
fileset = {a.sample: {"files": {f: "Events" for f in a.files}, "metadata": {"is_data": False, "skim_factor": 1.0, "year": a.year}}}
runner = processor.Runner(executor=processor.IterativeExecutor(), schema=AliasSchema, chunksize=50_000, savemetrics=True, skipbadfiles=False)
dbg = dict(debug=True, debug_branches=EVT_BRANCHES, include_default_debug_branches=False, debug_suppress_failures=False) if a.event_lists else {}
p = Proc([c for c in a.channels.split(",") if c], [h for h in a.hist_collections.split(",") if h], corrections=None, **dbg)
try:
    res = runner.run(fileset, processor_instance=p, treename="Events")
    out, metrics = res["out"], res.get("metrics", {})
except Exception:
    traceback.print_exc()
    print("RESULT: FAILED", flush=True)
    sys.exit(1)
cols = sorted(metrics.get("columns", []))
missing = [src for _, src in set(applied) if src not in cols]
json.dump({"columns": cols, "entries": metrics.get("entries"), "files": a.files, "flavour": a.flavour, "nseg_correction": a.nseg_correction,
           "aliases": sorted(set(applied)), "alias_sources_not_read": missing}, open(a.out + "_columns.json", "w"), indent=0)
if a.event_lists:
    import pandas as pd
    rows = []
    dbg_out = out[a.sample].pop("debug")
    for lj, chans in dbg_out.items():
        for ch, br in chans.items():
            v = {k: br[k].value for k in EVT_BRANCHES}
            if len({len(x) for x in v.values()}) != 1:
                print("RESULT: FAILED event-list branches of", ch, "differ in length", flush=True)
                sys.exit(1)
            d = pd.DataFrame({k: ak.to_numpy(v[k]) for k in ("run", "lumi", "event")})
            d["channel"], d["lj_reco"] = ch, lj
            for k in ("lj_pfMu_n", "lj_dsaMu_n", "lj_electron_n", "lj_photon_n"):
                d[k] = [list(map(int, x)) for x in ak.to_list(v[k])]
            rows.append(d)
    ev_df = pd.concat(rows, ignore_index=True)
    ev_df.to_parquet(a.out + "_events.parquet", index=False)
coffea.util.save(out, a.out + ".coffea")
with open(a.out + "_cutflow.txt", "w") as o:
    for ch, cf in out[a.sample]["cutflow"].items():
        if isinstance(cf, dict):
            for ch2, cf2 in cf.items():
                o.write("== %s %s\n" % (ch, ch2))
                for cut, row in cf2.rows.items():
                    o.write("  %-60s raw %s\n" % (cut, row["raw"]))
            continue
        o.write("== %s\n" % ch)
        for cut, row in cf.rows.items():
            o.write("  %-60s raw %s\n" % (cut, row["raw"]))
print("RESULT: OK entries", metrics.get("entries"), "columns read", len(cols), "| aliases applied", len(set(applied)), "| alias sources not read:", missing, flush=True)
