"""SidmProcessor on simulation ntuples of the same events in different flavours, without touching analysis code:
the cross-cleaning inputs can be taken from differently named columns (aliases applied to the schema's input form),
and the segment count can be replaced by the processor-level correction nDTSegments + ceil(trkNumCSCHits / 6).
Presets (--flavour):
  asprod    central columns as they are in the file
  ref       DSAMuon_<c> <- DSAMuonMA_ref_<c>               (AOD-route file of the prototype: reference columns)
  g         DSAMuon_<c> <- DSAMuonMA_G_<c>, Muon_<m> <- MuonMA_<m'>   (MiniAOD-route file of the prototype)
  g_lean    DSAMuon_<c> <- DSAMuon_G_<c>,   Muon_outerEta/Phi <- Muon_gOuterEta/Phi   (lean file)
Usage: PYTHONPATH=<pkg> python run_proc_alias.py --flavour F [--nseg-correction] --sample S --year Y --out PREFIX FILE..."""
import argparse, copy, json, sys, traceback
import numpy as np
import coffea.util
from coffea import processor
import sidm
from sidm.tools import sidm_processor, llpnanoaodschema

DEC = ["nSegments", "outerEta", "outerPhi"] + [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
PRESETS = {
    "asprod": {},
    "ref": {f"DSAMuon_{c}": f"DSAMuonMA_ref_{c}" for c in DEC},
    "g": {**{f"DSAMuon_{c}": f"DSAMuonMA_G_{c}" for c in DEC},
          "Muon_outerEta": "MuonMA_gOuterEta", "Muon_outerPhi": "MuonMA_gOuterPhi",
          "Muon_trkNumDTHits": "MuonMA_trkNumDTHits", "Muon_trkNumCSCHits": "MuonMA_trkNumCSCHits"},
    "g_lean": {**{f"DSAMuon_{c}": f"DSAMuon_G_{c}" for c in DEC},
               "Muon_outerEta": "Muon_gOuterEta", "Muon_outerPhi": "Muon_gOuterPhi"},
}
ap = argparse.ArgumentParser()
ap.add_argument("--flavour", required=True, choices=sorted(PRESETS))
ap.add_argument("--nseg-correction", action="store_true")
ap.add_argument("--sample", required=True)
ap.add_argument("--year", required=True)
ap.add_argument("--channels", default="base,4mu,2mu2e")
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


class Proc(sidm_processor.SidmProcessor):
    def process(self, events):
        if a.nseg_correction:
            d = events.DSAMuon
            events["DSAMuon", "nSegments"] = d.nDTSegments + np.ceil(d.trkNumCSCHits / 6.0)
        return super().process(events)


print("sidm package:", sidm.__file__, "| flavour", a.flavour, "| nseg correction", a.nseg_correction, flush=True)
fileset = {a.sample: {"files": {f: "Events" for f in a.files}, "metadata": {"is_data": False, "skim_factor": 1.0, "year": a.year}}}
runner = processor.Runner(executor=processor.IterativeExecutor(), schema=AliasSchema, chunksize=50_000, savemetrics=True, skipbadfiles=False)
p = Proc([c for c in a.channels.split(",") if c], [h for h in a.hist_collections.split(",") if h], corrections=None)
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
