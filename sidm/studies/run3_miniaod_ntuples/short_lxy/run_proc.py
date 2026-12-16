"""SidmProcessor on one side of a grid point, with the settings of the frozen test (frozen_test/tools/run_proc_alias.py:
channels base, 4mu, 2mu2e; histogram collection muon_base; no corrections; skim factor 1; IterativeExecutor).

  --side ref    the EXONanoAOD files, DSAMuon.nSegments := nDTSegments + ceil(trkNumCSCHits / 6) (as
                run_proc_alias.py --flavour asprod --nseg-correction)
  --side ours   the SIDMNANO files as written, with the branches of --drop removed from the input form. Default:
                Electron_mvaFall17V2noIso_WPL, which the frozen test's files lacked (the cut MVANonIsoWPL was skipped
                there with a warning) and which EXONanoAOD lacks; our production ntuple has it since 2026-12-07.
                Removing it keeps the cut skipped on both sides.

Simulation of the signal grid only: any path outside run3_signal_miniaod is refused.
usage: PYTHONPATH=<pkg> python run_proc.py --side ref|ours --sample S --year Y --out PREFIX FILE...
Writes PREFIX.coffea, PREFIX_cutflow.txt, PREFIX_columns.json."""
import argparse, json, sys, traceback
import numpy as np
import coffea.util
from coffea import processor
import sidm
from sidm.tools import sidm_processor, llpnanoaodschema

ap = argparse.ArgumentParser()
ap.add_argument("--side", required=True, choices=["ref", "ours"])
ap.add_argument("--drop", nargs="*", default=["Electron_mvaFall17V2noIso_WPL"])
ap.add_argument("--sample", required=True)
ap.add_argument("--year", required=True)
ap.add_argument("--channels", default="base,4mu,2mu2e")
ap.add_argument("--hist-collections", default="muon_base")
ap.add_argument("--out", required=True)
ap.add_argument("files", nargs="+")
a = ap.parse_args()
for f in a.files:
    if "/run3_signal_miniaod/" not in f:
        sys.exit("refusing a file outside the signal grid: " + f)
DROP = a.drop if a.side == "ours" else []
dropped = []


class DropSchema(llpnanoaodschema.LLPNanoAODSchema):
    def __init__(self, base_form, *args, **kwargs):
        fields, contents = base_form["fields"], base_form["contents"]
        for name in DROP:
            if name in fields:
                i = fields.index(name)
                del fields[i], contents[i]
                dropped.append(name)
        super().__init__(base_form, *args, **kwargs)


class Proc(sidm_processor.SidmProcessor):
    def process(self, events):
        if a.side == "ref":
            d = events.DSAMuon
            events["DSAMuon", "nSegments"] = d.nDTSegments + np.ceil(d.trkNumCSCHits / 6.0)
        return super().process(events)


print("sidm package:", sidm.__file__, "| side", a.side, "| drop", DROP, flush=True)
fileset = {a.sample: {"files": {f: "Events" for f in a.files}, "metadata": {"is_data": False, "skim_factor": 1.0, "year": a.year}}}
runner = processor.Runner(executor=processor.IterativeExecutor(), schema=DropSchema, chunksize=50_000, savemetrics=True, skipbadfiles=False)
p = Proc([c for c in a.channels.split(",") if c], [h for h in a.hist_collections.split(",") if h], corrections=None)
try:
    res = runner.run(fileset, processor_instance=p, treename="Events")
    out, metrics = res["out"], res.get("metrics", {})
except Exception:
    traceback.print_exc()
    print("RESULT: FAILED", flush=True)
    sys.exit(1)
cols = sorted(metrics.get("columns", []))
json.dump({"columns": cols, "entries": metrics.get("entries"), "files": a.files, "side": a.side,
           "dropped_from_form": sorted(set(dropped))}, open(a.out + "_columns.json", "w"), indent=0)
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
print("RESULT: OK entries", metrics.get("entries"), "columns read", len(cols), "| dropped from the form", sorted(set(dropped)), flush=True)
