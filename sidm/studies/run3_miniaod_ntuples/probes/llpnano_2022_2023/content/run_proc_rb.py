"""Run SidmProcessor on simulation files the way condor/run_sidm_chunk.py does (coffea Runner, LLPNanoAODSchema,
metadata is_data/skim_factor/year), with savemetrics=True so the Runner's access log gives the branches read.
Simulation only: refuses a file whose name contains a data primary-dataset path.
Usage: PYTHONPATH=<pkg> python run_proc_rb.py --sample S --year Y [--channels base,4mu,2mu2e]
       [--hist-collections muon_base] [--corrections default|none|a,b] [--chunksize N] [--maxchunks N]
       --out PREFIX FILE [FILE ...]   -> PREFIX.coffea, PREFIX_columns.json, PREFIX_cutflow.txt"""
import argparse, json, sys, traceback
import coffea.util
from coffea import processor
import sidm
from sidm.tools import sidm_processor, llpnanoaodschema

ap = argparse.ArgumentParser()
ap.add_argument("--sample", required=True)
ap.add_argument("--year", required=True)
ap.add_argument("--channels", default="base,4mu,2mu2e")
ap.add_argument("--hist-collections", default="muon_base")
ap.add_argument("--corrections", default="default")
ap.add_argument("--chunksize", type=int, default=50_000)
ap.add_argument("--maxchunks", type=int, default=None)
ap.add_argument("--out", required=True)
ap.add_argument("files", nargs="+")
a = ap.parse_args()
for f in a.files:
    if any(s in f for s in ("/Muon/", "/Muon0/", "/Muon1/", "/SingleMuon/", "/DoubleMuon/", "/SIDM/Data/")) or "/d2" in f:
        sys.exit("refusing data file " + f)
print("sidm package:", sidm.__file__, flush=True)
corr = True if a.corrections == "default" else (None if a.corrections in ("none", "") else a.corrections.split(","))
fileset = {a.sample: {"files": {f: "Events" for f in a.files},
                      "metadata": {"is_data": False, "skim_factor": 1.0, "year": a.year}}}
runner = processor.Runner(executor=processor.IterativeExecutor(), schema=llpnanoaodschema.LLPNanoAODSchema,
                          chunksize=a.chunksize, maxchunks=a.maxchunks, savemetrics=True, skipbadfiles=False)
p = sidm_processor.SidmProcessor([c for c in a.channels.split(",") if c],
                                 [h for h in a.hist_collections.split(",") if h], corrections=corr)
try:
    res = runner.run(fileset, processor_instance=p, treename="Events")   # savemetrics: a dict out/metrics/...
    out, metrics = res["out"], res.get("metrics", {})
except Exception:
    traceback.print_exc()
    print("RESULT: FAILED", flush=True)
    sys.exit(1)
cols = sorted(metrics.get("columns", []))
json.dump({"columns": cols, "entries": metrics.get("entries"), "files": a.files, "channels": a.channels,
           "hist_collections": a.hist_collections, "corrections": a.corrections}, open(a.out + "_columns.json", "w"), indent=0)
coffea.util.save(out, a.out + ".coffea")
def write_cutflow(out, sample, path):
    """simulation only: raw counts per cut (SimpleCutflow.rows), per channel"""
    with open(path, "w") as o:
        for ch, cf in out[sample]["cutflow"].items():
            if isinstance(cf, dict):   # {lj_reco: {channel: cutflow}} layout
                for ch2, cf2 in cf.items():
                    o.write("== %s %s\n" % (ch, ch2))
                    for cut, row in cf2.rows.items():
                        o.write("  %-60s raw %s\n" % (cut, row["raw"]))
                continue
            o.write("== %s\n" % ch)
            for cut, row in cf.rows.items():
                o.write("  %-60s raw %s\n" % (cut, row["raw"]))
write_cutflow(out, a.sample, a.out + "_cutflow.txt")
print("RESULT: OK entries", metrics.get("entries"), "columns read", len(cols), flush=True)
