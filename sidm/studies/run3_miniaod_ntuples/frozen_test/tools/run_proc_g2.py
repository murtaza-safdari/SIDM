"""SidmProcessor on a simulation file of the diagnostic build, with the cross-cleaning inputs taken from the file
g2_make.py wrote for it (same events, same rows): either the successor's columns or frozen G's.

  --prefix G2_   DSAMuon_<c> <- DSAMuon_G2_<c>, Muon_outerEta/Phi <- Muon_g2OuterEta/Phi   (the successor)
  --prefix G_    DSAMuon_<c> <- DSAMuon_G_<c>,  Muon_outerEta/Phi <- Muon_gOuterEta/Phi    (frozen G; must give the
                 yields of run_proc_alias.py --flavour g_lean on the lean file of the same sample)

The columns are attached chunk by chunk after checking run, lumi, event and the DSAMuon and Muon row counts of every
event against the NANO file. The schema has already turned the file's muonMatchNidx columns into global indices
(DSAMuon.muonMatchNidxG and the nested DSAMuon.muonIdxG, which the matched_muons behaviour reads), so these are
rebuilt here from the attached local indices with the arithmetic of coffea's local2global and nestedindex; attaching
the thirteen decision columns alone leaves the matched PF muons those of the file's own columns. The number of
attached events and rows comes back through the processor output (the Runner works on a pickled copy of the
processor, so a module-level counter stays at zero). Analysis code is not touched. Simulation only: data paths are
refused.
usage: PYTHONPATH=<pkg> python run_proc_g2.py --prefix G2_|G_ --friend G2FILE.root --sample S --year Y --out PREFIX DIAG.root"""
import argparse, json, sys, traceback
import awkward as ak
import numpy as np
import uproot
import coffea.util
from coffea import processor
import sidm
from sidm.tools import sidm_processor, llpnanoaodschema

DEC = ["nSegments", "outerEta", "outerPhi"] + [f"muonMatch{k}" for k in range(1, 6)] + [f"muonMatch{k}idx" for k in range(1, 6)]
ap = argparse.ArgumentParser()
ap.add_argument("--prefix", required=True, choices=["G2_", "G_"])
ap.add_argument("--friend", required=True)
ap.add_argument("--sample", required=True)
ap.add_argument("--year", required=True)
ap.add_argument("--channels", default="base,4mu,2mu2e")
ap.add_argument("--hist-collections", default="muon_base")
ap.add_argument("--out", required=True)
ap.add_argument("file")
a = ap.parse_args()
for f in (a.file, a.friend):
    if any(s in f for s in ("/Muon/", "/Muon0/", "/Muon1/", "/SingleMuon/", "/DoubleMuon/", "/SIDM/Data/", "pairs/", "Muon_20", "Muon0_20", "Muon1_20", "T22", "T23", "T24")):
        sys.exit("refusing data file " + f)
OUTER = {"G2_": ("g2OuterEta", "g2OuterPhi"), "G_": ("gOuterEta", "gOuterPhi")}[a.prefix]
COLS = (["run", "luminosityBlock", "event", "nDSAMuon", "nMuon"] + [f"DSAMuon_{a.prefix}{c}" for c in DEC]
        + [f"Muon_{o}" for o in OUTER])


class Proc(sidm_processor.SidmProcessor):
    def process(self, events):
        start, stop = events.metadata["entrystart"], events.metadata["entrystop"]
        fr = uproot.open(a.friend)["Events"].arrays(COLS, entry_start=start, entry_stop=stop)
        if len(fr) != len(events):
            raise RuntimeError(f"friend has {len(fr)} events for entries {start}-{stop}, the file {len(events)}")
        for k in ("run", "luminosityBlock", "event"):
            if not ak.all(fr[k] == events[k]):
                raise RuntimeError(f"friend and file differ in {k}")
        if not ak.all(fr.nDSAMuon == ak.num(events.DSAMuon)) or not ak.all(fr.nMuon == ak.num(events.Muon)):
            raise RuntimeError("friend and file differ in the DSAMuon or Muon row counts")
        for c in DEC:
            events["DSAMuon", c] = fr[f"DSAMuon_{a.prefix}{c}"]
        events["Muon", "outerEta"] = fr[f"Muon_{OUTER[0]}"]
        events["Muon", "outerPhi"] = fr[f"Muon_{OUTER[1]}"]
        off = np.zeros(len(fr) + 1, dtype=np.int64)
        off[1:] = np.cumsum(ak.to_numpy(fr.nMuon))
        stack, nvalid = [], 0
        for k in range(1, 6):
            loc = ak.values_astype(fr[f"DSAMuon_{a.prefix}muonMatch{k}idx"], np.int64)
            glob = loc.mask[loc >= 0] + off[:-1]
            glob = ak.values_astype(ak.fill_none(glob.mask[glob < off[1:]], -1), np.int64)
            events["DSAMuon", f"muonMatch{k}idxG"] = glob
            stack.append(glob[:, :, np.newaxis])
            nvalid += int(ak.sum(glob >= 0))
        events["DSAMuon", "muonIdxG"] = ak.concatenate(stack, axis=2)
        out = super().process(events)
        out[events.metadata["dataset"]]["g2_attached"] = {"chunks": 1, "events": len(events), "dsa_rows": int(ak.sum(fr.nDSAMuon)),
                                                          "mu_rows": int(ak.sum(fr.nMuon)), "valid_match_indices": nvalid}
        return out


print("sidm package:", sidm.__file__, "| friend", a.friend, "| prefix", a.prefix, flush=True)
fileset = {a.sample: {"files": {a.file: "Events"}, "metadata": {"is_data": False, "skim_factor": 1.0, "year": a.year}}}
runner = processor.Runner(executor=processor.IterativeExecutor(), schema=llpnanoaodschema.LLPNanoAODSchema, chunksize=50_000, savemetrics=True, skipbadfiles=False)
p = Proc([c for c in a.channels.split(",") if c], [h for h in a.hist_collections.split(",") if h], corrections=None)
try:
    res = runner.run(fileset, processor_instance=p, treename="Events")
    out, metrics = res["out"], res.get("metrics", {})
except Exception:
    traceback.print_exc()
    print("RESULT: FAILED", flush=True)
    sys.exit(1)
attached = out[a.sample].get("g2_attached", {})
if attached.get("events") != metrics.get("entries"):
    print("RESULT: FAILED columns attached for", attached.get("events"), "of", metrics.get("entries"), "events", flush=True)
    sys.exit(1)
json.dump({"file": a.file, "friend": a.friend, "prefix": a.prefix, "attached": attached, "entries": metrics.get("entries"),
           "columns": sorted(metrics.get("columns", []))}, open(a.out + "_columns.json", "w"), indent=0)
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
print("RESULT: OK entries", metrics.get("entries"), "| attached", attached, flush=True)
