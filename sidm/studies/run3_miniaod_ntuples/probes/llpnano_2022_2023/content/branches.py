"""Per file: trees, Events branches with their uproot typenames, Runs and LuminosityBlocks branches and the
Runs-tree values (summed over rows). Usage: python -I branches.py OUT.json TAG=PATH [TAG=PATH ...]"""
import json, sys
import numpy as np
import uproot

out = {}
for arg in sys.argv[2:]:
    tag, path = arg.split("=", 1)
    f = uproot.open(path, timeout=300)
    rec = {"path": path, "trees": sorted({k.split(";")[0] for k in f.keys()})}
    ev = f["Events"]
    rec["n_events"] = int(ev.num_entries)
    rec["events"] = {k: str(ev[k].typename) for k in ev.keys()}
    rec["events_title"] = {k: ev[k].title for k in ev.keys()}
    for tname in ("Runs", "LuminosityBlocks"):
        if tname in f:
            t = f[tname]
            rec[tname] = {k: str(t[k].typename) for k in t.keys()}
            rec[tname + "_entries"] = int(t.num_entries)
    if "Runs" in f:
        t = f["Runs"]
        vals = {}
        for k in t.keys():
            try:
                a = t[k].array(library="np")
                if a.dtype == object:
                    a = np.stack([np.asarray(x, dtype=float) for x in a])
                vals[k] = np.asarray(a, dtype=float).sum(axis=0).tolist()
            except Exception as e:
                vals[k] = "unreadable: %s" % type(e).__name__
        rec["Runs_values"] = vals
    out[tag] = rec
    print(tag, rec["n_events"], "events", len(rec["events"]), "Events branches; trees", rec["trees"], flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=0)
