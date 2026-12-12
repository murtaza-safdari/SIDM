#!/usr/bin/env python
"""Run one processor wrapper of frozen_test/tools (run_proc_alias.py or run_proc_g2.py) unchanged, with the selected
events of every channel recorded: the SidmProcessor of the package on PYTHONPATH is given its debug output (run, lumi,
event of every selected event; per lepton jet the PF muons, DSA muons, electrons and photons; the indices of the DSA
muons in the lepton jets) and an extra per-event object "evtid". Neither changes a cut or a count. The tool runs through
runpy with the arguments given after "--"; its outputs are written as before, and the event list goes to
<--out of the tool>_events.parquet (one row per selected event and channel).

usage: PYTHONPATH=<pkg> python with_event_lists.py TOOL.py -- <the tool's arguments>
"""
import runpy, sys

import awkward as ak
import pandas as pd
from sidm.tools import sidm_processor

tool, args = sys.argv[1], sys.argv[sys.argv.index("--") + 1:]
BR = {
    "run": lambda so, ev: so["evtid"].run, "lumi": lambda so, ev: so["evtid"].lumi, "event": lambda so, ev: so["evtid"].event,
    "lj_pfMu_n": lambda so, ev: so["ljs"].pfMu_n, "lj_dsaMu_n": lambda so, ev: so["ljs"].dsaMu_n,
    "lj_electron_n": lambda so, ev: so["ljs"].electron_n, "lj_photon_n": lambda so, ev: so["ljs"].photon_n,
    "lj_dsa_pt": lambda so, ev: so["ljs"].dsaMuons.pt, "lj_dsa_eta": lambda so, ev: so["ljs"].dsaMuons.eta,
    "lj_dsa_phi": lambda so, ev: so["ljs"].dsaMuons.phi,
}
_init = sidm_processor.SidmProcessor.__init__


def init(self, *a, **k):
    k.update(debug=True, debug_branches=BR, include_default_debug_branches=False, debug_suppress_failures=False)
    _init(self, *a, **k)
    self.obj_defs = dict(self.obj_defs, evtid=lambda ev: ak.zip({"run": ev.run, "lumi": ev.luminosityBlock, "event": ev.event}))


sidm_processor.SidmProcessor.__init__ = init
sys.argv = [tool] + args
try:
    g = runpy.run_path(tool, run_name="__main__")
except SystemExit as e:
    if e.code not in (0, None):
        raise
    sys.exit("the tool exited before returning its output")
out, sample, prefix = g["out"], g["a"].sample, g["a"].out
rows = []
for lj, chans in out[sample]["debug"].items():
    for ch, br in chans.items():
        v = {k: br[k].value for k in BR}
        if len({len(x) for x in v.values()}) != 1:
            sys.exit(f"event-list branches of {ch} differ in length")
        d = pd.DataFrame({k: ak.to_numpy(v[k]) for k in ("run", "lumi", "event")})
        d["channel"], d["lj_reco"] = ch, lj
        for k in BR:
            if k.startswith("lj_"):
                d[k] = ak.to_list(v[k])
        rows.append(d)
pd.concat(rows, ignore_index=True).to_parquet(prefix + "_events.parquet", index=False)
print("EVENT LISTS: OK", sum(len(r) for r in rows), "rows", flush=True)
