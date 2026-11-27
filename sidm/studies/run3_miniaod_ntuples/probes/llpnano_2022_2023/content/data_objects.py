"""Object-level readiness on any file, data included (blinded analysis: no event selection, no channel, no cutflow).
Per file: (1) presence and uproot type of every branch the processor read on simulation (COLUMNS json from
run_proc_rb.py), compared with the type in REF (a simulation file the processor ran on); (2) NanoEvents with
LLPNanoAODSchema (virtual mode, as coffea's Runner): each preLj_objs definition of sidm/definitions/objects.py built,
OK or the exception; (3) per-event multiplicities of Muon, DSAMuon, Electron, Photon and PV npvs/npvsGood;
(4) DSAMuon.matched_muons (the cross-reference the cross-cleaning reads) built; (5) fractions of the four trigger bits.
Usage: PYTHONPATH=<pkg> python data_objects.py COLUMNS.json REF=PATH OUT.json TAG=PATH [TAG=PATH ...]"""
import json, sys, warnings
import numpy as np
import awkward as ak
import uproot
from coffea.nanoevents import NanoEventsFactory
import sidm
from sidm.tools.llpnanoaodschema import LLPNanoAODSchema
from sidm.definitions.objects import preLj_objs
# importing the processor module installs its local2global transform (cast of the float32 *idx columns to int64),
# without which coffea's transform raises RuntimeError on the DSAMuon_muonMatchNidx cross-reference
import sidm.tools.sidm_processor  # noqa: F401
warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=FutureWarning)

cols = json.load(open(sys.argv[1]))["columns"]
reftag, refpath = sys.argv[2].split("=", 1)
outp = sys.argv[3]
reft = uproot.open(refpath)["Events"]
reftypes = {c: str(reft[c].typename) for c in cols if c in reft}
TRIG = ["HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed", "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4",
        "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4"]
res = {"sidm": sidm.__file__, "columns_file": sys.argv[1], "n_columns": len(cols), "ref": refpath}
def q(a):
    a = np.asarray(a)
    return {"mean": float(a.mean()), "p50": float(np.percentile(a, 50)), "p90": float(np.percentile(a, 90)),
            "p99": float(np.percentile(a, 99)), "max": float(a.max()), "frac0": float((a == 0).mean())}
for arg in sys.argv[4:]:
    tag, path = arg.split("=", 1)
    r = {"path": path}
    t = uproot.open(path)["Events"]
    r["n_events"] = int(t.num_entries)
    missing = [c for c in cols if c not in t]
    typed = {c: (str(t[c].typename), reftypes.get(c)) for c in cols if c in t and str(t[c].typename) != reftypes.get(c)}
    r["columns_missing"] = missing
    r["columns_type_differs_from_ref"] = typed
    ev = NanoEventsFactory.from_root({path: "Events"}, schemaclass=LLPNanoAODSchema, mode="virtual").events()
    built = {}
    for name, fn in preLj_objs.items():
        try:
            obj = fn(ev)
            n = len(obj)
            if hasattr(obj, "fields") and obj.fields:   # touch one field so a missing branch shows up
                ak.materialize(obj[obj.fields[0]]) if hasattr(ak, "materialize") else np.asarray(ak.flatten(obj[obj.fields[0]], axis=None))
            built[name] = "OK"
        except Exception as e:
            built[name] = "%s: %s" % (type(e).__name__, str(e).splitlines()[0][:120])
    r["objects"] = built
    mult = {}
    for c in ("Muon", "DSAMuon", "Electron", "Photon"):
        mult["n" + c] = q(ak.to_numpy(ak.num(ev[c])))
    mult["PV_npvs"] = q(ak.to_numpy(ev.PV.npvs)); mult["PV_npvsGood"] = q(ak.to_numpy(ev.PV.npvsGood))
    r["multiplicity"] = mult
    try:
        mm = ev.DSAMuon.matched_muons
        nm = ak.flatten(mm.numMatch, axis=None)
        pt = ak.flatten(mm.pt, axis=None)
        r["matched_muons"] = {"dsa_rows": int(ak.sum(ak.num(ev.DSAMuon))), "slots": int(len(nm)),
                              "slots_numMatch_ge1": int(ak.sum(nm >= 1)),
                              "slots_none_pf": int(ak.sum(ak.is_none(pt))),
                              "slots_numMatch_ge1_and_none_pf": int(ak.sum((nm >= 1) & ak.is_none(pt)))}
    except Exception as e:
        r["matched_muons"] = "%s: %s" % (type(e).__name__, str(e)[:200])
    trig = {}
    arr = t.arrays([p for p in TRIG if p in t], library="np")
    orr = np.zeros(r["n_events"], bool)
    for p in TRIG:
        if p in arr:
            trig[p] = float(arr[p].mean()); orr |= arr[p]
        else:
            trig[p] = None
    trig["OR"] = float(orr.mean())
    r["trigger_fractions"] = trig
    res[tag] = r
    print(tag, r["n_events"], "missing", len(missing), "typediff", len(typed),
          "objects not OK:", {k: v for k, v in built.items() if v != "OK"}, flush=True)
json.dump(res, open(outp, "w"), indent=1)
