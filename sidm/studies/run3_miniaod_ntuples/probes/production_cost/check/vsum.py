#!/usr/bin/env python3
"""Check of the cost measurement: independent read of FJR, TrigReport and the NANO output for jobs of the probe or of the verifier.

usage (sidm_venv python):  python3 vsum.py <base dir: G5 or G5/verify> job [job ...]  -> JSON lines on stdout
Per job: FJR NumberEvents, TotalLoopCPU, TotalInitCPU, TotalLoopTime, PeakValueRss, read MB; Events entries;
TrigReport counts of the table producers (executed) and the number of modules executed on every event;
Runs tree: every field, full vectors; LuminosityBlocks (run, LS) list; sum of genWeight over Events;
PV_npvs and nMuon / nDSAMuon means (technical multiplicities only).
"""
import json
import os
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np
import uproot

TABLES = ["muonTable", "jetPuppiTable", "triggerObjectTable", "finalMuons", "miniAODDSAMuonTable",
          "miniAODMuonExtendedTable", "DSAmuonsSimpleTable", "genWeightsTable", "lheInfoTable", "genParticleTable",
          "sidmHLTFilter", "TriggerResults"]


def fjr(base, job):
    r = ET.parse(os.path.join(base, "fjr", f"{job}.xml")).getroot()
    m = {x.get("Name"): x.get("Value") for x in r.iter("Metric")}
    out = {k: float(m[k]) for k in ("NumberEvents", "TotalLoopCPU", "TotalInitCPU", "TotalLoopTime", "TotalJobCPU",
                                     "PeakValueRss", "ROOT-tfile-read-totalMegabytes") if k in m}
    out["EventsRead"] = sum(int(f.find("EventsRead").text) for f in r.iter("InputFile") if f.find("EventsRead") is not None)
    return out


def trig(base, job):
    mods, total, sect = {}, None, ""
    for ln in open(os.path.join(base, "logs", f"{job}.err")):
        if not ln.startswith("TrigReport"):
            continue
        if "Events total" in ln:
            total = int(re.search(r"total = (\d+)", ln).group(1))
        elif "----------" in ln:
            sect = ln
        elif "Module Summary" in sect:
            p = ln.split()
            if len(p) == 7 and p[1].isdigit():
                mods[p[6]] = (int(p[1]), int(p[2]))
    return {"trig_total": total, "n_modules": len(mods),
            "n_exec_all": sum(1 for v in mods.values() if v[1] == total),
            "exec_all_names": sorted(k for k, v in mods.items() if v[1] == total),
            "tables": {k: mods[k] for k in TABLES if k in mods}}


def out(base, job):
    res = {}
    with uproot.open(os.path.join(base, "out", f"{job}.root")) as f:
        ev = f["Events"]
        res["n_out"] = ev.num_entries
        keys = set(ev.keys())
        if ev.num_entries:
            for b in ("PV_npvs", "nMuon", "nDSAMuon"):
                if b in keys:
                    res["mean_" + b] = float(np.mean(ev[b].array(library="np")))
        if "genWeight" in keys:
            w = ev["genWeight"].array(library="np").astype(np.float64)
            res["sum_genw_events"] = float(w.sum())
            res["n_neg_genw_events"] = int((w < 0).sum())
        lb = f["LuminosityBlocks"].arrays(["run", "luminosityBlock"], library="np")
        res["lumis"] = sorted(set(zip(lb["run"].tolist(), lb["luminosityBlock"].tolist())))
        runs = f["Runs"]
        rr = {}
        for k in runs.keys():
            a = runs[k].array(library="np")
            if a.dtype == object:
                a = [np.asarray(x, dtype=np.float64) for x in a]
                rr[k] = [x.tolist() for x in a]
            else:
                rr[k] = a.tolist()
        res["runs"] = rr
    return res


def main():
    base = sys.argv[1]
    for job in sys.argv[2:]:
        s = {"job": job}
        s.update(fjr(base, job))
        s.update(trig(base, job))
        s.update(out(base, job))
        n = s["NumberEvents"]
        s["loop_cpu_per_ev"] = s["TotalLoopCPU"] / n
        s["loop_wall_over_cpu"] = s["TotalLoopTime"] / s["TotalLoopCPU"]
        s["read_kB_per_ev"] = s.get("ROOT-tfile-read-totalMegabytes", 0) * 1e3 / n
        s["size_B"] = os.path.getsize(os.path.join(base, "out", f"{job}.root"))
        print(json.dumps(s))


if __name__ == "__main__":
    main()
