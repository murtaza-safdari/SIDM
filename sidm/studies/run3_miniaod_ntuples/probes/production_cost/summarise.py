#!/usr/bin/env python3
"""G5: per-job summary of cost and content. Run with the sidm_venv python (uproot, awkward), from G5/.

usage: python3 scripts/summarise.py job [job ...]      -> results/summary_<job>.json and a table on stdout

Per job, from the framework job report fjr/<job>.xml (Timing and SimpleMemoryCheck services of the
TimeMemorySummary customisation), /usr/bin/time -v (logs/<job>.time), the TrigReport / TimeReport summaries in
logs/<job>.err and the output file out/<job>.root:
  n_in       events processed (FJR NumberEvents)
  n_out      entries of the Events tree
  loop_cpu   TotalLoopCPU / n_in   (event loop only; first-event setup counts in the loop, module construction and
             the beginJob/beginRun work before the first event count in init)
  job_cpu    TotalJobCPU / n_in    (everything, incl. initialisation)
  loop_wall  TotalLoopTime / n_in
  rss_fjr    PeakValueRss [MB];  rss_time  max RSS from /usr/bin/time [MB]
  size       output file bytes; bytes_in = size / n_in; bytes_out = size / n_out
  ev_bytes   compressed bytes of the Events tree / n_out
  n_branch   branches of the Events tree
  runs       Runs tree content (generator counters); lumis = entries of LuminosityBlocks
  sum_genw   sum of Events genWeight (simulation)
  modules    TrigReport module summary (visited, executed) and TimeReport per-event real time for chosen modules
"""
import json
import os
import re
import sys
import xml.etree.ElementTree as ET

import awkward as ak
import numpy as np
import uproot

G5 = "/uscms_data/d3/murtazas/miniaod_probe/G5"
WATCH = ["sidmHLTFilter", "genWeightsTable", "DSAmuonsSimpleTable", "miniAODDSAMuonTable", "miniAODMuonExtendedTable",
         "muonTable", "jetPuppiTable", "finalMuons", "triggerObjectTable", "lheInfoTable", "genParticleTable",
         "slimmedMuonsWithUserData", "TriggerResults", "NANOAODoutput", "NANOAODSIMoutput"]


def fjr(job):
    root = ET.parse(os.path.join(G5, "fjr", f"{job}.xml")).getroot()
    vals = {}
    for m in root.iter("Metric"):
        vals[m.get("Name")] = m.get("Value")
    out = {}
    for f in root.iter("File"):
        te = f.find("TotalEvents")
        if te is not None and te.text is not None:
            out["fjr_out_events"] = int(te.text.strip())
    inp = [int(f.find("EventsRead").text) for f in root.iter("InputFile") if f.find("EventsRead") is not None]
    out["fjr_events_read"] = sum(inp)
    for k in ("NumberEvents", "TotalLoopCPU", "TotalLoopTime", "TotalJobCPU", "TotalJobTime", "TotalInitCPU",
              "TotalInitTime", "PeakValueRss", "AvgEventTime", "NumberOfThreads", "TotalEventSetupTime",
              "ROOT-tfile-read-totalMegabytes", "Timing-tstoragefile-read-totalMsecs"):
        if k in vals:
            out[k] = float(vals[k])
    return out


def timev(job):
    t = open(os.path.join(G5, "logs", f"{job}.time")).read()
    g = lambda pat: float(re.search(pat, t).group(1))
    return {"time_maxrss_MB": g(r"Maximum resident set size \(kbytes\): (\d+)") / 1024.0,
            "time_user": g(r"User time \(seconds\): ([\d.]+)"), "time_sys": g(r"System time \(seconds\): ([\d.]+)")}


def reports(job):
    lines = open(os.path.join(G5, "logs", f"{job}.err")).read().splitlines()
    res = {"paths": {}, "modules": {}, "time": {}}
    sect = None
    for ln in lines:
        if not ln.startswith(("TrigReport", "TimeReport")):
            continue
        if "Events total" in ln:
            m = re.search(r"total = (\d+) passed = (\d+)", ln)
            res["events_total"], res["events_passed"] = int(m.group(1)), int(m.group(2))
            continue
        if "----------" in ln:
            sect = ln
            continue
        parts = ln.split()
        if sect and ln.startswith("TrigReport") and "Path   Summary" in sect and len(parts) == 8 and parts[1].isdigit():
            res["paths"][parts[7]] = {"executed": int(parts[3]), "passed": int(parts[4])}
        if sect and ln.startswith("TrigReport") and "Module Summary" in sect and len(parts) == 7 and parts[1].isdigit():
            res["modules"][parts[6]] = {"visited": int(parts[1]), "executed": int(parts[2]), "passed": int(parts[3])}
        if sect and ln.startswith("TimeReport") and "Module Summary" in sect and len(parts) >= 4:
            try:
                res["time"][parts[-1]] = float(parts[1])  # per event, real seconds
            except ValueError:
                pass
    return res


def output(job):
    path = os.path.join(G5, "out", f"{job}.root")
    res = {"size": os.path.getsize(path)}
    with uproot.open(path) as f:
        ev = f["Events"]
        res["n_out"] = ev.num_entries
        res["n_branch"] = len(ev.keys())
        res["ev_comp_bytes"] = int(sum(b.compressed_bytes for b in ev.branches))
        res["dsa_branches"] = sorted(k for k in ev.keys() if k.startswith("DSAMuon"))
        res["muon_branches"] = len([k for k in ev.keys() if k.startswith("Muon_")])
        if "genWeight" in ev.keys():
            w = ev["genWeight"].array(library="np")
            res["sum_genw"], res["n_genw"] = float(w.sum()), int(len(w))
        if "nDSAMuon" in ev.keys() and ev.num_entries:
            n = ev["nDSAMuon"].array(library="np")
            res["dsa_rows_per_event"] = float(n.mean())
        lb = f["LuminosityBlocks"]
        res["n_lumis"] = lb.num_entries
        if lb.num_entries:
            r = lb.arrays(["run", "luminosityBlock"], library="np")
            res["lumis"] = sorted(set(zip(r["run"].tolist(), r["luminosityBlock"].tolist())))[:5]
        runs = f["Runs"]
        res["runs_entries"] = runs.num_entries
        res["runs_branches"] = sorted(runs.keys())
        res["runs"] = {}
        for k in ("genEventCount", "genEventSumw", "genEventSumw2", "LHEScaleSumw", "LHEPdfSumw", "PSSumw",
                  "nLHEScaleSumw", "nLHEPdfSumw", "nPSSumw"):
            if k in runs.keys():
                a = runs[k].array()
                a = ak.to_list(a)
                if a and isinstance(a[0], list):
                    a = [x[:3] for x in a]  # first entries of vector counters
                res["runs"][k] = a
    return res


def main(jobs):
    os.makedirs(os.path.join(G5, "results"), exist_ok=True)
    for job in jobs:
        s = {"job": job}
        s.update(fjr(job))
        s.update(timev(job))
        rep = reports(job)
        s["events_total"], s["events_passed"] = rep.get("events_total"), rep.get("events_passed")
        s["paths"] = rep["paths"]
        s["modules_watch"] = {m: rep["modules"].get(m) for m in WATCH if m in rep["modules"]}
        s["time_watch"] = {m: rep["time"].get(m) for m in WATCH if m in rep["time"]}
        s["time_all"] = rep["time"]
        s["n_modules_executed_eq_all"] = sum(1 for v in rep["modules"].values() if v["executed"] == s["events_total"])
        s["n_modules"] = len(rep["modules"])
        s.update(output(job))
        n = s["NumberEvents"]
        s["loop_cpu_per_ev"] = s["TotalLoopCPU"] / n
        s["job_cpu_per_ev"] = s["TotalJobCPU"] / n
        s["loop_wall_per_ev"] = s["TotalLoopTime"] / n
        s["bytes_per_in"] = s["size"] / n
        s["bytes_per_out"] = s["size"] / s["n_out"] if s["n_out"] else None
        s["evbytes_per_out"] = s["ev_comp_bytes"] / s["n_out"] if s["n_out"] else None
        s["read_bytes_per_in"] = s.get("ROOT-tfile-read-totalMegabytes", 0) * 1e6 / n
        node = open(os.path.join(G5, "logs", f"{job}.node")).read().split("\n")
        s["node"] = [x.strip() for x in node if x.strip()]
        json.dump(s, open(os.path.join(G5, "results", f"summary_{job}.json"), "w"), indent=1, default=str)
        bo = s["bytes_per_out"] or float("nan")
        print(f"{job:16s} n_in={n:6.0f} n_out={s['n_out']:6d} loopCPU/ev={s['loop_cpu_per_ev']:.4f} "
              f"jobCPU/ev={s['job_cpu_per_ev']:.4f} wall/ev={s['loop_wall_per_ev']:.4f} init={s['TotalInitCPU']:.1f}s "
              f"rss={s['PeakValueRss']:.0f}/{s['time_maxrss_MB']:.0f}MB B/in={s['bytes_per_in']:.0f} B/out={bo:.0f} "
              f"nbr={s['n_branch']} lumis={s['n_lumis']} read/in={s['read_bytes_per_in']:.0f} sumw={s.get('sum_genw', '')}")


if __name__ == "__main__":
    main(sys.argv[1:])
