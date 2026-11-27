#!/usr/bin/env python3
"""CPU per event and output bytes per event from the framework job reports and output files.
usage: python3 timing_table.py <out.csv> <name>:<fjr.xml>:<output.root> [...]
CPU/event (loop)  = TotalLoopCPU / events processed  (excludes job start-up: TotalInitCPU)
CPU/event (job)   = TotalJobCPU / events processed   (includes start-up; this is what 100-event jobs cost)
bytes/event(file) = output file size / events; bytes/event(Events) = compressed bytes of the Events tree / events
"""
import sys, csv, os
import xml.etree.ElementTree as ET
import uproot
rows = []
for spec in sys.argv[2:]:
    name, fjr, out = spec.split(":")
    root = ET.parse(fjr).getroot()
    m = {}
    for summ in root.iter("PerformanceSummary"):
        for met in summ.iter("Metric"):
            m[f"{summ.get('Metric')}.{met.get('Name')}"] = met.get("Value")
    nev = sum(int(e.text) for f in root.iter("File") for e in f.iter("TotalEvents") if f.find("OutputModuleClass") is not None)
    nin = sum(int(e.text) for f in root.iter("InputFile") for e in f.iter("EventsRead"))
    g = lambda k: float(m.get(f"Timing.{k}", "nan"))
    t = uproot.open(out)["Events"]
    zipb = sum(b.compressed_bytes for b in t.branches)
    size = os.path.getsize(out)
    rows.append({"config": name, "events_read": nin, "events_written": nev,
                 "threads": m.get("Timing.NumberOfThreads"), "streams": m.get("Timing.NumberOfStreams"),
                 "TotalJobCPU_s": g("TotalJobCPU"), "TotalInitCPU_s": g("TotalInitCPU"), "TotalLoopCPU_s": g("TotalLoopCPU"),
                 "cpu_per_event_loop_s": round(g("TotalLoopCPU") / nin, 4), "cpu_per_event_job_s": round(g("TotalJobCPU") / nin, 4),
                 "AvgEventCPU_s": g("AvgEventCPU"), "TotalJobTime_s": g("TotalJobTime"),
                 "peak_rss_MB": m.get("ApplicationMemory.PeakValueRss"),
                 "file_bytes": size, "bytes_per_event_file": round(size / nev), "events_tree_zip_bytes": zipb,
                 "bytes_per_event_events_tree": round(zipb / nev), "n_branches": len(t.branches)})
with open(sys.argv[1], "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
for r in rows:
    print(r["config"], r["events_read"], "CPU/ev loop", r["cpu_per_event_loop_s"], "job", r["cpu_per_event_job_s"],
          "init", r["TotalInitCPU_s"], "B/ev file", r["bytes_per_event_file"], "B/ev Events", r["bytes_per_event_events_tree"],
          "branches", r["n_branches"], "rss", r["peak_rss_MB"])
