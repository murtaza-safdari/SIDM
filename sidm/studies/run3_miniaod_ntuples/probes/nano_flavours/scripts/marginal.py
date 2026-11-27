#!/usr/bin/env python3
"""Marginal CPU and bytes per event from the 100- and 300-event runs of the same configuration:
(X(300) - X(100)) / 200, which removes the fixed per-job and per-file costs.
usage: python3 marginal.py results/timing_r1.csv results/timing_r2_300ev.csv results/marginal.csv"""
import sys, csv
a = {r["config"]: r for r in csv.DictReader(open(sys.argv[1]))}
b = {r["config"]: r for r in csv.DictReader(open(sys.argv[2]))}
rows = []
for c in b:
    r1, r2 = a[c], b[c]
    n1, n2 = int(r1["events_read"]), int(r2["events_read"])
    d = n2 - n1
    rows.append({"config": c, "events": f"{n1}->{n2}",
                 "marginal_cpu_s_per_event_loop": round((float(r2["TotalLoopCPU_s"]) - float(r1["TotalLoopCPU_s"])) / d, 4),
                 "marginal_cpu_s_per_event_job": round((float(r2["TotalJobCPU_s"]) - float(r1["TotalJobCPU_s"])) / d, 4),
                 "marginal_file_bytes_per_event": round((int(r2["file_bytes"]) - int(r1["file_bytes"])) / d),
                 "marginal_events_tree_bytes_per_event": round((int(r2["events_tree_zip_bytes"]) - int(r1["events_tree_zip_bytes"])) / d)})
with open(sys.argv[3], "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
