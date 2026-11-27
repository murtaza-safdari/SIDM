#!/usr/bin/env python3
"""Print one line per G5 job from results/summary_<job>.json.

usage (from G5/): python3 scripts/table.py [job ...]   (default: every summary file)
"""
import glob
import json
import re
import sys

G5 = "/uscms_data/d3/murtazas/miniaod_probe/G5"
jobs = sys.argv[1:] or sorted(re.sub(r".*summary_(.*)\.json", r"\1", f) for f in glob.glob(f"{G5}/results/summary_*.json"))
print("job n_in n_out loopCPU/ev jobCPU/ev loopWall/ev initCPU_s rssFJR_MB rssTime_MB size_MB B/in B/out evB/out nbranch "
      "read_kB/in nlumis runs_genEventCount runs_genEventSumw events_sum_genw load_start load_end")
for j in jobs:
    s = json.load(open(f"{G5}/results/summary_{j}.json"))
    runs = s.get("runs") or {}
    gc = runs.get("genEventCount", ["-"])[0] if runs else "-"
    gs = runs.get("genEventSumw", ["-"])[0] if runs else "-"
    loads = [re.search(r"load average: ([\d.]+)", x).group(1) if "load average" in x else "-" for x in s.get("node", [])]
    loads += ["-"] * (2 - len(loads))
    print(j, int(s["NumberEvents"]), s["n_out"], f"{s['loop_cpu_per_ev']:.4f}", f"{s['job_cpu_per_ev']:.4f}",
          f"{s['loop_wall_per_ev']:.4f}", f"{s['TotalInitCPU']:.1f}", f"{s['PeakValueRss']:.0f}", f"{s['time_maxrss_MB']:.0f}",
          f"{s['size']/1e6:.2f}", f"{s['bytes_per_in']:.0f}", f"{s['bytes_per_out']:.0f}" if s["n_out"] else "-",
          f"{s['evbytes_per_out']:.0f}" if s["n_out"] else "-", s["n_branch"], f"{s['read_bytes_per_in']/1e3:.1f}",
          s["n_lumis"], gc, gs if isinstance(gs, str) else f"{gs:.2f}",
          f"{s['sum_genw']:.2f}" if s.get("sum_genw") not in (None, "") else "-", loads[0], loads[1])
