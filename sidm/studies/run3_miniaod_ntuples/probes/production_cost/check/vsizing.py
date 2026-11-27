#!/usr/bin/env python3
"""Check of the cost measurement: independent recomputation of the 2024 gate rows.

usage (sidm_venv, from G5/verify): python3 scripts/vsizing.py
Event counts: verifier's own DAS summary for the 22 2024 muon datasets (das/summary_counts.txt); 2024 background
totals from the probe's das/sizing_das_counts.txt (three datasets cross-checked against the verifier's DAS query).
Per-event CPU: FJR TotalLoopCPU/NumberEvents of the probe's jobs (re-read by vsum.py) plus TotalInitCPU per input
file. Wall = CPU x r + files x 120 s; r is varied (1.10 probe, and the verifier's measured remote-read ratios).
"""
import json
import re

G5 = "/uscms_data/d3/murtazas/miniaod_probe/G5"
V = G5 + "/verify"

# 2024 muon data from the verifier's own DAS summary
data = []
for ln in open(V + "/das/summary_counts.txt"):
    if not ln.startswith("/Muon"):
        continue
    ds, js = ln.split(" ", 1)
    d = json.loads(js)[0]
    data.append((ds, d["nevents"], d["file_size"], d["nfiles"]))
assert len(data) == 22, len(data)

mc = []
for ln in open(G5 + "/das/sizing_das_counts.txt"):
    p = ln.split()
    if p[0] == "mc" and p[1] == "2024":
        nums = sorted(int(x) for x in p[3:] if re.fullmatch(r"\d+", x))
        mc.append((p[2], nums[1], nums[2], nums[0]))  # nfiles < nevents < size for these rows
assert len(mc) == 50, len(mc)

J = {}
for fn in ("results/probe_jobs_vsum.jsonl", "results/probe_jobs_vsum2.jsonl"):
    for ln in open(V + "/" + fn):
        s = json.loads(ln)
        J[s["job"]] = s


def cost(rows, job):
    s = J[job]
    loop = s["TotalLoopCPU"] / s["NumberEvents"]
    ev = sum(r[1] for r in rows)
    files = sum(r[3] for r in rows)
    cpu_h = (ev * loop + files * s["TotalInitCPU"]) / 3600
    return ev, files, cpu_h, sum(r[2] for r in rows)


def days(cpu_h, files, r, slots=500):
    return (cpu_h * r + files * 120 / 3600) / slots / 24


out = {}
for name, rows, jobs in (("data2024", data, ["d24_std", "d24_lean", "d24_trigC", "d24_trigD", "d24_trigN"]),
                         ("bkg2024", mc, ["tt24_std", "tt24_lean", "qcd24_lean", "tt24_trigC_w", "tt24_trigD_w", "tt24_trigN_w"])):
    for j in jobs:
        ev, files, cpu_h, size = cost(rows, j)
        out[(name, j)] = (ev, files, cpu_h, size)
        print(f"{name:9s} {j:13s} ev={ev:,} files={files:,} TB={size/1e12:.1f} cpu_h={cpu_h:,.0f} "
              f"days@500(r=1.10)={days(cpu_h, files, 1.10):.2f}")

print()
for label, dj, mj in (("unfiltered", "d24_lean", "tt24_lean"), ("(c) both", "d24_trigC", "tt24_trigC_w"),
                      ("(d) both", "d24_trigD", "tt24_trigD_w"), ("(c) data only", "d24_trigC", "tt24_lean")):
    a, b = out[("data2024", dj)], out[("bkg2024", mj)]
    cpu = a[2] + b[2]
    files = a[1] + b[1]
    row = " ".join(f"r={r:.2f}:{days(cpu, files, r):.1f}d" for r in (1.10, 1.5, 2.0, 3.0))
    print(f"{label:14s} cpu_h={cpu:,.0f} files={files:,}  days@500 {row}  slots for 14 d @r=1.10: "
          f"{(cpu*1.10 + files*120/3600)/14/24:.0f}")
tb = sum(r[2] for r in data) / 1e12 + sum(r[2] for r in mc) / 1e12
print(f"\n2024 data+bkg input {tb:.1f} TB; sustained rate for 14 days {tb*1e12/(14*86400)/1e9:.3f} GB/s")
