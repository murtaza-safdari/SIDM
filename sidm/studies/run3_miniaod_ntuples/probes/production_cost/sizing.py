#!/usr/bin/env python3
"""G5 sizing: CPU-hours, output volume and wall time on N condor slots, from the measured per-event numbers.

usage (sidm_venv or any python3, from G5/): python3 scripts/sizing.py  -> results/sizing.json, results/sizing.md

Event counts and input sizes: DAS, re-queried by das_sizing.sh (das/sizing_das_counts.txt) for the dataset lists of
the dataset inventory (muon PDs DoubleMuon/Muon/Muon0/Muon1, nominal + prompt-only processings; background MINIAODSIM nominal rows).
Per-event cost: results/summary_<job>.json (one thread, loop CPU per input event) plus the per-job initialisation
CPU spread over one input file per job (events per file from DAS, per dataset).
Era mapping: 2024 data -> d24_* jobs (Muon0 2024F file); 2022 data -> data22_*_3k (Muon 2022D), 2023 data ->
data23_*_3k (Muon0 2023C); 2024 simulation -> tt24_* (TTto2L2Nu Summer24); 2022/2022EE/2023/2023BPix simulation ->
tt23_*_3k (TTto2L2Nu Summer23; the 2022 campaigns were not measured and take the 2023 numbers).
'floor' = the filter that rejects every event (trigN): the cost of reading the input, a lower bound for any filter.
Wall time: CPU x (wall/CPU ratio) / slots, with the ratio measured in the remote-read QCD job (xrootd through the FNAL
site redirector on an interactive node), plus a fixed overhead per job (assumption: 120 s for start-up and stage-out).
Requirement fixed beforehand: pass if within about two weeks (<= 14 days), fail if more than two months (> 61 days).
"""
import json
import os
import re

G5 = "/uscms_data/d3/murtazas/miniaod_probe/G5"
JOB_OVERHEAD_S = 120.0
SLOTS = [500, 1000, 2000]
ASSUMED_SLOTS = 500

CFG = {  # (kind, era group) -> config label -> job
    ("data", "2024"): {"(a) standard NANO": "d24_std", "(b) lean, unfiltered": "d24_lean", "(c) lean + filter 4 paths": "d24_trigC",
                       "(d) lean + filter HLT_DoubleL2Mu*": "d24_trigD", "floor (filter rejects all)": "d24_trigN"},
    ("data", "2022"): {"(b) lean, unfiltered": "data22_lean_3k", "(c) lean + filter 4 paths": "data22_trigC_3k",
                       "(d) lean + filter HLT_DoubleL2Mu*": "data22_trigD_3k", "floor (filter rejects all)": "d24_trigN"},
    ("data", "2023"): {"(b) lean, unfiltered": "data23_lean_3k", "(c) lean + filter 4 paths": "data23_trigC_3k",
                       "(d) lean + filter HLT_DoubleL2Mu*": "data23_trigD_3k", "floor (filter rejects all)": "d24_trigN"},
    ("mc", "2024"): {"(a) standard NANO": "tt24_std", "(b) lean, unfiltered": "tt24_lean",
                     "(b') lean, unfiltered, QCD-MuEnriched cost": "qcd24_lean",
                     "(c) lean + filter 4 paths + weights path": "tt24_trigC_w",
                     "(d) lean + filter HLT_DoubleL2Mu* + weights path": "tt24_trigD_w", "floor (filter rejects all)": "tt24_trigN_w"},
    ("mc", "old"): {"(b) lean, unfiltered": "tt23_lean_3k", "(c) lean + filter 4 paths + weights path": "tt23_trigC_w_3k",
                    "(d) lean + filter HLT_DoubleL2Mu* + weights path": "tt23_trigD_w_3k", "floor (filter rejects all)": "tt24_trigN_w"},
}


def das_counts():
    rows = []
    for ln in open(f"{G5}/das/sizing_das_counts.txt"):
        parts = ln.split()
        kind, era, ds = parts[:3]
        nums = [int(x) for x in parts[3:] if re.fullmatch(r"\d+", x)]
        if len(nums) != 3:
            raise SystemExit(f"cannot parse: {ln}")
        # dasgoclient prints the requested fields in its own order; nevents < nfiles is impossible, size is largest
        size = max(nums)
        rest = sorted(n for n in nums if n != size) if nums.count(size) == 1 else sorted(nums)[:2]
        nfiles, nev = rest[0], rest[1]
        rows.append({"kind": kind, "era": era, "dataset": ds, "nevents": nev, "size": size, "nfiles": nfiles})
    return rows


def S(job):
    return json.load(open(f"{G5}/results/summary_{job}.json"))


def per_event(job, ev_per_file):
    s = S(job)
    cpu = s["TotalLoopCPU"] / s["NumberEvents"] + s["TotalInitCPU"] / ev_per_file
    # output bytes per input event at production file size: Events-tree bytes of the written events plus the fixed
    # per-file part (file size minus Events-tree bytes, about 3 MB: metadata, Runs, LuminosityBlocks, branch headers)
    # spread over one input file per job (unmerged output)
    fixed = s["size"] - s["ev_comp_bytes"]
    ev_b = s["ev_comp_bytes"] / s["NumberEvents"]
    return {"cpu": cpu, "bytes_in": ev_b + fixed / ev_per_file, "pass": s["n_out"] / s["NumberEvents"],
            "rss": s["PeakValueRss"]}


def group(r):
    if r["kind"] == "data":  # the dataset inventory labels 2022 E-G as 2022EE and 2023D as 2023BPix
        return ("data", r["era"][:4])
    return ("mc", "2024" if r["era"] == "2024" else "old")


def size_rows(rows, wall_ratio):
    """Sum CPU, output and wall over datasets for every config defined in all of their era groups."""
    groups = {group(r) for r in rows}
    labels = [l for l in CFG[sorted(groups)[0]] if all(l in CFG[g] for g in groups)]
    out = {}
    for label in labels:
        cpu_s = out_b = nev = size = nfiles = 0.0
        jobs = set()
        rss = 0.0
        for r in rows:
            job = CFG[group(r)][label]
            jobs.add(job)
            pe = per_event(job, r["nevents"] / r["nfiles"])
            cpu_s += r["nevents"] * pe["cpu"]
            out_b += r["nevents"] * pe["bytes_in"]
            nev += r["nevents"]
            size += r["size"]
            nfiles += r["nfiles"]
            rss = max(rss, pe["rss"])
        wall_core_h = cpu_s / 3600.0 * wall_ratio + nfiles * JOB_OVERHEAD_S / 3600.0
        days = {n: wall_core_h / n / 24.0 for n in SLOTS}
        out[label] = {"jobs": sorted(jobs), "nevents": nev, "input_TB": size / 1e12, "nfiles": nfiles,
                      "cpu_s_per_ev": cpu_s / nev, "cpu_h": cpu_s / 3600.0, "out_TB": out_b / 1e12,
                      "wall_core_h": wall_core_h, "days": days,
                      "aggregate_read_MBps": {n: size / (wall_core_h * 3600.0 / n) / 1e6 for n in SLOTS},
                      "peak_rss_MB": rss}
    return out


def gate(d):
    return "PASS" if d <= 14 else ("FAIL" if d > 61 else "neither (14-61 d)")


def main():
    rows = das_counts()
    sel = {
        "2024 muon data": [r for r in rows if r["kind"] == "data" and r["era"] == "2024"],
        "Run 3 muon data (2022-2024)": [r for r in rows if r["kind"] == "data"],
        "2024 background simulation": [r for r in rows if r["kind"] == "mc" and r["era"] == "2024"],
        "Run 3 background simulation (all eras)": [r for r in rows if r["kind"] == "mc"],
    }
    tot = {k: {"nevents": sum(r["nevents"] for r in v), "size": sum(r["size"] for r in v),
               "nfiles": sum(r["nfiles"] for r in v), "ndatasets": len(v)} for k, v in sel.items()}
    q = S("qcd24_lean")
    wall_ratio = q["TotalLoopTime"] / q["TotalLoopCPU"]
    res = {k: size_rows(v, wall_ratio) for k, v in sel.items()}
    # the gate quantity: data and the background simulation together, same filter choice on both
    combos = {"2024 data + 2024 background simulation": ("2024 muon data", "2024 background simulation"),
              "Run 3 data + Run 3 background simulation": ("Run 3 muon data (2022-2024)", "Run 3 background simulation (all eras)")}
    pairs = [("(b) lean, unfiltered", "(b) lean, unfiltered"),
             ("(c) lean + filter 4 paths", "(c) lean + filter 4 paths + weights path"),
             ("(d) lean + filter HLT_DoubleL2Mu*", "(d) lean + filter HLT_DoubleL2Mu* + weights path"),
             ("(c) lean + filter 4 paths", "(b) lean, unfiltered")]
    comb = {}
    for name, (sd, sm) in combos.items():
        for ld, lm in pairs:
            a, b = res[sd][ld], res[sm][lm]
            wch = a["wall_core_h"] + b["wall_core_h"]
            comb[f"{name} | data {ld} ; simulation {lm}"] = {
                "cpu_h": a["cpu_h"] + b["cpu_h"], "out_TB": a["out_TB"] + b["out_TB"], "wall_core_h": wch,
                "input_TB": a["input_TB"] + b["input_TB"], "nevents": a["nevents"] + b["nevents"],
                "days": {n: wch / n / 24.0 for n in SLOTS}}
    L = ["| sample | config | jobs (cost source) | events | input TB | CPU s/ev | CPU-hours | output TB | days @500 | @1000 | @2000 | gate @500 | read MB/s @500 |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for sample, cf in res.items():
        for label, r in cf.items():
            L.append(f"| {sample} | {label} | {', '.join(r['jobs'])} | {r['nevents']/1e9:.3f}B | {r['input_TB']:.0f} | "
                     f"{r['cpu_s_per_ev']:.4f} | {r['cpu_h']:,.0f} | {r['out_TB']:.2f} | {r['days'][500]:.1f} | "
                     f"{r['days'][1000]:.1f} | {r['days'][2000]:.1f} | {gate(r['days'][500])} | {r['aggregate_read_MBps'][500]:,.0f} |")
    # read-bound time: the whole input read once at a given aggregate rate, whatever the slot count
    READ_GBPS = [0.5, 1.0, 2.0]
    L += ["", "| combined (gate quantity) | configs (data ; simulation) | CPU-hours | output TB | input TB | days @500 | @1000 | @2000 | "
          "gate @500 | read-bound days @0.5 / 1 / 2 GB/s |", "|---|---|---|---|---|---|---|---|---|---|"]
    for k, r in comb.items():
        rb = " / ".join(f"{r['input_TB'] * 1e12 / (g * 1e9) / 86400.0:.1f}" for g in READ_GBPS)
        r["read_bound_days"] = {g: r["input_TB"] * 1e12 / (g * 1e9) / 86400.0 for g in READ_GBPS}
        L.append(f"| {k} | {r['cpu_h']:,.0f} | {r['out_TB']:.2f} | {r['input_TB']:.0f} | {r['days'][500]:.1f} | "
                 f"{r['days'][1000]:.1f} | {r['days'][2000]:.1f} | {gate(r['days'][500])} | {rb} |")
    json.dump({"totals": tot, "wall_over_cpu_ratio": wall_ratio, "job_overhead_s": JOB_OVERHEAD_S,
               "assumed_slots": ASSUMED_SLOTS, "rows": res, "combined": comb}, open(f"{G5}/results/sizing.json", "w"), indent=1)
    open(f"{G5}/results/sizing.md", "w").write("\n".join(L) + "\n")
    print(json.dumps(tot, indent=1))
    print("wall/CPU ratio", wall_ratio)
    print("\n".join(L))


if __name__ == "__main__":
    main()
