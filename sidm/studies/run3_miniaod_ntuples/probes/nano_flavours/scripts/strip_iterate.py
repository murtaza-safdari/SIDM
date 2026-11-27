#!/usr/bin/env python3
"""Run the unmodified EXO nano configuration, and after each failure delete the module named in the first
fatal exception (python only: `delattr(process, label)`, which also takes it out of every Task, Sequence
and Path), then run again, until the job succeeds or MAXITER is reached.

Single thread, one stream (the EXO customisation itself sets 4 threads / 4 streams; we override it so the
order of failures is reproducible and CPU per event is not mixed with threading).

usage (inside the CMSSW_16_0_10 environment, from the work directory):
    python3 scripts/strip_iterate.py exo_data      # base config cfg/exo_data_cfg.py
writes  iter/<name>/step<k>_cfg.py, step<k>.log/.err, step<k>_fjr.xml, and iter/<name>/steps.json
"""
import json, os, re, subprocess, sys, time

name = sys.argv[1]
maxiter = int(sys.argv[2]) if len(sys.argv) > 2 else 20
base = open(f"cfg/{name}_cfg.py").read()
d = f"iter/{name}"
os.makedirs(d, exist_ok=True)
removed, steps = [], []

def first_exception(text):
    m = re.search(r"-+ Begin Fatal Exception.*?-+ End Fatal Exception", text, re.S)
    if not m:
        return None
    blk = m.group(0)
    info = {"block": blk}
    c = re.search(r"An exception of category '([^']+)'", blk)
    info["category"] = c.group(1) if c else None
    mods = re.findall(r"module (\S+)/'([^']+)'", blk) or re.findall(r"class=(\S+) label='([^']+)'", blk)
    # the innermost module in the context list is the one that threw
    info["module_type"], info["module_label"] = mods[-1] if mods else (None, None)
    for key, pat in [("missing_type", r"Looking for type: (.*)"),
                     ("missing_label", r"Looking for module label: (.*)"),
                     ("missing_instance", r"Looking for productInstanceName: (.*)"),
                     ("missing_process", r"Looking for process: (.*)")]:
        mm = re.search(pat, blk)
        info[key] = mm.group(1).strip() if mm else None
    msg = re.search(r"Exception Message:\n(.*?)\n", blk)
    info["message"] = msg.group(1).strip() if msg else None
    return info

for k in range(maxiter):
    cfg = f"{d}/step{k}_cfg.py"
    tail = ["", "# ---- single thread, modules removed after earlier failures ----",
            "process.options.numberOfThreads = 1", "process.options.numberOfStreams = 0",
            f"process.output_name_ = None"]
    tail = tail[:-1]
    out_line = [l for l in base.splitlines() if "fileName = cms.untracked.string('file:out/" in l]
    for lab in removed:
        tail.append(f"if hasattr(process, '{lab}'): delattr(process, '{lab}')")
    txt = base.replace(f"file:out/{name}.root", f"file:{d}/step{k}.root") + "\n".join(tail) + "\n"
    open(cfg, "w").write(txt)
    t0 = time.time()
    with open(f"{d}/step{k}.log", "w") as fo, open(f"{d}/step{k}.err", "w") as fe:
        rc = subprocess.call(["cmsRun", "-j", f"{d}/step{k}_fjr.xml", cfg], stdout=fo, stderr=fe)
    wall = time.time() - t0
    text = open(f"{d}/step{k}.err").read() + open(f"{d}/step{k}.log").read()
    exc = first_exception(text)
    step = {"step": k, "removed_before": list(removed), "exit": rc, "wall_s": round(wall, 1)}
    if exc:
        step.update({kk: v for kk, v in exc.items() if kk != "block"})
        open(f"{d}/step{k}_first_exception.txt", "w").write(exc["block"] + "\n")
    steps.append(step)
    json.dump(steps, open(f"{d}/steps.json", "w"), indent=1)
    print(json.dumps({kk: v for kk, v in step.items() if kk != "removed_before"}), flush=True)
    if rc == 0:
        break
    if not exc or not exc["module_label"] or exc["module_label"] in removed:
        print("stopping: no removable module identified", flush=True)
        break
    removed.append(exc["module_label"])
