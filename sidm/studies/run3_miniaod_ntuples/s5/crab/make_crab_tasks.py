#!/usr/bin/env python3
"""Write the CRAB task configurations of the 2024 ntuple production from MiniAOD (one per input dataset), or print what
a choice of splitting gives. Writes files only; submitting them is a separate decision (README.md).

usage: python3 make_crab_tasks.py --kind data|mc --out-dir DIR [--filter LABEL --hlt-paths P1,P2,...]
                                  [--files-per-job N] [--pset PSET --output NAME.root] [--def-commit C]
                                  [--dataset DS ...] [--test --total-units N] [--lumi-mask FILE_OR_URL] [--datasets FILE]
       python3 make_crab_tasks.py --summary [--datasets FILE]

  --kind           data or mc: the rows of --datasets used (default datasets_2024.txt beside this script)
  --filter         label of the trigger filter; it names the output directory and the tasks, so that two filters never
                   share one. Default l2novtx_mu37: the OR of the four L2 NoVtx paths of the trigger selection and
                   HLT_Mu37_TkMu27 (the reference trigger of the efficiency measurement), for data and simulation
  --hlt-paths      the path list of the filter (default the five paths above); "" for no filter (give --filter none)
  --files-per-job  input files per job (FileBased splitting; one output file per job); default 50 for data, 100 for
                   simulation
  --pset           a configuration written by ../../cmssw/make_nano_job.py --crab, with --output its output file;
                   default: make it here (in the CMSSW_16_0_10 environment of a release area built with
                   ../../cmssw/setup.sh, the area CRAB ships), into DIR/pset/
  --def-commit     the SIDMNano commit that names the definition (default b61f9e2e, the commit of the signal pilot);
                   the checkout's ../../cmssw/SIDMNano must hold the same files (git diff), else the script stops.
                   It is the pset's definition tag (SIDMNano/MiniAODDSA@<commit>) and, with the window scale, the
                   output directory <def-tag> = <commit>_ws20
  --dataset        only these datasets of the list (repeatable)
  --test           test tasks: output under .../<def-tag>/crabtest/ instead of the production layout, and
                   Data.totalUnits = --total-units (input files per task)
  --lumi-mask      data only: CRAB Data.lumiMask (a golden JSON); default none, every lumi section

Output (T3_US_FNALLPC):
  /store/group/lpcmetx/SIDM/run3_ntuples/<def-tag>/<filter>/<kind>/2024/<primary dataset>/<processed dataset>/
  <YYMMDD_HHMMSS>/000N/<name>_<job>.root   (the part after the processed dataset is CRAB's own; with --test the
  <filter> directory is preceded by crabtest/)
The job logs are not copied to EOS (General.transferLogs = False): each would take a file entry of the group area.

--summary prints, for several files-per-job values, the number of jobs (= output files) of the data and simulation
datasets, the CPU per job and the mean output file size from the per-event numbers of ../../probes/production_cost
(results/sizing.md; measured for no filter and the four-path filter only).
"""
import argparse
import hashlib
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CMSSW_DIR = os.path.normpath(os.path.join(HERE, "..", "..", "cmssw"))
LFN_BASE = "/store/group/lpcmetx/SIDM/run3_ntuples"
WINDOW_SCALE = 20
DEFAULT_FILTER = "l2novtx_mu37"
DEFAULT_PATHS = ["HLT_DoubleL2Mu23NoVtx_2Cha_v*", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed_v*",
                 "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4_v*", "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4_v*",
                 "HLT_Mu37_TkMu27_v*"]
FILES_PER_JOB = {"data": 50, "mc": 100}
# per input event, from probes/production_cost/results/sizing.md (2024; CPU one thread incl. initialisation spread over
# one file; output TB / input events): {kind: {filter: (CPU s, output bytes)}}. l2novtx_mu37: the CRAB test of
# 2026-12-13 (README.md), the larger value of its jobs: data 9.8 to 11.4 ms of CPU and 176 to 183 bytes of output per
# event read (Muon1 Run2024G); simulation 33 to 44 ms and 1.1 to 1.2 kB (DYto2Mu, which passes the filter in 34% of
# its events against 9% for TTto2L2Nu). Used for the job run-time limit only.
# Memory per job in MB: the CRAB test of 2026-12-13 peaked at 2,414 and 2,479 MB (RSS) in data and 2,078 to 2,137 MB
# in DYto2Mu; 2,500 is what CRAB guarantees at every site (a larger request may find fewer sites, as CRAB warns), and
# too tight for data.
MEMORY = {"data": 3000, "mc": 2500}
COST = {"data": {"none": (0.0306, 8.06e12 / 3.550e9), "l2novtx": (0.0066, 0.67e12 / 3.550e9),
                 "l2novtx_mu37": (0.0114, 183.)},
        "mc": {"none": (0.0538, 35.12e12 / 9.061e9), "l2novtx": (0.0136, 4.13e12 / 9.061e9),
               "l2novtx_mu37": (0.044, 1200.)}}

CONFIG = """from CRABClient.UserUtilities import config
config = config()
config.General.requestName = {request!r}
config.General.workArea = {work_area!r}
config.General.transferOutputs = True
config.General.transferLogs = False
config.JobType.pluginName = 'Analysis'
config.JobType.psetName = {pset!r}
config.JobType.disableAutomaticOutputCollection = True
config.JobType.outputFiles = [{output!r}]
config.JobType.numCores = 1
config.JobType.maxMemoryMB = {memory}
config.JobType.maxJobRuntimeMin = {runtime}
config.Data.inputDataset = {dataset!r}
config.Data.inputDBS = 'global'
config.Data.splitting = 'FileBased'
config.Data.unitsPerJob = {files_per_job}
{total}config.Data.publication = False
config.Data.outLFNDirBase = {lfn!r}
config.Data.outputDatasetTag = {tag!r}
{lumi}config.Site.storageSite = 'T3_US_FNALLPC'
"""


def datasets(path):
    rows = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        kind, ds, nfiles, nev, size = line.split()
        rows.append({"kind": kind, "dataset": ds, "nfiles": int(nfiles), "nevents": int(nev), "bytes": int(size)})
    return rows


def summary(rows):
    print("files/job | kind | datasets | jobs = output files | input files | mean CPU h/job (none, l2novtx) | "
          "mean output MB/file (none, l2novtx)")
    for n in (5, 10, 20, 50, 100, 200):
        tot = 0
        for kind in ("data", "mc"):
            r = [x for x in rows if x["kind"] == kind]
            jobs = sum(math.ceil(x["nfiles"] / n) for x in r)
            nev = sum(x["nevents"] for x in r)
            nf = sum(x["nfiles"] for x in r)
            cpu = [COST[kind][f][0] * nev / jobs / 3600 for f in ("none", "l2novtx")]
            mb = [COST[kind][f][1] * nev / jobs / 1e6 for f in ("none", "l2novtx")]
            tot += jobs
            print(f"{n:9d} | {kind:4s} | {len(r):8d} | {jobs:19,d} | {nf:11,d} | {cpu[0]:6.1f}, {cpu[1]:5.1f} | "
                  f"{mb[0]:7.0f}, {mb[1]:6.0f}")
        print(f"{n:9d} | both | {'':8s} | {tot:19,d} |")


def make_pset(kind, label, paths, commit, out_dir):
    """Run make_nano_job.py --crab; returns (pset path, output file name)."""
    pkg = os.path.join(CMSSW_DIR, "SIDMNano")
    same = subprocess.run(["git", "-C", CMSSW_DIR, "diff", "--quiet", commit, "--", pkg]).returncode == 0
    untracked = subprocess.run(["git", "-C", CMSSW_DIR, "status", "--porcelain", "--", pkg],
                               capture_output=True, text=True).stdout.strip()
    if not same or untracked:
        sys.exit(f"{pkg} differs from commit {commit}: give the commit that holds this package (--def-commit)")
    name = f"sidmnano_{kind}2024_{label}"
    cmd = [sys.executable, os.path.join(CMSSW_DIR, "make_nano_job.py"), "--kind", f"{kind}2024",
           "--window-scale", str(WINDOW_SCALE), "--crab", "--name", name, "--hlt-paths", ",".join(paths),
           "--definition-tag", f"SIDMNano/MiniAODDSA@{commit}", "--out-dir", out_dir]
    subprocess.run(cmd, check=True)
    full = f"{name}_production_ws{WINDOW_SCALE}"
    return os.path.join(out_dir, f"{full}_cfg.py"), f"{full}.root"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", default=os.path.join(HERE, "datasets_2024.txt"))
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--kind", choices=["data", "mc"])
    ap.add_argument("--filter", default=DEFAULT_FILTER)
    ap.add_argument("--hlt-paths", default=None)
    ap.add_argument("--files-per-job", type=int)
    ap.add_argument("--pset")
    ap.add_argument("--output")
    ap.add_argument("--out-dir")
    ap.add_argument("--def-commit", default="b61f9e2e")
    ap.add_argument("--dataset", action="append", default=[])
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--total-units", type=int)
    ap.add_argument("--lumi-mask", default="")
    a = ap.parse_args()
    rows = datasets(a.datasets)
    if a.summary:
        summary(rows)
        return
    if not a.kind or not a.out_dir:
        ap.error("--kind and --out-dir are required")
    if bool(a.pset) != bool(a.output):
        ap.error("--pset and --output go together")
    if a.test != bool(a.total_units):
        ap.error("--test and --total-units go together")
    if a.lumi_mask and a.kind != "data":
        ap.error("--lumi-mask is for data")
    if a.hlt_paths is None:
        if a.filter != DEFAULT_FILTER:
            ap.error(f"--filter {a.filter} needs its --hlt-paths")
        paths = DEFAULT_PATHS
    else:
        paths = [p.strip() for p in a.hlt_paths.split(",") if p.strip()]
    if (a.filter == "none") != (not paths):
        ap.error("--filter none goes with an empty --hlt-paths, and only with it")
    rows = [x for x in rows if x["kind"] == a.kind and (not a.dataset or x["dataset"] in a.dataset)]
    missing = set(a.dataset) - {x["dataset"] for x in rows}
    if missing:
        ap.error(f"not {a.kind} datasets of {a.datasets}: {sorted(missing)}")
    files_per_job = a.files_per_job or FILES_PER_JOB[a.kind]
    out = os.path.abspath(a.out_dir)
    os.makedirs(out, exist_ok=True)
    if a.pset:
        pset, output = os.path.abspath(a.pset), a.output
    else:
        pset, output = make_pset(a.kind, a.filter, paths, a.def_commit, os.path.join(out, "pset"))
    cpu = COST[a.kind].get(a.filter, COST[a.kind]["none"])[0]
    def_tag = f"{a.def_commit}_ws{WINDOW_SCALE}"
    lfn = f"{LFN_BASE}/{def_tag}/" + ("crabtest/" if a.test else "") + f"{a.filter}/{a.kind}/2024"
    njobs = 0
    for r in rows:
        _, pd, proc, _ = r["dataset"].split("/")
        # CRAB task names are at most 100 characters: primary dataset, then a hash of the full dataset name
        h = hashlib.sha1(r["dataset"].encode()).hexdigest()[:8]
        request = ("crabtest_" if a.test else "") + f"sidmnano_{a.filter}_{pd}"
        request = request[:90] + "_" + h
        # run time: the per-event CPU of the filter (no filter if it was not measured) for the mean file, times 2
        runtime = min(2750, max(240, int(2 * cpu * r["nevents"] / r["nfiles"] * files_per_job / 60)))
        lumi = f"config.Data.lumiMask = {a.lumi_mask!r}\n" if a.lumi_mask else ""
        total = f"config.Data.totalUnits = {a.total_units}\n" if a.test else ""
        text = CONFIG.format(request=request, work_area=os.path.join(out, "crab_projects"), pset=pset,
                             output=output, runtime=runtime, memory=MEMORY[a.kind], dataset=r["dataset"],
                             files_per_job=files_per_job,
                             total=total, lfn=lfn, tag=proc, lumi=lumi)
        open(os.path.join(out, f"crab_{request}.py"), "w").write(text)
        nf = min(r["nfiles"], a.total_units) if a.test else r["nfiles"]
        njobs += math.ceil(nf / files_per_job)
    print(f"{len(rows)} task configurations in {out}; {njobs} jobs = output files; output under {lfn}; "
          f"filter {a.filter}: {paths}")


if __name__ == "__main__":
    main()
