#!/usr/bin/env python3
"""Write the CRAB task configurations of the 2024 ntuple production from MiniAOD (one per input dataset), or print what
a choice of splitting gives. Writes files only; submitting them is a separate decision (README.md).

usage: python3 make_crab_tasks.py --kind data|mc --filter LABEL --pset PSET --output NAME.root --files-per-job N
                                  --out-dir DIR [--def-tag TAG] [--lumi-mask FILE_OR_URL] [--datasets FILE]
       python3 make_crab_tasks.py --summary [--datasets FILE]

  --kind           data or mc: the rows of --datasets used (default datasets_2024.txt beside this script)
  --filter         label of the trigger filter the pset was made with (e.g. none, l2novtx); it names the output
                   directory and the task, so that two filters never share one
  --pset           the configuration written by ../../cmssw/make_nano_job.py --crab (one per kind and filter)
  --output         the output file the pset writes (<name>.root of make_nano_job.py)
  --files-per-job  input files per job (FileBased splitting); one output file per job
  --def-tag        the definition directory name, e.g. b61f9e2e_ws20 (the SIDMNano commit and the window scale)
  --lumi-mask      data only: CRAB Data.lumiMask (a golden JSON); default none, every lumi section

Output (T3_US_FNALLPC):
  /store/group/lpcmetx/SIDM/run3_ntuples/<def-tag>/<filter>/<kind>/2024/<primary dataset>/<processed dataset>/
  <YYMMDD_HHMMSS>/000N/<name>_<job>.root   (the part after the processed dataset is CRAB's own)
The job logs are not copied to EOS (General.transferLogs = False): each would take a file entry of the group area.

--summary prints, for several files-per-job values, the number of jobs (= output files) of the data and simulation
datasets, the CPU per job and the mean output file size from the per-event numbers of ../../probes/production_cost
(results/sizing.md; measured for no filter and the four-path filter only).
"""
import argparse
import hashlib
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
LFN_BASE = "/store/group/lpcmetx/SIDM/run3_ntuples"
# per input event, from probes/production_cost/results/sizing.md (2024; CPU one thread incl. initialisation spread over
# one file; output TB / input events): {kind: {filter: (CPU s, output bytes)}}
COST = {"data": {"none": (0.0306, 8.06e12 / 3.550e9), "l2novtx": (0.0066, 0.67e12 / 3.550e9)},
        "mc": {"none": (0.0538, 35.12e12 / 9.061e9), "l2novtx": (0.0136, 4.13e12 / 9.061e9)}}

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
config.JobType.maxMemoryMB = 3000
config.JobType.maxJobRuntimeMin = {runtime}
config.Data.inputDataset = {dataset!r}
config.Data.inputDBS = 'global'
config.Data.splitting = 'FileBased'
config.Data.unitsPerJob = {files_per_job}
config.Data.publication = False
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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", default=os.path.join(HERE, "datasets_2024.txt"))
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--kind", choices=["data", "mc"])
    ap.add_argument("--filter")
    ap.add_argument("--pset")
    ap.add_argument("--output")
    ap.add_argument("--files-per-job", type=int)
    ap.add_argument("--out-dir")
    ap.add_argument("--def-tag", default="b61f9e2e_ws20")
    ap.add_argument("--lumi-mask", default="")
    a = ap.parse_args()
    rows = datasets(a.datasets)
    if a.summary:
        summary(rows)
        return
    if not all([a.kind, a.filter, a.pset, a.output, a.files_per_job, a.out_dir]):
        ap.error("--kind, --filter, --pset, --output, --files-per-job and --out-dir are required")
    if a.lumi_mask and a.kind != "data":
        ap.error("--lumi-mask is for data")
    out = os.path.abspath(a.out_dir)
    os.makedirs(out, exist_ok=True)
    pset = os.path.abspath(a.pset)
    cpu = COST[a.kind].get(a.filter, COST[a.kind]["none"])[0]
    lfn = f"{LFN_BASE}/{a.def_tag}/{a.filter}/{a.kind}/2024"
    njobs = 0
    for r in (x for x in rows if x["kind"] == a.kind):
        _, pd, proc, _ = r["dataset"].split("/")
        # CRAB task names are at most 100 characters: primary dataset, then a hash of the full dataset name
        h = hashlib.sha1(r["dataset"].encode()).hexdigest()[:8]
        request = f"sidmnano_{a.filter}_{pd}"[:90] + "_" + h
        # run time: the per-event CPU of the filter (no filter if it was not measured) for the mean file, times 2
        runtime = min(2750, max(240, int(2 * cpu * r["nevents"] / r["nfiles"] * a.files_per_job / 60)))
        lumi = f"config.Data.lumiMask = {a.lumi_mask!r}\n" if a.lumi_mask else ""
        text = CONFIG.format(request=request, work_area=os.path.join(out, "crab_projects"), pset=pset,
                             output=a.output, runtime=runtime, dataset=r["dataset"], files_per_job=a.files_per_job,
                             lfn=lfn, tag=proc, lumi=lumi)
        open(os.path.join(out, f"crab_{request}.py"), "w").write(text)
        njobs += math.ceil(r["nfiles"] / a.files_per_job)
    n = sum(1 for x in rows if x["kind"] == a.kind)
    print(f"{n} task configurations in {out}; {njobs} jobs = output files; output under {lfn}")


if __name__ == "__main__":
    main()
