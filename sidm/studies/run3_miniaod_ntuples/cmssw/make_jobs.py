#!/usr/bin/env python3
"""Write the round-2 job configurations (inside el8, in the CMSSW_16_0_10 environment of setup.sh).

usage: python3 make_jobs.py <out_dir> <job> [<job> ...]     (job names below; "all" for every job)

For each job: a base configuration from cmsDriver (one per kind), the job's input file, lumi sections, event range and
thread count set, our tables added after the EXO customisation and before the early-deletion setup, and the result
expanded with edmConfigDump into <out_dir>/<job>_cfg.py, which needs no python from the package at run time.
Kinds:
  mc_aod     PAT,NANO:@EXO from AODSIM, central EXO tables and ours side by side
  mc_mini    NANO:@EXO from MiniAODSIM, AOD-only EXO tables removed, ours added
  data_aod, data_mini   the same on data
  data_lean  standard NANO plus the DSA and PF muon tables only (add_lean_tables)
  data_std   standard NANO alone (for the cost increment of our tables)
  mc_lean_diag, data_lean_diag   lean configuration with the auxiliary table and the diagnostic columns
"""
import os
import subprocess
import sys

XRD = "root://cmsxrootd.fnal.gov/"
S2A = "TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e2mm-MALP-7_TuneCP5_13p6TeV_madgraph-pythia8"
S2B = "TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e3mm-MALP-7_TuneCP5_13p6TeV_madgraph-pythia8"
MC_AOD = "/store/mc/RunIII2024Summer24DRPremix/{s}/AODSIM/140X_mcRun3_2024_realistic_v26-v2/2520000/{f}.root"
MC_MINI = "/store/mc/RunIII2024Summer24MiniAODv6/{s}/MINIAODSIM/150X_mcRun3_2024_realistic_v2-v2/2520000/{f}.root"
S2A_AOD = MC_AOD.format(s=S2A, f="e0da859e-9580-4ee4-adf4-5908077daab6")
S2A_MINI = MC_MINI.format(s=S2A, f="c36e07e4-6f6c-4061-b319-ecee54fd1166")
S2B_AOD = MC_AOD.format(s=S2B, f="9cacf281-9cb2-416e-ad37-6e636b974eac")
S2B_MINI = MC_MINI.format(s=S2B, f="86c23577-85f4-463a-9b2f-72ef4e56e7e6")
S3_AOD = "/store/data/Run2024D/Muon0/AOD/2024CDEReprocessing-v1/2560000/00a7b7bb-821b-4f23-8fc1-464457b94371.root"
S1_MINI = "/uscms_data/d3/murtazas/miniaod_probe/C1/out/miniv6.root"
S3_MINI = "/store/data/Run2024D/Muon0/MINIAOD/MINIv6NANOv15-v1/110000/14ce4c53-f40a-4415-b2a2-185d7d417a76.root"

# job: (kind, input, run, lumis or None, skipEvents, maxEvents, threads)
JOBS = {
    "s2a_aod_1": ("mc_aod", S2A_AOD, 1, [838, 843], 0, -1, 1),
    "s2a_aod_2": ("mc_aod", S2A_AOD, 1, [844, 846], 0, -1, 1),
    "s2a_mini": ("mc_mini", S2A_MINI, 1, [838, 843, 844, 846], 0, -1, 1),
    "s2b_aod_1": ("mc_aod", S2B_AOD, 1, [539, 555], 0, -1, 1),
    "s2b_aod_2": ("mc_aod", S2B_AOD, 1, [589, 625], 0, -1, 1),
    "s2b_mini": ("mc_mini", S2B_MINI, 1, [539, 555, 589, 625], 0, -1, 1),
    "s3_aod_1": ("data_aod", S3_AOD, 380624, [616], 0, -1, 2),
    "s3_aod_2": ("data_aod", S3_AOD, 380624, [617], 0, -1, 2),
    "s3_mini": ("data_mini", S3_MINI, 380624, [616, 617], 0, -1, 1),
    # class S closure in data and cost: lean configuration, one thread, 50k events in five jobs, one short job
    **{f"s3_lean_{k}": ("data_lean", S3_MINI, None, None, 10000 * k, 10000, 1) for k in range(5)},
    "s3_lean_short": ("data_lean", S3_MINI, None, None, 60000, 2000, 1),
    # the same events in standard NANO alone, for the increment of our tables
    "s3_std_long": ("data_std", S3_MINI, None, None, 0, 10000, 1),
    "s3_std_short": ("data_std", S3_MINI, None, None, 60000, 2000, 1),
    # diagnostic build (writeDiagnosticsV2), MiniAOD route, lean configuration with the auxiliary table
    "s1_diag": ("mc_lean_diag", "file:" + S1_MINI, None, None, 0, -1, 1),
    "s2a_diag": ("mc_lean_diag", S2A_MINI, 1, [838, 843, 844, 846], 0, -1, 1),
    "s2b_diag": ("mc_lean_diag", S2B_MINI, 1, [539, 555, 589, 625], 0, -1, 1),
    "s3_diag": ("data_lean_diag", S3_MINI, 380624, [616, 617], 0, -1, 1),
}

DRIVER = {
    "mc_aod": "--step PAT,NANO:@EXO --mc --conditions 150X_mcRun3_2024_realistic_v2 --datatier NANOAODSIM --eventcontent NANOAODSIM",
    "mc_mini": "--step NANO:@EXO --mc --conditions 150X_mcRun3_2024_realistic_v2 --datatier NANOAODSIM --eventcontent NANOAODSIM",
    "data_aod": "--step PAT,NANO:@EXO --data --conditions 150X_dataRun3_v2 --datatier NANOAOD --eventcontent NANOAOD",
    "data_mini": "--step NANO:@EXO --data --conditions 150X_dataRun3_v2 --datatier NANOAOD --eventcontent NANOAOD",
    "data_lean": "--step NANO --data --conditions 150X_dataRun3_v2 --datatier NANOAOD --eventcontent NANOAOD",
    "data_std": "--step NANO --data --conditions 150X_dataRun3_v2 --datatier NANOAOD --eventcontent NANOAOD",
    "mc_lean_diag": "--step NANO --mc --conditions 150X_mcRun3_2024_realistic_v2 --datatier NANOAODSIM --eventcontent NANOAODSIM",
    "data_lean_diag": "--step NANO --data --conditions 150X_dataRun3_v2 --datatier NANOAOD --eventcontent NANOAOD",
}
CUSTOM = {
    "mc_aod": ["add_miniaod_dsa_tables"],
    "data_aod": ["add_miniaod_dsa_tables"],
    "mc_mini": ["add_miniaod_dsa_tables", "remove_aod_only_tables"],
    "data_mini": ["add_miniaod_dsa_tables", "remove_aod_only_tables"],
    "data_lean": ["add_lean_tables"],
    "data_std": [],
    "mc_lean_diag": ["add_lean_diag_tables"],
    "data_lean_diag": ["add_lean_diag_tables"],
}


def base_config(kind, out_dir):
    path = os.path.join(out_dir, f"base_{kind}_cfg.py")
    if os.path.exists(path):
        return open(path).read()
    cmd = (f"cmsDriver.py {kind} {DRIVER[kind]} --scenario pp --era Run3_2024 -n -1 --no_exec "
           f"--filein file:dummy.root --fileout file:out.root --python_filename {path}")
    subprocess.run(cmd, shell=True, check=True, cwd=out_dir, stdout=subprocess.DEVNULL)
    text = open(path).read()
    anchor = "# Add early deletion"
    assert text.count(anchor) == 1
    funcs = CUSTOM[kind]
    ins = f"from SIDMNano.MiniAODDSA.miniaod_dsa_cff import {', '.join(funcs)}\n" if funcs else ""
    ins += "".join(f"process = {f}(process)\n" for f in funcs)
    text = text.replace(anchor, ins + anchor)
    open(path, "w").write(text)
    return text


def main(out_dir, names):
    os.makedirs(out_dir, exist_ok=True)
    names = list(JOBS) if names == ["all"] else names
    for name in names:
        kind, inp, run, lumis, skip, nmax, threads = JOBS[name]
        text = base_config(kind, out_dir)
        tail = [
            "",
            "# ---- job settings ----",
            f"process.source.fileNames = cms.untracked.vstring('{inp if inp.startswith('file:') else XRD + inp}')",
            f"process.maxEvents.input = {nmax}",
            f"process.options.numberOfThreads = {threads}",
            "process.options.numberOfStreams = 0",
            f"process.source.skipEvents = cms.untracked.uint32({skip})",
        ]
        if lumis:
            tail.append("process.source.lumisToProcess = cms.untracked.VLuminosityBlockRange("
                        + ", ".join(f"'{run}:{l}-{run}:{l}'" for l in lumis) + ")")
        tail.append("for _o in process.outputModules_().values(): _o.fileName = cms.untracked.string('file:%s.root')" % name)
        tmp = os.path.join(out_dir, f"{name}_undumped_cfg.py")
        open(tmp, "w").write(text + "\n".join(tail) + "\n")
        dump = subprocess.run(["edmConfigDump", tmp], check=True, capture_output=True, text=True).stdout
        # the EXO customisation prints to stdout while the configuration is evaluated: keep the dump only
        start = dump.index("import FWCore.ParameterSet.Config as cms\n")
        dump = dump[start:]
        open(os.path.join(out_dir, f"{name}_cfg.py"), "w").write(dump)
        os.remove(tmp)
        print(f"{name}: {kind} {inp} lumis={lumis} skip={skip} max={nmax} threads={threads}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
