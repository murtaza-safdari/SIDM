#!/usr/bin/env python3
"""Check of the cost measurement: job configurations on OTHER inputs, reusing the probe's variant configurations read-only.

usage (from G5/verify/, any python3):  python3 scripts/make_verify_cfgs.py
Writes cfg/job_<job>_cfg.py (exec of ../cfg/<flavour>_<variant>_cfg.py, then input, range, output in verify/out)
and jobs.txt. Nothing outside G5/verify/ is written.

Inputs (DAS, file-level site T1_US_FNAL_Disk, read through root://cmsxrootd-site.fnal.gov/ so the filtered jobs
also give a remote-read wall/CPU ratio):
  data: /Muon1/Run2024G-MINIv6NANOv15-v2/MINIAOD file 72cbe838 (74,637 events)
  sim:  /DYto2Mu_Bin-MLL-50to130_..._powhegMINNLO-pythia8-photos/RunIII2024Summer24MiniAODv6-..._v2-v2 file
        4172791b (14,229 events; MiNNLO has negative weights and LHE scale/PDF weights)
The job 'v_d_lean_frozen' sets the six definition-G parameters of miniAODDSAMuonTable to the values in the
prototype's python file as read at 14:40 CST 2026-11-24 (windows 3/5/3/5 cm, cscCount ceil6), for a COST
measurement only; no column of it is compared with anything.
"""
import os

V = "/uscms_data/d3/murtazas/miniaod_probe/G5/verify"
CFG = "/uscms_data/d3/murtazas/miniaod_probe/G5/cfg"
XR = "root://cmsxrootd-site.fnal.gov/"
DATA = XR + "/store/data/Run2024G/Muon1/MINIAOD/MINIv6NANOv15-v2/2520001/72cbe838-69e2-4214-9798-aa9519b91bba.root"
DY = XR + ("/store/mc/RunIII2024Summer24MiniAODv6/DYto2Mu_Bin-MLL-50to130_TuneCP5_13p6TeV_powhegMINNLO-pythia8-photos/"
           "MINIAODSIM/150X_mcRun3_2024_realistic_v2-v2/2550004/4172791b-3ffa-4a0d-8088-8c4b86052d31.root")
FROZEN = ("process.miniAODDSAMuonTable.windowDTx = 3.\nprocess.miniAODDSAMuonTable.windowDTy = 5.\n"
          "process.miniAODDSAMuonTable.windowCSCx = 3.\nprocess.miniAODDSAMuonTable.windowCSCy = 5.\n"
          "process.miniAODDSAMuonTable.requireHitStation = True\nprocess.miniAODDSAMuonTable.cscCount = 'ceil6'\n")

# job: (variant config, input, skip, nmax, extra)
JOBS = {
    "v_d_std": ("data24_std", DATA, 0, 10000, ""),
    "v_d_lean": ("data24_lean", DATA, 0, 10000, ""),
    "v_d_lean_rep": ("data24_lean", DATA, 0, 10000, ""),
    "v_d_trigC": ("data24_trigC", DATA, 0, 10000, ""),
    "v_d_trigD": ("data24_trigD", DATA, 0, 10000, ""),
    "v_d_trigN": ("data24_trigN", DATA, 0, 10000, ""),
    "v_d_lean_frozen": ("data24_lean", DATA, 0, 10000, FROZEN),
    "v_dy_lean": ("mc24_lean", DY, 0, 5000, ""),
    "v_dy_trigC": ("mc24_trigC", DY, 0, 5000, ""),
    "v_dy_trigC_w": ("mc24_trigC_w", DY, 0, 5000, ""),
    "v_dy_trigN_w": ("mc24_trigN_w", DY, 0, 5000, ""),
}


def main():
    os.makedirs(os.path.join(V, "cfg"), exist_ok=True)
    for job, (var, inp, skip, nmax, extra) in JOBS.items():
        out = os.path.join(V, "out", f"{job}.root")
        txt = (f"exec(open('{CFG}/{var}_cfg.py').read())\n" + extra
               + f"process.source.fileNames = cms.untracked.vstring('{inp}')\n"
               f"process.source.skipEvents = cms.untracked.uint32({skip})\n"
               f"process.maxEvents.input = {nmax}\n"
               "process.options.numberOfThreads = 1\nprocess.options.numberOfStreams = 0\n"
               "process.options.wantSummary = True\n"
               "process.MessageLogger.cerr.FwkReport.reportEvery = 1000\n"
               f"for _o in process.outputModules_().values(): _o.fileName = cms.untracked.string('file:{out}')\n")
        open(os.path.join(V, "cfg", f"job_{job}_cfg.py"), "w").write(txt)
    open(os.path.join(V, "jobs.txt"), "w").write("\n".join(JOBS) + "\n")
    print("\n".join(JOBS))


if __name__ == "__main__":
    main()
