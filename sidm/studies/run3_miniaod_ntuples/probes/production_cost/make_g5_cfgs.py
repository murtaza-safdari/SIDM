#!/usr/bin/env python3
"""G5: write the NANO-from-MiniAOD configurations and the job configurations.

usage (in the G5 CMSSW_16_0_10 environment, from G5/):  python3 scripts/make_g5_cfgs.py

Base configurations (cmsDriver, one per flavour) go to cfg/base_<flavour>_cfg.py; one variant file per
(flavour, variant) to cfg/<flavour>_<variant>_cfg.py; one job file per job to cfg/job_<job>_cfg.py (it exec's the
variant file and sets input, event range and output). jobs.txt lists the jobs for run_jobs.sh.

cmsDriver options: as in the prototype's make_jobs.py (data_std / data_lean kinds: --step NANO, --era Run3_2024,
150X_dataRun3_v2 and 150X_mcRun3_2024_realistic_v2), one thread, plus the TimeMemorySummary customisation for the
framework job report timing and memory. The 2022/2023 MiniAOD (CMSSW_12_4 / 13_0) take the era modifier
run3_nanoAOD_pre142X, as relval_nano.py of CMSSW_16_0_10 does for 12.4 and 13.0 inputs (NANO_data12.4: era
Run3,run3_nanoAOD_pre142X; NANO_data13.0: era Run3_2023,run3_nanoAOD_pre142X; conditions auto:run3_data).

Variants:
  std     standard NANO
  lean    standard NANO + add_lean_tables (SIDMNano.MiniAODDSA.miniaod_dsa_cff)
  trigC   lean, TriggerResultsFilter on the OR of the four analysis paths placed first on the NANO path, output
          module selecting on that path (tables in Tasks run on demand only for selected events)
  trigD   as trigC with HLT_DoubleL2Mu*
  trigN   as trigC with a path pattern that matches nothing (control: every event rejected)
  *_w     (simulation) the same plus genWeightsTable on its own always-run Path, so its run counters see every
          input event
  exo     NANO:@EXO with remove_aod_only_tables (the EXO flavour on MiniAOD, as in ../nano_flavours/)
"""
import os
import subprocess

G5 = "/uscms_data/d3/murtazas/miniaod_probe/G5"
CFG = os.path.join(G5, "cfg")
TMS = "--customise Validation/Performance/TimeMemorySummary.customiseWithTimeMemorySummary"
FLAVOURS = {
    "data24": "--step NANO --data --conditions 150X_dataRun3_v2 --era Run3_2024 --datatier NANOAOD --eventcontent NANOAOD",
    "mc24": "--step NANO --mc --conditions 150X_mcRun3_2024_realistic_v2 --era Run3_2024 --datatier NANOAODSIM --eventcontent NANOAODSIM",
    "exodata24": "--step NANO:@EXO --data --conditions 150X_dataRun3_v2 --era Run3_2024 --datatier NANOAOD --eventcontent NANOAOD",
    "data22": "--step NANO --data --conditions auto:run3_data --era Run3,run3_nanoAOD_pre142X --datatier NANOAOD --eventcontent NANOAOD",
    "data23": "--step NANO --data --conditions auto:run3_data --era Run3_2023,run3_nanoAOD_pre142X --datatier NANOAOD --eventcontent NANOAOD",
    # 2023 simulation (Run3Summer23MiniAODv4, CMSSW_13_0): as relval_nano.py NANO_mc13.0
    "mc23": "--step NANO --mc --conditions auto:phase1_2023_realistic --era Run3,run3_nanoAOD_pre142X --datatier NANOAODSIM --eventcontent NANOAODSIM",
}
PATHS_C = ["HLT_DoubleL2Mu23NoVtx_2Cha_v*", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed_v*",
           "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4_v*", "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4_v*"]
PATHS_D = ["HLT_DoubleL2Mu*"]
PATHS_N = ["HLT_ThisPathDoesNotExist_v*"]

LEAN = ("from SIDMNano.MiniAODDSA.miniaod_dsa_cff import add_lean_tables\n"
        "process = add_lean_tables(process)\n")
EXO = ("from SIDMNano.MiniAODDSA.miniaod_dsa_cff import remove_aod_only_tables\n"
       "process = remove_aod_only_tables(process)\n")


def filt(paths):
    return ("from HLTrigger.HLTfilters.triggerResultsFilter_cfi import triggerResultsFilter as _trf\n"
            "process.sidmHLTFilter = _trf.clone(hltResults = cms.InputTag('TriggerResults', '', 'HLT'),\n"
            "    l1tResults = cms.InputTag(''), throw = cms.bool(False),\n"
            f"    triggerConditions = cms.vstring({paths!r}))\n"
            "process.nanoAOD_step.insert(0, process.sidmHLTFilter)\n"
            "for _o in process.outputModules_().values():\n"
            "    _o.SelectEvents = cms.untracked.PSet(SelectEvents = cms.vstring('nanoAOD_step'))\n")


WEIGHTS = ("process.sidmWeightsPath = cms.Path(process.genWeightsTable)\n"
           "process.schedule.insert(0, process.sidmWeightsPath)\n")

VARIANTS = {
    "std": "", "lean": LEAN, "trigC": LEAN + filt(PATHS_C), "trigD": LEAN + filt(PATHS_D),
    "trigN": LEAN + filt(PATHS_N), "trigC_w": LEAN + filt(PATHS_C) + WEIGHTS,
    "trigD_w": LEAN + filt(PATHS_D) + WEIGHTS, "trigN_w": LEAN + filt(PATHS_N) + WEIGHTS, "exo": EXO,
}

IN = os.path.join(G5, "inputs")
DATA24 = f"file:{IN}/data_Muon0_2024F_202d742f.root"
TT24 = f"file:{IN}/mc_TTto2L2Nu_2024.root"
SIG24 = f"file:{IN}/sig_4Mu_200_1p2_4p8_2024_t000_MINIAODSIM.root"
QCD24 = "root://cmsxrootd-site.fnal.gov/" + open(os.path.join(IN, "qcd_lfn.txt")).read().strip() if os.path.exists(os.path.join(IN, "qcd_lfn.txt")) else None
OLD = {}
if os.path.exists(os.path.join(IN, "old_eras.txt")):
    for line in open(os.path.join(IN, "old_eras.txt")):
        k, v = line.split()
        OLD[k] = v

# job: (flavour, variant, input, skipEvents, maxEvents)
JOBS = {
    "d24_std": ("data24", "std", DATA24, 0, 20000),
    "d24_lean": ("data24", "lean", DATA24, 0, 20000),
    "d24_lean_rep": ("data24", "lean", DATA24, 0, 20000),
    "d24_trigC": ("data24", "trigC", DATA24, 0, 20000),
    "d24_trigD": ("data24", "trigD", DATA24, 0, 20000),
    "d24_trigN": ("data24", "trigN", DATA24, 0, 20000),
    "tt24_std": ("mc24", "std", TT24, 0, 10000),
    "tt24_lean": ("mc24", "lean", TT24, 0, 10000),
    "tt24_trigC": ("mc24", "trigC", TT24, 0, 10000),
    "tt24_trigD": ("mc24", "trigD", TT24, 0, 10000),
    "tt24_trigC_w": ("mc24", "trigC_w", TT24, 0, 10000),
    "tt24_trigD_w": ("mc24", "trigD_w", TT24, 0, 10000),
    "tt24_trigN": ("mc24", "trigN", TT24, 0, 3000),
    "tt24_trigN_w": ("mc24", "trigN_w", TT24, 0, 3000),
    "sig24_std": ("mc24", "std", SIG24, 0, -1),
    "sig24_lean": ("mc24", "lean", SIG24, 0, -1),
    "sig24_trigC": ("mc24", "trigC", SIG24, 0, -1),
    "sig24_trigD": ("mc24", "trigD", SIG24, 0, -1),
    "sig24_trigC_w": ("mc24", "trigC_w", SIG24, 0, -1),
    "exo_d24_0": ("exodata24", "exo", DATA24, 0, 1000),
    "exo_d24_1": ("exodata24", "exo", DATA24, 1000, 1000),
    "exo_d24_2": ("exodata24", "exo", DATA24, 2000, 1000),
}
if QCD24:
    JOBS["qcd24_std"] = ("mc24", "std", QCD24, 0, 5000)
    JOBS["qcd24_lean"] = ("mc24", "lean", QCD24, 0, 5000)
for k, v in OLD.items():  # data22 / data23 -> url
    JOBS[f"{k}_lean"] = (k, "lean", v, 0, 500)
    # cost measurement for the 2022/2023 inputs (the 500-event jobs only test that the configuration runs)
    JOBS[f"{k}_lean_3k"] = (k, "lean", v, 500, 3000)
    JOBS[f"{k}_trigC_3k"] = (k, "trigC", v, 500, 3000)
    JOBS[f"{k}_trigD_3k"] = (k, "trigD", v, 500, 3000)
TT23 = ("root://cmsxrootd-site.fnal.gov//store/mc/Run3Summer23MiniAODv4/TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8/"
        "MINIAODSIM/130X_mcRun3_2023_realistic_v14-v2/70000/002f0920-e438-4d0d-b479-0d5071d13b84.root")
JOBS["tt23_lean_3k"] = ("mc23", "lean", TT23, 0, 3000)
JOBS["tt23_trigC_w_3k"] = ("mc23", "trigC_w", TT23, 0, 3000)
JOBS["tt23_trigD_w_3k"] = ("mc23", "trigD_w", TT23, 0, 3000)


def base(flavour):
    path = os.path.join(CFG, f"base_{flavour}_cfg.py")
    if not os.path.exists(path):
        cmd = (f"cmsDriver.py {flavour} {FLAVOURS[flavour]} --scenario pp -n -1 --nThreads 1 --no_exec {TMS} "
               f"--filein file:dummy.root --fileout file:out.root --python_filename {path}")
        subprocess.run(cmd, shell=True, check=True, cwd=CFG, stdout=subprocess.DEVNULL)
    return open(path).read()


def variant(flavour, var):
    path = os.path.join(CFG, f"{flavour}_{var}_cfg.py")
    text = base(flavour)
    anchor = "# Add early deletion"
    assert text.count(anchor) == 1
    text = text.replace(anchor, "# ---- G5 variant " + var + " ----\n" + VARIANTS[var] + "# ---- end G5 variant ----\n" + anchor)
    if not os.path.exists(path) or open(path).read() != text:  # do not touch files of jobs that may be running
        open(path, "w").write(text)
    return path


def main():
    os.makedirs(CFG, exist_ok=True)
    done = {}
    lines = []
    for job, (fl, var, inp, skip, nmax) in JOBS.items():
        if (fl, var) not in done:
            done[(fl, var)] = variant(fl, var)
        out = os.path.join(G5, "out", f"{job}.root")
        tail = (f"exec(open('{done[(fl, var)]}').read())\n"
                # our signal MINIAODSIM was written by a process named NANO (PAT,NANO:@EXO in one job)
                + ("process.setName_('NANOG5')\n" if inp == SIG24 else "")
                + f"process.source.fileNames = cms.untracked.vstring('{inp}')\n"
                f"process.source.skipEvents = cms.untracked.uint32({skip})\n"
                f"process.maxEvents.input = {nmax}\n"
                "process.options.numberOfThreads = 1\nprocess.options.numberOfStreams = 0\n"
                "process.options.wantSummary = True\n"
                "process.MessageLogger.cerr.FwkReport.reportEvery = 1000\n"
                f"for _o in process.outputModules_().values(): _o.fileName = cms.untracked.string('file:{out}')\n")
        jp = os.path.join(CFG, f"job_{job}_cfg.py")
        if not os.path.exists(jp) or open(jp).read() != tail:
            open(jp, "w").write(tail)
        lines.append(job)
    open(os.path.join(G5, "jobs.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(f"{j}: {JOBS[j][:2]} skip={JOBS[j][3]} n={JOBS[j][4]}" for j in lines))


if __name__ == "__main__":
    main()
