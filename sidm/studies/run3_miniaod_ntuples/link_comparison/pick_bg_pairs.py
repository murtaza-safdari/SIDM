#!/usr/bin/env python3
"""Background-simulation pairs: private LLPNanoAOD files and the central MiniAODv4 file(s) of the same events.

For each sample, the LLPNanoAOD files are taken in name order (natural sort) until the event target is reached. Per
file the parentage is followed in DAS: LLPNanoAOD -> (private LLPminiAOD ->) AODSIM file(s) -> their MINIAODSIM children
in the central MiniAODv4 dataset of that AODSIM. A file whose MiniAOD child is missing, or has no disk replica, is
reported and skipped. The run:lumi sections of the LLPNanoAOD file (read from the file) become the lumi mask of the
MiniAOD job; events are matched on run:lumi:event afterwards.

usage: pick_bg_pairs.py OUTDIR   (dasgoclient, xrdcp, uproot; writes OUTDIR/pairs.json and OUTDIR/nano/<TAG>_<i>.root)
"""
import json, os, re, subprocess, sys
import uproot, numpy as np

SAMPLES = [  # tag, LLPNanoAOD dataset (phys03), central MiniAODv4 dataset, event target (None: all)
    ("DY22", "/DYJetsToLL_M-50_TuneCP5_13p6TeV-madgraphMLM-pythia8/jalimena-LLPnanoAODv1_Run3Summer22DRPremix-124X_v12-v2-00000000000000000000000000000000/USER",
     "/DYJetsToLL_M-50_TuneCP5_13p6TeV-madgraphMLM-pythia8/Run3Summer22MiniAODv4-130X_mcRun3_2022_realistic_v5-v2/MINIAODSIM", None),
    ("DY23", "/DYJetsToLL_M-50_TuneCP5_13p6TeV-madgraphMLM-pythia8/jalimena-LLPnanoAODv1_Run3Summer23DRPremix-Pilot_130X_mcRun3_2023_realistic_v14-v3-00000000000000000000000000000000/USER",
     "/DYJetsToLL_M-50_TuneCP5_13p6TeV-madgraphMLM-pythia8/Run3Summer23MiniAODv4-Pilot_130X_mcRun3_2023_realistic_v14-v3/MINIAODSIM", None),
    ("TT22", "/TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8/jalimena-LLPnanoAODv1_Run3Summer22DRPremix-124X_v12-v4-00000000000000000000000000000000/USER",
     "/TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8/Run3Summer22MiniAODv4-130X_mcRun3_2022_realistic_v5-v2/MINIAODSIM", 50000),
    ("QCD22", "/QCD_PT-50to80_MuEnrichedPt5_TuneCP5_13p6TeV_pythia8/jalimena-LLPnanoAODv1_Run3Summer22DRPremix-124X_v12-v2-00000000000000000000000000000000/USER",
     "/QCD_PT-50to80_MuEnrichedPt5_TuneCP5_13p6TeV_pythia8/Run3Summer22MiniAODv4-130X_mcRun3_2022_realistic_v5-v2/MINIAODSIM", 50000),
]
XRD = "root://cmsxrootd.fnal.gov/"
# xrdcp needs a CMSSW environment: LINKCMP_CMSENV (required) is the shell command that sets one up
CMSENV = os.environ["LINKCMP_CMSENV"]


def das(q):
    return subprocess.run(["dasgoclient", "-query", q], capture_output=True, text=True, check=True).stdout.split()


def nat(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


def aod_parents(lfn):
    out, todo = [], [lfn]
    while todo:
        f = todo.pop()
        for p in das(f"parent file={f} instance=prod/phys03") or das(f"parent file={f}"):
            (out if "/AODSIM/" in p else todo).append(p)
    return sorted(set(out))


def main():
    od = sys.argv[1]
    os.makedirs(os.path.join(od, "nano"), exist_ok=True)
    res = {}
    for tag, nano_ds, mini_ds, target in SAMPLES:
        rows = [l.split() for l in subprocess.run(["dasgoclient", "-query", f"file dataset={nano_ds} instance=prod/phys03 | grep file.name, file.nevents"],
                                                   capture_output=True, text=True, check=True).stdout.splitlines() if l.strip()]
        rows.sort(key=lambda r: nat(r[0]))
        mini_prefix = "/store/mc/" + mini_ds.split("/")[2].split("-", 1)[0] + "/" + mini_ds.split("/")[1] + "/MINIAODSIM/" + mini_ds.split("/")[2].split("-", 1)[1] + "/"
        got, picked, skipped = 0, [], []
        for lfn, nev in rows:
            if target is not None and got >= target:
                break
            aods = aod_parents(lfn)
            minis = sorted({c for a in aods for c in das(f"child file={a}") if c.startswith(mini_prefix)})
            if not aods or not minis:
                skipped.append({"nano": lfn, "why": f"AODSIM parents {aods}, MiniAOD children {minis}"}); print(tag, "SKIP", lfn, skipped[-1]["why"]); continue
            disk = {m: [s for s in das(f"site file={m}") if not s.endswith("_MSS") and "Tape" not in s] for m in minis}
            if not all(disk.values()):
                skipped.append({"nano": lfn, "why": f"no disk replica: {disk}"}); print(tag, "SKIP", lfn, skipped[-1]["why"]); continue
            local = os.path.join(od, "nano", f"{tag}_{len(picked)}.root")
            if not os.path.exists(local):
                # xrdcp from a CMSSW environment (not on the PATH of the analysis environment)
                subprocess.run(["bash", "-c", f"{CMSENV} && xrdcp -s {XRD}{lfn} {local}"], check=True)
            ev = uproot.open(local)["Events"].arrays(["run", "luminosityBlock"], library="np")
            lumis = sorted({(int(r), int(l)) for r, l in zip(ev["run"], ev["luminosityBlock"])})
            picked.append({"nano": lfn, "local": local, "nevents": int(len(ev["run"])), "das_nevents": int(nev), "aodsim": aods,
                           "mini": minis, "mini_sites": disk, "lumis": lumis})
            got += len(ev["run"])
            print(tag, lfn.split("/")[-1], len(ev["run"]), "events,", len(lumis), "lumis,", len(aods), "AOD,", len(minis), "MINI", flush=True)
        res[tag] = {"nano_dataset": nano_ds, "mini_dataset": mini_ds, "target": target, "events": got, "files": picked, "skipped": skipped}
    json.dump(res, open(os.path.join(od, "pairs.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
