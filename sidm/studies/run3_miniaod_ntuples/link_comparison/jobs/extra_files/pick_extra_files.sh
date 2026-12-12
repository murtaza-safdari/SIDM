#!/bin/bash
# Extra control-sample files: choice of the files and the 58 job lines, as run on 2026-12-10 (DAS answers of that day; the lists
# it wrote are committed next to it: runs_all.txt, runs_pick.txt, data_files_new.txt, jobs_extra.txt).
# Data: the runs of /Muon/Run2022F-22Sep2023-v2/MINIAOD that are in the 2022 golden JSON, 36 of them evenly spaced in
# run order (indices round(i (N-1) / 35)), and for each run the first file DAS lists for it (Data_4 .. Data_39; the
# first control-sample files Data_0 .. Data_3 are not among them). Simulation: lines 2-6 of the DAS file listing of
# DYto2Mu_MLL-50to120 (22EE MiniAODv4; line 1 is DY_0 of the first control-sample jobs) and lines 4-20 of the listing of Jpsito2Mu_JpsiPT8
# (lines 1-3 are Jpsi_0 .. Jpsi_2 of the first jobs); both listings were written with the first jobs by
# dasgoclient -query "file dataset=<dataset> | grep file.name, file.nevents, file.size" and are committed here
# (files_DYto2Mu_*.txt, files_Jpsito2Mu_*.txt).
# Environment (required): R5_DIR (output directory), R3_DIR (directory holding jobs_control.txt and the two listings),
# GOLDEN_JSON; dasgoclient on the PATH (a CMSSW environment).
for v in R5_DIR R3_DIR GOLDEN_JSON; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
cd $R5_DIR
D=/Muon/Run2022F-22Sep2023-v2/MINIAOD; dasgoclient -query "run dataset=$D" | sort -n > runs_all.txt; python3 - <<'EOF'
import json, os
g = json.load(open(os.environ["GOLDEN_JSON"]))
runs = [int(l) for l in open("runs_all.txt") if l.strip()]
good = [r for r in runs if str(r) in g]
used = set()
for l in open(os.path.join(os.environ["R3_DIR"], "jobs_control.txt")):
    pass
print(len(runs), "runs in dataset,", len(good), "golden")
n = 36
pick = [good[int(round(i * (len(good) - 1) / (n - 1)))] for i in range(n)]
open("runs_pick.txt", "w").write("\n".join(map(str, pick)) + "\n")
print(pick[:5], pick[-3:], len(set(pick)))
EOF
for r in $(cat runs_pick.txt); do f=$(dasgoclient -query "file run=$r dataset=$D" | head -1); echo "$r $f"; done > data_files_new.txt
X=root://cmsxrootd.fnal.gov/; E="Run3,run3_nanoAOD_pre142X"; GT=150X_mcRun3_2022_realistic_postEE_v1; { i=4; while read r f; do echo "Data_$i data $E auto:run3_data 1 $X$f"; i=$((i+1)); done < data_files_new.txt; i=1; sed -n 2,6p $R3_DIR/files_DYto2Mu_MLL-50to120_TuneCP5_13p6TeV_powheg-pythia8.txt | while read f n s; do echo "DY_$i mc $E $GT 1 $X$f"; i=$((i+1)); done; i=3; sed -n 4,20p $R3_DIR/files_Jpsito2Mu_JpsiPT8_TuneCP5_13p6TeV_pythia8.txt | while read f n s; do echo "Jpsi_$i mc $E $GT 1 $X$f"; i=$((i+1)); done; } > jobs_extra.txt
