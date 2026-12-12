#!/bin/bash
# Per run of the golden JSONs, the prescale table (HLT and L1 seeds, per change of prescale column) of the
# DoubleL2Mu NoVtx 2Cha paths: brilcalc trg takes one run at a time. Run after run_lumi.sh, in the same directory.
D=$(cd "$(dirname "$0")" && pwd)
IMG=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/cms-cloud/brilws-docker:latest
for y in 2022 2023 2024; do grep -v '^#' "$D/total_$y.csv" | cut -d: -f1 | sort -un; done > "$D/runs_all.txt"
mkdir -p "$D/trg"
split -n l/4 -d "$D/runs_all.txt" "$D/chunk_"
for c in "$D"/chunk_0[0-3]; do
  singularity -s exec --env PYTHONPATH=/home/bril/.local/lib/python3.10/site-packages -B /cvmfs,/tmp $IMG bash -c 'for r in $(cat "$1"); do brilcalc trg --prescale --hltpath "HLT_DoubleL2Mu2[35]NoVtx_2Cha*" -r $r -o "$2/trg/$r.csv" > "$2/trg/$r.log" 2>&1 || echo $r >> "$2/trg_failed.txt"; done' _ "$c" "$D" &
done
wait
