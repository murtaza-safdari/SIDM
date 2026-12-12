#!/bin/bash
# Four processor runs per signal point: muon pixel-hit column {stored, filled} x photon bit positions {2018, run3}.
# usage: PKG=<directory holding the sidm package> OUT=<output directory> bash run_variants.sh LIST [LIST ...]
# VARIANTS (optional) restricts the runs, e.g. VARIANTS="stored:2018 valid:2018" for the two pixel-hit columns alone.
# LIST: lines "label sample year file", as frozen_test/out_of_sample/oos_follow_1.txt and oos_follow_2.txt
# (reference columns: EXONanoAOD of the chain job; the segment count gets the processor-level correction).
# Run inside the notebook environment (sidm_venv). Four runs at a time, at low priority.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
: "${PKG:?set PKG to the directory that holds the sidm package}" "${OUT:?set OUT to the output directory}"
[ $# -ge 1 ] || { echo "usage: PKG=... OUT=... bash run_variants.sh LIST [LIST ...]"; exit 2; }
export PYTHONPATH=$PKG
mkdir -p "$OUT"
cat "$@" > "$OUT/list.txt"
for S in $(awk '{print $2}' "$OUT/list.txt" | sort -u); do
  FILES=$(awk -v s=$S '$2==s{print $4}' "$OUT/list.txt" | tr '\n' ' ')
  for C in ${VARIANTS:-stored:2018 valid:2018 stored:run3 valid:run3}; do
    PIX=${C%%:*}; PHO=${C##*:}; FL=asprod; [ $PIX = valid ] && FL=asprod_pix
    nice -n 19 python "$HERE/run_proc_variants.py" --flavour $FL --nseg-correction --phomap $PHO --sample $S --year 2024 \
      --out "$OUT/${S}_pix-${PIX}_pho-${PHO}" $FILES > "$OUT/${S}_pix-${PIX}_pho-${PHO}.log" 2>&1 &
  done
  wait
  echo "$S $(grep -c '^RESULT: OK' "$OUT"/${S}_pix-*.log | tr '\n' ' ')" >> "$OUT/done.txt"
done
echo "ALL DONE" >> "$OUT/done.txt"
