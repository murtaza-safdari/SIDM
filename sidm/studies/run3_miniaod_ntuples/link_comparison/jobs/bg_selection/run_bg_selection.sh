#!/bin/bash
# SidmProcessor on the files of bg_selection_files.py, twice per background sample: the reference's cross-cleaning
# columns (preset ref_pix) and ours, the scaled windows (preset g_pix). Both runs: --phomap run3 (the photon ID bitmap at
# the Run 3 positions), --event-lists, the six channels (the runner's default), histogram collection muon_base, no
# segment-count correction (the reference columns hold the LLPNanoAOD count, as in the per-muon tables). The sample name
# is the cross-section key of the process (used only to scale the histograms; the tables read raw counts). At most three
# processes at once, nice -n 19. Writes OUT/<sample>_<preset>{.coffea,_cutflow.txt,_columns.json,_events.parquet,.log},
# OUT/commands.txt (the command lines) and OUT/done.txt.
# environment (all required):
#   PKG     PYTHONPATH value: the directory holding the sidm package
#   VENV    python environment to activate
#   FILES   directory of the files of bg_selection_files.py (<pair>.root)
#   OUT     output directory
for v in PKG VENV FILES OUT; do [ -n "${!v}" ] || { echo "set $v"; exit 2; }; done
RUNNER=$(dirname "$(readlink -f "$0")")/audit_bg.py
source "$VENV/bin/activate"
export PYTHONPATH="$PKG"
mkdir -p "$OUT"
: > "$OUT/commands.txt"
# sample, cross-section key, year
while read -r S XS Y; do
  for P in ref_pix g_pix; do
    echo "nice -n 19 python $RUNNER --flavour $P --phomap run3 --event-lists --sample $XS --year $Y --out $OUT/${S}_$P $(ls "$FILES"/${S}_*.root | sort -V | tr '\n' ' ')" >> "$OUT/commands.txt"
  done
done <<'LIST'
DY22 DYJetsToLL_M50 2022
DY23 DYJetsToLL_M50 2023
TT22 TTJets 2022
QCD22 QCD_Pt50To80 2022
LIST
run() { local out; out=$(echo "$1" | sed 's/.* --out \([^ ]*\) .*/\1/'); eval "$1" > "$out.log" 2>&1; local rc=$?; echo "$(basename "$out") exit $rc $(grep -c '^RESULT: OK' "$out.log")" >> "$OUT/done.txt"; }
export -f run; export OUT
tr '\n' '\0' < "$OUT/commands.txt" | xargs -0 -P 3 -I{} bash -c 'run "$@"' _ {}
echo "END" >> "$OUT/done.txt"
