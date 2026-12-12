#!/bin/bash
# The processor runs of the 52 signal chunks of frozen_test/out_of_sample, ref and G2, again, with the selected events of
# every channel recorded (with_event_lists.py): the calls of frozen_test/tools/run_g2_follow.sh and of
# selection_on_main/run_selection_on_main.sh, tools unchanged, with the channel list extended by base_sr, 4mu_sr and
# 2mu2e_sr (channels do not interact; the cutflows of base, 4mu and 2mu2e are compared with the stored ones).
#   ref  run_proc_alias.py --flavour asprod --nseg-correction on the EXONanoAOD of the chunk (REF of the list line)
#   G2   run_proc_g2.py --prefix G2_ --friend <g2>/<TAG>_g2.root on <diag>/<TAG>_diag.root
# usage: run_oos_events.sh LIST...     (lines: TAG SAMPLE YEAR REF; frozen_test/out_of_sample/oos_follow_{1,2}.txt)
# environment (all required):
#   PKGS   space-separated NAME=DIR pairs: the sidm packages (PYTHONPATH values), e.g. "frozen=<dir> main=<dir>"
#   VENV   python environment to activate
#   G2DIR  directory of <TAG>_g2.root;  DIAG  directory of <TAG>_diag.root
#   OUT    output directory: <NAME>/<TAG>_{ref,G2}{.coffea,_cutflow.txt,_columns.json,_events.parquet,.log}, done.txt
for v in PKGS VENV G2DIR DIAG OUT; do [ -n "${!v}" ] || { echo "set $v"; exit 2; }; done
H=$(dirname "$(readlink -f "$0")")
TOOLS=$(readlink -f "$H/../../../frozen_test/tools")
W="$H/with_event_lists.py"
CH=base,4mu,2mu2e,base_sr,4mu_sr,2mu2e_sr
source "$VENV/bin/activate"
mkdir -p "$OUT"
: > "$OUT/commands.txt"
for P in $PKGS; do
  N=${P%%=*}; D=${P#*=}; mkdir -p "$OUT/$N"
  for LIST in "$@"; do
    while read -r T S Y REF; do
      [ -n "$T" ] || continue
      echo "PYTHONPATH=$D nice -n 19 python $W $TOOLS/run_proc_alias.py -- --flavour asprod --nseg-correction --sample $S --year $Y --channels $CH --out $OUT/$N/${T}_ref $REF" >> "$OUT/commands.txt"
      echo "PYTHONPATH=$D nice -n 19 python $W $TOOLS/run_proc_g2.py -- --prefix G2_ --friend $G2DIR/${T}_g2.root --sample $S --year $Y --channels $CH --out $OUT/$N/${T}_G2 $DIAG/${T}_diag.root" >> "$OUT/commands.txt"
    done < "$LIST"
  done
done
run() { local o; o=$(echo "$1" | sed 's/.* --out \([^ ]*\).*/\1/'); eval "$1" > "$o.log" 2>&1; local rc=$?; echo "${o#$OUT/} exit $rc $(grep -c '^RESULT: OK' "$o.log") $(grep -c '^EVENT LISTS: OK' "$o.log")" >> "$OUT/done.txt"; }
export -f run; export OUT
tr '\n' '\0' < "$OUT/commands.txt" | xargs -0 -P "${NPROC:-3}" -I{} bash -c 'run "$@"' _ {}
echo "END" >> "$OUT/done.txt"
