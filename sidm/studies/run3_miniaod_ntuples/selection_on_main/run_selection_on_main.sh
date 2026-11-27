#!/bin/bash
# SidmProcessor on the signal files of the frozen test, three flavours of the DSA-muon cross-cleaning columns per tag:
#   ref  run_proc_alias.py --flavour asprod --nseg-correction on the AOD-route NANO (REFP of the list line)
#   G2   run_proc_g2.py --prefix G2_ (rebuilt columns, scaled windows) on the diagnostic NANO with its g2 friend
#   G    run_proc_g2.py --prefix G_  (rebuilt columns, fixed windows), same files
# The three runs of a tag go in parallel (three processes at most), tags one after the other, under nice -n 19.
# usage: run_selection_on_main.sh LISTFILE...      list lines: TAG SAMPLE YEAR REFP (lines without SAMPLE are skipped)
# environment (all required):
#   PKG    PYTHONPATH value: the directory holding the sidm package to test
#   OUT    output directory (T_{ref,G2,G}.coffea, _cutflow.txt, _columns.json, .log; done.txt)
#   TOOLS  directory of run_proc_alias.py and run_proc_g2.py (frozen_test/tools)
#   FRIEND directory of the friend files <TAG>_g2.root
#   DIAG   directory of the diagnostic NANO files <TAG>_diag.root
#   VENV   python environment to activate
for v in PKG OUT TOOLS FRIEND DIAG VENV; do [ -n "${!v}" ] || { echo "set $v"; exit 2; }; done
source "$VENV/bin/activate"
export PYTHONPATH="$PKG"
mkdir -p "$OUT"
for LIST in "$@"; do
  while read -r T S Y REFP; do
    [ -n "$T" ] || continue
    case "$T" in \#*) continue;; esac
    if [ -z "$S" ] || [ -z "$REFP" ]; then echo "$T skipped: no sample name in $(basename "$LIST")" >> "$OUT/done.txt"; continue; fi
    nice -n 19 python "$TOOLS/run_proc_alias.py" --flavour asprod --nseg-correction --sample "$S" --year "$Y" \
      --out "$OUT/${T}_ref" "$REFP" > "$OUT/${T}_ref.log" 2>&1 &
    nice -n 19 python "$TOOLS/run_proc_g2.py" --prefix G2_ --friend "$FRIEND/${T}_g2.root" --sample "$S" --year "$Y" \
      --out "$OUT/${T}_G2" "$DIAG/${T}_diag.root" > "$OUT/${T}_G2.log" 2>&1 &
    nice -n 19 python "$TOOLS/run_proc_g2.py" --prefix G_ --friend "$FRIEND/${T}_g2.root" --sample "$S" --year "$Y" \
      --out "$OUT/${T}_G" "$DIAG/${T}_diag.root" > "$OUT/${T}_G.log" 2>&1 &
    wait
    r=""; for t in ref G2 G; do r="$r $t:$(grep -c '^RESULT: OK' "$OUT/${T}_$t.log")"; done
    echo "$T sample $S year $Y | RESULT OK count$r" >> "$OUT/done.txt"
  done < "$LIST"
done
echo "LIST END" >> "$OUT/done.txt"
