#!/bin/bash
# Method comparison, after all 27 jobs: Ours for the background pairs (frozen g2_make.py, unchanged), the frozen-test
# evaluation and its oracle on the rerun frozen-test jobs, the method evaluation and tables. Environment (required):
# STUDY_DIR, LINKCMP_WORK, PYTHON, FROZEN_DIAG_DIR, FROZEN_G2_DIR.
for v in STUDY_DIR LINKCMP_WORK PYTHON FROZEN_DIAG_DIR FROZEN_G2_DIR; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
S=$STUDY_DIR
PY="nice $PYTHON -I"
cd $LINKCMP_WORK/r2
BG=$(cut -d, -f1 cfg/jobs.txt); R1="TP1 TA1 TB1 TP2 TA2 T1000 T24I T22F T23D"
for t in $BG; do [ -f g2/${t}_g2.root ] || $PY $S/frozen_test/tools/g2_make.py g2/${t}_g2.root out_bg/$t.root > g2/${t}_g2.log 2>&1 || echo "g2_make $t FAILED"; done
$PY $S/link_comparison/frozen_test_eval.py --job-out out_r1 --out eval_r1 $R1 > eval_r1/eval.log 2>&1; echo "frozen-test eval rc=$?"
$PY $S/link_comparison/frozen_test_table.py eval_r1 > results_frozen_test_rerun.md; echo "frozen-test table/oracle rc=$?"
$PY $S/link_comparison/methods_eval.py --job-dir out_bg --g2-dir g2 --pairs pairs/pairs.json --out eval $BG > eval/eval_bg.log 2>&1; echo "eval2 bg rc=$?"
$PY $S/link_comparison/methods_eval.py --job-dir out_r1 --g2-dir g2 --pairs pairs/pairs.json --out eval $R1 > eval/eval_r1.log 2>&1; echo "eval2 r1 rc=$?"
$PY $S/link_comparison/methods_table.py eval pairs/pairs.json > ../results_methods.md; echo "table2 rc=$?"
