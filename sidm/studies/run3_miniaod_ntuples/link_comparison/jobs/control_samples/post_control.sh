#!/bin/bash
# Control samples, after the first 8 jobs: Ours per job (frozen g2_make.py, unchanged), per-probe tables, the tables
for v in STUDY_DIR LINKCMP_WORK PYTHON; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
S=$STUDY_DIR
PY="nice -n 19 $PYTHON -I"
cd $LINKCMP_WORK/r3
mkdir -p g2 ana
for t in $(cut -d, -f1 cfg/jobs.txt); do
  [ -f g2/${t}_g2.root ] || $PY $S/frozen_test/tools/g2_make.py g2/${t}_g2.root out/$t.root > g2/${t}_g2.log 2>&1 || echo "g2_make $t FAILED"
  $PY $S/link_comparison/control_samples.py --sample $t --job out/$t.root --g2 g2/${t}_g2.root --out ana > ana/${t}.log 2>&1 || echo "control_samples $t FAILED"
done
$PY $S/link_comparison/control_samples_table.py ana > ../results_control_samples.md; echo "table rc=$?"
