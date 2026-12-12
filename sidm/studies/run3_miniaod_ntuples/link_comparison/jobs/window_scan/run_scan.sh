#!/bin/bash
# window scan over every job file of the method comparison and the first control-sample jobs, two chains in parallel (nice 19); marker scan.done
for v in STUDY_DIR LINKCMP_WORK PYTHON FROZEN_G2_DIR; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
W=$LINKCMP_WORK
L=$STUDY_DIR/link_comparison
PY="nice -n 19 $PYTHON -I"
cd $W/r4
one() {  # name job g2 [jpsi]
  $PY $L/window_scan.py --name $1 --job $2 --g2 $3 --out rows ${4:+--jpsi $4} > rows/$1.log 2>&1; echo "$1 rc=$?" >> scan_done.txt
}
chainA() {
  for t in T22F TP1 TA1 TB1 TP2 TA2 T1000; do one $t $W/r2/out_r1/$t.root $FROZEN_G2_DIR/${t}_g2.root; done
  for t in Data_0 Data_1 Data_2 Data_3; do one $t $W/r3/out/$t.root $W/r3/g2/${t}_g2.root $W/r3/ana/${t}_jpsi.parquet; done
}
chainB() {
  for t in T23D T24I; do one $t $W/r2/out_r1/$t.root $FROZEN_G2_DIR/${t}_g2.root; done
  for t in $(cut -d, -f1 $W/r2/cfg/jobs.txt); do one $t $W/r2/out_bg/$t.root $W/r2/g2/${t}_g2.root; done
  one DY_0 $W/r3/out/DY_0.root $W/r3/g2/DY_0_g2.root
  for t in Jpsi_0 Jpsi_1 Jpsi_2; do one $t $W/r3/out/$t.root $W/r3/g2/${t}_g2.root $W/r3/ana/${t}_jpsi.parquet; done
}
rm -f scan_done.txt
chainA & chainB & wait
touch scan.done
