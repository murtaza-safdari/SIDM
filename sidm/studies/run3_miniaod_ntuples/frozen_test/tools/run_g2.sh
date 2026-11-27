#!/bin/bash
# The successor of definition G ("G2", constants in g2_make.py) on files of the diagnostic build, and its comparison
# with the reference next to frozen G's, both from the one file g2_make.py writes.
# usage: run_g2.sh TAG [TAG ...]
#   g2/refs.txt holds one line per TAG: "TAG <reference arguments of g_vs_ref.py>" (for the development samples
#   copied from succ/done.txt, so the references are those of the successor study).
#   results: g2/<TAG>_g2.root, g2/g2_make_<TAG>.txt, g2/g_vs_ref_<TAG>_G2.txt, g2/g_vs_ref_<TAG>_G.txt, g2/done.txt
F=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen
V=/uscms_data/d3/murtazas/miniaod_probe/verify/g5
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
mkdir -p $F/g2 && cd $F/g2 || exit 1
for T in "$@"; do
  REF=$(grep "^$T " refs.txt | tail -n 1 | cut -d" " -f2-)
  [ -n "$REF" ] || { echo "$T no reference line in refs.txt" >> done.txt; continue; }
  [ -s $V/out/${T}_diag.root ] || { echo "$T no diag file" >> done.txt; continue; }
  nice -n 19 python -I ../g2_make.py ${T}_g2.root $V/out/${T}_diag.root > g2_make_$T.txt 2> g2_make_$T.err; r0=$?
  [ $r0 = 0 ] || { echo "$T g2_make exit $r0 $(date +%H:%M:%S)" >> done.txt; continue; }
  nice -n 19 python -I ../g_vs_ref.py ${T}_G2 $REF --g ${T}_g2.root --g-prefix G2_ --g-mu-outer g2OuterEta g2OuterPhi > g_vs_ref_${T}_G2.txt 2> g_vs_ref_${T}_G2.err; r1=$?
  nice -n 19 python -I ../g_vs_ref.py ${T}_G $REF --g ${T}_g2.root --g-prefix G_ --g-mu-outer gOuterEta gOuterPhi > g_vs_ref_${T}_G.txt 2> g_vs_ref_${T}_G.err; r2=$?
  echo "$T g2 exit $r0 $r1 $r2 $(date +%H:%M:%S) | $REF" >> done.txt
done
echo "G2 LIST END $(date +%H:%M:%S)" >> done.txt
