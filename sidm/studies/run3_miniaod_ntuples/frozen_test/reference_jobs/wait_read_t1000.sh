#!/bin/bash
# Waits until each of the four T1000 reference jobs has an output of either kind (D1 15:48), then writes the
# reference line with mk_refs_line.sh and runs the frozen reading unchanged (run_g2.sh, run_g2_follow.sh,
# g2_report.py). New helper: it only calls the frozen tools.
W=/uscms_data/d3/murtazas/miniaod_probe/verify/aodref
F=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen
NAMES="t1000_aod_746 t1000_aod_752 t1000_aod_753 t1000_aod_775"
have() {
  N=$1
  { [ -s $W/out/$N.root ] && zcat $W/out/$N.log.gz 2>/dev/null | tail -n 3 | grep -q "^exit=0$"; } && return 0
  { [ -s $W/out_local/$N.root ] && grep -q "^$N local exit 0 " $W/local_done.txt; } && return 0
  return 1
}
ok=0
for i in $(seq 1 240); do
  ok=1; for N in $NAMES; do have $N || ok=0; done
  [ $ok = 1 ] && break
  sleep 30
done
[ $ok = 1 ] || { echo "T1000 WAIT TIMEOUT $(date +%H:%M:%S)"; exit 3; }
echo "T1000 all four jobs have an output $(date +%H:%M:%S)"
sleep 20
cd $W && ./mk_refs_line.sh T1000 $NAMES || { echo "mk_refs_line failed $(date +%H:%M:%S)"; exit 4; }
REFS=$(grep "^T1000 " $F/g2/refs.txt | tail -n 1 | tr " " "\n" | grep "\.root$")
ls -l --time-style=+%H:%M:%S $REFS | awk '{print "ref file", $7, $5, $6}' > $F/g2/T1000_ref_files_before.txt
cat $F/g2/T1000_ref_files_before.txt
cd $F && ./run_g2.sh T1000
cd $F && ./run_g2_follow.sh g2/follow_test_ttalp.txt
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
cd $F && nice -n 19 python -I g2_report.py --group test_ttalp sim T1000 > g2/report_test_ttalp.txt 2> g2/report_test_ttalp.err
echo "report exit $? $(date +%H:%M:%S)"
ls -l --time-style=+%H:%M:%S $REFS | awk '{print "ref file", $7, $5, $6}' > $F/g2/T1000_ref_files_after.txt
cmp -s $F/g2/T1000_ref_files_before.txt $F/g2/T1000_ref_files_after.txt && echo "reference files unchanged during the reading" || echo "REFERENCE FILE CHANGED DURING THE READING"
echo "T1000 READ END $(date +%H:%M:%S)"
