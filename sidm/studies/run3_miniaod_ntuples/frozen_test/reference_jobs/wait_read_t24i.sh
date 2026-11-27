#!/bin/bash
# Waits until each of the four T24I reference jobs has an output of either kind (D1 15:48), then writes the
# reference line with mk_refs_line.sh and runs the frozen reading unchanged (run_g2.sh, g2_report.py; object level
# only, the processor is never run on data). New helper: it only calls the frozen tools.
W=/uscms_data/d3/murtazas/miniaod_probe/verify/aodref
F=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen
NAMES="t24I_aod_0 t24I_aod_1 t24I_aod_2 t24I_aod_3"
have() {
  N=$1
  { [ -s $W/out/$N.root ] && zcat $W/out/$N.log.gz 2>/dev/null | tail -n 3 | grep -q "^exit=0$"; } && return 0
  { [ -s $W/out_local/$N.root ] && grep -q "^$N local exit 0 " $W/local_done.txt; } && return 0
  return 1
}
ok=0
for i in $(seq 1 480); do
  ok=1; for N in $NAMES; do have $N || ok=0; done
  [ $ok = 1 ] && break
  sleep 30
done
[ $ok = 1 ] || { echo "T24I WAIT TIMEOUT $(date +%H:%M:%S)"; exit 3; }
echo "T24I all four jobs have an output $(date +%H:%M:%S)"
sleep 20
cd $W && ./mk_refs_line.sh T24I $NAMES || { echo "mk_refs_line failed $(date +%H:%M:%S)"; exit 4; }
REFS=$(grep "^T24I " $F/g2/refs.txt | tail -n 1 | tr " " "\n" | grep "\.root$")
ls -l --time-style=+%H:%M:%S $REFS | awk '{print "ref file", $7, $5, $6}' > $F/g2/T24I_ref_files_before.txt
cat $F/g2/T24I_ref_files_before.txt
cd $F && ./run_g2.sh T24I
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
cd $F && nice -n 19 python -I g2_report.py --group test_data24 data99 T24I > g2/report_test_data24.txt 2> g2/report_test_data24.err
echo "report exit $? $(date +%H:%M:%S)"
ls -l --time-style=+%H:%M:%S $REFS | awk '{print "ref file", $7, $5, $6}' > $F/g2/T24I_ref_files_after.txt
cmp -s $F/g2/T24I_ref_files_before.txt $F/g2/T24I_ref_files_after.txt && echo "reference files unchanged during the reading" || echo "REFERENCE FILE CHANGED DURING THE READING"
echo "T24I READ END $(date +%H:%M:%S)"
