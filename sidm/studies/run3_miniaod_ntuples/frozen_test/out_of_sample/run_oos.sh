#!/bin/bash
# Read of the 52 condor chunks of the signal chain (plan written on 2026-11-27 before the read) with the tools of
# the test, unchanged: checksum of the tools, copy of the MINIAODSIM and EXONanoAOD of each chunk, diagnostic build
# (two lists side by side; run_diag2.sh itself keeps this account at two cmsRun on the node), evaluator and
# comparison with the reference, truth test and processor, report with one group per point and one of all chunks.
# Lists: oos_chunks.txt, oos_jobs_{1,2}.txt, oos_refs.txt,
# oos_follow_{1,2}.txt, oos_groups.txt, oos_tools.sha256. Progress in oos_run.log; the last line is "OOS END".
V=/uscms_data/d3/murtazas/miniaod_probe/verify
O=$V/g_frozen/g2/oos
IN=$V/g4/in/s4c
E=root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/run3_samplegen/miniaod_study/2024
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd $O || exit 2
log() { echo "$(date +%H:%M:%S) $*" >> oos_run.log; }
log "start on $(hostname)"
( cd $V && sha256sum -c $O/oos_tools.sha256 ) > tools_check.txt 2>&1 || { log "TOOLS CHECK FAILED"; exit 3; }
log "tools: $(grep -c ': OK' tools_check.txt) of $(wc -l < oos_tools.sha256) OK"
mkdir -p $IN
while read NAME CH; do
  for sfx in "" _MINIAODSIM; do
    f=${NAME}_2024_${CH}${sfx}.root
    [ -s $IN/$f ] || xrdcp -s $E/$NAME/$f $IN/$f || log "xrdcp failed $f"
  done
done < oos_chunks.txt
n=$(ls $IN/*.root | wc -l); log "inputs: $n files, $(du -sm $IN | cut -f1) MB"
[ "$n" = 104 ] || { log "INPUTS INCOMPLETE"; exit 4; }
( cd $V/g5 && ./run_diag2.sh < $O/oos_jobs_1.txt ) > diag_1.log 2>&1 &
( cd $V/g5 && ./run_diag2.sh < $O/oos_jobs_2.txt ) > diag_2.log 2>&1 &
wait
log "diagnostic build: $(grep -c '^O[a-h]_[sh]00[0-4] exit 0 ' $V/g5/done.txt) of 52 exit 0"
grep -q "^Oa_s000 " $V/g_frozen/g2/refs.txt || cat oos_refs.txt >> $V/g_frozen/g2/refs.txt
( cd $V/g_frozen && ./run_g2.sh $(cut -d" " -f1 $O/oos_refs.txt | tr "\n" " ") ) > g2.log 2>&1
log "evaluator and comparison: $(grep -c '^O[a-h]_[sh]00[0-4] g2 exit 0 0 0 ' $V/g_frozen/g2/done.txt) of 52 exit 0 0 0"
( cd $V/g_frozen && ./run_g2_follow.sh $O/oos_follow_1.txt ) > follow_1.log 2>&1 &
( cd $V/g_frozen && ./run_g2_follow.sh $O/oos_follow_2.txt ) > follow_2.log 2>&1 &
wait
log "follow: $(grep -c '^O[a-h]_[sh]00[0-4] follow exit truth 0 0 proc 0 0 0 ' $V/g_frozen/g2/follow_done.txt) of 52 all zero"
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
( cd $V/g_frozen && nice -n 19 python -I g2_report.py $(cat $O/oos_groups.txt) ) > report_oos.txt 2> report_oos.err
log "report exit $? lines $(wc -l < report_oos.txt)"
log "OOS END"
