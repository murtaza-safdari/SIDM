#!/bin/bash
# Information (D1 addendum 15:48): when the condor copies of the 2024I reference jobs 0 and 2 end, compare each with
# the local output that was used for the reading. Only reads; writes cmp_ref_pair_<name>.txt in this directory.
W=/uscms_data/d3/murtazas/miniaod_probe/verify/aodref
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
cd $W || exit 1
gone=0
for i in $(seq 1 240); do
  q=$(condor_q -name lpcschedd5.fnal.gov 31214658 -af ProcId JobStatus 2>/dev/null); rc=$?
  if [ $rc -eq 0 ] && ! echo "$q" | grep -q "^[02] "; then gone=1; break; fi
  sleep 60
done
date "+condor jobs 0 and 2 left the queue: $gone; %H:%M:%S (loop $i)"
sleep 30
condor_history -name lpcschedd5.fnal.gov 31214658 -af ProcId ExitCode Args 2>/dev/null | grep "t24I"
for n in t24I_aod_0 t24I_aod_2; do
  if [ -s out/$n.root ] && [ -s out_local/$n.root ]; then
    nice -n 19 python -I cmp_ref_pair.py $n > cmp_ref_pair_$n.txt 2> cmp_ref_pair_$n.err
    echo "$n cmp rc=$? $(date +%H:%M:%S)"
  else
    echo "$n: condor or local output missing"
  fi
done
echo "T24I CMP END $(date +%H:%M:%S)"
