#!/bin/bash
# Local fallback for the S4 signal test points while condor clusters 5084431 / 5084623 wait in the queue:
# the same chain script as cluster 5084431 (chain_job_keep_tiers.sh, 4 threads, TEST=2: AODSIM, MINIAODSIM and
# EXONanoAOD kept under run3_samplegen/miniaod_study/2024/<NAME>/), one point at a time, inside the el8 container,
# on an idle interactive node. JOBIDX L000 so that nothing collides with the condor jobs (s000-s004, h000-h002);
# seeds are drawn per job from OS entropy, so the events are independent of theirs.
# Each point runs in a new directory work/<TAG>_<time>; the chain removes its big files on exit, the small
# leftovers (two scram areas, configs, logs) stay for a later clean-up by hand.
# Stop cleanly between points: touch $B/STOP
B=/uscms_data/d3/murtazas/miniaod_probe/s4_local
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
# Second runner (2026-11-24): waits for the first runner to leave (it stops after its current point because of
# the STOP file), removes that STOP file, then runs points2.txt: two points at a mean decay length of about
# 40 cm first (4mu and 2mu2e, m_Bs 1000 / m_Zd 0.25 / ctau 0.2 mm), then the two points of the first list that
# had not started.
until grep -q "^runner end\|^STOP file found" $B/done.txt; do sleep 30; done
sleep 5
rm -f $B/STOP
echo "runner 2 start $(hostname -s) $(date +%F_%H:%M:%S)" >> $B/done.txt
while read MBs MDp CHAN CTAU NEV IDX; do
  [ -z "$MBs" ] && continue
  [ -e $B/STOP ] && { echo "STOP file found, leaving $(date +%H:%M:%S)" >> $B/done.txt; break; }
  TAG=${CHAN}_${MBs}_${MDp}_${CTAU}_${IDX}
  W=$B/work/${TAG}_$(date +%H%M%S); mkdir -p $W; cd $W || exit 1
  nice -n 19 /cvmfs/cms.cern.ch/common/cmssw-el8 -p --bind /uscms_data --bind /uscms --bind /cvmfs -- \
    bash $B/chain_job_keep_tiers.sh $MBs $MDp $CHAN $CTAU 2024 $NEV $IDX 2 > $B/logs/$TAG.out 2> $B/logs/$TAG.err
  rc=$?
  echo "$TAG exit $rc $(date +%H:%M:%S) $(cat $W/*.cksum 2>/dev/null | head -n 1 | cut -c1-120)" >> $B/done.txt
  cd $B
done < $B/points2.txt
echo "runner 2 end $(date +%F_%H:%M:%S)" >> $B/done.txt
