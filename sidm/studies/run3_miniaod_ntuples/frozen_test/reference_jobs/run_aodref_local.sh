#!/bin/bash
# Local run of AOD-route reference jobs, for the case that the condor jobs of aodref.sub do not start: the same
# sandbox (cmssw_area.tgz), the same job script (run_job.sh) and the same configuration (cfg/<name>_cfg.py), run in
# the EL8 container on an interactive node instead of a condor worker.
# usage: run_aodref_local.sh SLOT NAME [NAME ...]
# One scratch directory per SLOT (local/slot<SLOT>), reused by that slot's jobs one after the other. Outputs go to
# out_local/ (the condor jobs write to out/). A job is skipped when its condor output already exists; a job starts
# only while fewer than two cmsRun of this account run on the node.
W=/uscms_data/d3/murtazas/miniaod_probe/verify/aodref
SLOT=$1; shift
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh
D=$W/local/slot$SLOT
mkdir -p $D $W/out_local && cd $D || exit 1
cp -p $W/cmssw_area.tgz . || exit 1
for N in "$@"; do
  if [ -s $W/out/$N.root ]; then echo "$N skipped: condor output exists $(date +%H:%M:%S)" >> $W/local_done.txt; continue; fi
  cp -p $W/cfg/${N}_cfg.py . || { echo "$N no configuration" >> $W/local_done.txt; continue; }
  while [ "$(pgrep -u $USER -x cmsRun | wc -l)" -ge 2 ]; do sleep 20; done
  echo "$N local start $(hostname -s) $(date +%H:%M:%S)" >> $W/local_done.txt
  nice -n 19 cmssw-el8 --bind /uscms_data/d3 --command-to-run "cd $D && bash $W/run_job.sh $N" > $N.local.out 2>&1 < /dev/null
  rc=$?
  cp -p $N.root ${N}_fjr.xml $N.log.gz $N.time $W/out_local/ 2> /dev/null
  echo "$N local exit $rc $(hostname -s) $(date +%H:%M:%S) $(stat -c %s $W/out_local/$N.root 2> /dev/null)" >> $W/local_done.txt
done
echo "LOCAL SLOT $SLOT END $(hostname -s) $(date +%H:%M:%S)" >> $W/local_done.txt
