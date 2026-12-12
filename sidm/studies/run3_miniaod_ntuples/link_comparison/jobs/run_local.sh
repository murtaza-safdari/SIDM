#!/bin/bash
# Interactive runner of the same configurations (cfg/), used because the condor queue did not move: local inputs
# by absolute path; environment (required): CFGDIR, OUTDIR, DONEFILE, CMSSW_SRC; at most two cmsRun of this account at a time, nice 19. Appends "TAG exit rc time size" to done.txt.
for v in CFGDIR OUTDIR DONEFILE CMSSW_SRC; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
CFG=$CFGDIR; OUT=$OUTDIR; DONE=$DONEFILE; mkdir -p $OUT
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd $CMSSW_SRC && eval $(scram runtime -sh) && cd $OUT
while IFS=, read TAG THR MEM XFER; do
  [ -z "$TAG" ] && continue
  XFER=$(echo $XFER)
  case "$XFER" in /*) sed "s|'file:${XFER##*/}'|'file:$XFER'|" $CFG/${TAG}_cfg.py > ${TAG}_cfg.py ;; *) cp $CFG/${TAG}_cfg.py . ;; esac
  while [ "$(pgrep -u $USER -x cmsRun | wc -l)" -ge 2 ]; do sleep 20; done
  ( nice -n 19 cmsRun -j ${TAG}_fjr.xml ${TAG}_cfg.py > ${TAG}.log 2>&1 < /dev/null
    echo "$TAG exit $? $(date +%H:%M:%S) $(stat -c %s ${TAG}.root 2>/dev/null)" >> $DONE ) &
  sleep 30
done < $CFG/jobs.txt
wait
echo "ALL END $(date +%H:%M:%S)" >> $DONE
