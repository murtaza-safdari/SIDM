#!/bin/bash
# Check of the cost measurement: run jobs, at most 2 cmsRun at a time (node memory), one thread, nice 10, in the probe's release
# (read-only cmsenv via ../scripts/g5env.sh). usage (from G5/verify): cmssw-el8 -B /uscms_data/d3 -- bash
#   ../scripts/g5env.sh bash scripts/run_verify.sh job1 job2 ...
V=/uscms_data/d3/murtazas/miniaod_probe/G5/verify
cd $V; mkdir -p logs fjr out
one() {
  j=$1
  { echo "start $(hostname) $(date '+%F %T %Z') $(uptime)"; } > logs/$j.node
  nice -n 10 /usr/bin/time -v -o logs/$j.time cmsRun -j fjr/$j.xml cfg/job_${j}_cfg.py > logs/$j.log 2> logs/$j.err
  echo "rc=$? end $(hostname) $(date '+%F %T %Z') $(uptime)" >> logs/$j.node
}
export -f one; export V
printf '%s\n' "$@" | xargs -P 2 -I{} bash -c 'cd $V; one {}'
