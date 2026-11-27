#!/bin/bash
# Run G5 jobs, at most 3 cmsRun at a time, one thread each, nice 10. usage: bash run_jobs.sh job1 job2 ...
# Per job: logs/<job>.log (stdout incl. TimeReport), logs/<job>.err, logs/<job>.time (/usr/bin/time -v),
# logs/<job>.node (host, uptime, date at start and end), fjr/<job>.xml (framework job report).
G5=/uscms_data/d3/murtazas/miniaod_probe/G5
cd $G5; mkdir -p logs fjr out
one() {
  j=$1
  { echo "start $(hostname) $(date '+%F %T %Z') $(uptime)"; } > logs/$j.node
  nice -n 10 /usr/bin/time -v -o logs/$j.time cmsRun -j fjr/$j.xml cfg/job_${j}_cfg.py > logs/$j.log 2> logs/$j.err
  echo "rc=$? end $(hostname) $(date '+%F %T %Z') $(uptime)" >> logs/$j.node
}
export -f one; export G5
printf '%s\n' "$@" | xargs -P 3 -I{} bash -c 'cd $G5; one {}'
