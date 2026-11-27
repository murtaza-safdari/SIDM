#!/bin/bash
# Wait until no G5 run_jobs.sh batch is running, then run the given jobs (keeps the 3-process limit).
# usage (in g5env): bash queue_after.sh job1 job2 ...
G5=/uscms_data/d3/murtazas/miniaod_probe/G5
while pgrep -u murtazas -f "bash scripts/run_jobs.sh" > /dev/null; do sleep 30; done
bash $G5/scripts/run_jobs.sh "$@"
