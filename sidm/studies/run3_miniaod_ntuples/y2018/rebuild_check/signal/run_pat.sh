#!/bin/bash
# run_pat.sh CMSSW_AREA CFG_TEMPLATE INPUT_AOD OUTPUT_MINIAOD [MAXEVENTS]  (inside the el7 container)
# The PAT step of make_pat_cfg.sh on one AOD file (absolute paths); writes OUTPUT_MINIAOD, its log, job report and
# configuration next to it, and prints the exit code and the /usr/bin/time line.
export SCRAM_ARCH=slc7_amd64_gcc700
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$1/src" && eval `scram runtime -sh` || exit 1
cd "$(dirname "$4")" || exit 1
out=$(basename "$4" .root)
sed -e "s#file:in.root#file:$3#" -e "s#file:out.root#file:$out.root#" "$2" > ${out}_cfg.py
[ -n "$5" ] && echo "process.maxEvents.input = $5" >> ${out}_cfg.py
/usr/bin/time -f "%e s wall %U s user %M kB maxrss" nice -n 19 cmsRun -j ${out}_fjr.xml ${out}_cfg.py > ${out}.log 2>&1
rc=$?; echo "$out exit $rc"; tail -1 ${out}.log; exit $rc
