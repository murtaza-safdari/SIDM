#!/bin/bash
# Condor worker (rhel8 image): unpack the release area (cmssw_area*.tgz, see make_tarball.sh), run <name>_cfg.py with
# cmsRun -j, and check that the events read equal the events written.
# arg: <name>. The job's results are put into the directory <name>_out/, whose contents condor transfers back:
#   success: <name>.root;  failure: <name>.failed (one line: the reason and the exit code), and no <name>.root.
# The log, the /usr/bin/time record and the job report are transferred in either case.
# Exit codes: cmsRun's own on a cmsRun failure; 3 when the events read differ from the events written (cmsRun's codes
# 80xx appear as 65-99 modulo 256, so they cannot be confused with 3).
N=$1
echo "host=$(hostname) start=$(date)"
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el8_amd64_gcc13
for t in cmssw_area*.tgz; do tar -xzf "$t"; done
cd CMSSW_16_0_10/src && scramv1 b ProjectRename > /dev/null 2>&1; eval "$(scramv1 runtime -sh)"; cd ../..
mkdir -p ${N}_out
/usr/bin/time -v cmsRun -j ${N}_fjr.xml ${N}_cfg.py > ${N}.log 2> ${N}.time
rc=$?
reason="cmsRun exit code $rc"
if [ $rc -eq 0 ]; then
  nin=$(grep -o "<EventsRead>[0-9]*" ${N}_fjr.xml | cut -d'>' -f2 | awk '{s+=$1} END {print s+0}')
  nout=$(python3 -c "import ROOT; f = ROOT.TFile.Open('${N}.root'); print(int(f.Get('Events').GetEntries()))" 2>> ${N}.log)
  echo "events read $nin written $nout" >> ${N}.log
  [ "$nin" = "0" ] && echo "WARNING: 0 events read" >> ${N}.log
  if [ "$nin" != "$nout" ]; then rc=3; reason="events read $nin, written $nout"; fi
fi
if [ $rc -eq 0 ]; then
  mv ${N}.root ${N}_out/
else
  rm -f ${N}.root
  echo "$reason" > ${N}_out/${N}.failed
fi
echo "exit=$rc" >> ${N}.log
gzip -f ${N}.log
touch ${N}_fjr.xml ${N}.time
echo "end=$(date) exit=$rc"
exit $rc
