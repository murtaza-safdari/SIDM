#!/bin/bash
# condor worker (rhel8 image): unpack the release area, run one configuration. arg: <name>
# condor transfers back only <name>.root, <name>_fjr.xml, <name>.log.gz, <name>.time; the scratch dir goes at job exit.
N=$1
echo "host=$(hostname) start=$(date)"
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el8_amd64_gcc13
for t in cmssw_area*.tgz; do tar -xzf $t; done
cd CMSSW_16_0_10/src && scramv1 b ProjectRename > /dev/null 2>&1; eval "$(scramv1 runtime -sh)"; cd ../..
/usr/bin/time -v cmsRun -j ${N}_fjr.xml ${N}_cfg.py > ${N}.log 2> ${N}.time
rc=$?
echo "exit=$rc" >> ${N}.log
gzip -f ${N}.log
touch ${N}.root ${N}_fjr.xml
echo "end=$(date) exit=$rc"
exit $rc
