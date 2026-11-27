#!/bin/bash
# Run one configuration: bash scripts/run_cfg.sh <name>   (cfg/<name>_cfg.py -> logs/<name>.log, logs/<name>_fjr.xml)
source /cvmfs/cms.cern.ch/cmsset_default.sh
W=/uscms_data/d3/murtazas/miniaod_probe/E
cd $W/CMSSW_16_0_10/src && eval `scramv1 runtime -sh` && cd $W
n=$1
/usr/bin/time -v cmsRun -j logs/${n}_fjr.xml cfg/${n}_cfg.py > logs/${n}.log 2> logs/${n}.err
echo "exit=$?" >> logs/${n}.err
