#!/bin/bash
source /cvmfs/cms.cern.ch/cmsset_default.sh
W=/uscms_data/d3/murtazas/miniaod_probe/E
cd $W/CMSSW_16_0_10/src && eval `scramv1 runtime -sh` && cd $W
python3 scripts/strip_iterate.py $1 ${2:-20}
