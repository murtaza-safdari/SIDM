#!/bin/bash
# run_signal.sh AREA MINIDIR RUNDIR
# The two rebuilds (windowScalePt 0 = definition G, 20 = G2) of the signal MiniAOD files MINIDIR/*.root made by
# pat_job.sh, interactive, in one cmsRun each, with the global tag of their PAT step. AREA is a CMSSW_16_0_10 area with
# the SIDMNano package of ../../../cmssw/ built; outputs rebuild_ws0.root and rebuild_ws20.root in RUNDIR.
HERE=$(cd $(dirname $0) && pwd)
AREA=${1:?CMSSW area}; MINI=$(readlink -f ${2:?MiniAOD directory}); RUN=${3:?output directory}
cd $AREA/src && source /cvmfs/cms.cern.ch/cmsset_default.sh && eval "$(scram runtime -sh)" && mkdir -p $RUN && cd $RUN || exit 1
TAG=SIDMNano/MiniAODDSA@$(git -C $HERE rev-parse --short=8 HEAD)
IN=$(ls $MINI/*.root | sed 's#^#inputFiles=file:#')
for S in 0 20; do
  nice -n 19 cmsRun -j fjr_ws$S.xml $HERE/../rebuild_2018_cfg.py $IN outputFile=rebuild_ws$S.root windowScalePt=$S \
    globalTag=106X_upgrade2018_realistic_v16_L1v1 definitionTag=$TAG > ws$S.log 2>&1 &
done
wait
grep -H "Events total" ws0.log ws20.log
