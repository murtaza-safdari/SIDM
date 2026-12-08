#!/bin/bash
# run_2018.sh AREA RUNDIR
# The two rebuilds of the three 2018C MiniAOD files of the same-event sample, interactive: windowScalePt 0
# (definition G) and 20 (its successor G2). AREA is a CMSSW_16_0_10 area with the SIDMNano package of ../../cmssw/
# built; the outputs rebuild_ws0.root and rebuild_ws20.root go to RUNDIR.
HERE=$(cd $(dirname $0) && pwd)
AREA=${1:?CMSSW area}; RUN=${2:?output directory}
cd $AREA/src && source /cvmfs/cms.cern.ch/cmsset_default.sh && eval "$(scram runtime -sh)" && mkdir -p $RUN && cd $RUN || exit 1
TAG=SIDMNano/MiniAODDSA@$(git -C $HERE rev-parse --short=8 HEAD)
F=root://cmsxrootd-site.fnal.gov//store/data/Run2018C/DoubleMuon/MINIAOD/UL2018_MiniAODv2_GT36-v1/2530000
for S in 0 20; do
  nice -n 19 cmsRun -j fjr_ws$S.xml $HERE/rebuild_2018_cfg.py inputFiles=$F/81B440EF-75AF-CA42-B423-3D7C892E0304.root inputFiles=$F/AD383BBF-7094-A041-9224-2C879B22C5A0.root inputFiles=$F/D3643C71-4596-3748-9625-461DC989F61A.root outputFile=rebuild_ws$S.root windowScalePt=$S lumiJSON=$HERE/results/lumis_ref.json definitionTag=$TAG > ws$S.log 2>&1 &
done
wait
echo done > ALL.done
