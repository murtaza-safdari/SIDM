#!/bin/bash
# make_pat_cfg.sh AREA_DIR
# The PAT step of the UL18 MiniAODv2 campaign (McM request EGM-RunIISummer20UL18MiniAODv2-00004, get_setup), without
# its job-monitoring customisation: writes pat_ul18_cfg.py (input file:in.root, output file:out.root, all events),
# which pat_job.sh fills in per AOD file. Creates CMSSW_10_6_20 in AREA_DIR. Run inside the el7 container:
#   /cvmfs/cms.cern.ch/common/cmssw-el7 -B <your disk> -- bash make_pat_cfg.sh AREA_DIR
set -e
export SCRAM_ARCH=slc7_amd64_gcc700
source /cvmfs/cms.cern.ch/cmsset_default.sh
mkdir -p "$1" && cd "$1"
[ -d CMSSW_10_6_20 ] || scram p CMSSW CMSSW_10_6_20
cd CMSSW_10_6_20/src && eval `scram runtime -sh` && cd ../..
cmsDriver.py --eventcontent MINIAODSIM --datatier MINIAODSIM --conditions 106X_upgrade2018_realistic_v16_L1v1 \
  --step PAT --procModifiers run2_miniAOD_UL --geometry DB:Extended --era Run2_2018 \
  --python_filename pat_ul18_cfg.py --fileout file:out.root --filein file:in.root -n -1 --runUnscheduled --no_exec --mc
