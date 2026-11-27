#!/bin/bash
# G5 probe: private CMSSW_16_0_10 area with a COPY of the maker package (the prototype's worktree is read-only and
# still changing). Run inside el8:  /cvmfs/cms.cern.ch/common/cmssw-el8 -B /uscms_data/d3 -- bash setup_g5.sh
set -e
G5=/uscms_data/d3/murtazas/miniaod_probe/G5
SRC=<MAKER_WORKTREE>/sidm/studies/run3_miniaod_ntuples/cmssw/SIDMNano/MiniAODDSA
export SCRAM_ARCH=el8_amd64_gcc13
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd $G5
[ -r CMSSW_16_0_10/src ] || scram p CMSSW CMSSW_16_0_10
cd CMSSW_16_0_10/src
eval "$(scram runtime -sh)"
mkdir -p SIDMNano
if [ ! -e SIDMNano/MiniAODDSA ]; then
  rsync -a --exclude __pycache__ $SRC/ SIDMNano/MiniAODDSA/
  date > $G5/package_copy.txt
  git -C <MAKER_WORKTREE> log -1 --format='prototype worktree HEAD %H %cd' >> $G5/package_copy.txt
  git -C <MAKER_WORKTREE> status --short -- sidm/studies/run3_miniaod_ntuples/cmssw >> $G5/package_copy.txt
  (cd SIDMNano/MiniAODDSA && find . -type f | sort | xargs sha256sum) >> $G5/package_copy.txt
fi
nice -n 10 scram b -j 4
