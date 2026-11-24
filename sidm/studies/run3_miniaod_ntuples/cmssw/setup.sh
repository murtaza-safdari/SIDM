#!/bin/bash
# Creates the CMSSW_16_0_10 release area and links the SIDMNano package into it, then builds.
# Run inside el8:  /cvmfs/cms.cern.ch/common/cmssw-el8 -B /uscms_data/d3 -- bash setup.sh [work_area]
# The work area defaults to /uscms_data/d3/murtazas/miniaod_proto.
set -e
PKG_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
W=${1:-/uscms_data/d3/murtazas/miniaod_proto}
export SCRAM_ARCH=el8_amd64_gcc13
source /cvmfs/cms.cern.ch/cmsset_default.sh
mkdir -p "$W"
cd "$W"
[ -r CMSSW_16_0_10/src ] || scram p CMSSW CMSSW_16_0_10
cd CMSSW_16_0_10/src
eval "$(scram runtime -sh)"
mkdir -p SIDMNano
[ -e SIDMNano/MiniAODDSA ] || ln -s "$PKG_DIR/SIDMNano/MiniAODDSA" SIDMNano/MiniAODDSA
scram b -j 4
