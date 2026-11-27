#!/bin/bash
# Run a command in the G5 CMSSW_16_0_10 environment, from the directory it was called in.
# usage: /cvmfs/cms.cern.ch/common/cmssw-el8 -B /uscms_data/d3 -- bash g5env.sh <command> [args]
HERE=$(pwd)
export SCRAM_ARCH=el8_amd64_gcc13
source /cvmfs/cms.cern.ch/cmsset_default.sh > /dev/null
cd /uscms_data/d3/murtazas/miniaod_probe/G5/CMSSW_16_0_10/src && eval "$(scram runtime -sh)"
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd "$HERE"
exec "$@"
