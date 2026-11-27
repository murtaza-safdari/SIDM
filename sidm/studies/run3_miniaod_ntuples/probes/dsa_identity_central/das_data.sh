#!/bin/bash
# Run 3 muon DATA: which AOD datasets exist with a MINIAOD made from them, and where each is held (disk/tape).
# Usage: bash das_data.sh > das_data.txt
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh
for pat in "/Muon0/Run2024*/AOD" "/Muon0/Run2023*/AOD" "/Muon/Run2022*/AOD"; do
  echo "### query: dataset=$pat"
  for ds in $(dasgoclient -query="dataset=$pat"); do
    s=$(dasgoclient -query="site dataset=$ds" | tr "\n" " ")
    kids=$(dasgoclient -query="child dataset=$ds" | grep "/MINIAOD$")
    echo "AOD $ds | sites: $s"
    for k in $kids; do echo "    MINIAOD child $k | sites: $(dasgoclient -query="site dataset=$k" | tr "\n" " ")"; done
  done
done
