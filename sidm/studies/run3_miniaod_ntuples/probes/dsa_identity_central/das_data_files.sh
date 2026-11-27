#!/bin/bash
# one file-level check: Run 3 data AOD and its MINIAOD child both on T1_US_FNAL_Disk, for the same lumi sections
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh
for pair in "/Muon0/Run2024I-PromptReco-v1/AOD /Muon0/Run2024I-MINIv6NANOv15_v2-v1/MINIAOD" "/Muon0/Run2024D-2024CDEReprocessing-v1/AOD /Muon0/Run2024D-MINIv6NANOv15-v1/MINIAOD"; do
  set -- $pair
  na=$(dasgoclient -query="file dataset=$1 site=T1_US_FNAL_Disk" | wc -l); ta=$(dasgoclient -query="file dataset=$1" | wc -l)
  nm=$(dasgoclient -query="file dataset=$2 site=T1_US_FNAL_Disk" | wc -l); tm=$(dasgoclient -query="file dataset=$2" | wc -l)
  echo "$1: $na of $ta files on T1_US_FNAL_Disk; $2: $nm of $tm files on T1_US_FNAL_Disk"
  m=$(dasgoclient -query="file dataset=$2 site=T1_US_FNAL_Disk" | head -1)
  echo "  example MINIAOD file on FNAL disk: $m"
  for p in $(dasgoclient -query="parent file=$m"); do echo "  its parent AOD file: $p | sites: $(dasgoclient -query="site file=$p" | tr "\n" " ")"; done
done
