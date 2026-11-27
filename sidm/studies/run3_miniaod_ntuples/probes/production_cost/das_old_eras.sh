#!/bin/bash
# Task 4: is there a newer MiniAOD reprocessing of 2022-2023 muon data? Output: G5/das/old_eras_*.txt
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh > /dev/null
D=/uscms_data/d3/murtazas/miniaod_probe/G5/das; cd $D
date > old_eras_date.txt
q() { echo "### $1" ; dasgoclient -query="$1" 2>&1 | sort ; echo "### n=$(dasgoclient -query="$1" 2>/dev/null | wc -l)"; }
{
# positive controls: known datasets must come back
q "dataset=/Muon0/Run2024*-MINIv6NANOv15*/MINIAOD"
q "dataset=/Muon/Run2022D-22Sep2023-v1/MINIAOD"
# every MINIAOD of the 2022/2023 muon PDs, any processing, VALID
for pd in DoubleMuon Muon Muon0 Muon1 SingleMuon; do
  q "dataset=/$pd/Run2022*/MINIAOD"
  q "dataset=/$pd/Run2023*/MINIAOD"
done
# any status (PRODUCTION, INVALID, ...) for the muon PDs
for pd in Muon Muon0 Muon1; do
  q "dataset status=* dataset=/$pd/Run2022*/MINIAOD"
  q "dataset status=* dataset=/$pd/Run2023*/MINIAOD"
done
# any PD with a MINIv6 / NANOv15-era processing name in 2022 or 2023
q "dataset status=* dataset=/*/Run2022*MINIv6*/MINIAOD"
q "dataset status=* dataset=/*/Run2023*MINIv6*/MINIAOD"
q "dataset status=* dataset=/*/Run2022*NANOv15*/*"
q "dataset status=* dataset=/*/Run2023*NANOv15*/*"
q "dataset status=* dataset=/*/Run2022*MINIv*/*"
q "dataset status=* dataset=/*/Run2023*MINIv*/*"
# NanoAODv15 (or later) of 2022/2023 muon data, any processing name (would show a re-NANO from MiniAOD)
q "dataset status=* dataset=/Muon/Run2022*/NANOAOD"
q "dataset status=* dataset=/Muon0/Run2023*/NANOAOD"
} > old_eras_queries.txt
# releases of what was found for the muon PDs
for ds in $(grep "^/Muon[01]*/Run202[23]" old_eras_queries.txt | grep "/MINIAOD$" | sort -u); do
  echo "$ds $(dasgoclient -query="release dataset=$ds" | tr '\n' ' ') $(dasgoclient -query="dataset dataset=$ds | grep dataset.nevents, dataset.status" 2>/dev/null | tr '\n' ' ')"
done > old_eras_releases.txt
