#!/bin/bash
# Verifier: independent DAS counts for the 22 2024 muon MINIAOD datasets used in G5 sizing and two bkg datasets.
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null
V=/uscms_data/d3/murtazas/miniaod_probe/G5/verify
grep "^data 2024 " $V/../das/sizing_dataset_list.txt | awk "{print \$3}" > $V/das/ds22.txt
echo "/TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v3/MINIAODSIM" > $V/das/ds_mc.txt
echo "/DYto2Mu-4Jets_Bin-MLL-50_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v3/MINIAODSIM" >> $V/das/ds_mc.txt
echo "/DYto2Tau-4Jets_Bin-MLL-50_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v5/MINIAODSIM" >> $V/das/ds_mc.txt
for ds in $(cat $V/das/ds22.txt $V/das/ds_mc.txt); do
  echo "$ds $(dasgoclient -query="summary dataset=$ds" | tr -d "\n")"
done > $V/das/summary_counts.txt
