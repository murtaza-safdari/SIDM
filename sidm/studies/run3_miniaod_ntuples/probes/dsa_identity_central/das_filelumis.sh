#!/bin/bash
# file -> lumi maps for one sample in the three tiers. Usage: bash das_filelumis.sh <sample-tag e.g. ctau-1e2mm-MALP-7>
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh
S=$1
P=/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-${S}_TuneCP5_13p6TeV_madgraph-pythia8
mkdir -p lumis/$S
dasgoclient -query="file,run,lumi dataset=$P/RunIII2024Summer24NanoAODv15-EXONanoV15_150X_mcRun3_2024_realistic_v2-v1/NANOAODSIM" > lumis/$S/nano.txt
dasgoclient -query="file,run,lumi dataset=$P/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM" > lumis/$S/mini.txt
dasgoclient -query="file,run,lumi dataset=$P/RunIII2024Summer24DRPremix-140X_mcRun3_2024_realistic_v26-v2/AODSIM" > lumis/$S/aod.txt
dasgoclient -query="file dataset=$P/RunIII2024Summer24NanoAODv15-EXONanoV15_150X_mcRun3_2024_realistic_v2-v1/NANOAODSIM | grep file.name,file.nevents" > lumis/$S/nano_nev.txt
dasgoclient -query="file dataset=$P/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM | grep file.name,file.nevents" > lumis/$S/mini_nev.txt
dasgoclient -query="file dataset=$P/RunIII2024Summer24DRPremix-140X_mcRun3_2024_realistic_v26-v2/AODSIM | grep file.name,file.nevents" > lumis/$S/aod_nev.txt
wc -l lumis/$S/*.txt
