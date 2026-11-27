#!/bin/bash
# files of one sample held at T1_US_FNAL_Disk, per tier. Usage: bash das_fnalfiles.sh <sample-tag>
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh
S=$1
P=/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-${S}_TuneCP5_13p6TeV_madgraph-pythia8
dasgoclient -query="file dataset=$P/RunIII2024Summer24NanoAODv15-EXONanoV15_150X_mcRun3_2024_realistic_v2-v1/NANOAODSIM site=T1_US_FNAL_Disk" > lumis/$S/nano_fnal.txt
dasgoclient -query="file dataset=$P/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM site=T1_US_FNAL_Disk" > lumis/$S/mini_fnal.txt
dasgoclient -query="file dataset=$P/RunIII2024Summer24DRPremix-140X_mcRun3_2024_realistic_v26-v2/AODSIM site=T1_US_FNAL_Disk" > lumis/$S/aod_fnal.txt
wc -l lumis/$S/*_fnal.txt
