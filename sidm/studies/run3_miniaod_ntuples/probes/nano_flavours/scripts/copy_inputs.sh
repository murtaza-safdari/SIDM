#!/bin/bash
# Step 0: copy 300 events of one central 2024 data MiniAOD file and one RunIII2024Summer24MiniAODv6 MC file.
set -e
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh
W=/uscms_data/d3/murtazas/miniaod_probe/E
cd $W/CMSSW_16_0_10/src && eval `scramv1 runtime -sh` && cd $W
mkdir -p inputs
DATA=/store/data/Run2024F/Muon0/MINIAOD/MINIv6NANOv15-v1/2530002/202d742f-0058-4cd8-b2a6-ddf446cba90a.root
MC=/store/mc/RunIII2024Summer24MiniAODv6/DYto2Mu-2Jets_Bin-0J-MLL-50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/MINIAODSIM/150X_mcRun3_2024_realistic_v2-v3/2520001/de9e09f4-6655-4dfc-b011-00f69bc4853f.root
cmsRun scripts/copy_events_cfg.py inputFiles=root://cmsxrootd.fnal.gov/$DATA outputFile=inputs/data_Muon0_2024F_300ev.root maxEvents=300 > inputs/copy_data.log 2>&1
cmsRun scripts/copy_events_cfg.py inputFiles=root://cms-xrd-global.cern.ch/$MC outputFile=inputs/mc_DYto2Mu0J_2024_300ev.root maxEvents=300 > inputs/copy_mc.log 2>&1
# VarParsing('analysis') appends _numEvent<N> to the output name
mv inputs/data_Muon0_2024F_300ev_numEvent300.root inputs/data_Muon0_2024F_300ev.root
mv inputs/mc_DYto2Mu0J_2024_300ev_numEvent300.root inputs/mc_DYto2Mu0J_2024_300ev.root
# provenance of the inputs (release and global tag of each process)
for f in data_Muon0_2024F_300ev mc_DYto2Mu0J_2024_300ev; do edmProvDump inputs/$f.root > inputs/prov_$f.txt 2>&1; edmDumpEventContent inputs/$f.root > inputs/content_$f.txt; done
ls -la inputs
