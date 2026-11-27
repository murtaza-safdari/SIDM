#!/bin/bash
# C2 main run: central 2024 TTALPto2Mu ctau=100 mm, m(ALP)=7 GeV; one AOD file, its MiniAODv6 and EXONanoAOD rows, 4 lumi sections.
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /uscms_data/d3/murtazas/miniaod_probe/C2/CMSSW_16_0_10/src && eval $(scram runtime -sh) 2>/dev/null && cd ../..
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
S=TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e2mm-MALP-7_TuneCP5_13p6TeV_madgraph-pythia8
python3 compare_dsa.py --nano data/nano_ctau-1e2mm-MALP-7_91a2867c.root \
  --mini root://cmsxrootd.fnal.gov//store/mc/RunIII2024Summer24MiniAODv6/$S/MINIAODSIM/150X_mcRun3_2024_realistic_v2-v2/2520000/c36e07e4-6f6c-4061-b319-ecee54fd1166.root \
  --aod root://cmsxrootd.fnal.gov//store/mc/RunIII2024Summer24DRPremix/$S/AODSIM/140X_mcRun3_2024_realistic_v26-v2/2520000/e0da859e-9580-4ee4-adf4-5908077daab6.root \
  --lumis 838,843,844,846 --out results/c2_ctau-1e2mm-MALP-7
