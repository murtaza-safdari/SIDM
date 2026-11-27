#!/bin/bash
# Reproduces every number of this directory on a cmslpc el9 node. Needs a valid grid proxy in X509_USER_PROXY.
# W is a scratch work directory (about 300 MB); the scripts of this directory are copied into it.
set -e
W=${W:-/uscms_data/d3/murtazas/miniaod_probe/C1}
HERE=$(cd $(dirname $0) && pwd)
EOS=root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/run3_samplegen
mkdir -p $W/input/v2test $W/results; cp $HERE/*.py $HERE/make_mini_nano.sh $W/
# inputs: the only 2024 AODSIM kept (300 events), and the v2 test job's EXONanoAOD + MiniAOD (200 other events)
xrdcp -s -f $EOS/outputs/2024_aodsim/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000.root \
  $W/input/aodsim_4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000.root
for f in SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000.root SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000_MINIAODSIM.root; do
  xrdcp -s -f $EOS/outputs_v2/test/2024/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8/$f $W/input/v2test/$f
done
# MiniAOD (central RunIII2024Summer24MiniAODv6 recipe, CMSSW_15_0_20) and EXONanoAOD + MiniAOD (v2 nano step, CMSSW_16_0_10)
source /cvmfs/cms.cern.ch/cmsset_default.sh
W=$W cmssw-el8 -- bash $W/make_mini_nano.sh > $W/make_mini_nano.log 2>&1
# comparisons (FWLite, CMSSW_16_0_10 on el9)
cd $W; [ -r CMSSW_16_0_10/src ] || scram p CMSSW CMSSW_16_0_10
cd CMSSW_16_0_10/src; eval `scram runtime -sh`; cd $W
python3 compare_dsa.py --aod input/aodsim_4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000.root --nano out/exo16_inNANOAODSIM.root \
  --mini miniv6=out/miniv6.root --mini mini16=out/exo16.root --out results/C1_4Mu_MBs200_MDp1p2_ctau4p8
python3 compare_nano_mini.py --nano input/v2test/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000.root \
  --mini input/v2test/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000_MINIAODSIM.root --out results/v2test_4Mu_MBs200_MDp1p2_ctau4p8_nano_vs_mini16
python3 dsa_track_content.py --nano out/exo16_inNANOAODSIM.root --mini out/miniv6.root > results/dsa_track_content_miniv6.log
python3 central_dsa_count.py root://cmsxrootd.fnal.gov//store/mc/RunIII2024Summer24MiniAODv6/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e-1mm-MALP-0p35_TuneCP5_13p6TeV_madgraph-pythia8/MINIAODSIM/150X_mcRun3_2024_realistic_v2-v2/120000/26520d8d-5841-4f8a-b8bf-3bdc82be27cc.root 200 > results/central_dsa_count.log
