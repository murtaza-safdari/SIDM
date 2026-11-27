#!/bin/bash
# Runs inside cmssw-el8. Makes, from the same 2024 AODSIM file:
#  (1) standard MiniAOD with the central RunIII2024Summer24MiniAODv6 recipe (McM get_setup of EXO-RunIII2024Summer24MiniAODv6-06591)
#  (2) EXONanoAOD (+ its MiniAOD) with the v2 production nano step (chain_job_v2.sh STEP4, TEST=1 variant, flat NANOAODSIM output)
set -x
W=${W:-/uscms_data/d3/murtazas/miniaod_probe/C1}
AOD=$W/input/aodsim_4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000.root
source /cvmfs/cms.cern.ch/cmsset_default.sh
mkdir -p $W/el8 $W/out
# ---- (1) central MiniAODv6 recipe ----
export SCRAM_ARCH=el8_amd64_gcc12
cd $W/el8; [ -r CMSSW_15_0_20/src ] || scram p CMSSW CMSSW_15_0_20
cd CMSSW_15_0_20/src; eval `scram runtime -sh`
cmsDriver.py  --era Run3_2024 --customise Configuration/DataProcessing/Utils.addMonitoring --step PAT --geometry DB:Extended \
  --conditions 150X_mcRun3_2024_realistic_v2 --datatier MINIAODSIM --eventcontent MINIAODSIM1 \
  --python_filename $W/out/miniv6_cfg.py --fileout file:$W/out/miniv6.root --filein file:$AOD -n -1 --no_exec --mc || exit 1
cd $W/out; cmsRun -j fjr_miniv6.xml miniv6_cfg.py > miniv6.log 2>&1; echo "MINIV6 exit $?"
# ---- (2) v2 production EXONano step (16_0_10), plus its MiniAOD ----
export SCRAM_ARCH=el8_amd64_gcc13
cd $W/el8; [ -r CMSSW_16_0_10/src ] || scram p CMSSW CMSSW_16_0_10
cd CMSSW_16_0_10/src; eval `scram runtime -sh`
cmsDriver.py step3 --scenario pp --mc --step PAT,NANO:@EXO --datatier MINIAODSIM,NANOAODSIM --eventcontent MINIAODSIM,NANOAODSIM \
  --era Run3_2024 --conditions 150X_mcRun3_2024_realistic_v2 --customise Configuration/DataProcessing/Utils.addMonitoring \
  --nThreads 4 --filein file:$AOD --fileout file:$W/out/exo16.root --python_filename $W/out/exo16_cfg.py --no_exec -n -1 || exit 2
cd $W/out; cmsRun -j fjr_exo16.xml exo16_cfg.py > exo16.log 2>&1; echo "EXO16 exit $?"
ls -la $W/out
echo "### DONE ###"
