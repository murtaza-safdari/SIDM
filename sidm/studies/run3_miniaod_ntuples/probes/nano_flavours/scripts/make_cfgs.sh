#!/bin/bash
# Build the four NANO configurations with cmsDriver in CMSSW_16_0_10 (no execution).
#   exo_{data,mc}: --step NANO:@EXO (autoNANO['EXO'] = @PHYS + custom_exo_cff.add_exonanoTables), unmodified
#   std_{data,mc}: --step NANO (standard nano)
# Era Run3_2024. Conditions = the global tag of the PAT (MiniAOD) process in the input provenance:
#   data 150X_dataRun3_v2 (Muon0 Run2024F MINIv6NANOv15, PAT in CMSSW_15_0_2),
#   MC   150X_mcRun3_2024_realistic_v2 (RunIII2024Summer24MiniAODv6, PAT in CMSSW_15_0_2; also the GT of our v2 EXONano 2024 step).
# Single thread, so that CPU seconds per event are not mixed with threading effects.
# TimeMemorySummary writes per-event CPU averages into the framework job report.
set -e
source /cvmfs/cms.cern.ch/cmsset_default.sh
W=/uscms_data/d3/murtazas/miniaod_probe/E
cd $W/CMSSW_16_0_10/src && eval `scramv1 runtime -sh` && cd $W
mkdir -p cfg out logs
N=${N:-100}
TMS="--customise Validation/Performance/TimeMemorySummary.customiseWithTimeMemorySummary"
DIN=file:$W/inputs/data_Muon0_2024F_300ev.root
MIN=file:$W/inputs/mc_DYto2Mu0J_2024_300ev.root
DATA="--data --conditions 150X_dataRun3_v2 --datatier NANOAOD --eventcontent NANOAOD --filein $DIN"
MC="--mc --conditions 150X_mcRun3_2024_realistic_v2 --datatier NANOAODSIM --eventcontent NANOAODSIM --filein $MIN"
COMMON="--scenario pp --era Run3_2024 -n $N --nThreads 1 --no_exec $TMS"
set -x
cmsDriver.py exo_data --step NANO:@EXO $DATA $COMMON --fileout file:out/exo_data.root --python_filename cfg/exo_data_cfg.py
cmsDriver.py exo_mc   --step NANO:@EXO $MC   $COMMON --fileout file:out/exo_mc.root   --python_filename cfg/exo_mc_cfg.py
cmsDriver.py std_data --step NANO      $DATA $COMMON --fileout file:out/std_data.root --python_filename cfg/std_data_cfg.py
cmsDriver.py std_mc   --step NANO      $MC   $COMMON --fileout file:out/std_mc.root   --python_filename cfg/std_mc_cfg.py
