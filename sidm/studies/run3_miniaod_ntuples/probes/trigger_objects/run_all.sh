#!/bin/bash
# The test of the TrigObj rows of the trigger-selection paths. W/old/pkg and W/new/pkg hold the cmssw/ directory
# before and after the change; ../analysis_columns/run_extras.sh builds each and makes the six 300-event ntuples.
W=/uscms_data/d3/murtazas/miniaod_probe/trigobj_1208; M=/uscms_data/d3/murtazas/miniaod_probe; S4=$M/verify/g4/in/s4l
P=$(cd "$(dirname "$0")" && pwd)
[ "$1" = "--no-ntuples" ] || bash $P/../analysis_columns/run_extras.sh $W old new > $W/run.log 2>&1
export SCRAM_ARCH=el9_amd64_gcc13; source /cvmfs/cms.cern.ch/cmsset_default.sh
cd $W/new/CMSSW_16_0_10/src && eval "$(scram runtime -sh)"
mkdir -p $W/hlt $W/results; cd $W/hlt
D24=/store/data/Run2024F/Muon0/MINIAOD/MINIv6NANOv15-v1/2530002/202d742f-0058-4cd8-b2a6-ddf446cba90a.root
SIG=/store/group/lpcmetx/SIDM/run3_samplegen/miniaod_study/2024/SIDM_BsTo2DpTo4Mu_MBs-500_MDp-0p25_ctau-4p0/SIDM_BsTo2DpTo4Mu_MBs-500_MDp-0p25_ctau-4p0_2024_L000_MINIAODSIM.root
python3 $P/survey_hlt_objects.py root://cmsxrootd.fnal.gov/$D24 3000 > $W/results/survey_data_2024F.txt 2> survey.err
python3 $P/survey_hlt_objects.py root://cmseos.fnal.gov/$SIG 5000 > $W/results/survey_signal_4mu.txt 2>> survey.err
python3 $P/survey_hlt_objects.py root://cmsxrootd.fnal.gov/$D24 1000 HLT_IsoMu24_v HLT_Mu50_v > $W/results/survey_control_2024F.txt 2>> survey.err
while read n f; do python3 $P/count_hlt_objects.py $f 300 $n.json; done > count.log 2>&1 <<LIST
d22 $M/R/C/mini/Muon_2022F.root
d23 $M/R/C/mini/Muon0_2023D.root
d24 $M/E/inputs/data_Muon0_2024F_300ev.root
dy24 $M/E/inputs/mc_DYto2Mu0J_2024_300ev.root
s4mu $S4/SIDM_BsTo2DpTo4Mu_MBs-1000_MDp-0p25_ctau-2p0_2024_L000_MINIAODSIM.root
s2mu2e $S4/SIDM_BsTo2DpTo2Mu2E_MBs-1000_MDp-0p25_ctau-2p0_2024_L000_MINIAODSIM.root
LIST
cd $P
python3 compare_trigobj.py $W/old/jobs $W/new/jobs $W/hlt d22 d23 d24 dy24 s4mu s2mu2e > $W/results/compare.txt 2> $W/compare.err
for n in d22 d23 d24 dy24 s4mu s2mu2e; do echo "== $n"; python3 inspect_trigobj.py $W/old/jobs $W/new/jobs $W/hlt $n; done > $W/results/inspect.txt 2>> $W/compare.err
echo "done $(date +%H:%M)" > $W/DONE
