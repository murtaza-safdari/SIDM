#!/bin/bash
# succ_study.py on development samples: the reference of each sample and its file of the diagnostic build (verify/g5).
# usage: run_succ.sh TAG [TAG ...]   (results in g_frozen/succ/succ_<TAG>.{txt,json})
F=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen
G=/uscms_data/d3/murtazas/miniaod_probe/verify/g4
V=/uscms_data/d3/murtazas/miniaod_probe/verify/g5
A=<PROTO_WORK>
RC=/uscms_data/d3/murtazas/miniaod_probe/R/C/nano
MA="--ref-dsa-table DSAMuonMA --ref-prefix ref_ --ref-mu-table MuonMA"
S4=$G/in/s4l/SIDM_BsTo2Dp
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
mkdir -p $F/succ && cd $F/succ || exit 1
for T in "$@"; do
  case $T in
    S1) REF="--ref $A/s1f/aod_nano.root $MA" ;;
    P1) REF="--ref ${S4}To4Mu_MBs-1000_MDp-0p25_ctau-2p0_2024_L000.root --ref-nseg-ceil6" ;;
    P2) REF="--ref ${S4}To4Mu_MBs-1000_MDp-1p2_ctau-0p96_2024_L000.root --ref-nseg-ceil6" ;;
    PA) REF="--ref ${S4}To4Mu_MBs-1000_MDp-0p25_ctau-0p2_2024_L000.root --ref-nseg-ceil6" ;;
    PB) REF="--ref ${S4}To2Mu2E_MBs-1000_MDp-0p25_ctau-0p2_2024_L000.root --ref-nseg-ceil6" ;;
    PC) REF="--ref ${S4}To2Mu2E_MBs-1000_MDp-0p25_ctau-2p0_2024_L000.root --ref-nseg-ceil6" ;;
    PD) REF="--ref ${S4}To4Mu_MBs-500_MDp-0p25_ctau-4p0_2024_L000.root --ref-nseg-ceil6" ;;
    era_2024) REF="--ref $G/in/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000.root --ref-nseg-ceil6" ;;
    era_*) REF="--ref $G/in/era/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8_${T#era_}_t000.root --ref-nseg-ceil6" ;;
    s2a|s2b) REF="--ref $A/condor/out/${T}_aod_1.root $A/condor/out/${T}_aod_2.root $MA" ;;
    Muon0_2024D) REF="--ref $(ls $A/condor/out/s3_aod_1.root $A/condor/out/s3_aod_2.root 2>/dev/null | tr '\n' ' ') $MA" ;;
    Muon_2022D) REF="--ref $RC/Muon_2022D__250113_152938_output_51.root" ;;
    Muon0_2023C) REF="--ref $RC/Muon0_2023C__250207_104351_output_163.root $RC/Muon0_2023C__250207_104351_output_207.root" ;;
    *) echo "$T unknown" >> done.txt; continue ;;
  esac
  [ -s $V/out/${T}_diag.root ] || { echo "$T no diag file" >> done.txt; continue; }
  nice -n 19 python -I ../succ_study.py $T $REF --diag $V/out/${T}_diag.root > succ_$T.txt 2> succ_$T.err
  echo "$T succ_study exit $? $(date +%H:%M:%S) | $REF" >> done.txt
done
