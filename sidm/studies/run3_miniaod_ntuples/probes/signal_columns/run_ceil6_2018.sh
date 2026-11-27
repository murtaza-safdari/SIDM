#!/bin/bash
# builds the file list (first two files of each sample) and runs ceil6_llpnano.py
cd /uscms_data/d3/murtazas/miniaod_probe/verify/g4
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
B=/store/group/lpcmetx/SIDM/ULSignalSamples/2018_v10
ARGS=()
for ch in 4Mu 2Mu2e; do
  for pt in 150_MDp-0p25_ctau-6p7 150_MDp-1p2_ctau-32p0 150_MDp-5p0_ctau-130p0 500_MDp-0p25_ctau-2p0 500_MDp-1p2_ctau-9p6 500_MDp-5p0_ctau-40p0 1000_MDp-0p25_ctau-1p0 1000_MDp-1p2_ctau-4p8 1000_MDp-5p0_ctau-20p0; do
    d=$B/BsTo2DpTo$ch/CutDecayFalse_SIDM_BsTo2DpTo${ch}_MBs-${pt}_v3/LLPnanoAODv2
    fl=$(xrdfs root://cmseos.fnal.gov ls $d | grep "\.root$" | sort | head -n 2 | sed "s#^#root://cmseos.fnal.gov/#" | paste -sd, -)
    [ -n "$fl" ] && ARGS+=("${ch}_${pt}=$fl") || echo "NO FILES $d"
  done
done
echo "samples: ${#ARGS[@]}"
python -I ceil6_llpnano.py ceil6_2018_signal.json "${ARGS[@]}"
