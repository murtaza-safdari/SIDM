#!/bin/bash
# Second try for the background MC input: a TTto2L2Nu 2024 file that DAS places on T1_US_FNAL_Disk (the first
# candidate, c99745b4..., is listed at T1_US_FNAL_Tape, CSCS, Lisbon, Purdue only and the FNAL site redirector
# answered [3011] No servers are available).
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh > /dev/null
cd /uscms_data/d3/murtazas/miniaod_probe/G5/inputs
TT_DS=/TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2_ext1-v2/MINIAODSIM
dasgoclient -query="file dataset=$TT_DS site=T1_US_FNAL_Disk" | head -3 > tt_fnal_disk_candidates.txt
LFN=$(head -1 tt_fnal_disk_candidates.txt)
echo "site file=$LFN: $(dasgoclient -query="site file=$LFN" | tr '\n' ' ')" >> read_rates.txt
t0=$(date +%s.%N); xrdcp -s -f root://cmsxrootd-site.fnal.gov/$LFN mc_TTto2L2Nu_2024.root; rc=$?; t1=$(date +%s.%N)
b=$(stat -c %s mc_TTto2L2Nu_2024.root)
echo "mc_TTto2L2Nu_2024.root rc=$rc bytes=$b seconds=$(echo "$t1 - $t0" | bc) MBps=$(echo "scale=1; $b/1000000/($t1 - $t0)" | bc) node=$(hostname) url=root://cmsxrootd-site.fnal.gov/$LFN $(date) load=[$(cut -d' ' -f1-3 /proc/loadavg)]" >> read_rates.txt
