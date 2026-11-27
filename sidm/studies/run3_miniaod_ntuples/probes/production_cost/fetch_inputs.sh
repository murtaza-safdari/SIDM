#!/bin/bash
# Copy the G5 input files to local disk, timing each whole-file read through the FNAL redirector.
# Output: G5/inputs/*.root, G5/inputs/read_rates.txt (one line per file: name, bytes, seconds, MB/s, node, uptime)
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh > /dev/null
G5=/uscms_data/d3/murtazas/miniaod_probe/G5; mkdir -p $G5/inputs; cd $G5/inputs
TT_DS=/TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2_ext1-v2/MINIAODSIM
dasgoclient -query="file dataset=$TT_DS | grep file.name, file.nevents, file.size" | head -3 > tt_candidates.txt
TT_LFN=$(head -1 tt_candidates.txt | awk '{print $1}')
copy() {  # name url
  local t0=$(date +%s.%N)
  xrdcp -s -f "$2" "$1" ; local rc=$?
  local t1=$(date +%s.%N)
  local b=$(stat -c %s "$1")
  echo "$1 rc=$rc bytes=$b seconds=$(echo "$t1 - $t0" | bc) MBps=$(echo "scale=1; $b/1000000/($t1 - $t0)" | bc) node=$(hostname) url=$2 $(date) load=[$(cut -d' ' -f1-3 /proc/loadavg)]" >> read_rates.txt
}
copy data_Muon0_2024F_202d742f.root root://cmsxrootd-site.fnal.gov//store/data/Run2024F/Muon0/MINIAOD/MINIv6NANOv15-v1/2530002/202d742f-0058-4cd8-b2a6-ddf446cba90a.root
copy mc_TTto2L2Nu_2024.root root://cmsxrootd-site.fnal.gov/$TT_LFN
echo "TT file: $TT_LFN" >> read_rates.txt
copy sig_4Mu_200_1p2_4p8_2024_t000_MINIAODSIM.root root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/run3_samplegen/outputs_v2/test/2024/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000_MINIAODSIM.root
