#!/bin/bash
# DAS lookups for the G5 inputs and the read side. Output: G5/das/*.txt
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh > /dev/null
D=/uscms_data/d3/murtazas/miniaod_probe/G5/das; mkdir -p $D; cd $D
date > das_date.txt
# 1) site of every 2024 Muon0/Muon1 MINIv6NANOv15 MINIAOD dataset
dasgoclient -query="dataset=/Muon*/Run2024*-MINIv6NANOv15*/MINIAOD" > muon2024_miniaod_datasets.txt
: > muon2024_miniaod_sites.txt
for ds in $(cat muon2024_miniaod_datasets.txt); do
  echo "## $ds" >> muon2024_miniaod_sites.txt
  dasgoclient -query="site dataset=$ds" -json | python3 -c '
import json,sys
for r in json.load(sys.stdin):
    for s in r.get("site",[]):
        print(s.get("name"), s.get("kind",""), s.get("replica_fraction",""), s.get("block_completion",""), s.get("dataset_fraction",""))' >> muon2024_miniaod_sites.txt
done
# 2) background MC file candidates (2024), with event counts
for ds in /TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v3/MINIAODSIM \
          /DYto2Mu-4Jets_Bin-MLL-50_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v3/MINIAODSIM ; do
  n=$(echo $ds | cut -d/ -f2 | cut -c1-20)
  dasgoclient -query="site dataset=$ds" > mc_site_$n.txt
  dasgoclient -query="file dataset=$ds | grep file.name, file.nevents, file.size" | head -5 > mc_files_$n.txt
done
# 3) signal test MiniAOD on LPC EOS
eos root://cmseos.fnal.gov ls -l /store/group/lpcmetx/SIDM/run3_samplegen/outputs_v2/test/2024/ > signal_test_2024_ls.txt 2>&1
