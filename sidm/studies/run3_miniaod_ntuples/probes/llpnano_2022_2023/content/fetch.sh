#!/bin/bash
# Copy the sampled files (sample_files.tsv) plus the 2018 reference and one EXONanoAOD signal file into files/.
# Private /store/user files through the global redirector, LPC EOS files through cmseos. Three copies at a time.
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null
cd "$(dirname "$0")"; mkdir -p files
{
awk -F'\t' '{print $1, "root://cms-xrd-global.cern.ch/" $5}' sample_files.tsv
echo "ref2018 root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/Data/2018data/NanoAOD/DoubleMuon/LLPnanoAODv1_Run2018C-15Feb2022_UL2018-v1/251125_125646/0000/output_300.root"
echo "exosig root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/run3_samplegen/outputs_v2/2022/SIDM_BsTo2DpTo4Mu_MBs-500_MDp-1p2_ctau-9p6/SIDM_BsTo2DpTo4Mu_MBs-500_MDp-1p2_ctau-9p6_2022_j000.root"
} > fetch_list.txt
xargs -P 3 -L 1 bash -c 'nice -n 10 xrdcp -s -f "$1" files/$0.root && echo "OK $0 $(stat -c %s files/$0.root)" || echo "FAIL $0"' < fetch_list.txt
