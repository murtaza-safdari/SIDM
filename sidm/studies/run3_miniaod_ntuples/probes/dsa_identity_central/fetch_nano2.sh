source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /uscms_data/d3/murtazas/miniaod_probe/C2/CMSSW_16_0_10/src && eval $(scram runtime -sh) 2>/dev/null
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd /uscms_data/d3/murtazas/miniaod_probe/C2/data
xrdcp -f --retry 3 root://cms-xrd-global.cern.ch//store/mc/RunIII2024Summer24NanoAODv15/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e3mm-MALP-7_TuneCP5_13p6TeV_madgraph-pythia8/NANOAODSIM/EXONanoV15_150X_mcRun3_2024_realistic_v2-v1/2520000/1526d8aa-56cd-4776-bfae-03eae1a6049d.root nano_ctau-1e3mm-MALP-7_1526d8aa.root && echo FETCHED
