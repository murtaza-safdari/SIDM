#!/bin/bash
# Run pick_cfg.py for one pair (nice'd); from /uscms_data/d3/murtazas/miniaod_probe/R/C:
#   bash scripts/run_pick.sh <pair> [REDIRECTOR]
# Default redirector root://cmsxrootd.fnal.gov/ (used for 2022D and 2023C); 2022F and 2023D were rerun with
# root://xrootd-cms.infn.it/ after the first attempt hung 17 minutes on file opens through cms-xrd-global.
p=$1
R=${2:-root://cmsxrootd.fnal.gov/}
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd CMSSW_16_0_10/src && eval $(scram runtime -sh) && cd ../..
mkdir -p mini
date
echo "redirector $R"
/usr/bin/time -v nice -n 10 cmsRun scripts/pick_cfg.py pairjson=das/pick_$p.json out=mini/$p.root redirector=$R > logs/pick_$p.log 2>&1
echo "exit $?"
date
