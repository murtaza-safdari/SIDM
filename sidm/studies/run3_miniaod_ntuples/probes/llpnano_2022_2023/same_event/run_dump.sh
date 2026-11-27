#!/bin/bash
# FWLite dump of the local MINIAOD pick of one pair; from /uscms_data/d3/murtazas/miniaod_probe/R/C:
#   bash scripts/run_dump.sh <pair>     -> dumps/<pair>.npz, logs/dump_<pair>.log
p=$1
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1
cd CMSSW_16_0_10/src && eval $(scram runtime -sh) && cd ../..
mkdir -p dumps
python3 -c "import json; json.dump(json.load(open('das/pick_$p.json'))['pick_lumis'], open('dumps/lumis_$p.json', 'w'))"
date
echo "release $CMSSW_VERSION arch $SCRAM_ARCH"
/usr/bin/time -v nice -n 10 python3 scripts/mini_dump_rc.py dumps/$p.npz dumps/lumis_$p.json mini/$p.root > logs/dump_$p.log 2>&1
echo "exit $?"
date
