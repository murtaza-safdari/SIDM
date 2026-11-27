#!/bin/bash
# Part B: run probe_muons.py on the first 2000 events of every selected file (3 in parallel); a file not
# copied to files/ is read over xrootd. Outputs probe/<era>_<tag>.json, _examples.txt, .log
source /cvmfs/cms.cern.ch/cmsset_default.sh
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd /uscms_data/d3/murtazas/miniaod_probe/AB/CMSSW_15_0_22/src && eval $(scram runtime -sh) && cd ../..
mkdir -p probe
ONLY=${ONLY:-.}
awk -v only="$ONLY" '$0 ~ only {f="files/"$1"_"$2".root"; if ((getline line < f) < 0) f="root://cmsxrootd.fnal.gov/"$4; close("files/"$1"_"$2".root"); print $1"_"$2, f}' files_selected.txt |
  xargs -P 3 -L 1 sh -c 'python3 probe_muons.py "$1" probe/"$0" --nevents 2000 --examples 6 > probe/"$0".log 2>&1'
echo PROBE_ALL_DONE
