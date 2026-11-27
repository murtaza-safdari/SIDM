#!/bin/bash
# Part A inventory. For each selected file (files_selected.txt): full edmDumpEventContent and edmProvDump
# into content/, then inventory_table.py builds the product table and the provenance summary.
# Usage: bash inventory.sh   (run in /uscms_data/d3/murtazas/miniaod_probe/AB)
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /uscms_data/d3/murtazas/miniaod_probe/AB/CMSSW_15_0_22/src && eval $(scram runtime -sh) && cd ../..
mkdir -p content
while read era tag ds lfn size nev nfiles site; do
  f=files/${era}_${tag}.root
  [ -s $f ] || f=root://cmsxrootd.fnal.gov/${lfn}
  export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
  edmDumpEventContent $f > content/${era}_${tag}.content.txt 2>&1
  edmProvDump $f > content/${era}_${tag}.prov.txt 2>&1
  echo "$era $tag $(wc -l < content/${era}_${tag}.content.txt) products"
done < files_selected.txt
python3 inventory_table.py
