#!/bin/bash
# DAS view of the replica sites and summary of each private dataset (role private in datasets.txt).
# Usage: das_sites.sh datasets.txt > out/das_sites.txt
export X509_USER_PROXY=${X509_USER_PROXY:-/uscms_data/d3/murtazas/x509_proxy.pem}
source /cvmfs/cms.cern.ch/cmsset_default.sh
grep -v '^#' "$1" | awk '$3=="private"{print $2}' | while read d; do
  echo "== $d"
  echo "-- site"; dasgoclient -query="site dataset=$d instance=prod/phys03"
  echo "-- summary"; dasgoclient -query="summary dataset=$d instance=prod/phys03"
done
