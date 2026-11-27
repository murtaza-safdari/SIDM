#!/bin/bash
# Copy the selected files (files_selected.txt) to files/<era>_<tag>.root through xrootd (FNAL redirector,
# then the global one), with a 15-minute limit per attempt. Files already present with the DAS size are kept.
source /cvmfs/cms.cern.ch/cmsset_default.sh
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd /uscms_data/d3/murtazas/miniaod_probe/AB
mkdir -p files
while read era tag ds lfn size nev nfiles site; do
  out=files/${era}_${tag}.root
  [ -s $out ] && [ $(stat -c %s $out) = $size ] && { echo "have $out"; continue; }
  for redir in root://cmsxrootd.fnal.gov/ root://cms-xrd-global.cern.ch/; do
    timeout 900 xrdcp -f -s ${redir}${lfn} $out && break
  done
  echo "$out $(stat -c %s $out 2>/dev/null) expected $size (site $site)"
done < files_selected.txt
echo FETCH_DONE
