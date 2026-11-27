#!/bin/bash
# Second fetch pass for the files fetch.sh did not bring within ~35 min (the first pass was stopped by hand).
# Per tag: each of the first 3 LFNs of the DAS list (das/<tag>_files.json, LFN order) through the FNAL then the
# global redirector, 300 s per attempt. The 2018 reference and the EXONanoAOD signal file from cmseos.
# Log: fetch2.log ("OK tag lfn size" / "FAIL tag").
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null
cd "$(dirname "$0")"
grep -E "^(ref2018|exosig) " fetch_list.txt | while read tag url; do
  [ -s files/$tag.root ] || { timeout 600 xrdcp -s -f "$url" files/$tag.root && echo "OK $tag $url $(stat -c %s files/$tag.root)" || echo "FAIL $tag $url"; }
done
for tag in "$@"; do
  [ -s files/$tag.root ] && { echo "HAVE $tag"; continue; }
  got=0
  for lfn in $(python3 -c "import json,sys; print('\n'.join(sorted({f['name'] for r in json.load(open('das/$tag'+'_files.json')) for f in r.get('file',[]) if f.get('nevents',0)>0})[:3]))"); do
    for rd in cmsxrootd.fnal.gov cms-xrd-global.cern.ch; do
      if timeout 300 nice -n 10 xrdcp -s -f root://$rd/$lfn files/$tag.root; then
        echo "OK $tag $lfn via $rd $(stat -c %s files/$tag.root)"; got=1; break 2
      else
        rm -f files/$tag.root; echo "try-failed $tag $lfn via $rd"
      fi
    done
  done
  [ $got = 1 ] || echo "FAIL $tag"
done
