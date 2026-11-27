#!/bin/bash
# For each dataset in datasets.txt: the smallest file with >= 2000 events, preferring files hosted at
# a US disk site (T1_US_FNAL_Disk, then T2_US_*), else any disk site. Output: files_selected.txt
# (era tag dataset lfn size nevents nfiles_in_dataset site). Run in /uscms_data/d3/murtazas/miniaod_probe/AB.
source /cvmfs/cms.cern.ch/cmsset_default.sh
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd /uscms_data/d3/murtazas/miniaod_probe/AB
OUT=${OUT:-files_selected.txt}; : > $OUT
while read era tag ds; do
  [ -s das_files_${era}_${tag}.json ] && grep -q "$(basename $(dirname $(dirname $ds)))" das_files_${era}_${tag}.json || dasgoclient -query="file dataset=$ds" -json > das_files_${era}_${tag}.json
  sites=$(dasgoclient -query="site dataset=$ds" | grep -v Tape)
  pick=""
  for s in $(echo "$sites" | grep T1_US_FNAL_Disk) $(echo "$sites" | grep T2_US_) $(echo "$sites" | grep -v -E "T1_US_FNAL_Disk|T2_US_"); do
    dasgoclient -query="file dataset=$ds site=$s" > atsite.txt 2>/dev/null
    pick=$(python3 - "$era" "$tag" "$ds" das_files_${era}_${tag}.json atsite.txt "$s" <<'PY'
import json, sys
era, tag, ds, fn, at, site = sys.argv[1:7]
here = set(l.strip() for l in open(at) if l.strip())
files = {}
for r in json.load(open(fn)):
    for f in r.get("file", []):
        if f.get("name") and f.get("size") and f.get("nevents"):
            files[f["name"]] = (int(f["size"]), int(f["nevents"]))
c = sorted((s, e, n) for n, (s, e) in files.items() if e >= 2000 and n in here)
if c:
    s, e, n = c[0]; print(era, tag, ds, n, s, e, len(files), site)
PY
)
    [ -n "$pick" ] && break
  done
  echo "$pick" >> $OUT
done < ${DSLIST:-datasets.txt}
cat $OUT
