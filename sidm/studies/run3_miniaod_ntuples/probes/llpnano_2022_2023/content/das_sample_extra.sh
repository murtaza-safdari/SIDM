#!/bin/bash
# das_sample.sh for the tags given as arguments only (appends to sample_files.tsv); added after the jniedzie 23BPix
# files of the first choice could not be read (fetch2.log: "No servers are available").
source /cvmfs/cms.cern.ch/cmsset_default.sh
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd "$(dirname "$0")"
for tag in "$@"; do
  ds=$(awk -v t=$tag '$1==t{print $2}' datasets.txt)
  dasgoclient -query="file dataset=$ds instance=prod/phys03" -json > das/${tag}_files.json 2> das/${tag}_err.txt
  dasgoclient -query="site dataset=$ds instance=prod/phys03" > das/${tag}_site.txt 2>> das/${tag}_err.txt
  python3 - "$tag" "$ds" das/${tag}_files.json >> sample_files.tsv <<'PY'
import json, sys
tag, ds, fn = sys.argv[1:4]
rows = sorted({(f["name"], f.get("nevents", 0), f.get("size", 0)) for r in json.load(open(fn)) for f in r.get("file", [])})
good = [r for r in rows if r[1] and r[1] > 0]
lfn, nev, size = good[0] if good else ("NONE", 0, 0)
print("\t".join(map(str, [tag, ds, len(rows), sum(r[1] for r in rows), lfn, nev, size])))
PY
done
