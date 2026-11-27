#!/bin/bash
# For each dataset in datasets.txt: dataset summary and the file list (LFN, events, size) from DAS prod/phys03.
# Picks the first file (sorted by LFN) with nevents > 0 as the sample. Output: das/<tag>_files.json, sample_files.tsv
source /cvmfs/cms.cern.ch/cmsset_default.sh
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd "$(dirname "$0")"
mkdir -p das
: > sample_files.tsv
grep -v '^#' datasets.txt | while read tag ds; do
  dasgoclient -query="file dataset=$ds instance=prod/phys03" -json > das/${tag}_files.json 2> das/${tag}_err.txt
  dasgoclient -query="dataset dataset=$ds instance=prod/phys03" -json > das/${tag}_dataset.json 2>> das/${tag}_err.txt
  python3 - "$tag" "$ds" das/${tag}_files.json >> sample_files.tsv <<'PY'
import json, sys
tag, ds, fn = sys.argv[1:4]
rows = []
for r in json.load(open(fn)):
    for f in r.get("file", []):
        rows.append((f["name"], f.get("nevents", 0), f.get("size", 0)))
rows = sorted(set(rows))
good = [r for r in rows if r[1] and r[1] > 0]
tot = sum(r[1] for r in rows)
if good:
    # choose the median-sized-by-name file: first in LFN order
    lfn, nev, size = good[0]
    print("\t".join(map(str, [tag, ds, len(rows), tot, lfn, nev, size])))
else:
    print("\t".join(map(str, [tag, ds, len(rows), tot, "NONE", 0, 0])))
PY
done
