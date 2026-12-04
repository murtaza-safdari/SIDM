#!/bin/bash
# das_inventory.sh [OUTDIR]
# Every central EXONanoAOD dataset in DAS (prod/global), any status, with per-dataset status, release, files,
# events, creation date and the first two LFNs in `file dataset=` order (the first is the file read; the second
# is the fallback). Writes OUTDIR/das/{queries.txt,datasets.txt,inventory.csv}.
# Needs a VOMS proxy in X509_USER_PROXY and the cms environment (dasgoclient).
OUTDIR=${1:-${OUT:-/uscms_data/d3/murtazas/miniaod_probe/probe_outputs/exonano_nsegments}}
D=$OUTDIR/das; mkdir -p $D
source /cvmfs/cms.cern.ch/cmsset_default.sh
DBS=https://cmsweb.cern.ch:8443/dbs/prod/global/DBSReader
X=$X509_USER_PROXY; CURL="curl -sf --cert $X --key $X --capath /etc/grid-security/certificates"
# The patterns of the inventory. dasgoclient answers "no APIs found" to `dataset=<pattern> status=*` and needs the
# explicit selector: `dataset dataset=<pattern> status=*` (same DBS call, dataset_access_type=*).
PATTERNS="/*/*EXONano*/NANOAODSIM /*/*EXONano*/NANOAOD /TTALPto2Mu*/RunIII2024Summer24NanoAODv15-pilot*/NANOAODSIM"
NOW=$(date -u +%Y-%m-%dT%H:%MZ)
{ echo "# DAS queries, run $NOW, dasgoclient $(dasgoclient -version 2>&1 | head -1)"
  for p in $PATTERNS; do
    q="dataset dataset=$p status=*"; r=$(dasgoclient -query="$q"); rc=$?
    echo; echo "## $q   (exit $rc, $(echo -n "$r" | grep -c .) datasets)"; echo "$r"
  done; } > $D/queries.txt
grep '^/' $D/queries.txt | sort -u > $D/datasets.txt
echo "dataset,status,release,files,events,created_utc,file1,file2" > $D/inventory.csv
while read ds; do
  st=$($CURL "$DBS/datasets?dataset=$ds&dataset_access_type=*&detail=1" | python3 -c '
import json,sys,datetime; d=json.load(sys.stdin)[0]
print(d["dataset_access_type"], datetime.datetime.utcfromtimestamp(d["creation_date"]).strftime("%Y-%m-%d"))')
  rel=$(dasgoclient -query="release dataset=$ds" | paste -sd'|')
  sm=$(dasgoclient -query="summary dataset=$ds" | python3 -c 'import json,sys; d=json.load(sys.stdin)[0]; print(d["nfiles"], d["nevents"])')
  ff=$(dasgoclient -query="file dataset=$ds" | head -2 | paste -sd' ')
  # a failed query leaves its field empty and would shift the later ones
  [ -n "$st" ] && [ -n "$rel" ] && [ -n "$sm" ] && [ -n "$ff" ] || { echo "a DBS or DAS query failed for $ds" >&2; exit 1; }
  set -- $st $sm $ff
  echo "$ds,$1,$rel,$3,$4,$2,$5,${6:-}" >> $D/inventory.csv
done < $D/datasets.txt
echo "$(($(wc -l < $D/inventory.csv) - 1)) datasets -> $D/inventory.csv"
