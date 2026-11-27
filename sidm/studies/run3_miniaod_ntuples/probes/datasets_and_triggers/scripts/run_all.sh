#!/bin/bash
# Reruns the whole inventory on cmslpc. Usage: bash run_all.sh [sections]
# Needs a valid grid proxy at $X509_USER_PROXY (read-only DAS and xrootd access).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=${WORK:-/uscms_data/d3/murtazas/miniaod_probe/L}
OUT=${OUT:-$WORK/out}
SECTIONS=${1:-data,mc,exonano,llpnano,prov,sitectl}
export X509_USER_PROXY=${X509_USER_PROXY:-/uscms_data/d3/murtazas/x509_proxy.pem}
source /cvmfs/cms.cern.ch/cmsset_default.sh
mkdir -p "$OUT"
python3 "$HERE/inventory.py" --out "$OUT" --sections "$SECTIONS" --workers 8
python3 "$HERE/llpnano_coverage.py" --out "$OUT" > "$OUT/llpnano_coverage.txt"
# EXONanoAOD in prod/global in any DBS status (VALID, PRODUCTION, INVALID, ...), and a control
# showing that status=* does widen a dataset query
for t in NANOAOD NANOAODSIM; do
  dasgoclient -query="dataset dataset=/*/*EXONano*/$t status=*" > "$OUT/exonano_anystatus_$t.txt"
done
for p in "/DoubleMuon/Run2018*/MINIAOD" "/Muon/Run2022*/MINIAOD"; do
  echo "$p valid=$(dasgoclient -query="dataset dataset=$p" | wc -l) anystatus=$(dasgoclient -query="dataset dataset=$p status=*" | wc -l)"
done > "$OUT/exonano_anystatus_control.txt"
bash "$HERE/run_hlt.sh"
