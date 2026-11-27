#!/bin/bash
# HLT path -> primary dataset map: one process per dataset in parallel, then merge and summarise.
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=${WORK:-/uscms_data/d3/murtazas/miniaod_probe/L}
OUT=${OUT:-$WORK/out}
export X509_USER_PROXY=${X509_USER_PROXY:-/uscms_data/d3/murtazas/x509_proxy.pem}
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$WORK/CMSSW_15_0_15_patch4/src" && eval "$(scram runtime -sh)"
N=$(python3 -c "import sys; sys.path.insert(0,'$HERE'); import hlt_pd_map as h; print(len(h.DATASETS))")
for i in $(seq 0 $((N-1))); do
  python3 "$HERE/hlt_pd_map.py" --out "$OUT" --nevents 20 --only $i > "$OUT/hlt_part_$i.log" 2>&1 &
done
wait
python3 "$HERE/hlt_pd_map.py" --out "$OUT" --merge
python3 "$HERE/summarize.py" --out "$OUT" > /dev/null
