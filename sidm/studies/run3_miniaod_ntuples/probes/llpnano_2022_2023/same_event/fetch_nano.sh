#!/bin/bash
# Copy the picked private LLPNanoAOD files to nano/<pair>__<crabtask>_<file>.root and list them; files already present
# are skipped. From /uscms_data/d3/murtazas/miniaod_probe/R/C:  bash scripts/fetch_nano.sh [REDIRECTOR]
# (default root://cms-xrd-global.cern.ch/; the 2022D and 2022F files came through it, the rest through
# root://cmsxrootd.fnal.gov/ after a cms-xrd-global copy hung for 12 minutes on 2026-11-24)
R=${1:-root://cms-xrd-global.cern.ch/}
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
mkdir -p nano
for p in Muon_2022D Muon_2022F Muon0_2023C Muon0_2023D; do
  for f in $(python3 -c "import json; print(' '.join(json.load(open('das/pick_$p.json'))['pick_private']))"); do
    t=$(echo $f | awk -F/ '{print $(NF-2)"_"$NF}')
    [ -s nano/${p}__$t ] && { echo "$p $f nano/${p}__$t $(stat -c %s nano/${p}__$t) (present)"; continue; }
    timeout 900 xrdcp -s -f $R$f nano/${p}__$t && echo "$p $f nano/${p}__$t $(stat -c %s nano/${p}__$t) via $R" \
      || echo "$p $f FAILED via $R"
  done
done
