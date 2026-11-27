#!/bin/bash
# edmDumpEventContent of the first picked MINIAOD file of each pair; full listing in content/<pair>.txt,
# muon and track collections in content/<pair>_muon_track.txt. Run from /uscms_data/d3/murtazas/miniaod_probe/R/C:
#   bash scripts/content.sh [REDIRECTOR]   (cmsxrootd-site.fnal.gov failed: none of these files is at FNAL)
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd CMSSW_16_0_10/src && eval $(scram runtime -sh) && cd ../..
echo "release $CMSSW_VERSION arch $SCRAM_ARCH"
R=${1:-root://xrootd-cms.infn.it/}
echo "redirector $R"
for p in Muon_2022D Muon_2022F Muon0_2023C Muon0_2023D; do
  f=$(python3 -c "import json; print(json.load(open('das/pick_$p.json'))['pick_mini'][0])")
  echo "== $p $f"
  edmDumpEventContent $R$f > content/$p.txt 2> content/$p.err
  echo "exit $? lines $(wc -l < content/$p.txt)"
  grep -i "muon\|reco::Track\b\|TrackExtra\|TrackingRecHit\|Segment" content/$p.txt > content/${p}_muon_track.txt
done
