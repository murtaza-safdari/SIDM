#!/bin/bash
# Second runner of the diagnostic build (same build and switches as run_diag.sh; that script is not edited while
# it runs). Differences: several lumi ranges separated by commas; it starts a cmsRun only while fewer than two
# cmsRun of this account run on the node; the reserved list names files, so that the long-lifetime development
# file of the ctau 1000 mm sample (86c23577, read in the frozen pass of G) can be run while the reserved file of
# the same sample (MiniAOD 09d9977f, AOD 11fde2db) is refused.
# Job lines on stdin:  TAG KIND ERA COND THREADS INPUT [PROCNAME|-] [LUMIS]
V=/uscms_data/d3/murtazas/miniaod_probe/verify/g5
cd $V || exit 1
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd CMSSW_16_0_10/src && eval $(scram runtime -sh) && cd $V
mkdir -p out cfg
while read TAG KIND ERA_ COND_ THR INPUT PROC LUMIS; do
  [ -z "$TAG" ] && continue
  if [ -z "$ALLOW_RESERVED" ]; then
    case "$TAG$INPUT" in
      *2022F*|*2023D*|*L00[1-9]*|*2024I*|*2024C*|*09d9977f*|*11fde2db*|*812df842*|*17edb9fd*|*02e6a610*|*3c124980*) echo "$TAG refused: reserved sample" >> done.txt; continue;;
      *ctau-1e3mm*86c23577*) ;;
      *ctau-1e3mm*) echo "$TAG refused: ctau 1000 mm file other than the development file" >> done.txt; continue;;
    esac
  fi
  [ "$PROC" = - ] && PROC=
  {
    echo "process.miniAODDSAMuonTable.writeAux = True"
    echo "process.miniAODDSAMuonTable.writeDiagnosticsV2 = True"
    echo "process.miniAODMuonExtendedTable.writeDiagnosticsV2 = True"
    [ -n "$LUMIS" ] && echo "process.source.lumisToProcess = cms.untracked.VLuminosityBlockRange(\"$(echo $LUMIS | sed 's/,/", "/g')\")"
  } > cfg/${TAG}.extra
  case "$INPUT" in
    root://*) PROCNAME=$PROC ERA=$ERA_ COND=$COND_ ./mk_lean_cfg.sh $KIND PLACEHOLDER_INPUT.root out/${TAG}_diag.root cfg/${TAG}_cfg.py cfg/${TAG}.extra < /dev/null || { echo "$TAG driver failed $(date +%H:%M:%S)" >> done.txt; continue; }
              sed -i "s|file:PLACEHOLDER_INPUT.root|$INPUT|" cfg/${TAG}_cfg.py ;;
    *)        PROCNAME=$PROC ERA=$ERA_ COND=$COND_ ./mk_lean_cfg.sh $KIND $INPUT out/${TAG}_diag.root cfg/${TAG}_cfg.py cfg/${TAG}.extra < /dev/null || { echo "$TAG driver failed $(date +%H:%M:%S)" >> done.txt; continue; } ;;
  esac
  sed -i "s/^process.options.numberOfThreads = 1$/process.options.numberOfThreads = ${THR}/" cfg/${TAG}_cfg.py
  grep -q "writeDiagnosticsV2 = True" cfg/${TAG}_cfg.py || { echo "$TAG switch missing" >> done.txt; continue; }
  grep -q "${INPUT##*/}" cfg/${TAG}_cfg.py || { echo "$TAG input not set" >> done.txt; continue; }
  [ -n "$LUMIS" ] && { grep -q "lumisToProcess" cfg/${TAG}_cfg.py || { echo "$TAG lumis not set" >> done.txt; continue; }; }
  while [ "$(pgrep -u $USER -x cmsRun | wc -l)" -ge 2 ]; do sleep 20; done
  nice -n 19 cmsRun cfg/${TAG}_cfg.py > out/${TAG}_diag.cmsrun.log 2>&1 < /dev/null
  echo "$TAG exit $? $(date +%H:%M:%S) $(stat -c %s out/${TAG}_diag.root 2>/dev/null)" >> done.txt
done
echo "LIST 2 END $(date +%H:%M:%S)" >> done.txt
