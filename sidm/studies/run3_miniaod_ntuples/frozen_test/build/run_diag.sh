#!/bin/bash
# Diagnostic build (maker commit d8734740, built independently in verify/g5): lean configuration with the auxiliary
# segment table and the diagnostic columns for a successor of G (writeAux, writeDiagnosticsV2). The frozen columns
# are unchanged by the switch (checked with cols_same.py against the frozen build's files of the same input).
# Reads a list of jobs from stdin, one per line:  TAG KIND ERA COND THREADS INPUT [PROCNAME] [LUMIS]
#   KIND = mc | data ; INPUT = local path or root:// URL ; LUMIS = e.g. 380624:616-380624:617
# One cmsRun at a time. Only development samples (already read with frozen G) may be listed; the script refuses the
# reserved names unless ALLOW_RESERVED is set (used only after the successor is frozen).
V=/uscms_data/d3/murtazas/miniaod_probe/verify/g5
cd $V || exit 1
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd CMSSW_16_0_10/src && eval $(scram runtime -sh) && cd $V
mkdir -p out cfg
while read TAG KIND ERA_ COND_ THR INPUT PROC LUMIS; do
  [ -z "$TAG" ] && continue
  if [ -z "$ALLOW_RESERVED" ]; then
    case "$TAG$INPUT" in *2022F*|*2023D*|*L00[1-9]*|*2024I*|*2024C*|*ctau-1e3mm*) echo "$TAG refused: reserved sample" >> done.txt; continue;; esac
  fi
  [ "$PROC" = - ] && PROC=
  {
    echo "process.miniAODDSAMuonTable.writeAux = True"
    echo "process.miniAODDSAMuonTable.writeDiagnosticsV2 = True"
    echo "process.miniAODMuonExtendedTable.writeDiagnosticsV2 = True"
    [ -n "$LUMIS" ] && echo "process.source.lumisToProcess = cms.untracked.VLuminosityBlockRange(\"$LUMIS\")"
  } > cfg/${TAG}.extra
  case "$INPUT" in
    root://*) PROCNAME=$PROC ERA=$ERA_ COND=$COND_ ./mk_lean_cfg.sh $KIND PLACEHOLDER_INPUT.root out/${TAG}_diag.root cfg/${TAG}_cfg.py cfg/${TAG}.extra || { echo "$TAG driver failed $(date +%H:%M:%S)" >> done.txt; continue; }
              sed -i "s|file:PLACEHOLDER_INPUT.root|$INPUT|" cfg/${TAG}_cfg.py ;;
    *)        PROCNAME=$PROC ERA=$ERA_ COND=$COND_ ./mk_lean_cfg.sh $KIND $INPUT out/${TAG}_diag.root cfg/${TAG}_cfg.py cfg/${TAG}.extra || { echo "$TAG driver failed $(date +%H:%M:%S)" >> done.txt; continue; } ;;
  esac
  sed -i "s/^process.options.numberOfThreads = 1$/process.options.numberOfThreads = ${THR}/" cfg/${TAG}_cfg.py
  grep -q "writeDiagnosticsV2 = True" cfg/${TAG}_cfg.py || { echo "$TAG switch missing" >> done.txt; continue; }
  grep -q "${INPUT##*/}" cfg/${TAG}_cfg.py || { echo "$TAG input not set" >> done.txt; continue; }
  nice -n 19 cmsRun cfg/${TAG}_cfg.py > out/${TAG}_diag.cmsrun.log 2>&1
  echo "$TAG exit $? $(date +%H:%M:%S) $(stat -c %s out/${TAG}_diag.root 2>/dev/null)" >> done.txt
done
echo "LIST END $(date +%H:%M:%S)" >> done.txt
