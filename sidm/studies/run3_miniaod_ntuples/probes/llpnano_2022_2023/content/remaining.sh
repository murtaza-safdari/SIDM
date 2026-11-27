#!/bin/bash
# Remaining R-B runs on cmslpc (from /uscms_data/d3/murtazas/miniaod_probe/R/B). Three sequential lanes, each niced.
# Usage: ./remaining.sh procs|tables|objects    (one lane per invocation, run in the background)
set -u
cd /uscms_data/d3/murtazas/miniaod_probe/R/B
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
PY=/uscms_data/d3/murtazas/SIDM/sidm_venv/bin/python
F=files
DATA="d22C=$F/d22C.root d22D=$F/d22D.root d22E=$F/d22E.root d22F=$F/d22F.root d22G=$F/d22G.root d23C0=$F/d23C0.root d23C1=$F/d23C1.root d23D0=$F/d23D0.root"
SIM="q22=$F/q22.root q22EE=$F/q22EE.root q23=$F/q23.root t22=$F/t22.root t22EE=$F/t22EE.root t23=$F/t23.root t23BPj=$F/t23BPj.root"
REF="ref2018=$F/ref2018.root exosig=$F/exosig.root"
case "$1" in
procs)
  # simulation only (the script refuses data); patched package copy; corrections off (no Run 3 entries)
  for spec in "q22EE QCD_PT-120to170_MuEnrichedPt5_13p6TeV 2022EE" "t22 TTto2L2Nu_13p6TeV 2022" \
              "t22EE TTto2L2Nu_13p6TeV 2022EE" "t23BPj TTto2L2Nu_13p6TeV 2023BPix"; do
    set -- $spec
    date
    PYTHONPATH=$PWD/pkg_patched nice -n 10 timeout 3000 $PY run_proc_rb.py --sample "$2" --year "$3" \
      --channels base,4mu,2mu2e --hist-collections muon_base --corrections none --out proc/full_$1 $F/$1.root \
      > proc/full_$1.log 2>&1
    echo "$1 exit $?"
  done
  date ;;
tables)
  date
  nice -n 10 $PY -I branches.py branches_all.json $DATA $SIM $REF > branches_all.log 2>&1; echo "branches exit $?"
  nice -n 10 $PY -I branch_tables.py branches_all.json tables > tables.log 2>&1; echo "tables exit $?"
  nice -n 10 $PY -I skim_check.py skim_d22F.json d22F=$F/d22F.root=/Muon/Run2022F-PromptReco-v1/AOD > skim_d22F.log 2>&1
  echo "skim exit $?"; date ;;
objects)
  date
  PYTHONPATH=$PWD/pkg_patched nice -n 10 timeout 3000 $PY data_objects.py proc/columns_union.json ref=$F/q22.root \
    objects_all.json $DATA $SIM ref2018=$F/ref2018.root > objects_all.log 2>&1; echo "objects exit $?"
  nice -n 10 timeout 3000 $PY -I xclean_cols.py xclean_all.json $DATA $SIM $REF > xclean_all.log 2>&1
  echo "xclean exit $?"; date ;;
esac
