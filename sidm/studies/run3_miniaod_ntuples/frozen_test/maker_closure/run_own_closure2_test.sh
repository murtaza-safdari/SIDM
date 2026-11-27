#!/bin/bash
# own_closure2.py on the test samples: the maker's production layout at window scale 20 (jobs of the maker
# prototype made after the test) against the evaluator output of the test. usage: run_own_closure2_test.sh TAG [TAG ...]
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
T=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen/g2
A=<PROTO_WORK>
cd $T/tmp || exit 2
for TAG in "$@"; do
  F=$(ls $A/condor_r6/out/${TAG}_production_ws20.root $A/condor_r6/out/${TAG}_[a-z0-9]*_production_ws20.root 2>/dev/null | paste -sd, -)
  if [ -z "$F" ]; then echo "== $TAG: NO MAKER FILE"; continue; fi
  nice -n 19 python -I own_closure2.py "$TAG" $T/${TAG}_g2.root "$F"; echo "rc=$?"
done
echo "OWN CLOSURE 2 TEST END $(date +%H:%M:%S)"
