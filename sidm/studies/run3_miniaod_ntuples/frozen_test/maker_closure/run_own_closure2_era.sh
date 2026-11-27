#!/bin/bash
# own_closure2.py on the four 200-event signal files of 2022 to 2023BPix: the maker's production layout at window
# scale 20, made by the job maker with the *_sidmchain kinds, against the evaluator output of the same events.
# usage: run_own_closure2_era.sh TAG [TAG ...]
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
T=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen/g2
A=<PROTO_WORK>
cd $T/tmp || exit 2
for TAG in "$@"; do
  F=$A/condor_r7/out/${TAG}_production_ws20.root
  if [ ! -s "$F" ]; then echo "== $TAG: NO MAKER FILE"; continue; fi
  nice -n 19 python -I own_closure2.py "$TAG" $T/${TAG}_g2.root "$F"; echo "rc=$?"
done
echo "OWN CLOSURE 2 ERA END $(date +%H:%M:%S)"
