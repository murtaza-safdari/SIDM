#!/bin/bash
# Recorded luminosity of the golden JSON per year with the physics normtag: per run (total_<year>.csv), per
# lumisection (byls_<year>.csv) and per HLT path after HLT and L1 prescales (path_<year>_<path>.csv). For comparison,
# per lumisection without a normtag (byls_<year>_online.csv) and with normtag_BRIL.json (byls_<year>_bril.csv).
# Run on lxplus; writes into the directory of this script.
D=$(cd "$(dirname "$0")" && pwd)
IMG=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/cms-cloud/brilws-docker:latest
N=/cvmfs/cms-bril.cern.ch/cms-lumi-pog/Normtags
C=/eos/user/c/cmsdqm/www/CAF/certification
bc() { singularity -s exec --env PYTHONPATH=/home/bril/.local/lib/python3.10/site-packages -B /cvmfs,/eos,/afs,/tmp $IMG brilcalc "$@"; }
one_year() {
  y=$1; j=$2
  cp "$j" "$D/golden_$y.json"
  bc lumi --normtag $N/normtag_PHYSICS.json -u /pb -i "$D/golden_$y.json" -o "$D/total_$y.csv" > "$D/total_$y.log" 2>&1
  bc lumi --normtag $N/normtag_PHYSICS.json -u /pb -i "$D/golden_$y.json" --byls -o "$D/byls_$y.csv" > "$D/byls_$y.log" 2>&1
  bc lumi -u /pb -i "$D/golden_$y.json" --byls -o "$D/byls_${y}_online.csv" > "$D/byls_${y}_online.log" 2>&1
  bc lumi --normtag $N/normtag_BRIL.json -u /pb -i "$D/golden_$y.json" --byls -o "$D/byls_${y}_bril.csv" > "$D/byls_${y}_bril.log" 2>&1
  for p in DoubleL2Mu23NoVtx_2Cha DoubleL2Mu23NoVtx_2Cha_CosmicSeed DoubleL2Mu25NoVtx_2Cha_Eta2p4 DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4; do
    bc lumi --normtag $N/normtag_PHYSICS.json -u /pb -i "$D/golden_$y.json" --hltpath "HLT_${p}_v*" -o "$D/path_${y}_${p}.csv" > "$D/path_${y}_${p}.log" 2>&1
  done
}
one_year 2022 $C/Collisions22/Cert_Collisions2022_355100_362760_Golden.json &
one_year 2023 $C/Collisions23/Cert_Collisions2023_366442_370790_Golden.json &
one_year 2024 $C/Collisions24/Cert_Collisions2024_378981_386951_Golden.json &
wait
