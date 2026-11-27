#!/bin/bash
# Check of the maker's outputs: the three other central 2022-23 simulation kinds, each against
# central NanoAODv15 of the same events. Reads the maker's job outputs; writes only into this directory.
set -u
HERE=/uscms_data/d3/murtazas/miniaod_probe/verify/r7_check
O=<PROTO_WORK>/condor_r7/out
PY=/uscms_data/d3/murtazas/SIDM/sidm_venv/bin/python
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
D=DYto2Mu_MLL-50to120_TuneCP5_13p6TeV_powheg-pythia8
X=root://cmsxrootd.fnal.gov/
cd "$HERE" || exit 2
run() {  # tag, maker file, central NanoAODv15 file
  nice -n 19 $PY -I own_nanodiff.py "$1" "$O/$2" "$X$3" > $1.txt 2> $1.err; echo "$1 rc=$? $(date +%H:%M:%S)"
}
run DY2022EE DY2022EEMiniAODv4_production_ws20.root /store/mc/Run3Summer22EENanoAODv15/$D/NANOAODSIM/150X_mcRun3_2022_realistic_postEE_v1-v4/130000/b25fac14-f097-439e-b54a-5e69bb4d9205.root
run DY2023 DY2023MiniAODv4_production_ws20.root /store/mc/Run3Summer23NanoAODv15/$D/NANOAODSIM/150X_mcRun3_2023_realistic_v1-v3/2560000/ac23d2a4-10d4-48a5-86d2-1cb0fc653843.root
run DY2023BPix DY2023BPixMiniAODv4_production_ws20.root /store/mc/Run3Summer23BPixNanoAODv15/$D/NANOAODSIM/150X_mcRun3_2023_realistic_postBPix_v1-v3/2560000/6d8af7e1-a697-4690-a80d-9a13d6cb71ed.root
echo "R7 CHECK END $(date +%H:%M:%S)"
