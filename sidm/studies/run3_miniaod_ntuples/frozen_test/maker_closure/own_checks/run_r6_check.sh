#!/bin/bash
# Check of the maker's outputs: two data global tags, and the central 2022 simulation kind
# against central NanoAODv15. Reads the maker's job outputs; writes only into this directory.
set -u
HERE=/uscms_data/d3/murtazas/miniaod_probe/verify/r6_check
O=<PROTO_WORK>/condor_r6/out
PY=/uscms_data/d3/murtazas/SIDM/sidm_venv/bin/python
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cd "$HERE" || exit 2
j() { local IFS=,; echo "$*"; }
A22=$(j $O/T22F_p{1,2,3,4}_production_ws20.root); B22=$(j $O/T22F_p{1,2,3,4}_production_ws20_gt-150X_dataRun3_v5.root)
A23=$(j $O/T23D_p{1,2,3}_production_ws20.root);   B23=$(j $O/T23D_p{1,2,3}_production_ws20_gt-150X_dataRun3_v5.root)
nice -n 19 $PY -I own_nanodiff.py T22F_auto_vs_v5 "$A22" "$B22" > T22F_tags.txt 2> T22F_tags.err; echo "T22F rc=$? $(date +%H:%M:%S)"
nice -n 19 $PY -I own_nanodiff.py T23D_auto_vs_v5 "$A23" "$B23" > T23D_tags.txt 2> T23D_tags.err; echo "T23D rc=$? $(date +%H:%M:%S)"
C=root://cmsxrootd.fnal.gov//store/mc/Run3Summer22NanoAODv15/DYto2Mu_MLL-50to120_TuneCP5_13p6TeV_powheg-pythia8/NANOAODSIM/150X_mcRun3_2022_realistic_v1-v3/130000/3b8a5f0a-67ed-4c1d-8f48-bb438a2a7108.root
nice -n 19 $PY -I own_nanodiff.py DY2022_maker_vs_centralNanoAODv15 $O/DY2022MiniAODv4_production_ws20.root "$C" > DY_central.txt 2> DY_central.err; echo "DY rc=$? $(date +%H:%M:%S)"
(
  source /cvmfs/cms.cern.ch/cmsset_default.sh
  cd /uscms_data/d3/murtazas/miniaod_probe/C2/CMSSW_16_0_10/src && eval "$(scramv1 runtime -sh)" && cd "$HERE" || exit 3
  python3 own_gt_in_file.py $O/T22F_p1_production_ws20.root $O/T22F_p1_production_ws20_gt-150X_dataRun3_v5.root \
      $O/T23D_p1_production_ws20.root $O/T23D_p1_production_ws20_gt-150X_dataRun3_v5.root > gt_in_file.txt 2> gt_in_file.err
  echo "gt_in_file rc=$? $(date +%H:%M:%S)"
  conddb diff 150X_dataRun3_v5 150X_dataRun3_v8 > conddb_diff_v5_v8.txt 2> conddb_diff_v5_v8.err
  echo "conddb rc=$? lines=$(wc -l < conddb_diff_v5_v8.txt) $(date +%H:%M:%S)"
)
echo "R6 CHECK END $(date +%H:%M:%S)"
