#!/bin/bash
# AOD-route references for the two reserved test pairs that have none (D1, addendum of 14:15, point 4):
#   data  Run2024I Muon0, run 386604 lumi 223
#   MC    TTALPto2Mu ctau 1000 mm, run 1 lumis 746, 752, 753, 775
# Each job configuration is a copy of one of the maker prototype's frozen job configurations (the ones that made the
# references of the 2024D pair and of the ctau 1000 mm development file) with the input file, the lumis and the
# output name changed, and for the data lumi an event range appended so that it runs as four one-thread jobs.
# Nothing else is changed; <name>.diff is the proof. This script only writes configurations: it opens no input file.
# usage: ./mk_aodref.sh        (run once; then condor_submit aodref.sub, only after the successor's freeze is in D1)
A=<PROTO_WORK>/condor     # job area of the maker prototype: read, never written
W=/uscms_data/d3/murtazas/miniaod_probe/verify/aodref
mkdir -p $W/cfg $W/out $W/logs || exit 1
[ -s $W/cmssw_area.tgz ] || cp -p $A/cmssw_area.tgz $W/cmssw_area.tgz
[ -s $W/run_job.sh ] || cp -p $A/run_job.sh $W/run_job.sh
sha256sum $A/cmssw_area.tgz $W/cmssw_area.tgz $A/run_job.sh $W/run_job.sh > $W/sandbox.sha256

DATA='root://cmsxrootd.fnal.gov//store/data/Run2024I/Muon0/AOD/PromptReco-v1/000/386/604/00000/17edb9fd-40cb-4b54-b72d-049bffa25ad7.root'
MC='root://cmsxrootd.fnal.gov//store/mc/RunIII2024Summer24DRPremix/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e3mm-MALP-7_TuneCP5_13p6TeV_madgraph-pythia8/AODSIM/140X_mcRun3_2024_realistic_v26-v2/2520000/11fde2db-f17f-432b-9287-886e4f53fa33.root'

mk() {  # name template input lumis threads [skipEvents maxEvents]
  local n=$1 t=$2 f=$3 l=$4 th=$5 skip=$6 max=$7
  sed -e "7s#fileNames = cms.untracked.vstring('[^']*')#fileNames = cms.untracked.vstring('$f')#" \
      -e "8s#VLuminosityBlockRange(.*)#VLuminosityBlockRange($l)#" \
      -e "s#numberOfThreads = cms.untracked.uint32([0-9]*)#numberOfThreads = cms.untracked.uint32($th)#" \
      -e "s#fileName = cms.untracked.string('file:$t.root')#fileName = cms.untracked.string('file:$n.root')#" \
      $A/frozen/${t}_cfg.py > $W/cfg/${n}_cfg.py
  if [ -n "$skip" ]; then
    printf '\n# event range of this job (the lumi is split over four jobs)\nprocess.source.skipEvents = cms.untracked.uint32(%s)\nprocess.maxEvents.input = cms.untracked.int32(%s)\n' "$skip" "$max" >> $W/cfg/${n}_cfg.py
  fi
  diff $A/frozen/${t}_cfg.py $W/cfg/${n}_cfg.py > $W/cfg/${n}.diff
  echo "$n: from ${t}_cfg.py, $(grep -c '^>' $W/cfg/${n}.diff) lines changed or added"
}

# data: one lumi of about 7,900 events, four jobs of 2,000 events (the last takes the rest)
mk t24I_aod_0 s3_aod_2 "$DATA" '"386604:223-386604:223"' 1 0    2000
mk t24I_aod_1 s3_aod_2 "$DATA" '"386604:223-386604:223"' 1 2000 2000
mk t24I_aod_2 s3_aod_2 "$DATA" '"386604:223-386604:223"' 1 4000 2000
mk t24I_aod_3 s3_aod_2 "$DATA" '"386604:223-386604:223"' 1 6000 -1
# simulation: one job per lumi
for L in 746 752 753 775; do
  mk t1000_aod_$L s2b_aod_1 "$MC" "\"1:$L-1:$L\"" 1
done
cat > $W/jobs.txt <<EOT
t24I_aod_0, 1, 3200MB
t24I_aod_1, 1, 3200MB
t24I_aod_2, 1, 3200MB
t24I_aod_3, 1, 3200MB
t1000_aod_746, 1, 3200MB
t1000_aod_752, 1, 3200MB
t1000_aod_753, 1, 3200MB
t1000_aod_775, 1, 3200MB
EOT
for n in $(cut -d, -f1 $W/jobs.txt); do
  python3 -c "import ast,sys; ast.parse(open('$W/cfg/${n}_cfg.py').read())" && echo "$n syntax ok"
done
