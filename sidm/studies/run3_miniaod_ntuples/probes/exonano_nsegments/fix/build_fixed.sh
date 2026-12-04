#!/bin/bash
# build_fixed.sh [DIR]
# Make a CMSSW_16_0_10 area (el8_amd64_gcc13) under DIR whose only change to the release is the one-line fix of
# DSAMuonTableProducer::getSegments, build it, and pack it as DIR/CMSSW_16_0_10_fixed.tgz for the condor jobs.
# Run inside the el8 container: /cvmfs/cms.cern.ch/common/cmssw-el8 -B /uscms_data -- bash build_fixed.sh DIR
set -e
HERE=$(cd $(dirname $0) && pwd)
DIR=${1:-${OUT:-/uscms_data/d3/murtazas/miniaod_probe/probe_outputs/exonano_nsegments}/build}
REL=CMSSW_16_0_10; export SCRAM_ARCH=el8_amd64_gcc13
mkdir -p $DIR; cd $DIR
source /cvmfs/cms.cern.ch/cmsset_default.sh
[ -d $REL ] || scram project $REL
cd $REL/src; eval $(scram runtime -sh)
# the package from the release itself, no git
[ -d PhysicsTools/NanoAOD ] || { mkdir -p PhysicsTools; cp -r $CMSSW_RELEASE_BASE/src/PhysicsTools/NanoAOD PhysicsTools/; }
# --forward skips a patch already applied (a rerun of this script); either way the fix must be in place after it
patch -p1 --forward < $HERE/DSAMuonTableProducer_nCSCSegments.patch || true
awk '/DSAMuonTableProducer::getSegments/{f=1} f{print} f&&/^}/{exit}' PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc |
  tr '\n' ' ' | grep -qE 'MuonSubdetId::CSC\) +nHitsCSC\+\+' || { echo "the fix is not in getSegments" >&2; exit 1; }
echo "=== diff -r against the release ==="
diff -r $CMSSW_RELEASE_BASE/src/PhysicsTools/NanoAOD PhysicsTools/NanoAOD | tee $DIR/diff_vs_release.txt || true
nice -n 19 scram b -j 4 > $DIR/scram_build.log 2>&1
tail -3 $DIR/scram_build.log
cd $DIR; tar czf ${REL}_fixed.tgz --exclude="$REL/tmp" $REL
ls -la ${REL}_fixed.tgz
