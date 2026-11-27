#!/bin/bash
# Independent build of the maker prototype's diagnostic maker (the maker branch, commit given as $1)
# in its own CMSSW_16_0_10 area. The source is taken with `git archive` from the maker's worktree (read only).
# The frozen build of definition G in verify/g4 is not touched.
C=${1:?commit}
V=/uscms_data/d3/murtazas/miniaod_probe/verify/g5
W=<MAKER_WORKTREE>
SUB=sidm/studies/run3_miniaod_ntuples/cmssw
mkdir -p $V/diag_src && cd $V || exit 1
[ -e CMSSW_16_0_10 ] && { echo "area exists already"; exit 2; }
git -C $W archive $C $SUB | tar -x -C diag_src || { echo "archive failed"; exit 3; }
source /cvmfs/cms.cern.ch/cmsset_default.sh
scram project CMSSW CMSSW_16_0_10 > scram_project.log 2>&1 || { echo "scram project failed"; exit 4; }
cp -r diag_src/$SUB/SIDMNano CMSSW_16_0_10/src/
cd CMSSW_16_0_10/src && eval $(scram runtime -sh) && nice -n 19 scram b -j 4 > ../../build.log 2>&1
rc=$?
cd $V
{
  echo "DIAG build: source = git archive of commit $(git -C $W rev-parse $C) (maker branch), taken $(date '+%Y-%m-%d %H:%M %Z'), scram b rc=$rc, arch $SCRAM_ARCH"
  for f in $(cd diag_src/$SUB/SIDMNano/MiniAODDSA && find . -type f | sort); do
    a=$(git -C $W show $C:$SUB/SIDMNano/MiniAODDSA/${f#./} | md5sum | cut -d' ' -f1)
    b=$(md5sum CMSSW_16_0_10/src/SIDMNano/MiniAODDSA/${f#./} | cut -d' ' -f1)
    echo "$a $b ${f#./}"
  done
} > build_snapshot_diag.txt
echo "build rc=$rc $(date +%H:%M:%S)" >> done.txt
