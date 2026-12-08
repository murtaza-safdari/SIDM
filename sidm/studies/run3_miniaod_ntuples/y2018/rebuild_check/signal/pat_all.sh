#!/bin/bash
# pat_all.sh CMSSW_10_6_20_AREA PAT_CFG AOD_LIST AOD_DIR MINI_DIR
# The PAT step, interactively and one file at a time, on the AOD files named in AOD_LIST (event_overlap.py
# --subset-out; the files themselves copied to AOD_DIR): MINI_DIR/mini_<job number>.root, with a <name>.status line
# per file. Files already done (status "exit 0") are skipped. Absolute paths.
AREA=${1:?}; CFG=${2:?}; LIST=${3:?}; AOD=${4:?}; MINI=${5:?}
HERE=$(cd $(dirname $0) && pwd)
mkdir -p $MINI && cd $MINI || exit 1
for f in $(cat $LIST); do
  b=$(basename $f .root); id=$(echo $b | sed -E 's/.*_v3_([0-9]+)_aod/\1/')
  [ -s mini_$id.root ] && grep -q "exit 0" mini_$id.status 2> /dev/null && continue
  /cvmfs/cms.cern.ch/common/cmssw-el7 -B $(echo $MINI | cut -d/ -f2 | sed 's#^#/#') -B /cvmfs -- \
    $HERE/run_pat.sh $AREA $CFG $AOD/$b.root $MINI/mini_$id.root > mini_$id.status 2>&1
  cat mini_$id.status
done
echo ALLDONE
