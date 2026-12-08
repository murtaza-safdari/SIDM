#!/bin/bash
# aod_keys.sh AREA FILELIST OUT
# run, luminosity block, event and TTree entry of every event of the EDM files listed in FILELIST (one path per line,
# /store/... read from root://cmseos.fnal.gov, or root://... or local), from edmFileUtil -e; AREA is a CMSSW area
# (any release that reads the files). One line per event in OUT: <file stem> <run> <lumi> <event> <entry>.
AREA=${1:?CMSSW area}; LIST=${2:?file list}; OUT=${3:?output}
LIST=$(readlink -f $LIST); OUT=$(readlink -f $(dirname $OUT))/$(basename $OUT)
cd $AREA/src && source /cvmfs/cms.cern.ch/cmsset_default.sh && eval "$(scram runtime -sh)" && cd - > /dev/null || exit 1
: > $OUT
while read f; do
  case $f in /store/*) u=root://cmseos.fnal.gov/$f ;; *) u=$f ;; esac
  edmFileUtil -e $u 2> /dev/null | awk -v b=$(basename $f .root) 'NF == 4 && $4 ~ /^[0-9]+$/ {print b, $1, $2, $3, $4}' >> $OUT \
    || { echo "edmFileUtil failed: $f"; exit 1; }
done < $LIST
wc -l < $OUT
