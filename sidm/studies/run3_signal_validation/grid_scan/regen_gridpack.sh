#!/bin/bash
# Run a gridpack's own script for one request, as the production job does (four cores, el8 image):
#   bash regen_gridpack.sh <gridpack file, or its name on EOS> <events> <seed argument> <new directory>
# Leaves cmsgrid_final.lhe and run.log in the directory; `regen_check.py seeds` prints the arguments.
set -u
EOS=root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/run3_samplegen/gridpacks
GP=$1
[ -f "$GP" ] && GP=$(readlink -f "$GP")
[ -e "$4" ] && { echo "$4 exists: a run needs a new directory"; exit 1; }
mkdir -p "$4" && cd "$4" || exit 1
[ -f "$GP" ] || { xrdcp -f -N "$EOS/$GP" . || exit 2; }
tar xf "$GP" || exit 3
# an empty environment: variables of the calling shell (a Python or LCG setup) break the setup the gridpack makes for itself
env -i HOME="$HOME" PATH=/usr/bin:/bin /cvmfs/cms.cern.ch/common/cmssw-el8 --command-to-run "./runcmsgrid.sh $2 $3 4" > run.log 2>&1
RC=$?
echo "exit $RC" >> run.log
# success: the gridpack's script exited with 0 and wrote events
[ "$RC" -eq 0 ] && [ -s cmsgrid_final.lhe ]
