#!/bin/bash
# One reserved collimated test file end to end, after its chain's "exit 0" line: fetch from EOS, diagnostic build
# (frozen run_diag2.sh with the reserved inputs allowed), evaluator and comparison (frozen run_g2.sh), truth and
# processor follow-up (frozen run_g2_follow.sh). The frozen scripts are called, not changed.
# usage: run_coll_test.sh <sample name N> <chain index L00x> <jobs list in verify/g5> <TAG> <follow list in g_frozen/g2>
V=/uscms_data/d3/murtazas/miniaod_probe/verify/g5
F=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen
N=$1; L=$2; JOBS=$3; TAG=$4; FOLLOW=$5
cd $V || exit 1
./fetch_test.sh $N $L || { echo "$TAG fetch failed $(date +%H:%M:%S)" >> $V/done.txt; exit 2; }
ALLOW_RESERVED=1 ./run_diag2.sh < $JOBS
grep -q "^$TAG exit 0 " $V/done.txt || { echo "$TAG diag build did not end with exit 0"; exit 3; }
cd $F || exit 1
echo "TEST START $(date +%H:%M:%S) $TAG" >> g2/done.txt
./run_g2.sh $TAG
./run_g2_follow.sh g2/$FOLLOW
echo "$TAG chain of test steps ended $(date +%H:%M:%S)"
