#!/bin/bash
# usage: mk_refs_line.sh TAG NAME [NAME ...]
# Builds the refs.txt line of an AOD-route reference from the outputs of its jobs by the rule of D1 15:48: for each
# job the condor output (aodref/out) if it is non-empty and its log ends with exit=0, otherwise the local output
# (aodref/out_local) with a "local exit 0" line. Refuses if a job has neither. Appends the line to
# g_frozen/g2/refs.txt (run_g2.sh takes the last line of a tag) and logs which output was used for which job.
W=/uscms_data/d3/murtazas/miniaod_probe/verify/aodref
F=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen
TAG=$1; shift
LINE="$TAG --ref"; USED=""
for N in "$@"; do
  if [ -s $W/out/$N.root ] && zcat $W/out/$N.log.gz 2>/dev/null | tail -n 3 | grep -q "^exit=0$"; then
    LINE="$LINE $W/out/$N.root"; USED="$USED $N:condor"
  elif [ -s $W/out_local/$N.root ] && grep -q "^$N local exit 0 " $W/local_done.txt && zcat $W/out_local/$N.log.gz 2>/dev/null | tail -n 3 | grep -q "^exit=0$"; then
    LINE="$LINE $W/out_local/$N.root"; USED="$USED $N:local"
  else
    echo "$TAG: job $N has no usable output; no line written"; exit 2
  fi
done
LINE="$LINE --ref-dsa-table DSAMuonMA --ref-prefix ref_ --ref-mu-table MuonMA"
echo "$LINE" >> $F/g2/refs.txt
echo "$TAG reference line written $(date +%H:%M:%S):$USED" | tee -a $F/g2/refs_used.txt
