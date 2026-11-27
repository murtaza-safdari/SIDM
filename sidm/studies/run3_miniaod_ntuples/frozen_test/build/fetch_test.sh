#!/bin/bash
# Fetch the two files of one finished test chain (flat EXONanoAOD reference and MiniAOD) from EOS into verify/g4/in/s4t.
# usage: fetch_test.sh <sample name N> <chain index, e.g. L001>
# The chain's line in s4_local/done.txt must say "exit 0" before this is called; sizes are printed next to the EOS sizes.
N=$1; L=$2
D=/uscms_data/d3/murtazas/miniaod_probe/verify/g4/in/s4t
E=/store/group/lpcmetx/SIDM/run3_samplegen/miniaod_study/2024/$N
mkdir -p $D && cd $D || exit 1
for f in ${N}_2024_${L}.root ${N}_2024_${L}_MINIAODSIM.root; do
  [ -s $f ] || xrdcp -s root://cmseos.fnal.gov/$E/$f $f || { echo "$f xrdcp failed"; exit 2; }
  echo "$f local $(stat -c %s $f) eos $(xrdfs root://cmseos.fnal.gov stat $E/$f | awk '/Size/{print $2}')"
done
