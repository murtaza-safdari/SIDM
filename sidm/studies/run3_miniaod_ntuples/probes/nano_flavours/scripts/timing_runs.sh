#!/bin/bash
# Timing runs, one after the other on the same node, single thread:
#   std_data, std_mc       : plain --step NANO
#   exo_data/mc_stripped   : NANO:@EXO with the three failing modules removed (iter/<name>/step3_cfg.py)
# usage: bash scripts/timing_runs.sh <rep> [<events>=100]
# outputs out/<name>_r<rep>.root, logs/<name>_r<rep>_fjr.xml; rep >= 2 also prints the per-module TimeReport.
source /cvmfs/cms.cern.ch/cmsset_default.sh
W=/uscms_data/d3/murtazas/miniaod_probe/E
cd $W/CMSSW_16_0_10/src && eval `scramv1 runtime -sh` && cd $W
rep=${1:-1}; N=${2:-100}
for x in data mc; do
  sed "s#file:iter/exo_$x/step3.root#file:out/exo_${x}_stripped.root#" iter/exo_$x/step3_cfg.py > cfg/exo_${x}_stripped_cfg.py
done
for n in std_data exo_data_stripped std_mc exo_mc_stripped; do
  sed -e "s#file:out/$n.root#file:out/${n}_r$rep.root#" -e "s#input = cms.untracked.int32(100)#input = cms.untracked.int32($N)#" cfg/${n}_cfg.py > cfg/${n}_r${rep}_cfg.py
  [ "$rep" -ge 2 ] && echo "process.options.wantSummary = True" >> cfg/${n}_r${rep}_cfg.py
  /usr/bin/time -v cmsRun -j logs/${n}_r${rep}_fjr.xml cfg/${n}_r${rep}_cfg.py > logs/${n}_r${rep}.log 2> logs/${n}_r${rep}.err
  echo "$n rep$rep N=$N exit=$? $(hostname) $(date +%T)"
done
