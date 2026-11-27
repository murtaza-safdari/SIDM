#!/bin/bash
# Chains every step of this probe, in the order they were run (about 25 minutes on one cmslpc node).
# Work directory: /uscms_data/d3/murtazas/miniaod_probe/E (scripts in scripts/; CMSSW_16_0_10 area created there).
set -e
W=/uscms_data/d3/murtazas/miniaod_probe/E
cd $W
mkdir -p logs cfg out iter results branches inputs
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc13
[ -d CMSSW_16_0_10 ] || scram p CMSSW CMSSW_16_0_10
bash scripts/copy_inputs.sh                       # 300 events of each central file -> inputs/
bash scripts/make_cfgs.sh > logs/make_cfgs.log 2>&1   # the four cmsDriver configurations
bash scripts/run_cfg.sh exo_data; bash scripts/run_cfg.sh exo_mc   # unmodified NANO:@EXO (fails)
bash scripts/run_iter.sh exo_data > logs/iter_exo_data.log 2>&1   # remove failing modules one at a time
bash scripts/run_iter.sh exo_mc   > logs/iter_exo_mc.log 2>&1
bash scripts/timing_runs.sh 1 100 > logs/timing_r1.log 2>&1
bash scripts/timing_runs.sh 2 300 > logs/timing_r2.log 2>&1
cd CMSSW_16_0_10/src && eval `scramv1 runtime -sh` && cd $W
python3 scripts/timing_table.py results/timing_r1.csv \
  std_data:logs/std_data_r1_fjr.xml:out/std_data_r1.root exo_data_stripped:logs/exo_data_stripped_r1_fjr.xml:out/exo_data_stripped_r1.root \
  std_mc:logs/std_mc_r1_fjr.xml:out/std_mc_r1.root exo_mc_stripped:logs/exo_mc_stripped_r1_fjr.xml:out/exo_mc_stripped_r1.root \
  exo_data_iter3:iter/exo_data/step3_fjr.xml:iter/exo_data/step3.root exo_mc_iter3:iter/exo_mc/step3_fjr.xml:iter/exo_mc/step3.root
python3 scripts/timing_table.py results/timing_r2_300ev.csv \
  std_data:logs/std_data_r2_fjr.xml:out/std_data_r2.root exo_data_stripped:logs/exo_data_stripped_r2_fjr.xml:out/exo_data_stripped_r2.root \
  std_mc:logs/std_mc_r2_fjr.xml:out/std_mc_r2.root exo_mc_stripped:logs/exo_mc_stripped_r2_fjr.xml:out/exo_mc_stripped_r2.root
python3 scripts/marginal.py results/timing_r1.csv results/timing_r2_300ev.csv results/marginal.csv
for x in data mc; do
  python3 scripts/module_timing.py logs/exo_${x}_stripped_r2.err logs/std_${x}_r2.err out/exo_${x}_stripped_r2.root out/std_${x}_r2.root results/breakdown_${x}_300ev
done
bash scripts/run_compare.sh
