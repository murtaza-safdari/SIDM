#!/bin/bash
# usage: run_extras.sh W VARIANT [VARIANT ...]   (each W/<VARIANT>/pkg holds a copy of cmssw/)
W=$1; shift; M=/uscms_data/d3/murtazas/miniaod_probe
S4=$M/verify/g4/in/s4l
export SCRAM_ARCH=el9_amd64_gcc13
source /cvmfs/cms.cern.ch/cmsset_default.sh
for v in "$@"; do
  cd $W/$v
  [ -d CMSSW_16_0_10 ] || scram p CMSSW CMSSW_16_0_10 > scram_p.log 2>&1
  cd CMSSW_16_0_10/src && eval "$(scram runtime -sh)" || exit 1
  mkdir -p SIDMNano && ln -sfn $W/$v/pkg/SIDMNano/MiniAODDSA SIDMNano/MiniAODDSA
  scram b -j 8 > $W/$v/build.log 2>&1; echo "$v build exit $? $(date +%H:%M)"
  mkdir -p $W/$v/jobs; cd $W/$v/jobs
  mk () { python3 $W/$v/pkg/make_nano_job.py --kind $1 --window-scale 20 --out-dir $W/$v/jobs --inputs $2 \
          --max-events 300 --name $3 --definition-tag test $4 > /dev/null 2>> mk.err || echo "make_nano_job failed $3"; }
  mk data2022 $M/R/C/mini/Muon_2022F.root d22 ""
  mk data2023 $M/R/C/mini/Muon0_2023D.root d23 ""
  mk data2024 $M/E/inputs/data_Muon0_2024F_300ev.root d24 ""
  mk mc2024 $M/E/inputs/mc_DYto2Mu0J_2024_300ev.root dy24 ""
  mk mc2024 $S4/SIDM_BsTo2DpTo4Mu_MBs-1000_MDp-0p25_ctau-2p0_2024_L000_MINIAODSIM.root s4mu "--process-name SIDMNANO"
  mk mc2024 $S4/SIDM_BsTo2DpTo2Mu2E_MBs-1000_MDp-0p25_ctau-2p0_2024_L000_MINIAODSIM.root s2mu2e "--process-name SIDMNANO"
  n=0
  for c in *_production_ws20_cfg.py; do
    j=${c%_cfg.py}
    ( /usr/bin/time -f "%e s %M kB" cmsRun -j ${j}_fjr.xml $c > ${j}.log 2>&1; echo "$v $j exit $?" ) &
    n=$((n+1)); [ $((n % 3)) -eq 0 ] && wait
  done
  wait
done
echo "== done $(date +%H:%M)"
