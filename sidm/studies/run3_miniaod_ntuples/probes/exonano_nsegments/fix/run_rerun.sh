#!/bin/bash
# run_rerun.sh BUILD LUMI [NEV]
# One condor job: the 2024 EXONano step of s4/chain_job_keep_tiers.sh (PAT,NANO:@EXO in CMSSW_16_0_10, then the
# central NANO flatten) on one lumi section of the input AODSIM file, with BUILD = asis (the plain release) or
# fixed (the area of build_fixed.sh, shipped as CMSSW_16_0_10_fixed.tgz).
# Output: nano_<BUILD>_<LUMI>.root (flat EXONanoAOD) and stat_<BUILD>_<LUMI>.txt (wall time of the cmsRun step).
# The AODSIM file is first copied to the scratch directory, from the first of these that answers within 20 minutes:
# the FNAL disk door, the global redirector, the FNAL redirector. On 2026-12-03 cmsxrootd.fnal.gov timed out
# ("Operation expired"), from the workers and from the login nodes.
# Condor removes the scratch directory at job exit; only those two files are transferred back.
BUILD=$1; LUMI=$2; NEV=${3:--1}   # NEV: event cap for a local test; the jobs process the whole lumi section
LFN=/store/mc/RunIII2024Summer24DRPremix/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e2mm-MALP-7_TuneCP5_13p6TeV_madgraph-pythia8/AODSIM/140X_mcRun3_2024_realistic_v26-v2/2520000/e0da859e-9580-4ee4-adf4-5908077daab6.root
REL=CMSSW_16_0_10; export SCRAM_ARCH=el8_amd64_gcc13
WORKDIR=$(pwd); STAT=$WORKDIR/stat_${BUILD}_${LUMI}.txt
echo "### rerun BUILD=$BUILD LUMI=$LUMI host=$(hostname) os=$(cat /etc/redhat-release) $(date)"
source /cvmfs/cms.cern.ch/cmsset_default.sh
case $BUILD in
  asis)  scram project $REL || exit 4;;
  fixed) tar xzf ${REL}_fixed.tgz || exit 4; (cd $REL && scram b ProjectRename) || exit 4;;
  *) echo "unknown BUILD=$BUILD"; exit 2;;
esac
for U in root://cmsdcadisk.fnal.gov//dcache/uscmsdisk$LFN root://cms-xrd-global.cern.ch/$LFN root://cmsxrootd.fnal.gov/$LFN; do
  echo "xrdcp $U $(date)"
  timeout 1200 xrdcp -f $U $WORKDIR/input_AODSIM.root && { echo "copied from $U $(date)"; break; }
  rm -f $WORKDIR/input_AODSIM.root
done
[ -s $WORKDIR/input_AODSIM.root ] || { echo "FAIL: input AODSIM not copied"; exit 3; }
AOD=file:$WORKDIR/input_AODSIM.root
cd $REL/src; eval $(scram runtime -sh)
echo "CMSSW_BASE=$CMSSW_BASE; local packages: $(ls -d */* 2>/dev/null | tr '\n' ' ')"
cmsDriver.py step3 --scenario pp --mc --step PAT,NANO:@EXO --datatier NANOAODSIM --eventcontent NANOEDMAODSIM1 \
  --era Run3_2024 --conditions 150X_mcRun3_2024_realistic_v2 \
  --customise Configuration/DataProcessing/Utils.addMonitoring --nThreads 4 \
  --filein $AOD --fileout file:step4_nanoedm.root -n $NEV \
  --customise_commands "process.source.lumisToProcess = cms.untracked.VLuminosityBlockRange('1:$LUMI-1:$LUMI')" \
  --python_filename nano_cfg.py --no_exec > $WORKDIR/nano_drv.log 2>&1 || { tail -20 $WORKDIR/nano_drv.log; exit 5; }
T0=$(date +%s)
cmsRun -j $WORKDIR/fjr_nano.xml nano_cfg.py > $WORKDIR/step4.log 2>&1 || { tail -50 $WORKDIR/step4.log; exit 6; }
T1=$(date +%s)
python3 - <<'PYEOF' > $WORKDIR/merge_drv.log 2>&1 || exit 7
from Configuration.DataProcessing.Merge import mergeProcess
p = mergeProcess("file:step4_nanoedm.root", output_file="step5_nano.root", mergeNANO=True)
open("merge_cfg.py", "w").write(p.dumpPython())
PYEOF
cmsRun -j $WORKDIR/fjr_merge.xml merge_cfg.py > $WORKDIR/step5.log 2>&1 || { tail -30 $WORKDIR/step5.log; exit 8; }
mv step5_nano.root $WORKDIR/nano_${BUILD}_${LUMI}.root
python3 - $WORKDIR/fjr_nano.xml $T0 $T1 $BUILD $LUMI <<'PYEOF' > $STAT
import re, sys
x = open(sys.argv[1]).read(); t0, t1 = int(sys.argv[2]), int(sys.argv[3])
nev = int(re.findall(r"<TotalEvents>(\d+)</TotalEvents>", x)[0])
v = lambda k: float(re.search(r'Name="%s" Value="([^"]+)"' % k, x).group(1))
print("build=%s lumi=%s events=%d cmsRun_wall_s=%d fjr_TotalJobTime_s=%.1f fjr_TotalJobCPU_s=%.1f "
      "wall_s_per_event=%.3f peakRSS_MB=%.0f nthreads=4" % (sys.argv[4], sys.argv[5], nev, t1 - t0,
      v("TotalJobTime"), v("TotalJobCPU"), v("TotalJobTime") / nev, v("PeakValueRss")))
PYEOF
cat $STAT
echo "### done $(date)"
