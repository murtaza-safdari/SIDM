#!/bin/bash
# condor wrapper: the environment of ../condor_lj_eff/run_lj_eff.sh, then one job script of this directory
# (grid_scan_job.py, or the one named as sixth argument)
set -euo pipefail
PRODUCTION=$1; ERA=$2; NAMES=$3; OUT=$4; COMMIT=$5; SCRIPT=${6:-grid_scan_job.py}
cd "${_CONDOR_SCRATCH_DIR}"
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
scramv1 project CMSSW CMSSW_14_1_0_pre4 >/dev/null
cd CMSSW_14_1_0_pre4/src; eval `scramv1 runtime -sh`; cd "${_CONDOR_SCRATCH_DIR}"
python3 -m venv sidm_venv --system-site-packages; source sidm_venv/bin/activate
export PIP_CACHE_DIR="${_CONDOR_SCRATCH_DIR}/pip_cache"
python -m pip install --quiet --upgrade pip setuptools wheel
python -m pip install --quiet --no-cache-dir -r requirements.txt
tar xzf grid_scan_code.tar.gz
python "sidm/studies/run3_signal_validation/grid_scan/$SCRIPT" "$PRODUCTION" "$ERA" "$NAMES" "$OUT" "$COMMIT"
