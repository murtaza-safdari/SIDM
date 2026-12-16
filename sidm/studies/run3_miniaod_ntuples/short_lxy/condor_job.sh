#!/bin/bash
# Condor job of one grid point: the worker environment of the analysis (condor/run_job.sh: CMSSW_14_1_0_pre4 and a venv
# from condor/requirements.txt), then run_point.sh. Returns out.tgz (NAME/ and the pip log).
# usage: condor_job.sh ERA NAME JOB [JOB ...]
set -x
ERA=$1; NAME=$2
cd "${_CONDOR_SCRATCH_DIR}"
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
scramv1 project CMSSW CMSSW_14_1_0_pre4 > /dev/null
cd CMSSW_14_1_0_pre4/src && eval `scramv1 runtime -sh` && cd "${_CONDOR_SCRATCH_DIR}"
python3 -m venv venv --system-site-packages && source venv/bin/activate
export PIP_CACHE_DIR="${_CONDOR_SCRATCH_DIR}/pip_cache"
python -m pip install --upgrade pip setuptools wheel > pip.log 2>&1
python -m pip install --no-cache-dir -r requirements.txt -c constraints.txt >> pip.log 2>&1 || { tail -30 pip.log; exit 2; }
python -c "import coffea, awkward, uproot, scipy, XRootD; print('coffea', coffea.__version__, 'awkward', awkward.__version__, 'uproot', uproot.__version__, 'scipy', scipy.__version__)" || exit 3
tar -xzf short_lxy_code.tar.gz
export TOOLS=$PWD/code/tools HERE=$PWD/code/short_lxy PKG=$PWD/code/pkg
set +x
bash "$HERE/run_point.sh" "$@"
rc=$?
tar -czf out.tgz "$NAME" pip.log
grep -c " 0$" "$NAME/exit.txt"
exit $rc
