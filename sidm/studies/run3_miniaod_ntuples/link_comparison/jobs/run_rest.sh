#!/bin/bash
# relaunch after the first runner was stopped at 12:50 (QCD22_2 and _3 cut, the rest not started): QCD22_2..5, then the
# nine frozen-test jobs. Writes run_rest.done at the end.
for v in STUDY_DIR LINKCMP_WORK CMSSW_SRC; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
cd $STUDY_DIR/link_comparison/jobs
R=$LINKCMP_WORK/r2
CFGDIR=$R/cfg_rest OUTDIR=$R/out_bg DONEFILE=$R/done.txt ./run_local.sh
CFGDIR=$LINKCMP_WORK/condor/cfg OUTDIR=$R/out_r1 DONEFILE=$R/done.txt ./run_local.sh
touch $R/run_rest.done
