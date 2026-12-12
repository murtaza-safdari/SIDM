#!/bin/bash
# Method comparison: the 18 background jobs, then the 9 frozen-test jobs again with the window sets (same configurations
# as the frozen-test evaluation)
for v in STUDY_DIR LINKCMP_WORK CMSSW_SRC; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
cd $STUDY_DIR/link_comparison/jobs
CFGDIR=$LINKCMP_WORK/r2/cfg OUTDIR=$LINKCMP_WORK/r2/out_bg DONEFILE=$LINKCMP_WORK/r2/done.txt ./run_local.sh
CFGDIR=$LINKCMP_WORK/condor/cfg OUTDIR=$LINKCMP_WORK/r2/out_r1 DONEFILE=$LINKCMP_WORK/r2/done.txt ./run_local.sh
