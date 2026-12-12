#!/bin/bash
# Extra control-sample files: the 58 jobs, interactive (condor test job 31344349 did not start within an hour), two at a time,
# order interleaved (J/psi, data, data, DY), marker run_extra.done
# Environment (required): STUDY_DIR, LINKCMP_WORK, CMSSW_SRC.
for v in STUDY_DIR LINKCMP_WORK CMSSW_SRC; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
cd $STUDY_DIR/link_comparison/jobs
CFGDIR=$LINKCMP_WORK/r5/cfg_int OUTDIR=$LINKCMP_WORK/r5/out DONEFILE=$LINKCMP_WORK/r5/done.txt ./run_local.sh
touch $LINKCMP_WORK/r5/run_extra.done
