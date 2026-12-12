#!/bin/bash
# Z and J/psi control samples: the first 8 jobs (4 Muon 2022F files, DY 30k events, 3 J/psi files), interactive, two at a time; marker run_control.done
for v in STUDY_DIR LINKCMP_WORK CMSSW_SRC; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
cd $STUDY_DIR/link_comparison/jobs
R=$LINKCMP_WORK/r3
CFGDIR=$R/cfg OUTDIR=$R/out DONEFILE=$R/done.txt ./run_local.sh
touch $R/run_control.done
