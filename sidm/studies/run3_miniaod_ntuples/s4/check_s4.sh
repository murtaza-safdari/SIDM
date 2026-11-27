#!/bin/bash
# check_s4.sh [CLUSTER] [SCHEDD]  -- read-only status of the miniaod_s4 production (README.md).
# Per point and chunk: the three files (AODSIM, MINIAODSIM, EXONanoAOD) on EOS under
# run3_samplegen/miniaod_study/2024/<NAME>/ with their sizes, and the job's condor state (condor_q, else
# condor_history). Points and chunks are read from the queue rows of s4.sub beside this script.
# Exit 0 when every job of the cluster is found in condor_q or condor_history, 1 otherwise.
CLUSTER=${1:-5084431}; SCHEDD=${2:-lpcschedd4.fnal.gov}
HERE=$(cd "$(dirname "$0")" && pwd)
EOSP=/store/group/lpcmetx/SIDM/run3_samplegen/miniaod_study/2024
ERA=2024

# job state per argument string ("MBs MDp CHAN CTAU ERA NEV JOBIDX 2"); condor_q first, history for finished jobs
declare -A STATE
st(){ case $1 in 1) echo idle;; 2) echo running;; 3) echo removed;; 4) echo "completed(exit=$2)";; 5) echo held;;
  6) echo transferring;; 7) echo suspended;; *) echo "status=$1";; esac; }
while IFS=$'\t' read -r js ec args; do [ -n "$args" ] && [ -z "${STATE[$args]}" ] && STATE[$args]=$(st "$js" "$ec")
done < <(condor_q -name "$SCHEDD" "$CLUSTER" -af:t JobStatus ExitCode Args 2>/dev/null
         condor_history -name "$SCHEDD" "$CLUSTER" -af:t JobStatus ExitCode Args 2>/dev/null)

declare -A NST; nmiss=0; n=0
sz(){ xrdfs root://cmseos.fnal.gov stat "$EOSP/$name/$1" 2>/dev/null | grep -oE 'Size:[[:space:]]*[0-9]+' | grep -oE '[0-9]+' || echo -; }
printf "cluster %s on %s; EOS %s\n" "$CLUSTER" "$SCHEDD" "$EOSP"
printf "%-52s %-5s %-18s %12s %12s %12s\n" NAME chunk condor AODSIM MINIAODSIM NANO
while read -r mbs mdp chan ctau jidx name; do
  n=$((n+1)); args="$mbs $mdp $chan $ctau $ERA 500 $jidx 2"
  s=${STATE[$args]:-NOT_FOUND}; [ "$s" = NOT_FOUND ] && nmiss=$((nmiss+1)); k=${s%%\(*}; NST[$k]=$(( ${NST[$k]:-0} + 1 ))
  printf "%-52s %-5s %-18s %12s %12s %12s\n" "$name" "$jidx" "$s" \
    "$(sz ${name}_${ERA}_${jidx}_AODSIM.root)" "$(sz ${name}_${ERA}_${jidx}_MINIAODSIM.root)" "$(sz ${name}_${ERA}_${jidx}.root)"
done < <(sed -n '/^queue .* from (/,/^)/{/^ /p}' "$HERE/s4.sub")
printf "jobs: %d;" "$n"; for k in "${!NST[@]}"; do printf " %s=%d" "$k" "${NST[$k]}"; done; echo
echo "expected paths: $EOSP/<NAME>/<NAME>_${ERA}_<chunk>{_AODSIM,_MINIAODSIM,}.root"
[ "$n" -gt 0 ] && [ "$nmiss" -eq 0 ]
