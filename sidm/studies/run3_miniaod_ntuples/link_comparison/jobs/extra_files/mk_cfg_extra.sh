#!/bin/bash
# Extra control-sample files: configurations of the 58 jobs, as run on 2026-12-10. cfg/: jobs/control_samples/mk_cfg_control.sh on jobs_extra.txt (one thread,
# for condor; memory 3000 MB); cfg_int/: the configurations the interactive runner used (condor did not start), with
# two threads for the data and DY jobs and the job order interleaved J/psi, data, data, DY.
# Environment (required): R5_DIR (holding jobs_extra.txt; cfg/ and cfg_int/ are written there), STUDY_DIR, CMSSW_SRC,
# GOLDEN_JSON (read by mk_cfg_control.sh).
for v in R5_DIR STUDY_DIR CMSSW_SRC GOLDEN_JSON; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
cd $R5_DIR
CFGDIR=$(pwd)/cfg $STUDY_DIR/link_comparison/jobs/control_samples/mk_cfg_control.sh < jobs_extra.txt; echo rc=$?; wc -l < cfg/jobs.txt; sed -i 's/, 6000MB,/, 3000MB,/' cfg/jobs.txt
mkdir -p cfg_int; python3 - <<'EOF'
import re
lines = [l.strip() for l in open("cfg/jobs.txt") if l.strip()]
J = [l for l in lines if l.startswith("Jpsi_")]; D = [l for l in lines if l.startswith("Data_")]; Y = [l for l in lines if l.startswith("DY_")]
order = []
while J or D or Y:
    for src in (J, D, D, Y):
        if src: order.append(src.pop(0))
out = []
for l in order:
    name, thr, mem, cfg = [x.strip() for x in l.split(",")]
    t = open(f"cfg/{name}_cfg.py").read()
    if not name.startswith("Jpsi_"):
        t = t.replace("process.options.numberOfThreads = 1\n", "process.options.numberOfThreads = 2\n")
    open(f"cfg_int/{name}_cfg.py", "w").write(t)
    out.append(f"{name}, {'1' if name.startswith('Jpsi_') else '2'}, {mem}, {name}_cfg.py")
open("cfg_int/jobs.txt", "w").write("\n".join(out) + "\n")
print(len(out), out[:5])
EOF
