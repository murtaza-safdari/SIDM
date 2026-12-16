#!/bin/bash
# Make the code tarball and submit one condor job per point of jobs_<ERA>.txt (pair_check.py).
# usage: [MEM=1500MB] submit_points.sh ERA JOBLIST OUTDIR [N]   (N: submit only the first N points, for the test job;
#   MEM: request_memory, at most 4GB; one point peaks at 0.58 GB)
# The code tarball holds the frozen test's tools (g_vs_ref.py, truth_g3d.py, unchanged), the scripts of this directory,
# and the sidm package the frozen test ran the processor with (PKG, default its copy on cmslpc).
set -eu
ERA=$1; LIST=$(readlink -f "$2"); OUT=$3; N=${4:-100000}
HERE=$(dirname "$(readlink -f "$0")")
PKG=${PKG:-/uscms_data/d3/murtazas/miniaod_probe/verify/g4/pkg}
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
mkdir -p "$OUT/logs" "$OUT/results" && cd "$OUT"
STAGE=$(mktemp -d "$PWD/stage.XXXX")
mkdir -p "$STAGE/code/tools" "$STAGE/code/short_lxy" "$STAGE/code/pkg"
cp "$HERE/../frozen_test/tools/g_vs_ref.py" "$HERE/../frozen_test/tools/truth_g3d.py" "$STAGE/code/tools/"
cp "$HERE"/*.py "$HERE"/run_point.sh "$STAGE/code/short_lxy/"
tar -C "$PKG" --exclude=sidm/studies --exclude=sidm/test_notebooks --exclude=__pycache__ -cf - sidm | tar -C "$STAGE/code/pkg" -xf -
tar -C "$STAGE" -czf short_lxy_code.tar.gz code
cp "$REPO/condor/requirements.txt" "$REPO/condor/constraints.txt" "$HERE/condor_job.sh" .
(cd "$HERE/../frozen_test/tools" && sha256sum g_vs_ref.py truth_g3d.py) > tools_sha256.txt
head -n "$N" "$LIST" | awk -v e="$ERA" '{printf "%s", e; for (i = 1; i <= NF; i++) if (i != 2) printf " %s", $i; print ""}' > args.txt
cat > submit.sub <<SUB
universe = vanilla
executable = condor_job.sh
arguments = \$(args)
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = short_lxy_code.tar.gz, requirements.txt, constraints.txt
transfer_output_files = out.tgz
transfer_output_remaps = "out.tgz = results/\$(Cluster)_\$(Process).tgz"
output = logs/\$(Cluster)_\$(Process).out
error  = logs/\$(Cluster)_\$(Process).err
log    = logs/\$(Cluster)_\$(Process).log
request_cpus = 1
request_memory = ${MEM:-1500MB}
request_disk = 3GB
priority = 15
x509userproxy = \$ENV(X509_USER_PROXY)
queue args from args.txt
SUB
echo "points: $(wc -l < args.txt)"
condor_submit submit.sub
