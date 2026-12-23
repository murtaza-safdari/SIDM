#!/bin/bash
# code and location YAMLs of the grid scan, stamped with the commit. usage: make_tarball.sh OUTDIR [COMMIT]
# From a checkout the commit is read, and a changed file marks it dirty. COMMIT is for a tree without .git, exported
# with git archive COMMIT.
set -euo pipefail
OUT=$(realpath "$1"); cd "$(dirname "$0")/../../../.."
D=sidm/studies/run3_signal_validation; STAMP=$D/grid_scan/TARBALL_COMMIT
if [ -n "${2:-}" ]; then H=$2; M=""
else H=$(git rev-parse --short=8 HEAD); M=$(git status --porcelain -- "$D/*.py" "$D/grid_scan" sidm/configs/ntuples | grep -v TARBALL_COMMIT || true); fi
echo "$H${M:+-dirty}" > "$STAMP"
tar czf "$OUT/grid_scan_code.tar.gz" $D/run3_lj_eff.py $D/gen_requirement.py $D/grid_scan/grid_scan_job.py $D/grid_scan/gen_scan_job.py \
  $D/grid_scan/pos_scan_job.py $D/grid_scan/lhe_cuts.py "$STAMP" \
  sidm/configs/ntuples/signal_4mu_v10.yaml sidm/configs/ntuples/signal_2mu2e_v10.yaml \
  sidm/configs/ntuples/signal_run3_v2_{2022,2022EE,2023,2023BPix,2024}.yaml \
  sidm/configs/ntuples/signal_run3_miniaod_{2022,2022EE,2023,2023BPix,2024}.yaml
rm -f "$STAMP"
echo "tarball commit: $H${M:+-dirty}"
