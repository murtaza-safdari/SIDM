#!/bin/bash
# Provenance of the private package copy used by the test processor runs (verify/g4/pkg): compares every file of
# pkg/sidm (caches excluded) with a commit of the cluster repository, blob by blob, and prints the diffs of the
# files that differ. usage: pkg_provenance.sh COMMIT
G=/uscms_data/d3/murtazas/miniaod_probe/verify/g4
C=${1:-27598a2d}
cd /uscms_data/d3/murtazas/SIDM || exit 1
echo "package copy: $G/pkg/sidm; compared with commit $(git rev-parse $C) ($(git log -1 --format='%cd %s' --date=format:'%Y-%m-%d %H:%M' $C))"
n=0; same=0; diffs=(); absent=()
while IFS= read -r -d '' f; do
  rel=${f#$G/pkg/}
  n=$((n+1))
  b=$(git hash-object "$f")
  t=$(git rev-parse -q --verify "$C:$rel" 2>/dev/null)
  if [ -z "$t" ]; then absent+=("$rel"); elif [ "$b" = "$t" ]; then same=$((same+1)); else diffs+=("$rel"); fi
done < <(find $G/pkg/sidm -type f -not -path '*/__pycache__/*' -not -name '*.pyc' -print0)
echo "files in the copy: $n; identical to the commit: $same; different: ${#diffs[@]}; not in the commit: ${#absent[@]}"
nc=$(git ls-tree -r --name-only $C sidm | wc -l)
echo "files under sidm/ in the commit: $nc"
for rel in "${absent[@]}"; do echo "not in the commit: $rel"; done
for rel in "${diffs[@]}"; do
  echo "===== differs: $rel  (< commit, > copy)"
  git show "$C:$rel" | diff - "$G/pkg/$rel"
done
echo "===== dR_outer in the copy"
sed -n '/^def dR_outer/,/^def drop_none/p' $G/pkg/sidm/tools/utilities.py | sed '$d'
