#!/bin/bash
# Provenance of the package copy used by run_selection_on_main.sh: compares every file of PKGDIR/sidm (caches
# excluded) with COMMIT of the repository holding this script, blob by blob, and prints the diff of each file that
# differs. usage: pkg_provenance.sh PKGDIR COMMIT
P=$(readlink -f "$1"); C=$2
cd "$(dirname "$0")" || exit 1
echo "package copy: <pkg>/sidm; compared with commit $(git rev-parse $C) ($(git log -1 --format='%cd %s' --date=format:'%Y-%m-%d %H:%M' $C))"
n=0; same=0; diffs=(); absent=()
while IFS= read -r -d '' f; do
  rel=${f#$P/}
  n=$((n+1))
  b=$(git hash-object "$f")
  t=$(git rev-parse -q --verify "$C:$rel" 2>/dev/null)
  if [ -z "$t" ]; then absent+=("$rel"); elif [ "$b" = "$t" ]; then same=$((same+1)); else diffs+=("$rel"); fi
done < <(find "$P/sidm" -type f -not -path '*/__pycache__/*' -not -name '*.pyc' -print0)
echo "files in the copy: $n; identical to the commit: $same; different: ${#diffs[@]}; not in the commit: ${#absent[@]}"
echo "files under sidm/ in the commit: $(git ls-tree -r --name-only $C -- "$(git rev-parse --show-toplevel)/sidm" | wc -l)"
for rel in "${absent[@]}"; do echo "not in the commit: $rel"; done
for rel in "${diffs[@]}"; do
  echo "===== differs: $rel  (< commit, > copy)"
  git show "$C:$rel" | diff - "$P/$rel"
done
