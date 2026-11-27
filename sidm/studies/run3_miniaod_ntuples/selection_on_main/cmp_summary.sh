#!/bin/bash
# cmp_coffea.py (frozen_test/tools) per tag on the outputs of run_selection_on_main.sh, for the three flavour pairs;
# prints the count line of each comparison and one summary line per pair.
# usage: cmp_summary.sh LISTFILE...      environment: PKG, OUT, TOOLS, VENV as for run_selection_on_main.sh
for v in PKG OUT TOOLS VENV; do [ -n "${!v}" ] || { echo "set $v"; exit 2; }; done
source "$VENV/bin/activate"
export PYTHONPATH="$PKG"
tmp=$(mktemp)
for LIST in "$@"; do
  while read -r T S Y REFP; do
    [ -n "$T" ] && [ -n "$REFP" ] || continue
    case "$T" in \#*) continue;; esac
    for pr in "ref G" "ref G2" "G G2"; do
      set -- $pr
      l=$(nice -n 19 python "$TOOLS/cmp_coffea.py" "$OUT/${T}_$1.coffea" "$OUT/${T}_$2.coffea" 2>/dev/null | grep "^histograms:")
      echo "$T $1_vs_$2 $l" | tee -a "$tmp"
    done
  done < "$LIST"
done
echo "== summary per pair (tags; tags with every histogram identical; histograms compared; histograms that differ)"
for p in ref_vs_G ref_vs_G2 G_vs_G2; do
  awk -v p=$p '$2==p { n++; gsub(/[,;]/,""); h+=$4; d+=$8; if ($8==0) s++ }
    END { printf "%-10s tags %d; all identical in %d; histograms %d; different %d\n", p, n, s, h, d }' "$tmp"
done
rm -f "$tmp"
