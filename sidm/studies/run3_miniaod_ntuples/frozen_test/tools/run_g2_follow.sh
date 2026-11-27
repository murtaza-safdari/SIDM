#!/bin/bash
# After run_g2.sh, simulation only: the truth test (G3d) and the processor yields (G4) of the successor and of frozen
# G, both from the one file g2_make.py wrote (the processor wrapper refuses data; truth needs generated muons).
# usage: run_g2_follow.sh LISTFILE        lines: TAG [SAMPLE YEAR REF]
#   SAMPLE YEAR REF given: run the processor. REF is the corrected-reference .coffea made earlier (development
#   samples; if a <...>_g_lean.coffea sits next to an <...>_asprod_corr.coffea it is used as the positive control of
#   the wrapper), or the flat NANO of the AOD route (.root): then the reference is made here with
#   run_proc_alias.py --flavour asprod --nseg-correction.
# results in g2/: truth_g3d_<TAG>_{G2,G}.{txt,json}; proc/<TAG>_{ref,G2,G}_cutflow.txt, proc/<TAG>_summary.txt;
#   one line per TAG in follow_done.txt, then "FOLLOW LIST END".
F=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen
G=/uscms_data/d3/murtazas/miniaod_probe/verify/g4
V=/uscms_data/d3/murtazas/miniaod_probe/verify/g5
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
LIST=$(readlink -f "$1")
cd $F/g2 || exit 1
mkdir -p proc
while read -r T S Y REFP; do
  [ -n "$T" ] || continue
  case "$T" in \#*) continue;; esac
  REF=$(grep "^$T " refs.txt | tail -n 1 | cut -d" " -f2-)
  if [ -z "$REF" ] || [ ! -s ${T}_g2.root ]; then echo "$T no reference line or no g2 file" >> follow_done.txt; continue; fi
  nice -n 19 python -I ../truth_g3d.py ${T}_G2 $REF --g ${T}_g2.root --g-prefix G2_ --g-mu-outer g2OuterEta g2OuterPhi > truth_g3d_${T}_G2.txt 2> truth_g3d_${T}_G2.err; t1=$?
  nice -n 19 python -I ../truth_g3d.py ${T}_G $REF --g ${T}_g2.root --g-prefix G_ --g-mu-outer gOuterEta gOuterPhi > truth_g3d_${T}_G.txt 2> truth_g3d_${T}_G.err; t2=$?
  p0=-; p1=-; p2=-
  if [ -n "$S" ]; then
    rm -f proc/${T}_ref_cutflow.txt proc/${T}_G2_cutflow.txt proc/${T}_G_cutflow.txt proc/${T}_summary.txt
    RC=; LEAN=
    case "$REFP" in
      *.coffea) cp ${REFP%.coffea}_cutflow.txt proc/${T}_ref_cutflow.txt; p0=$?; RC=$REFP
                [ -s ${REFP%_asprod_corr.coffea}_g_lean.coffea ] && LEAN=${REFP%_asprod_corr.coffea}_g_lean;;
      *.root) ( export PYTHONPATH=$G/pkg; cd $G && nice -n 19 python run_proc_alias.py --flavour asprod --nseg-correction --sample $S --year $Y --out $F/g2/proc/${T}_ref $REFP > $F/g2/proc/${T}_ref.log 2>&1 ); p0=$?
              RC=$F/g2/proc/${T}_ref.coffea;;
      *) p0=noref;;
    esac
    ( export PYTHONPATH=$G/pkg
      nice -n 19 python ../run_proc_g2.py --prefix G2_ --friend ${T}_g2.root --sample $S --year $Y --out proc/${T}_G2 $V/out/${T}_diag.root > proc/${T}_G2.log 2>&1 ); p1=$?
    ( export PYTHONPATH=$G/pkg
      nice -n 19 python ../run_proc_g2.py --prefix G_ --friend ${T}_g2.root --sample $S --year $Y --out proc/${T}_G $V/out/${T}_diag.root > proc/${T}_G.log 2>&1 ); p2=$?
    {
      echo "$T | processor sample name $S | year $Y | reference $REFP"
      echo "--- processor exit codes (reference corrected, successor, frozen G): $p0 $p1 $p2"
      for t in ref G2 G; do grep "RESULT" proc/${T}_$t.log 2>/dev/null | cut -c1-240; done
      echo "--- cutflows: reference corrected | successor | frozen G"
      paste -d"|" <(cut -c1-76 proc/${T}_ref_cutflow.txt) <(sed "s/.*raw/raw/" proc/${T}_G2_cutflow.txt) <(sed "s/.*raw/raw/" proc/${T}_G_cutflow.txt)
      if [ -n "$RC" ]; then
        export PYTHONPATH=$G/pkg
        echo "--- histograms, reference corrected vs successor"; python $G/cmp_coffea.py $RC proc/${T}_G2.coffea 2>&1 | grep -v "Warning\|warn" | cut -c1-330
        echo "--- histograms, reference corrected vs frozen G"; python $G/cmp_coffea.py $RC proc/${T}_G.coffea 2>&1 | grep -v "Warning\|warn" | cut -c1-330
        echo "--- histograms, frozen G vs successor"; python $G/cmp_coffea.py proc/${T}_G.coffea proc/${T}_G2.coffea 2>&1 | grep -v "Warning\|warn" | cut -c1-330
        if [ -n "$LEAN" ]; then
          echo "--- positive control of the wrapper: frozen G from the lean file (run_proc_alias.py g_lean) vs frozen G attached by the wrapper"
          if diff -q ${LEAN}_cutflow.txt proc/${T}_G_cutflow.txt > /dev/null; then echo "cutflow files identical"; else echo "CUTFLOW FILES DIFFER"; fi
          python $G/cmp_coffea.py ${LEAN}.coffea proc/${T}_G.coffea 2>&1 | grep -v "Warning\|warn" | cut -c1-330
        fi
      fi
    } > proc/${T}_summary.txt 2>&1
  fi
  echo "$T follow exit truth $t1 $t2 proc $p0 $p1 $p2 $(date +%H:%M:%S)" >> follow_done.txt
done < "$LIST"
echo "FOLLOW LIST END $(date +%H:%M:%S)" >> follow_done.txt
