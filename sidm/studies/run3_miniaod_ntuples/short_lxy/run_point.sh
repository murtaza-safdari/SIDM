#!/bin/bash
# One grid point: the frozen test's tools between the reference (EXONanoAOD of a job, segment count corrected) and our
# ntuple (SIDMNANO of the same job), with the controls, then the processor on both sides.
# The tools join on (run, lumi, event), and every job of the grid numbers its events run 1, lumi 1, event 1..N, so
# two jobs of a point share their keys: the tools run job by job, never on several jobs at once.
# usage: run_point.sh ERA NAME JOB [JOB ...]
#   environment: TOOLS (frozen_test/tools), HERE (short_lxy), PKG (the sidm package for the processor); a python with
#   uproot, awkward, scipy and coffea. Writes into NAME/ under the current directory.
# Outputs, per job J (tag NAME_J):
#   g_vs_ref_<tag>_corr.json       reference corrected vs ours                   (requirements A, B)
#   g_vs_ref_<tag>_uncorr.json     reference with its stored nSegments vs ours   (negative control)
#   g_vs_ref_<tag>_self.json       reference corrected vs itself                 (control, must agree 100%)
#   g_vs_ref_<tag>_selftest.json   the same with --selftest (every 50th selected muon flipped; exit 1 if miscounted)
#   truth_g3d_<tag>_corr.json      generator truth, reference corrected vs ours  (requirement C; Lxy bins of A);
#                                  Lxy from the generated primary vertex (truth_g3d_genvtx.py)
# and per point, all jobs together (the processor does not join events):
#   proc_{ref,ours}{.coffea,_cutflow.txt,_columns.json,.log}                     (requirement D)
#   exit.txt                       exit code of every step
set -u
ERA=$1; NAME=$2; shift 2
DIR=root://cmseos.fnal.gov//store/user/murtazas/SIDM/run3_signal_miniaod/$ERA/$NAME
SAMPLE=${NAME#SIDM_BsTo2DpTo}   # starts with 4Mu or 2Mu2E: the processor's postprocess then assumes 1 fb, raw counts unchanged
mkdir -p "$NAME" && cd "$NAME" || exit 1
: > exit.txt
step() { local tag=$1; shift; "$@" > "$tag.log" 2>&1; echo "$tag $?" >> exit.txt; }
REFS=(); OURS=()
for J in "$@"; do
  R=$DIR/${NAME}_${ERA}_${J}.root; O=$DIR/${NAME}_${ERA}_${J}_SIDMNANO.root; T=${NAME}_${J}
  REFS+=("$R"); OURS+=("$O")
  step gvr_corr_$J     python "$TOOLS/g_vs_ref.py" "${T}_corr" --ref "$R" --ref-nseg-ceil6 --g "$O"
  step gvr_uncorr_$J   python "$TOOLS/g_vs_ref.py" "${T}_uncorr" --ref "$R" --g "$O"
  step gvr_self_$J     python "$HERE/vs_ref_self.py" "$TOOLS" "${T}_self" --ref "$R" --ref-nseg-ceil6 --g "$R"
  step gvr_selftest_$J python "$HERE/vs_ref_self.py" "$TOOLS" "${T}_selftest" --ref "$R" --ref-nseg-ceil6 --g "$R" --selftest
  step truth_corr_$J   python "$HERE/truth_g3d_genvtx.py" "${T}_corr" --ref "$R" --ref-nseg-ceil6 --g "$O"
done
step proc_ref  env PYTHONPATH="$PKG:${PYTHONPATH:-}" python "$HERE/run_proc.py" --side ref  --sample "$SAMPLE" --year "$ERA" --out proc_ref  "${REFS[@]}"
step proc_ours env PYTHONPATH="$PKG:${PYTHONPATH:-}" python "$HERE/run_proc.py" --side ours --sample "$SAMPLE" --year "$ERA" --out proc_ours "${OURS[@]}"
cat exit.txt
