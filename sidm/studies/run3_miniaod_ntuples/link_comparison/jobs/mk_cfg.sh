#!/bin/bash
# One configuration per frozen-test job line (frozen_test/samples/jobs_test*.txt, on stdin): the settings of
# tools/run_diag2.sh + tools/mk_lean_cfg.sh (era, global tag, process name, lumi sections, the lean tables with the
# auxiliary table and the diagnostic columns, window scale 0), plus the arbitrated-link tables.
# mk_lean_cfg.sh called add_lean_tables (producer at d8734740) and run_diag2.sh then switched writeAux and the
# diagnostic columns on; add_lean_diag_tables(process, 0) is that combination in the current producer.
# Environment (required): CFGDIR (output directory), CMSSW_SRC (src of the built release area).
# Writes $CFGDIR/<TAG>_cfg.py and jobs.txt lines "TAG, cpus, memory, input to transfer (or the cfg itself)".
set -e
for v in CFGDIR CMSSW_SRC; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
source /cvmfs/cms.cern.ch/cmsset_default.sh
CFG=$CFGDIR; mkdir -p $CFG
cd $CMSSW_SRC && eval $(scram runtime -sh) && cd $CFG
while read TAG KIND ERA COND THR INPUT PROC LUMIS; do
  [ -z "$TAG" ] && continue
  [ "$PROC" = - ] && PROC=
  if [ "$KIND" = mc ]; then OPTS="--mc --conditions $COND --datatier NANOAODSIM --eventcontent NANOAODSIM"
  else OPTS="--data --conditions $COND --datatier NANOAOD --eventcontent NANOAOD"; fi
  case "$INPUT" in root://*) FIN=$INPUT; XFER=$TAG\_cfg.py ;; *) FIN=file:${INPUT##*/}; XFER=$INPUT ;; esac
  cmsDriver.py $KIND --step NANO $OPTS ${PROC:+--processName $PROC} --scenario pp --era $ERA -n -1 --no_exec \
    --filein $FIN --fileout file:${TAG}.root --python_filename ${TAG}_cfg.py > ${TAG}_cfg.driver.log 2>&1
  python3 - ${TAG}_cfg.py $KIND "$LUMIS" <<"PY"
import sys
cfg, kind, lumis = sys.argv[1], sys.argv[2], sys.argv[3]
text = open(cfg).read()
anchor = "# Add early deletion"
assert text.count(anchor) == 1
ins = ("from SIDMNano.MiniAODDSA.miniaod_dsa_cff import add_lean_diag_tables\n"
       "process = add_lean_diag_tables(process, 0)\n"
       "from PhysicsTools.NanoAOD.custom_exo_cff import PATmuonExtendedSimpleTable, update_genParticleTable\n"
       "process.PATmuonExtendedSimpleTable = PATmuonExtendedSimpleTable.clone()\n"
       "process.miniAODDSATask.add(process.PATmuonExtendedSimpleTable)\n")
if kind == "mc":
    ins += "process = update_genParticleTable(process)\n"
ins += ("from SIDMNano.MiniAODDSA.arbitrated_links_cff import add_arbitrated_link_tables\n"
        "process = add_arbitrated_link_tables(process)\n")
if lumis:
    ins += "process.source.lumisToProcess = cms.untracked.VLuminosityBlockRange(%s)\n" % ", ".join('"%s"' % l for l in lumis.split(","))
ins += "process.options.numberOfThreads = 1\nprocess.options.numberOfStreams = 0\nprocess.options.wantSummary = True\n"
open(cfg, "w").write(text.replace(anchor, ins + anchor))
PY
  sed -i "s/^process.options.numberOfThreads = 1$/process.options.numberOfThreads = ${THR}/" ${TAG}_cfg.py
  MEM=$([ "$THR" -gt 1 ] && echo 6000MB || echo 3000MB)
  echo "$TAG, $THR, $MEM, $XFER" >> jobs.txt
done
