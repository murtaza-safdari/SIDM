#!/bin/bash
# usage: [PROCNAME=<name>] [ERA=<era list>] [COND=<global tag>] [NEV=<events>] mk_lean_cfg.sh <mc|data> <input file> <output file> <config name> [extra python lines file]
# Standard NANO (CMSSW_16_0_10, 2024 conditions) + the lean tables of SIDMNano/MiniAODDSA + the two EXO-flavour
# additions the processor reads: PATmuonExtendedSimpleTable (15 Muon columns) and, on simulation, the generator
# vertex and momentum columns (update_genParticleTable). Inserted before the early-deletion setup, as make_jobs.py does.
set -e
KIND=$1; IN=$2; OUT=$3; CFG=$4; EXTRA=$5
if [ "$KIND" = mc ]; then OPTS="--mc --conditions ${COND:-150X_mcRun3_2024_realistic_v2} --datatier NANOAODSIM --eventcontent NANOAODSIM"
else OPTS="--data --conditions ${COND:-150X_dataRun3_v2} --datatier NANOAOD --eventcontent NANOAOD"; fi
cmsDriver.py $KIND --step NANO $OPTS ${PROCNAME:+--processName $PROCNAME} --scenario pp --era ${ERA:-Run3_2024} -n ${NEV:--1} --no_exec --filein file:$IN --fileout file:$OUT --python_filename $CFG > ${CFG%.py}.driver.log 2>&1
python3 - "$CFG" "$KIND" "$EXTRA" <<"PY"
import sys
cfg, kind, extra = sys.argv[1], sys.argv[2], sys.argv[3]
text = open(cfg).read()
anchor = "# Add early deletion"
assert text.count(anchor) == 1
ins = ("from SIDMNano.MiniAODDSA.miniaod_dsa_cff import add_lean_tables\n"
       "process = add_lean_tables(process)\n"
       "from PhysicsTools.NanoAOD.custom_exo_cff import PATmuonExtendedSimpleTable, update_genParticleTable\n"
       "process.PATmuonExtendedSimpleTable = PATmuonExtendedSimpleTable.clone()\n"
       "process.miniAODDSATask.add(process.PATmuonExtendedSimpleTable)\n")
if kind == "mc":
    ins += "process = update_genParticleTable(process)\n"
if extra:
    ins += open(extra).read()
ins += "process.options.numberOfThreads = 1\nprocess.options.numberOfStreams = 0\nprocess.options.wantSummary = True\n"
open(cfg, "w").write(text.replace(anchor, ins + anchor))
PY
