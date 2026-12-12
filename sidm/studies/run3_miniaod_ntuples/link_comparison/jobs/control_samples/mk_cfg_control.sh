#!/bin/bash
# Configurations of the Z and J/psi control samples. Job lines on stdin: TAG KIND ERA COND THR INPUTS(comma list)
# Per job: standard NANO + the full-layout tables of the method comparison (add_lean_diag_tables(process, 0), the extended PF muon
# simple table, the generator columns on simulation, the arbitrated-link tables), plus
#   - the producer a second time in the production layout with window scale 20 (tables DSAMuonProd, MuonProd): the
#     oracle of the round compares the evaluation's scaled-window decision with these columns;
#   - two skim paths, the output keeping events that pass either: zSkim = HLT_IsoMu24 and two slimmedMuons with
#     pt > 19 GeV; jpsiSkim = HLT_Dimuon25_Jpsi and two slimmedMuons with pt > 4.5 GeV (below every threshold used);
#   - data: the 2022 golden JSON ($GOLDEN_JSON).
# Environment (required): CFGDIR, CMSSW_SRC, GOLDEN_JSON.
# Writes $CFGDIR/<TAG>_cfg.py and $CFGDIR/jobs.txt ("TAG, cpus, memory, cfg").
set -e
for v in CFGDIR CMSSW_SRC GOLDEN_JSON; do [ -n "${!v}" ] || { echo "set $v" >&2; exit 2; }; done
CFG=$CFGDIR; mkdir -p $CFG
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd $CMSSW_SRC && eval $(scram runtime -sh) && cd $CFG
while read TAG KIND ERA COND THR INPUT; do
  [ -z "$TAG" ] && continue
  if [ "$KIND" = mc ]; then OPTS="--mc --conditions $COND --datatier NANOAODSIM --eventcontent NANOAODSIM"
  else OPTS="--data --conditions $COND --datatier NANOAOD --eventcontent NANOAOD"; fi
  cmsDriver.py $KIND --step NANO $OPTS --scenario pp --era $ERA -n -1 --no_exec \
    --filein $INPUT --fileout file:${TAG}.root --python_filename ${TAG}_cfg.py > ${TAG}_cfg.driver.log 2>&1
  python3 - ${TAG}_cfg.py $KIND $GOLDEN_JSON <<"PY"
import sys
cfg, kind, golden = sys.argv[1:4]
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
ins += """from SIDMNano.MiniAODDSA.arbitrated_links_cff import add_arbitrated_link_tables
process = add_arbitrated_link_tables(process)
# the producer in the production layout, scaled windows, as separate tables (oracle)
process.prodDSAMuonTable = process.miniAODDSAMuonTable.clone(name = "DSAMuonProd", extension = False, layout = "production",
    windowScalePt = 20., writeAux = False, writeDiagnosticsV2 = False, definitionTag = "ws20 oracle")
process.prodMuonExtTable = process.miniAODMuonExtendedTable.clone(name = "MuonProd", extension = False, layout = "production",
    writeDiagnosticsV2 = False, definitionTag = "ws20 oracle")
process.miniAODDSATask.add(process.prodDSAMuonTable, process.prodMuonExtTable)
# skims
import HLTrigger.HLTfilters.hltHighLevel_cfi as hlt
process.zHlt = hlt.hltHighLevel.clone(HLTPaths = ["HLT_IsoMu24_v*"], throw = False)
process.jpsiHlt = hlt.hltHighLevel.clone(HLTPaths = ["HLT_Dimuon25_Jpsi_v*"], throw = False)
process.zMu = cms.EDFilter("PATMuonRefSelector", src = cms.InputTag("slimmedMuons"), cut = cms.string("pt > 19"))
process.zCount = cms.EDFilter("PATCandViewCountFilter", src = cms.InputTag("zMu"), minNumber = cms.uint32(2), maxNumber = cms.uint32(999))
process.jpsiMu = cms.EDFilter("PATMuonRefSelector", src = cms.InputTag("slimmedMuons"), cut = cms.string("pt > 4.5"))
process.jpsiCount = cms.EDFilter("PATCandViewCountFilter", src = cms.InputTag("jpsiMu"), minNumber = cms.uint32(2), maxNumber = cms.uint32(999))
process.zSkim = cms.Path(process.zHlt + process.zMu + process.zCount)
process.jpsiSkim = cms.Path(process.jpsiHlt + process.jpsiMu + process.jpsiCount)
process.schedule.insert(0, process.zSkim)
process.schedule.insert(1, process.jpsiSkim)
for _o in ("NANOAODoutput", "NANOAODSIMoutput"):
    if hasattr(process, _o):
        getattr(process, _o).SelectEvents = cms.untracked.PSet(SelectEvents = cms.vstring("zSkim", "jpsiSkim"))
"""
if kind == "data":
    ins += ("import FWCore.PythonUtilities.LumiList as LumiList\n"
            "process.source.lumisToProcess = LumiList.LumiList(filename = '%s').getVLuminosityBlockRange()\n" % golden)
ins += "process.options.numberOfThreads = 1\nprocess.options.numberOfStreams = 0\nprocess.options.wantSummary = True\n"
open(cfg, "w").write(text.replace(anchor, ins + anchor))
PY
  sed -i "s/^process.options.numberOfThreads = 1$/process.options.numberOfThreads = ${THR}/" ${TAG}_cfg.py
  echo "$TAG, $THR, 6000MB, ${TAG}_cfg.py" >> jobs.txt
done
