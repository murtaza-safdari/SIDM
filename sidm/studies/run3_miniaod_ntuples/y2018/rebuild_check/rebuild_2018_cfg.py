"""The rebuilt cross-cleaning columns of the MiniAOD route on UL18 MiniAOD (CMSSW_16_0_10, SIDMNano built as in
../../cmssw/setup.sh). A validation configuration, not 2018 NANO: it writes only what the comparison with the
LLPNanoAOD columns needs.

  cmsRun rebuild_2018_cfg.py inputFiles=<MiniAOD> [inputFiles=...] outputFile=OUT.root windowScalePt=0|20 \
      [lumiJSON=lumis.json] [globalTag=GT] [maxEvents=N]

- era Run2_2018; global tag 106X_dataRun2_v36 (the RECO global tag of the 15Feb2022 pass) by default, for simulation
  the tag of its PAT step (106X_upgrade2018_realistic_v16_L1v1 for UL18 MiniAODv2);
- Muon: slimmedMuons passing the NanoAODv9 finalMuons cut, in slimmedMuons order, so that Muon rows and the muon
  indices of the segment matches are those of LLPNanoAOD (../README.md: 256283 of 256283 rows identical); pt, eta,
  phi, charge, and the PF muon extension of ../../cmssw (production layout: outerEta, outerPhi propagated);
- DSAMuon: pt, eta, phi, charge of displacedStandAloneMuons and the DSA table of ../../cmssw in the production layout
  (nSegments, nDTSegments, nCSCSegments, muonMatch1..5, muonMatch1..5idx, outerEta, outerPhi under the standard
  names), with the auxiliary table DSAMuonSeg (one row per DSA muon, PF muon among the first five, chamber, segment
  match: dx, dy of the propagated DSA track, flags) for the offline controls. UL MiniAOD holds no displaced PAT
  muons: their inputs are empty (timing columns -999).
"""
import json

import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from Configuration.Eras.Era_Run2_2018_cff import Run2_2018
from PhysicsTools.NanoAOD.common_cff import Var, CandVars
from PhysicsTools.NanoAOD.simpleCandidateFlatTableProducer_cfi import simpleCandidateFlatTableProducer
from PhysicsTools.NanoAOD.custom_exo_cff import DSAmuonsSimpleTable

opts = VarParsing("analysis")
opts.register("windowScalePt", -1., VarParsing.multiplicity.singleton, VarParsing.varType.float,
              "0 = definition G (fixed windows), 20 = its successor (no default on purpose)")
opts.register("lumiJSON", "", VarParsing.multiplicity.singleton, VarParsing.varType.string,
              "{run: [lumi, ...]} of the events to read; empty: all")
opts.register("definitionTag", "unspecified", VarParsing.multiplicity.singleton, VarParsing.varType.string,
              "written into the doc strings")
opts.register("globalTag", "106X_dataRun2_v36", VarParsing.multiplicity.singleton, VarParsing.varType.string,
              "global tag: the RECO tag of the data (default), or for simulation the tag of its PAT step")
opts.register("threads", 1, VarParsing.multiplicity.singleton, VarParsing.varType.int, "threads")
opts.parseArguments()
if opts.windowScalePt < 0:
    raise SystemExit("give windowScalePt (0 or 20)")

process = cms.Process("SIDMCHK", Run2_2018)
process.load("FWCore.MessageService.MessageLogger_cfi")
process.MessageLogger.cerr.FwkReport.reportEvery = 5000
process.load("Configuration.StandardSequences.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
from Configuration.AlCa.GlobalTag import GlobalTag  # noqa: E402
process.GlobalTag = GlobalTag(process.GlobalTag, opts.globalTag, "")

process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(opts.inputFiles))
if opts.lumiJSON:
    lumis = json.load(open(opts.lumiJSON))
    process.source.lumisToProcess = cms.untracked.VLuminosityBlockRange(
        ["%s:%d-%s:%d" % (r, l, r, l) for r in sorted(lumis) for l in lumis[r]])
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(opts.maxEvents))
process.options = cms.untracked.PSet(numberOfThreads=cms.untracked.uint32(opts.threads),
                                     numberOfStreams=cms.untracked.uint32(0),
                                     wantSummary=cms.untracked.bool(True))

# NanoAODv9 (CMSSW_10_6) finalMuons, as a copy so that the table producers get a std::vector<pat::Muon>
process.finalMuons = cms.EDFilter("PATMuonSelector",
    src=cms.InputTag("slimmedMuons"),
    cut=cms.string("pt > 15 || (pt > 3 && (passed('CutBasedIdLoose') || passed('SoftCutBasedId') || "
                   "passed('SoftMvaId') || passed('CutBasedIdGlobalHighPt') || passed('CutBasedIdTrkHighPt')))"),
    filter=cms.bool(False),
)
process.muonTable = simpleCandidateFlatTableProducer.clone(
    src="finalMuons", name="Muon", doc="slimmedMuons passing the NanoAODv9 Muon selection",
    variables=cms.PSet(CandVars),
)
process.dsaTable = DSAmuonsSimpleTable.clone()

process.load("TrackingTools.TransientTrack.TransientTrackBuilder_cfi")
process.load("TrackPropagation.SteppingHelixPropagator.SteppingHelixPropagatorAny_cfi")
process.load("TrackPropagation.SteppingHelixPropagator.SteppingHelixPropagatorAlong_cfi")
process.load("RecoMuon.DetLayers.muonDetLayerGeometry_cfi")
process.load("RecoTracker.TkDetLayers.trackerRecoGeometry_cfi")
from SIDMNano.MiniAODDSA.miniaod_dsa_cff import miniAODDSAMuonTable, miniAODMuonExtendedTable  # noqa: E402
process.dsaExtTable = miniAODDSAMuonTable.clone(
    name="DSAMuon", extension=True, muons="finalMuons",
    displacedMuons="", displacedMuonTrackExtras="",
    layout="production", writeAux=True, windowScalePt=opts.windowScalePt, definitionTag=opts.definitionTag,
)
process.muonExtTable = miniAODMuonExtendedTable.clone(
    name="Muon", extension=True, muons="finalMuons", jets="slimmedJets",
    layout="production", definitionTag=opts.definitionTag,
)

process.out = cms.OutputModule("NanoAODOutputModule",
    fileName=cms.untracked.string(opts.outputFile),
    outputCommands=cms.untracked.vstring("drop *", "keep nanoaodFlatTable_*Table*_*_*"),
    compressionLevel=cms.untracked.int32(4),
    compressionAlgorithm=cms.untracked.string("LZMA"),
)
process.task = cms.Task(process.finalMuons, process.muonTable, process.dsaTable, process.dsaExtTable,
                        process.muonExtTable)
process.p = cms.Path(process.task)
process.e = cms.EndPath(process.out)
