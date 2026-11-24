"""Release check: a UL18 MiniAOD file read in the producer release, with the 2018 event setup.

  cmsRun release_check_cfg.py inputFiles=root://cmsxrootd-site.fnal.gov//store/data/... maxEvents=5

Reads displacedStandAloneMuons and slimmedMuons (EventContentAnalyzer with getData) and fetches the global
tracking geometry and the magnetic field (EventSetupRecordDataGetter) with era Run2_2018 and the Run 2 data
global tag of the release (autoCond run2_data).
"""
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from Configuration.Eras.Era_Run2_2018_cff import Run2_2018

opts = VarParsing("analysis")
opts.register("globalTag", "auto:run2_data", VarParsing.multiplicity.singleton, VarParsing.varType.string,
              "global tag (autoCond key or explicit tag)")
opts.parseArguments()

process = cms.Process("CHECK", Run2_2018)
process.load("FWCore.MessageService.MessageLogger_cfi")
process.MessageLogger.cerr.FwkReport.reportEvery = 1
process.load("Configuration.StandardSequences.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
from Configuration.AlCa.GlobalTag import GlobalTag  # noqa: E402
process.GlobalTag = GlobalTag(process.GlobalTag, opts.globalTag, "")

process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(opts.inputFiles))
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(opts.maxEvents))

process.content = cms.EDAnalyzer(
    "EventContentAnalyzer",
    getData=cms.untracked.bool(True),
    getDataForModuleLabels=cms.untracked.vstring("displacedStandAloneMuons", "slimmedMuons"),
    listContent=cms.untracked.bool(True),
)
process.esget = cms.EDAnalyzer(
    "EventSetupRecordDataGetter",
    toGet=cms.VPSet(
        cms.PSet(record=cms.string("GlobalTrackingGeometryRecord"), data=cms.vstring("GlobalTrackingGeometry")),
        cms.PSet(record=cms.string("IdealMagneticFieldRecord"), data=cms.vstring("MagneticField")),
    ),
    verbose=cms.untracked.bool(True),
)
process.p = cms.Path(process.content + process.esget)
