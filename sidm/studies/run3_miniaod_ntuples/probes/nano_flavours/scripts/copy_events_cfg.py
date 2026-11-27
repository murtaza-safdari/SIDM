# Copy the first N events of a central MiniAOD file to a local file, all products kept,
# so that the NANO timing below is not affected by remote reads.
# usage: cmsRun copy_events_cfg.py inputFiles=<LFN or URL> outputFile=<local.root> maxEvents=<N>
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
opts = VarParsing('analysis')
opts.parseArguments()
process = cms.Process("COPY")
process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(opts.inputFiles))
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(opts.maxEvents))
process.out = cms.OutputModule("PoolOutputModule", fileName=cms.untracked.string(opts.outputFile))
process.e = cms.EndPath(process.out)
