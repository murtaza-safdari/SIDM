"""Copy the events of the picked lumi sections of central MINIAOD files to a local file, all products kept.

cmsRun pick_cfg.py pairjson=das/pick_<pair>.json out=mini/<pair>.root [redirector=root://cmsxrootd.fnal.gov/]
The output holds exactly the events of `pick_lumis` that the MINIAOD files listed in `pick_mini` contain, with every
product of the input (outputCommands keep *), so later steps can run on the same MiniAOD content locally.
"""
import json

import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

opts = VarParsing()
opts.register("pairjson", "", VarParsing.multiplicity.singleton, VarParsing.varType.string, "pick_<pair>.json")
opts.register("out", "pick.root", VarParsing.multiplicity.singleton, VarParsing.varType.string, "output file")
opts.register("redirector", "root://cmsxrootd.fnal.gov/", VarParsing.multiplicity.singleton,
              VarParsing.varType.string, "xrootd redirector")
opts.parseArguments()
pick = json.load(open(opts.pairjson))

process = cms.Process("RCPICK")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.MessageLogger.cerr.FwkReport.reportEvery = 5000
process.source = cms.Source(
    "PoolSource",
    fileNames=cms.untracked.vstring([opts.redirector + f for f in pick["pick_mini"]]),
    lumisToProcess=cms.untracked.VLuminosityBlockRange([f"{r}:{l}-{r}:{l}" for r, l in pick["pick_lumis"]]),
)
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(-1))
process.out = cms.OutputModule("PoolOutputModule", fileName=cms.untracked.string(opts.out),
                               outputCommands=cms.untracked.vstring("keep *"))
process.e = cms.EndPath(process.out)
