import FWCore.ParameterSet.Config as cms

# Tables of DSA muons and PF muons that can be made from MiniAOD: copies of the central DSAMuonTableProducer and
# MuonExtendedTableProducer (PhysicsTools/NanoAOD, CMSSW_16_0_10) with the segment information rebuilt from the
# displaced PAT muons (see plugins/MiniAODDSAMuonTableProducer.cc).

miniAODDSAMuonTable = cms.EDProducer("MiniAODDSAMuonTableProducer",
    name = cms.string("DSAMuonMA"),
    extension = cms.bool(False),
    dsaMuons = cms.InputTag("displacedStandAloneMuons"),
    muons = cms.InputTag("linkedObjects", "muons"),
    displacedMuons = cms.InputTag("slimmedDisplacedMuons"),
    displacedMuonTrackExtras = cms.InputTag("slimmedDisplacedMuonTrackExtras"),
    primaryVertex = cms.InputTag("offlineSlimmedPrimaryVertices"),
    beamspot = cms.InputTag("offlineBeamSpot"),
)

miniAODMuonExtendedTable = cms.EDProducer("MiniAODMuonExtendedTableProducer",
    name = cms.string("MuonMA"),
    extension = cms.bool(False),
    rho = cms.InputTag("fixedGridRhoFastjetAll"),
    muons = cms.InputTag("linkedObjects", "muons"),
    primaryVertex = cms.InputTag("offlineSlimmedPrimaryVertices"),
    beamspot = cms.InputTag("offlineBeamSpot"),
    jets = cms.InputTag("linkedObjects", "jets"),
    jetsFat = cms.InputTag("slimmedJetsAK8"),
    jetsSub = cms.InputTag("slimmedJetsAK8PFPuppiSoftDropPacked", "SubJets"),
)


def add_miniaod_dsa_tables(process, replace=False):
    """Add the two tables to the nano sequence.

    replace=False: side by side with the central EXO tables, as separate tables DSAMuonMA and MuonMA (one row per
    DSAMuon and per Muon, same order).
    replace=True: in place of the central DSAmuonsTable and PATmuonExtendedTable, as extensions of DSAMuon and Muon.
    """
    process.load("TrackingTools.TransientTrack.TransientTrackBuilder_cfi")
    process.load("TrackPropagation.SteppingHelixPropagator.SteppingHelixPropagatorAny_cfi")
    process.miniAODDSAMuonTable = miniAODDSAMuonTable.clone()
    process.miniAODMuonExtendedTable = miniAODMuonExtendedTable.clone()
    if replace:
        process.miniAODDSAMuonTable.name = "DSAMuon"
        process.miniAODDSAMuonTable.extension = True
        process.miniAODMuonExtendedTable.name = "Muon"
        process.miniAODMuonExtendedTable.extension = True
        for label in ("DSAmuonsTable", "PATmuonExtendedTable"):
            if hasattr(process, label):
                delattr(process, label)
    process.miniAODDSATask = cms.Task(process.miniAODDSAMuonTable, process.miniAODMuonExtendedTable)
    process.nanoTableTaskCommon.add(process.miniAODDSATask)
    return process


def remove_aod_only_tables(process):
    """Remove the EXO tables whose inputs MiniAOD does not hold (DT and CSC rechits for the MDS clusters, generalTracks for the DSA vertex table)."""
    for label in ("cscMDSshowerTable", "dtMDSshowerTable", "DSAmuonVertexTable"):
        if hasattr(process, label):
            delattr(process, label)
    return process
