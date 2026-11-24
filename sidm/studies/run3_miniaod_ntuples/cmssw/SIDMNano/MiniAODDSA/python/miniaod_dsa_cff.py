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
    propagator = cms.string("SteppingHelixPropagatorAlong"),
    # definition G, frozen on the AOD jobs of S1 and S2 (ctau 100 mm, lumis 838, 843): |segment - propagated DSA|
    # local x, y window (cm), covering >= 99% of the DSA's own segments per station and pt bin; CSC segment count
    # sum over stations of ceil(valid CSC hits / 6), equal to the count of the track's CSC segments for every DSA
    # muon of those samples
    windowDTx = cms.double(3.),
    windowDTy = cms.double(5.),
    windowCSCx = cms.double(3.),
    windowCSCy = cms.double(5.),
    requireHitStation = cms.bool(True),
    cscCount = cms.string("ceil6"),
    writeAux = cms.bool(True),
    writeDiagnosticsV2 = cms.bool(False),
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
    propagator = cms.string("SteppingHelixPropagatorAlong"),
    writeDiagnosticsV2 = cms.bool(False),
)


def add_miniaod_dsa_tables(process, replace=False):
    """Add the two tables to the nano sequence.

    replace=False: side by side with the central EXO tables, as separate tables DSAMuonMA and MuonMA (one row per
    DSAMuon and per Muon, same order).
    replace=True: in place of the central DSAmuonsTable and PATmuonExtendedTable, as extensions of DSAMuon and Muon.
    """
    process.load("TrackingTools.TransientTrack.TransientTrackBuilder_cfi")
    process.load("TrackPropagation.SteppingHelixPropagator.SteppingHelixPropagatorAny_cfi")
    process.load("TrackPropagation.SteppingHelixPropagator.SteppingHelixPropagatorAlong_cfi")
    process.load("RecoMuon.DetLayers.muonDetLayerGeometry_cfi")
    process.load("RecoTracker.TkDetLayers.trackerRecoGeometry_cfi")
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


def add_lean_tables(process):
    """Standard NANO plus the DSA muon kinematics (central simple table) and the two tables, as extensions of DSAMuon and
    Muon, without the auxiliary rows: the content a MiniAOD-based production would add."""
    from PhysicsTools.NanoAOD.custom_exo_cff import DSAmuonsSimpleTable
    process.DSAmuonsSimpleTable = DSAmuonsSimpleTable.clone()
    process = add_miniaod_dsa_tables(process, replace=True)
    process.miniAODDSAMuonTable.writeAux = False
    process.miniAODDSATask.add(process.DSAmuonsSimpleTable)
    return process


def add_lean_diag_tables(process):
    """The lean configuration with the auxiliary table and the diagnostic columns for a successor of G."""
    process = add_lean_tables(process)
    process.miniAODDSAMuonTable.writeAux = True
    process.miniAODDSAMuonTable.writeDiagnosticsV2 = True
    process.miniAODMuonExtendedTable.writeDiagnosticsV2 = True
    return process


def add_diag_columns(process):
    """Switch the diagnostic columns on in tables already added (side-by-side configuration)."""
    process.miniAODDSAMuonTable.writeDiagnosticsV2 = True
    process.miniAODMuonExtendedTable.writeDiagnosticsV2 = True
    return process


def remove_aod_only_tables(process):
    """Remove the EXO tables whose inputs MiniAOD does not hold (DT and CSC rechits for the MDS clusters, generalTracks for the DSA vertex table)."""
    for label in ("cscMDSshowerTable", "dtMDSshowerTable", "DSAmuonVertexTable"):
        if hasattr(process, label):
            delattr(process, label)
    return process
