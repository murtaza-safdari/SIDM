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
    # both half-widths times max(1, windowScalePt / pT of the DSA muon): 0 = definition G (2da1fcd0), 20 = its successor
    windowScalePt = cms.double(0.),
    layout = cms.string("full"),
    definitionTag = cms.string("unspecified"),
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
    layout = cms.string("full"),
    definitionTag = cms.string("unspecified"),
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


def _is_mc(process):
    return hasattr(process, "nanoSequenceMC") and process.schedule.contains(process.nanoSequenceMC)


def add_production_tables(process, windowScalePt, definitionTag, diagnostics=False):
    """Standard NANO plus what SIDM reads from the EXO customisation: the DSA muon kinematics and the central PF muon
    extension (simple tables), the generator vertex and momentum precision (MC), and the two tables in the production
    layout, as extensions of DSAMuon and Muon: the definition under the standard names (DSAMuon_nSegments,
    nDTSegments, nCSCSegments, muonMatch1..5, muonMatch1..5idx, outerEta, outerPhi; Muon_outerEta, outerPhi) and the
    counters. windowScalePt: 0 = definition G, 20 = its successor (no default on purpose). diagnostics=True adds the
    auxiliary table DSAMuonSeg and the diagnostic columns."""
    from PhysicsTools.NanoAOD.custom_exo_cff import DSAmuonsSimpleTable, PATmuonExtendedSimpleTable, update_genParticleTable
    process.DSAmuonsSimpleTable = DSAmuonsSimpleTable.clone()
    process.PATmuonExtendedSimpleTable = PATmuonExtendedSimpleTable.clone()
    process = add_miniaod_dsa_tables(process, replace=True)
    for t in (process.miniAODDSAMuonTable, process.miniAODMuonExtendedTable):
        t.layout = "production"
        t.definitionTag = definitionTag
        t.writeDiagnosticsV2 = diagnostics
    process.miniAODDSAMuonTable.windowScalePt = float(windowScalePt)
    process.miniAODDSAMuonTable.writeAux = diagnostics
    process.miniAODDSATask.add(process.DSAmuonsSimpleTable, process.PATmuonExtendedSimpleTable)
    if _is_mc(process):
        process = update_genParticleTable(process)
    return process


def add_lean_diag_tables(process, windowScalePt, definitionTag="unspecified"):
    """Development layout: standard NANO, the DSA kinematics, and the two tables in the full layout as extensions of
    DSAMuon and Muon (the sets under their prefixes, G_*, ref_*, ex_*, rb3_*, gOuter*), with the auxiliary table and
    the diagnostic columns. The central algorithm's columns keep their standard names and hold its MiniAOD defaults:
    not for analysis."""
    from PhysicsTools.NanoAOD.custom_exo_cff import DSAmuonsSimpleTable
    process.DSAmuonsSimpleTable = DSAmuonsSimpleTable.clone()
    process = add_miniaod_dsa_tables(process, replace=True)
    process.miniAODDSATask.add(process.DSAmuonsSimpleTable)
    process.miniAODDSAMuonTable.windowScalePt = float(windowScalePt)
    process.miniAODDSAMuonTable.definitionTag = definitionTag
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
