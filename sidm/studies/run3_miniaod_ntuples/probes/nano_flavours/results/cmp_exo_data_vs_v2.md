# Branch comparison EXO nano on central MiniAOD (data) vs v2 EXONanoAOD 2024 (MC, signal)

- reference: `branches/v2_exonano_2024_4Mu_100_0p25_2p0_j000.csv` (2589 branches)
- test: `branches/exo_data_stripped.csv` (2944 branches); common 2094

## Collections of the reference absent from the test

- **DSAMuonVertex** (50 branches): DSAMuonVertex_chi2, DSAMuonVertex_dR, DSAMuonVertex_dRprox, DSAMuonVertex_dca, DSAMuonVertex_dcaStatus, DSAMuonVertex_dcax, DSAMuonVertex_dcay, DSAMuonVertex_dcaz, DSAMuonVertex_displacedTrackIso03Dimuon1, DSAMuonVertex_displacedTrackIso03Dimuon2, DSAMuonVertex_displacedTrackIso03Muon1, DSAMuonVertex_displacedTrackIso03Muon2 ...
- **DSAMuonVertexRefittedTracks** (25 branches): DSAMuonVertexRefittedTracks_charge, DSAMuonVertexRefittedTracks_chi2, DSAMuonVertexRefittedTracks_dxyPVSigned, DSAMuonVertexRefittedTracks_dxyPVSignedErr, DSAMuonVertexRefittedTracks_dxyPVTraj, DSAMuonVertexRefittedTracks_dxyPVTrajErr, DSAMuonVertexRefittedTracks_dzPV, DSAMuonVertexRefittedTracks_dzPVErr, DSAMuonVertexRefittedTracks_eta, DSAMuonVertexRefittedTracks_etaErr, DSAMuonVertexRefittedTracks_idx, DSAMuonVertexRefittedTracks_ip3DPVSigned ...
- **FiducialMET** (2 branches): FiducialMET_phi, FiducialMET_pt
- **GenDressedLepton** (7 branches): GenDressedLepton_eta, GenDressedLepton_hasTauAnc, GenDressedLepton_mass, GenDressedLepton_pdgId, GenDressedLepton_phi, GenDressedLepton_pt, nGenDressedLepton
- **GenIsolatedPhoton** (5 branches): GenIsolatedPhoton_eta, GenIsolatedPhoton_mass, GenIsolatedPhoton_phi, GenIsolatedPhoton_pt, nGenIsolatedPhoton
- **GenJet** (9 branches): GenJet_eta, GenJet_hadronFlavour, GenJet_mass, GenJet_nBHadrons, GenJet_nCHadrons, GenJet_partonFlavour, GenJet_phi, GenJet_pt, nGenJet
- **GenJetAK8** (9 branches): GenJetAK8_eta, GenJetAK8_hadronFlavour, GenJetAK8_mass, GenJetAK8_nBHadrons, GenJetAK8_nCHadrons, GenJetAK8_partonFlavour, GenJetAK8_phi, GenJetAK8_pt, nGenJetAK8
- **GenMET** (2 branches): GenMET_phi, GenMET_pt
- **GenPart** (16 branches): GenPart_eta, GenPart_genPartIdxMother, GenPart_iso, GenPart_mass, GenPart_pdgId, GenPart_phi, GenPart_pt, GenPart_px, GenPart_py, GenPart_pz, GenPart_status, GenPart_statusFlags ...
- **GenProton** (6 branches): GenProton_isPU, GenProton_px, GenProton_py, GenProton_pz, GenProton_vz, nGenProton
- **GenVisTau** (8 branches): GenVisTau_charge, GenVisTau_eta, GenVisTau_genPartIdxMother, GenVisTau_mass, GenVisTau_phi, GenVisTau_pt, GenVisTau_status, nGenVisTau
- **GenVtx** (4 branches): GenVtx_t0, GenVtx_x, GenVtx_y, GenVtx_z
- **Generator** (9 branches): Generator_binvar, Generator_id1, Generator_id2, Generator_scalePDF, Generator_weight, Generator_x1, Generator_x2, Generator_xpdf1, Generator_xpdf2
- **HTXS** (19 branches): HTXS_Higgs_pt, HTXS_Higgs_y, HTXS_Mjj, HTXS_V_pt, HTXS_dPhijj, HTXS_njets25, HTXS_njets30, HTXS_ptHjj, HTXS_stage1_1_cat_pTjet25GeV, HTXS_stage1_1_cat_pTjet30GeV, HTXS_stage1_1_fine_cat_pTjet25GeV, HTXS_stage1_1_fine_cat_pTjet30GeV ...
- **L1simulation** (1 branches): L1simulation_step
- **LHE** (11 branches): LHE_AlphaS, LHE_HT, LHE_HTIncoming, LHE_Nb, LHE_Nc, LHE_Nglu, LHE_Njets, LHE_NpLO, LHE_NpNLO, LHE_Nuds, LHE_Vpt
- **LHEPart** (11 branches): LHEPart_eta, LHEPart_firstMotherIdx, LHEPart_incomingpz, LHEPart_lastMotherIdx, LHEPart_mass, LHEPart_pdgId, LHEPart_phi, LHEPart_pt, LHEPart_spin, LHEPart_status, nLHEPart
- **LHEPdfWeight** (1 branches): nLHEPdfWeight
- **LHEReweightingWeight** (1 branches): nLHEReweightingWeight
- **LHEScaleWeight** (1 branches): nLHEScaleWeight
- **LHEWeight** (1 branches): LHEWeight_originalXWGTUP
- **MC** (1 branches): MC_PFScouting
- **PSWeight** (1 branches): nPSWeight
- **PatDSAMuonVertex** (50 branches): PatDSAMuonVertex_chi2, PatDSAMuonVertex_dR, PatDSAMuonVertex_dRprox, PatDSAMuonVertex_dca, PatDSAMuonVertex_dcaStatus, PatDSAMuonVertex_dcax, PatDSAMuonVertex_dcay, PatDSAMuonVertex_dcaz, PatDSAMuonVertex_displacedTrackIso03Dimuon1, PatDSAMuonVertex_displacedTrackIso03Dimuon2, PatDSAMuonVertex_displacedTrackIso03Muon1, PatDSAMuonVertex_displacedTrackIso03Muon2 ...
- **PatDSAMuonVertexRefittedTracks** (25 branches): PatDSAMuonVertexRefittedTracks_charge, PatDSAMuonVertexRefittedTracks_chi2, PatDSAMuonVertexRefittedTracks_dxyPVSigned, PatDSAMuonVertexRefittedTracks_dxyPVSignedErr, PatDSAMuonVertexRefittedTracks_dxyPVTraj, PatDSAMuonVertexRefittedTracks_dxyPVTrajErr, PatDSAMuonVertexRefittedTracks_dzPV, PatDSAMuonVertexRefittedTracks_dzPVErr, PatDSAMuonVertexRefittedTracks_eta, PatDSAMuonVertexRefittedTracks_etaErr, PatDSAMuonVertexRefittedTracks_idx, PatDSAMuonVertexRefittedTracks_ip3DPVSigned ...
- **PatMuonVertex** (50 branches): PatMuonVertex_chi2, PatMuonVertex_dR, PatMuonVertex_dRprox, PatMuonVertex_dca, PatMuonVertex_dcaStatus, PatMuonVertex_dcax, PatMuonVertex_dcay, PatMuonVertex_dcaz, PatMuonVertex_displacedTrackIso03Dimuon1, PatMuonVertex_displacedTrackIso03Dimuon2, PatMuonVertex_displacedTrackIso03Muon1, PatMuonVertex_displacedTrackIso03Muon2 ...
- **PatMuonVertexRefittedTracks** (25 branches): PatMuonVertexRefittedTracks_charge, PatMuonVertexRefittedTracks_chi2, PatMuonVertexRefittedTracks_dxyPVSigned, PatMuonVertexRefittedTracks_dxyPVSignedErr, PatMuonVertexRefittedTracks_dxyPVTraj, PatMuonVertexRefittedTracks_dxyPVTrajErr, PatMuonVertexRefittedTracks_dzPV, PatMuonVertexRefittedTracks_dzPVErr, PatMuonVertexRefittedTracks_eta, PatMuonVertexRefittedTracks_etaErr, PatMuonVertexRefittedTracks_idx, PatMuonVertexRefittedTracks_ip3DPVSigned ...
- **Pileup** (7 branches): Pileup_gpudensity, Pileup_nPU, Pileup_nTrueInt, Pileup_pthatmax, Pileup_pudensity, Pileup_sumEOOT, Pileup_sumLOOT
- **SubGenJetAK8** (5 branches): SubGenJetAK8_eta, SubGenJetAK8_mass, SubGenJetAK8_phi, SubGenJetAK8_pt, nSubGenJetAK8
- **TauSpinner** (10 branches): TauSpinner_weight_cp_0, TauSpinner_weight_cp_0_alt, TauSpinner_weight_cp_0p25, TauSpinner_weight_cp_0p25_alt, TauSpinner_weight_cp_0p375, TauSpinner_weight_cp_0p375_alt, TauSpinner_weight_cp_0p5, TauSpinner_weight_cp_0p5_alt, TauSpinner_weight_cp_minus0p25, TauSpinner_weight_cp_minus0p25_alt
- **TrackGenJetAK4** (4 branches): TrackGenJetAK4_eta, TrackGenJetAK4_phi, TrackGenJetAK4_pt, nTrackGenJetAK4
- **cscMDSCluster** (19 branches): cscMDSCluster_avgStation, cscMDSCluster_eta, cscMDSCluster_nMB1dtSeg, cscMDSCluster_nME11, cscMDSCluster_nME12, cscMDSCluster_nRB1hit, cscMDSCluster_nRE12hit, cscMDSCluster_nStation, cscMDSCluster_phi, cscMDSCluster_size, cscMDSCluster_time, cscMDSCluster_timeSpread ...
- **cscMDSClusterRechits** (17 branches): cscMDSClusterRechits_Chamber, cscMDSClusterRechits_E, cscMDSClusterRechits_Eta, cscMDSClusterRechits_HitWire, cscMDSClusterRechits_IChamber, cscMDSClusterRechits_NStrips, cscMDSClusterRechits_NWireGroups, cscMDSClusterRechits_Phi, cscMDSClusterRechits_Quality, cscMDSClusterRechits_Station, cscMDSClusterRechits_Tpeak, cscMDSClusterRechits_Twire ...
- **dtMDSCluster** (14 branches): dtMDSCluster_avgStation, dtMDSCluster_bx, dtMDSCluster_eta, dtMDSCluster_nRB1hit, dtMDSCluster_nRPC, dtMDSCluster_nStation, dtMDSCluster_phi, dtMDSCluster_size, dtMDSCluster_uniqueChamber, dtMDSCluster_wheel, dtMDSCluster_x, dtMDSCluster_y ...
- **dtMDSClusterRechits** (11 branches): dtMDSClusterRechits_Eta, dtMDSClusterRechits_Layer, dtMDSClusterRechits_Phi, dtMDSClusterRechits_Sector, dtMDSClusterRechits_Station, dtMDSClusterRechits_SuperLayer, dtMDSClusterRechits_Wheel, dtMDSClusterRechits_X, dtMDSClusterRechits_Y, dtMDSClusterRechits_Z, ndtMDSClusterRechits

## Columns absent from collections that are present

- **(event-level)** (12): LHEPdfWeight, LHEReweightingWeight, LHEScaleWeight, PSWeight, TrackGenJetAK4Njets10, TrackGenJetAK4Njets2, TrackGenJetAK4Njets5, TrackGenJetSoftActivityHT10, TrackGenJetSoftActivityHT2, TrackGenJetSoftActivityHT5, genTtbarId, genWeight
- **DST** (5): DST_PFScouting_CICADALoose, DST_PFScouting_CICADAMedium, DST_PFScouting_CICADATight, DST_PFScouting_CICADAVLoose, DST_PFScouting_CICADAVTight
- **Electron** (2): Electron_genPartFlav, Electron_genPartIdx
- **FatJet** (2): FatJet_genJetAK8Idx, FatJet_hadronFlavour
- **Flag** (1): Flag_trackingFailureFilter
- **Jet** (3): Jet_genJetIdx, Jet_hadronFlavour, Jet_partonFlavour
- **JetCHS** (3): JetCHS_genJetIdx, JetCHS_hadronFlavour, JetCHS_partonFlavour
- **L1**: 16 names absent (trigger-menu dependent; full list in the JSON)
- **LowPtElectron** (2): LowPtElectron_genPartFlav, LowPtElectron_genPartIdx
- **Muon** (2): Muon_genPartFlav, Muon_genPartIdx
- **Photon** (2): Photon_genPartFlav, Photon_genPartIdx
- **SubJet** (4): SubJet_hadronFlavour, SubJet_nBHadrons, SubJet_nCHadrons, SubJet_subGenJetAK8Idx
- **Tau** (2): Tau_genPartFlav, Tau_genPartIdx
- **boostedTau** (2): boostedTau_genPartFlav, boostedTau_genPartIdx

## Collections in the test absent from the reference

- **PPSLocalTrack** (9 branches)
- **Proton** (10 branches)
- **nProton** (2 branches)

## Columns in the test absent from the reference (collections present in both)

- **Flag** (28): Flag_BadChargedCandidateFilter_pRECO, Flag_BadChargedCandidateSummer16Filter_pRECO, Flag_BadPFMuonDzFilter_pRECO, Flag_BadPFMuonFilter_pRECO, Flag_BadPFMuonSummer16Filter_pRECO, Flag_CSCTightHalo2015Filter_pRECO, Flag_CSCTightHaloFilter_pRECO, Flag_CSCTightHaloTrkMuUnvetoFilter_pRECO, Flag_EcalDeadCellBoundaryEnergyFilter_pRECO, Flag_EcalDeadCellTriggerPrimitiveFilter_pRECO, Flag_HBHENoiseFilter_pRECO, Flag_HBHENoiseIsoFilter_pRECO, Flag_HcalStripHaloFilter_pRECO, Flag_METFilters, Flag_chargedHadronTrackResolutionFilter_pRECO, Flag_ecalBadCalibFilter_pRECO, Flag_ecalLaserCorrFilter_pRECO, Flag_eeBadScFilter_pRECO, Flag_globalSuperTightHalo2016Filter_pRECO, Flag_globalTightHalo2016Filter_pRECO, Flag_goodVertices_pRECO, Flag_hcalLaserEventFilter_pRECO, Flag_hfNoisyHitsFilter_pRECO, Flag_muonBadTrackFilter_pRECO, Flag_trkPOGFilters_pRECO, Flag_trkPOG_logErrorTooManyClusters_pRECO, Flag_trkPOG_manystripclus53X_pRECO, Flag_trkPOG_toomanystripclus53X_pRECO
- **L1**: 801 names (trigger-menu dependent)

## Checklist (present in test / present in reference)

| item | test | reference |
|---|---|---|
| DSAMuon_pt | True | True |
| DSAMuon_eta | True | True |
| DSAMuon_phi | True | True |
| DSAMuon_charge | True | True |
| DSAMuon_dxy | True | True |
| DSAMuon_dz | True | True |
| DSAMuon_dxyPVSignedErr | True | True |
| DSAMuon_ptErr | True | True |
| DSAMuon_normChi2 | True | True |
| DSAMuon_trkNumPlanes | True | True |
| DSAMuon_trkNumHits | True | True |
| DSAMuon_trkNumDTHits | True | True |
| DSAMuon_trkNumCSCHits | True | True |
| DSAMuon_trkNumPixelHits | False | False |
| DSAMuon_nSegments | True | True |
| DSAMuon_nDTSegments | True | True |
| DSAMuon_nCSCSegments | True | True |
| DSAMuon_displacedID | True | True |
| DSAMuon_muonMatch1 | True | True |
| DSAMuon_muonMatch2 | True | True |
| DSAMuon_muonMatch3 | True | True |
| DSAMuon_muonMatch4 | True | True |
| DSAMuon_muonMatch5 | True | True |
| DSAMuon_muonMatch1idx | True | True |
| DSAMuon_muonMatch2idx | True | True |
| DSAMuon_muonMatch3idx | True | True |
| DSAMuon_muonMatch4idx | True | True |
| DSAMuon_muonMatch5idx | True | True |
| GenPart_vx | False | True |
| GenPart_vy | False | True |
| GenPart_vz | False | True |
| HLT_DoubleL2Mu23NoVtx_2Cha | True | True |
| HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed | True | True |
| HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4 | True | True |
| HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4 | True | True |
| HLT_DoubleL2Mu23NoVtx_2Cha_NoL2Matched | False | False |
| HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed_NoL2Matched | False | False |
| Muon: number of branches | 118 | 120 |
| Muon: reference branches absent from test | Muon_genPartFlav, Muon_genPartIdx | |
| Electron: number of branches | 73 | 75 |
| Electron: reference branches absent from test | Electron_genPartFlav, Electron_genPartIdx | |
| Photon: number of branches | 48 | 50 |
| Photon: reference branches absent from test | Photon_genPartFlav, Photon_genPartIdx | |
| PV: number of branches | 11 | 11 |
| BeamSpot: number of branches | 5 | 5 |
| Flag: number of branches | 55 | 28 |
| Flag: reference branches absent from test | Flag_trackingFailureFilter | |
| HLT: number of branches | 718 | 718 |

## Collections added by the EXO customisation (in test, not in the standard nano of the same input)

- **Muon** (42)
- **DSAMuon** (57)
- **ElectronVertex** (35)
- **DispJetElectronVtx** (20)
- **ElectronVertexRefittedTracks** (34)
- **DispJetMuonVtx** (20)
- **DispJetElectronTrk** (14)
- **JetCHS** (38)
- **DispJetMuon** (3)
- **DispJetMuonTrk** (14)
- **DispJetElectron** (3)

Standard-nano branches absent from the test: 0 
