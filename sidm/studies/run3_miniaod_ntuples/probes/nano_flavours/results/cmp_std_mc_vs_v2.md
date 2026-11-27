# Branch comparison standard nano on central MiniAOD (MC) vs v2 EXONanoAOD 2024

- reference: `branches/v2_exonano_2024_4Mu_100_0p25_2p0_j000.csv` (2589 branches)
- test: `branches/std_mc.csv` (2013 branches); common 2013

## Collections of the reference absent from the test

- **DSAMuon** (57 branches): DSAMuon_charge, DSAMuon_chi2, DSAMuon_displacedID, DSAMuon_dxy, DSAMuon_dxyPVSigned, DSAMuon_dxyPVSignedErr, DSAMuon_dxyPVTraj, DSAMuon_dxyPVTrajErr, DSAMuon_dz, DSAMuon_dzPV, DSAMuon_dzPVErr, DSAMuon_eta ...
- **DSAMuonVertex** (50 branches): DSAMuonVertex_chi2, DSAMuonVertex_dR, DSAMuonVertex_dRprox, DSAMuonVertex_dca, DSAMuonVertex_dcaStatus, DSAMuonVertex_dcax, DSAMuonVertex_dcay, DSAMuonVertex_dcaz, DSAMuonVertex_displacedTrackIso03Dimuon1, DSAMuonVertex_displacedTrackIso03Dimuon2, DSAMuonVertex_displacedTrackIso03Muon1, DSAMuonVertex_displacedTrackIso03Muon2 ...
- **DSAMuonVertexRefittedTracks** (25 branches): DSAMuonVertexRefittedTracks_charge, DSAMuonVertexRefittedTracks_chi2, DSAMuonVertexRefittedTracks_dxyPVSigned, DSAMuonVertexRefittedTracks_dxyPVSignedErr, DSAMuonVertexRefittedTracks_dxyPVTraj, DSAMuonVertexRefittedTracks_dxyPVTrajErr, DSAMuonVertexRefittedTracks_dzPV, DSAMuonVertexRefittedTracks_dzPVErr, DSAMuonVertexRefittedTracks_eta, DSAMuonVertexRefittedTracks_etaErr, DSAMuonVertexRefittedTracks_idx, DSAMuonVertexRefittedTracks_ip3DPVSigned ...
- **DispJetElectron** (3 branches): DispJetElectron_idx, DispJetElectron_lIVF_match, nDispJetElectron
- **DispJetElectronTrk** (14 branches): DispJetElectronTrk_IVF_trackE, DispJetElectronTrk_IVF_trackcharge, DispJetElectronTrk_IVF_trackdxy, DispJetElectronTrk_IVF_trackdz, DispJetElectronTrk_IVF_trackelid, DispJetElectronTrk_IVF_tracketa, DispJetElectronTrk_IVF_trackphi, DispJetElectronTrk_IVF_trackpt, DispJetElectronTrk_IVF_tracksignedIP2D, DispJetElectronTrk_IVF_tracksignedIP2Dsig, DispJetElectronTrk_IVF_tracksignedIP3D, DispJetElectronTrk_IVF_tracksignedIP3Dsig ...
- **DispJetElectronVtx** (20 branches): DispJetElectronVtx_IVF_E, DispJetElectronVtx_IVF_chi2, DispJetElectronVtx_IVF_cx, DispJetElectronVtx_IVF_cy, DispJetElectronVtx_IVF_cz, DispJetElectronVtx_IVF_df, DispJetElectronVtx_IVF_elid, DispJetElectronVtx_IVF_eta, DispJetElectronVtx_IVF_mass, DispJetElectronVtx_IVF_ntracks, DispJetElectronVtx_IVF_phi, DispJetElectronVtx_IVF_pt ...
- **DispJetMuon** (3 branches): DispJetMuon_idx, DispJetMuon_lIVF_match, nDispJetMuon
- **DispJetMuonTrk** (14 branches): DispJetMuonTrk_IVF_trackE, DispJetMuonTrk_IVF_trackcharge, DispJetMuonTrk_IVF_trackdxy, DispJetMuonTrk_IVF_trackdz, DispJetMuonTrk_IVF_tracketa, DispJetMuonTrk_IVF_trackmuid, DispJetMuonTrk_IVF_trackphi, DispJetMuonTrk_IVF_trackpt, DispJetMuonTrk_IVF_tracksignedIP2D, DispJetMuonTrk_IVF_tracksignedIP2Dsig, DispJetMuonTrk_IVF_tracksignedIP3D, DispJetMuonTrk_IVF_tracksignedIP3Dsig ...
- **DispJetMuonVtx** (20 branches): DispJetMuonVtx_IVF_E, DispJetMuonVtx_IVF_chi2, DispJetMuonVtx_IVF_cx, DispJetMuonVtx_IVF_cy, DispJetMuonVtx_IVF_cz, DispJetMuonVtx_IVF_df, DispJetMuonVtx_IVF_eta, DispJetMuonVtx_IVF_mass, DispJetMuonVtx_IVF_muid, DispJetMuonVtx_IVF_ntracks, DispJetMuonVtx_IVF_phi, DispJetMuonVtx_IVF_pt ...
- **ElectronVertex** (35 branches): ElectronVertex_chi2, ElectronVertex_dR, ElectronVertex_dca, ElectronVertex_dcaStatus, ElectronVertex_dcax, ElectronVertex_dcay, ElectronVertex_dcaz, ElectronVertex_etaRefit, ElectronVertex_hitsInFrontOfVert1, ElectronVertex_hitsInFrontOfVert2, ElectronVertex_isValid, ElectronVertex_massRefit ...
- **ElectronVertexRefittedTracks** (34 branches): ElectronVertexRefittedTracks_charge, ElectronVertexRefittedTracks_chi2, ElectronVertexRefittedTracks_dxyBS, ElectronVertexRefittedTracks_dxyBSErr, ElectronVertexRefittedTracks_dxyBSSigned, ElectronVertexRefittedTracks_dxyBSSignedErr, ElectronVertexRefittedTracks_dxyBSTraj, ElectronVertexRefittedTracks_dxyBSTrajErr, ElectronVertexRefittedTracks_dxyPVSigned, ElectronVertexRefittedTracks_dxyPVSignedErr, ElectronVertexRefittedTracks_dxyPVTraj, ElectronVertexRefittedTracks_dxyPVTrajErr ...
- **JetCHS** (41 branches): JetCHS_PNetRegPtRawCorr, JetCHS_PNetRegPtRawCorrNeutrino, JetCHS_PNetRegPtRawRes, JetCHS_area, JetCHS_btagPNetB, JetCHS_btagPNetCvB, JetCHS_btagPNetCvL, JetCHS_btagPNetCvNotB, JetCHS_btagPNetQvG, JetCHS_btagPNetTauVJet, JetCHS_chEmEF, JetCHS_chFPV0EF ...
- **PatDSAMuonVertex** (50 branches): PatDSAMuonVertex_chi2, PatDSAMuonVertex_dR, PatDSAMuonVertex_dRprox, PatDSAMuonVertex_dca, PatDSAMuonVertex_dcaStatus, PatDSAMuonVertex_dcax, PatDSAMuonVertex_dcay, PatDSAMuonVertex_dcaz, PatDSAMuonVertex_displacedTrackIso03Dimuon1, PatDSAMuonVertex_displacedTrackIso03Dimuon2, PatDSAMuonVertex_displacedTrackIso03Muon1, PatDSAMuonVertex_displacedTrackIso03Muon2 ...
- **PatDSAMuonVertexRefittedTracks** (25 branches): PatDSAMuonVertexRefittedTracks_charge, PatDSAMuonVertexRefittedTracks_chi2, PatDSAMuonVertexRefittedTracks_dxyPVSigned, PatDSAMuonVertexRefittedTracks_dxyPVSignedErr, PatDSAMuonVertexRefittedTracks_dxyPVTraj, PatDSAMuonVertexRefittedTracks_dxyPVTrajErr, PatDSAMuonVertexRefittedTracks_dzPV, PatDSAMuonVertexRefittedTracks_dzPVErr, PatDSAMuonVertexRefittedTracks_eta, PatDSAMuonVertexRefittedTracks_etaErr, PatDSAMuonVertexRefittedTracks_idx, PatDSAMuonVertexRefittedTracks_ip3DPVSigned ...
- **PatMuonVertex** (50 branches): PatMuonVertex_chi2, PatMuonVertex_dR, PatMuonVertex_dRprox, PatMuonVertex_dca, PatMuonVertex_dcaStatus, PatMuonVertex_dcax, PatMuonVertex_dcay, PatMuonVertex_dcaz, PatMuonVertex_displacedTrackIso03Dimuon1, PatMuonVertex_displacedTrackIso03Dimuon2, PatMuonVertex_displacedTrackIso03Muon1, PatMuonVertex_displacedTrackIso03Muon2 ...
- **PatMuonVertexRefittedTracks** (25 branches): PatMuonVertexRefittedTracks_charge, PatMuonVertexRefittedTracks_chi2, PatMuonVertexRefittedTracks_dxyPVSigned, PatMuonVertexRefittedTracks_dxyPVSignedErr, PatMuonVertexRefittedTracks_dxyPVTraj, PatMuonVertexRefittedTracks_dxyPVTrajErr, PatMuonVertexRefittedTracks_dzPV, PatMuonVertexRefittedTracks_dzPVErr, PatMuonVertexRefittedTracks_eta, PatMuonVertexRefittedTracks_etaErr, PatMuonVertexRefittedTracks_idx, PatMuonVertexRefittedTracks_ip3DPVSigned ...
- **cscMDSCluster** (19 branches): cscMDSCluster_avgStation, cscMDSCluster_eta, cscMDSCluster_nMB1dtSeg, cscMDSCluster_nME11, cscMDSCluster_nME12, cscMDSCluster_nRB1hit, cscMDSCluster_nRE12hit, cscMDSCluster_nStation, cscMDSCluster_phi, cscMDSCluster_size, cscMDSCluster_time, cscMDSCluster_timeSpread ...
- **cscMDSClusterRechits** (17 branches): cscMDSClusterRechits_Chamber, cscMDSClusterRechits_E, cscMDSClusterRechits_Eta, cscMDSClusterRechits_HitWire, cscMDSClusterRechits_IChamber, cscMDSClusterRechits_NStrips, cscMDSClusterRechits_NWireGroups, cscMDSClusterRechits_Phi, cscMDSClusterRechits_Quality, cscMDSClusterRechits_Station, cscMDSClusterRechits_Tpeak, cscMDSClusterRechits_Twire ...
- **dtMDSCluster** (14 branches): dtMDSCluster_avgStation, dtMDSCluster_bx, dtMDSCluster_eta, dtMDSCluster_nRB1hit, dtMDSCluster_nRPC, dtMDSCluster_nStation, dtMDSCluster_phi, dtMDSCluster_size, dtMDSCluster_uniqueChamber, dtMDSCluster_wheel, dtMDSCluster_x, dtMDSCluster_y ...
- **dtMDSClusterRechits** (11 branches): dtMDSClusterRechits_Eta, dtMDSClusterRechits_Layer, dtMDSClusterRechits_Phi, dtMDSClusterRechits_Sector, dtMDSClusterRechits_Station, dtMDSClusterRechits_SuperLayer, dtMDSClusterRechits_Wheel, dtMDSClusterRechits_X, dtMDSClusterRechits_Y, dtMDSClusterRechits_Z, ndtMDSClusterRechits

## Columns absent from collections that are present

- **Flag** (1): Flag_trackingFailureFilter
- **GenPart** (6): GenPart_px, GenPart_py, GenPart_pz, GenPart_vx, GenPart_vy, GenPart_vz
- **Muon** (42): Muon_CQChi2Position, Muon_CQTrackKink, Muon_dxyPVSigned, Muon_dxyPVSignedErr, Muon_dxyPVTraj, Muon_dxyPVTrajErr, Muon_dzPV, Muon_dzPVErr, Muon_globalTrackNormalizedChi2, Muon_idx, Muon_innerEta, Muon_innerPhi, Muon_innerPt, Muon_innerTrackValidFraction, Muon_innerVx, Muon_innerVy, Muon_innerVz, Muon_ip3DPVSigned, Muon_ip3DPVSignedErr, Muon_jetFatIdx, Muon_jetPtRatio, Muon_jetPtRel, Muon_jetSelectedChargedMultiplicity, Muon_jetSubIdx, Muon_normChi2, Muon_numberInnerHits, Muon_numberInnerHitsMissing, Muon_numberOfMatchedStation, Muon_numberOfValidPixelHits, Muon_numberOfValidTrackerHits, Muon_outerEta, Muon_outerPhi, Muon_relIso0p4, Muon_trackerLayersWithMeasurement, Muon_trkNumCSCHits, Muon_trkNumDTHits, Muon_trkNumHits, Muon_trkNumPixelHits, Muon_trkNumPlanes, Muon_trkNumTrkLayers, Muon_trkPt, Muon_trkPtErr

## Collections in the test absent from the reference


## Columns in the test absent from the reference (collections present in both)


## Checklist (present in test / present in reference)

| item | test | reference |
|---|---|---|
| DSAMuon_pt | False | True |
| DSAMuon_eta | False | True |
| DSAMuon_phi | False | True |
| DSAMuon_charge | False | True |
| DSAMuon_dxy | False | True |
| DSAMuon_dz | False | True |
| DSAMuon_dxyPVSignedErr | False | True |
| DSAMuon_ptErr | False | True |
| DSAMuon_normChi2 | False | True |
| DSAMuon_trkNumPlanes | False | True |
| DSAMuon_trkNumHits | False | True |
| DSAMuon_trkNumDTHits | False | True |
| DSAMuon_trkNumCSCHits | False | True |
| DSAMuon_trkNumPixelHits | False | False |
| DSAMuon_nSegments | False | True |
| DSAMuon_nDTSegments | False | True |
| DSAMuon_nCSCSegments | False | True |
| DSAMuon_displacedID | False | True |
| DSAMuon_muonMatch1 | False | True |
| DSAMuon_muonMatch2 | False | True |
| DSAMuon_muonMatch3 | False | True |
| DSAMuon_muonMatch4 | False | True |
| DSAMuon_muonMatch5 | False | True |
| DSAMuon_muonMatch1idx | False | True |
| DSAMuon_muonMatch2idx | False | True |
| DSAMuon_muonMatch3idx | False | True |
| DSAMuon_muonMatch4idx | False | True |
| DSAMuon_muonMatch5idx | False | True |
| GenPart_vx | False | True |
| GenPart_vy | False | True |
| GenPart_vz | False | True |
| HLT_DoubleL2Mu23NoVtx_2Cha | True | True |
| HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed | True | True |
| HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4 | True | True |
| HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4 | True | True |
| HLT_DoubleL2Mu23NoVtx_2Cha_NoL2Matched | False | False |
| HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed_NoL2Matched | False | False |
| Muon: number of branches | 78 | 120 |
| Muon: reference branches absent from test | Muon_CQChi2Position, Muon_CQTrackKink, Muon_dxyPVSigned, Muon_dxyPVSignedErr, Muon_dxyPVTraj, Muon_dxyPVTrajErr, Muon_dzPV, Muon_dzPVErr, Muon_globalTrackNormalizedChi2, Muon_idx, Muon_innerEta, Muon_innerPhi, Muon_innerPt, Muon_innerTrackValidFraction, Muon_innerVx, Muon_innerVy, Muon_innerVz, Muon_ip3DPVSigned, Muon_ip3DPVSignedErr, Muon_jetFatIdx, Muon_jetPtRatio, Muon_jetPtRel, Muon_jetSelectedChargedMultiplicity, Muon_jetSubIdx, Muon_normChi2, Muon_numberInnerHits, Muon_numberInnerHitsMissing, Muon_numberOfMatchedStation, Muon_numberOfValidPixelHits, Muon_numberOfValidTrackerHits, Muon_outerEta, Muon_outerPhi, Muon_relIso0p4, Muon_trackerLayersWithMeasurement, Muon_trkNumCSCHits, Muon_trkNumDTHits, Muon_trkNumHits, Muon_trkNumPixelHits, Muon_trkNumPlanes, Muon_trkNumTrkLayers, Muon_trkPt, Muon_trkPtErr | |
| Electron: number of branches | 75 | 75 |
| Photon: number of branches | 50 | 50 |
| PV: number of branches | 11 | 11 |
| BeamSpot: number of branches | 5 | 5 |
| Flag: number of branches | 27 | 28 |
| Flag: reference branches absent from test | Flag_trackingFailureFilter | |
| HLT: number of branches | 718 | 718 |
