# Branch comparison EXO nano on central MiniAOD (MC, DY) vs v2 EXONanoAOD 2024 (MC, signal)

- reference: `branches/v2_exonano_2024_4Mu_100_0p25_2p0_j000.csv` (2589 branches)
- test: `branches/exo_mc_stripped.csv` (2302 branches); common 2302

## Collections of the reference absent from the test

- **DSAMuonVertex** (50 branches): DSAMuonVertex_chi2, DSAMuonVertex_dR, DSAMuonVertex_dRprox, DSAMuonVertex_dca, DSAMuonVertex_dcaStatus, DSAMuonVertex_dcax, DSAMuonVertex_dcay, DSAMuonVertex_dcaz, DSAMuonVertex_displacedTrackIso03Dimuon1, DSAMuonVertex_displacedTrackIso03Dimuon2, DSAMuonVertex_displacedTrackIso03Muon1, DSAMuonVertex_displacedTrackIso03Muon2 ...
- **DSAMuonVertexRefittedTracks** (25 branches): DSAMuonVertexRefittedTracks_charge, DSAMuonVertexRefittedTracks_chi2, DSAMuonVertexRefittedTracks_dxyPVSigned, DSAMuonVertexRefittedTracks_dxyPVSignedErr, DSAMuonVertexRefittedTracks_dxyPVTraj, DSAMuonVertexRefittedTracks_dxyPVTrajErr, DSAMuonVertexRefittedTracks_dzPV, DSAMuonVertexRefittedTracks_dzPVErr, DSAMuonVertexRefittedTracks_eta, DSAMuonVertexRefittedTracks_etaErr, DSAMuonVertexRefittedTracks_idx, DSAMuonVertexRefittedTracks_ip3DPVSigned ...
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

## Collections in the test absent from the reference


## Columns in the test absent from the reference (collections present in both)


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
| GenPart_vx | True | True |
| GenPart_vy | True | True |
| GenPart_vz | True | True |
| HLT_DoubleL2Mu23NoVtx_2Cha | True | True |
| HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed | True | True |
| HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4 | True | True |
| HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4 | True | True |
| HLT_DoubleL2Mu23NoVtx_2Cha_NoL2Matched | False | False |
| HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed_NoL2Matched | False | False |
| Muon: number of branches | 120 | 120 |
| Electron: number of branches | 75 | 75 |
| Photon: number of branches | 50 | 50 |
| PV: number of branches | 11 | 11 |
| BeamSpot: number of branches | 5 | 5 |
| Flag: number of branches | 27 | 28 |
| Flag: reference branches absent from test | Flag_trackingFailureFilter | |
| HLT: number of branches | 718 | 718 |

## Collections added by the EXO customisation (in test, not in the standard nano of the same input)

- **DispJetElectron** (3)
- **DispJetMuonVtx** (20)
- **ElectronVertexRefittedTracks** (34)
- **DispJetElectronTrk** (14)
- **JetCHS** (41)
- **GenPart** (6)
- **DispJetMuonTrk** (14)
- **DSAMuon** (57)
- **DispJetElectronVtx** (20)
- **Muon** (42)
- **ElectronVertex** (35)
- **DispJetMuon** (3)

Standard-nano branches absent from the test: 0 
