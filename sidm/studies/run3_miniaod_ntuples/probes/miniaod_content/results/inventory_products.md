# Part A: products relevant to muons, tracks, hits, segments, vertices
Source: `edmDumpEventContent <file>` and `edmProvDump <file>` (CMSSW_15_0_22), listings in content/.

## 2024 data

- dataset: `/Muon0/Run2024F-MINIv6NANOv15-v1/MINIAOD`
- file: `/store/data/Run2024F/Muon0/MINIAOD/MINIv6NANOv15-v1/2520000/e3bbfc84-bf19-41d1-a8fd-d343831da14b.root` (7617 events)
- process history: LHC CMSSW_14_0_11_MULTIARCHS -> HLT CMSSW_14_0_11_MULTIARCHS -> RECO CMSSW_14_0_11 -> PAT CMSSW_15_0_2
- global tags: HLT `140X_dataRun3_HLT_v3`, RECO `140X_dataRun3_Prompt_v4`, PAT `150X_dataRun3_v2`
- products in file: 107; relevant below: 44

| type | label | instance | process |
|---|---|---|---|
| `BXVector<l1t::Muon>` | gmtStage2Digis | Muon | RECO |
| `reco::BeamSpot` | offlineBeamSpot |  | RECO |
| `reco::CSCHaloData` | CSCHaloData |  | RECO |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | RECO |
| `vector<reco::Conversion>` | gsfTracksOpenConversions | gsfTracksOpenConversions | RECO |
| `vector<reco::Track>` | displacedGlobalMuons |  | RECO |
| `vector<reco::Track>` | displacedStandAloneMuons |  | RECO |
| `vector<reco::Track>` | displacedTracks |  | RECO |
| `edm::Association<vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedMuonTrackExtras |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedMuons |  | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEBRecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEERecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedESRecHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | reducedEgamma | reducedHBHEHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HFRecHit,edm::StrictWeakOrdering<HFRecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HORecHit,edm::StrictWeakOrdering<HORecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVertices |  | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedMuonTrackExtras |  | PAT |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | PAT |
| `vector<pat::IsolatedTrack>` | isolatedTracks |  | PAT |
| `vector<pat::Muon>` | slimmedDisplacedMuons |  | PAT |
| `vector<pat::Muon>` | slimmedMuons |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks |  | PAT |
| `vector<pat::PackedCandidate>` | packedPFCandidates |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks | eleTracks | PAT |
| `vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `vector<reco::GsfTrack>` | reducedEgamma | reducedGsfTracks | PAT |
| `vector<reco::TrackExtra>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `vector<reco::TrackExtra>` | slimmedMuonTrackExtras |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVertices |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedKshortVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedLambdaVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedSecondaryVertices |  | PAT |

## 2024 data_prompt

- dataset: `/Muon0/Run2024F-PromptReco-v1/MINIAOD`
- file: `/store/data/Run2024F/Muon0/MINIAOD/PromptReco-v1/000/383/173/00000/406f00b2-db38-4a1b-a741-fc074bba5446.root` (60711 events)
- process history: LHC CMSSW_14_0_11_MULTIARCHS -> HLT CMSSW_14_0_11_MULTIARCHS -> RECO CMSSW_14_0_11
- global tags: HLT `140X_dataRun3_HLT_v3`, RECO `140X_dataRun3_Prompt_v4`
- products in file: 102; relevant below: 43

| type | label | instance | process |
|---|---|---|---|
| `BXVector<l1t::Muon>` | gmtStage2Digis | Muon | RECO |
| `edm::Association<vector<reco::DeDxHitInfo>` | isolatedTracks |  | RECO |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedDisplacedMuonTrackExtras |  | RECO |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedMuonTrackExtras |  | RECO |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedDisplacedMuons |  | RECO |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedMuons |  | RECO |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedDisplacedMuons |  | RECO |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedMuons |  | RECO |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEBRecHits | RECO |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEERecHits | RECO |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedESRecHits | RECO |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | reducedEgamma | reducedHBHEHits | RECO |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | slimmedHcalRecHits | reducedHcalRecHits | RECO |
| `edm::SortedCollection<HFRecHit,edm::StrictWeakOrdering<HFRecHit>` | slimmedHcalRecHits | reducedHcalRecHits | RECO |
| `edm::SortedCollection<HORecHit,edm::StrictWeakOrdering<HORecHit>` | slimmedHcalRecHits | reducedHcalRecHits | RECO |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVertices |  | RECO |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVerticesWithBS |  | RECO |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedDisplacedMuonTrackExtras |  | RECO |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedMuonTrackExtras |  | RECO |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedDisplacedMuonTrackExtras |  | RECO |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedMuonTrackExtras |  | RECO |
| `reco::BeamSpot` | offlineBeamSpot |  | RECO |
| `reco::CSCHaloData` | CSCHaloData |  | RECO |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | RECO |
| `vector<pat::IsolatedTrack>` | isolatedTracks |  | RECO |
| `vector<pat::Muon>` | slimmedDisplacedMuons |  | RECO |
| `vector<pat::Muon>` | slimmedMuons |  | RECO |
| `vector<pat::PackedCandidate>` | lostTracks |  | RECO |
| `vector<pat::PackedCandidate>` | packedPFCandidates |  | RECO |
| `vector<pat::PackedCandidate>` | lostTracks | eleTracks | RECO |
| `vector<reco::Conversion>` | gsfTracksOpenConversions | gsfTracksOpenConversions | RECO |
| `vector<reco::DeDxHitInfo>` | isolatedTracks |  | RECO |
| `vector<reco::GsfTrack>` | reducedEgamma | reducedGsfTracks | RECO |
| `vector<reco::Track>` | displacedGlobalMuons |  | RECO |
| `vector<reco::Track>` | displacedStandAloneMuons |  | RECO |
| `vector<reco::Track>` | displacedTracks |  | RECO |
| `vector<reco::TrackExtra>` | slimmedDisplacedMuonTrackExtras |  | RECO |
| `vector<reco::TrackExtra>` | slimmedMuonTrackExtras |  | RECO |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVertices |  | RECO |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVerticesWithBS |  | RECO |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedKshortVertices |  | RECO |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedLambdaVertices |  | RECO |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedSecondaryVertices |  | RECO |

## 2024 data_prompt_run383033

- dataset: `/Muon0/Run2024F-PromptReco-v1/MINIAOD`
- file: `/store/data/Run2024F/Muon0/MINIAOD/PromptReco-v1/000/383/033/00000/86d73850-14c7-466a-971d-290e96594044.root` (2078 events)
- process history: LHC CMSSW_14_0_11_MULTIARCHS -> HLT CMSSW_14_0_11_MULTIARCHS -> RECO CMSSW_14_0_11
- global tags: HLT `140X_dataRun3_HLT_v3`, RECO `140X_dataRun3_Prompt_v4`
- products in file: 102; relevant below: 43

| type | label | instance | process |
|---|---|---|---|
| `BXVector<l1t::Muon>` | gmtStage2Digis | Muon | RECO |
| `edm::Association<vector<reco::DeDxHitInfo>` | isolatedTracks |  | RECO |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedDisplacedMuonTrackExtras |  | RECO |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedMuonTrackExtras |  | RECO |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedDisplacedMuons |  | RECO |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedMuons |  | RECO |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedDisplacedMuons |  | RECO |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedMuons |  | RECO |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEBRecHits | RECO |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEERecHits | RECO |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedESRecHits | RECO |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | reducedEgamma | reducedHBHEHits | RECO |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | slimmedHcalRecHits | reducedHcalRecHits | RECO |
| `edm::SortedCollection<HFRecHit,edm::StrictWeakOrdering<HFRecHit>` | slimmedHcalRecHits | reducedHcalRecHits | RECO |
| `edm::SortedCollection<HORecHit,edm::StrictWeakOrdering<HORecHit>` | slimmedHcalRecHits | reducedHcalRecHits | RECO |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVertices |  | RECO |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVerticesWithBS |  | RECO |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedDisplacedMuonTrackExtras |  | RECO |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedMuonTrackExtras |  | RECO |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedDisplacedMuonTrackExtras |  | RECO |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedMuonTrackExtras |  | RECO |
| `reco::BeamSpot` | offlineBeamSpot |  | RECO |
| `reco::CSCHaloData` | CSCHaloData |  | RECO |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | RECO |
| `vector<pat::IsolatedTrack>` | isolatedTracks |  | RECO |
| `vector<pat::Muon>` | slimmedDisplacedMuons |  | RECO |
| `vector<pat::Muon>` | slimmedMuons |  | RECO |
| `vector<pat::PackedCandidate>` | lostTracks |  | RECO |
| `vector<pat::PackedCandidate>` | packedPFCandidates |  | RECO |
| `vector<pat::PackedCandidate>` | lostTracks | eleTracks | RECO |
| `vector<reco::Conversion>` | gsfTracksOpenConversions | gsfTracksOpenConversions | RECO |
| `vector<reco::DeDxHitInfo>` | isolatedTracks |  | RECO |
| `vector<reco::GsfTrack>` | reducedEgamma | reducedGsfTracks | RECO |
| `vector<reco::Track>` | displacedGlobalMuons |  | RECO |
| `vector<reco::Track>` | displacedStandAloneMuons |  | RECO |
| `vector<reco::Track>` | displacedTracks |  | RECO |
| `vector<reco::TrackExtra>` | slimmedDisplacedMuonTrackExtras |  | RECO |
| `vector<reco::TrackExtra>` | slimmedMuonTrackExtras |  | RECO |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVertices |  | RECO |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVerticesWithBS |  | RECO |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedKshortVertices |  | RECO |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedLambdaVertices |  | RECO |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedSecondaryVertices |  | RECO |

## 2024 mc

- dataset: `/HTo2LongLivedTo2Mu2Jets_Par-MH-1000-MFF-150-Ctau-1000mm_TuneCP5_13p6TeV_pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v4/MINIAODSIM`
- file: `/store/mc/RunIII2024Summer24MiniAODv6/HTo2LongLivedTo2Mu2Jets_Par-MH-1000-MFF-150-Ctau-1000mm_TuneCP5_13p6TeV_pythia8/MINIAODSIM/150X_mcRun3_2024_realistic_v2-v4/2580000/cd137019-fc57-4422-91a2-25501938437b.root` (2000 events)
- process history: SIM CMSSW_14_0_25 -> HLT CMSSW_14_0_25 -> RECO CMSSW_14_0_25 -> PAT CMSSW_15_0_22 -> PAT CMSSW_15_0_22
- global tags: SIM `140X_mcRun3_2024_realistic_v26`, HLT `140X_mcRun3_2024_realistic_v26`, RECO `140X_mcRun3_2024_realistic_v26`, PAT `150X_mcRun3_2024_realistic_v2`
- products in file: 130; relevant below: 50

| type | label | instance | process |
|---|---|---|---|
| `vector<Run3ScoutingMuon>` | hltScoutingMuonPackerNoVtx |  | HLT |
| `vector<Run3ScoutingMuon>` | hltScoutingMuonPackerVtx |  | HLT |
| `vector<Run3ScoutingTrack>` | hltScoutingTrackPacker |  | HLT |
| `vector<Run3ScoutingVertex>` | hltScoutingMuonPackerNoVtx | displacedVtx | HLT |
| `vector<Run3ScoutingVertex>` | hltScoutingMuonPackerVtx | displacedVtx | HLT |
| `vector<Run3ScoutingVertex>` | hltScoutingPrimaryVertexPacker | primaryVtx | HLT |
| `BXVector<l1t::Muon>` | gmtStage2Digis | Muon | RECO |
| `reco::BeamSpot` | offlineBeamSpot |  | RECO |
| `reco::CSCHaloData` | CSCHaloData |  | RECO |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | RECO |
| `vector<reco::Conversion>` | gsfTracksOpenConversions | gsfTracksOpenConversions | RECO |
| `vector<reco::Track>` | displacedGlobalMuons |  | RECO |
| `vector<reco::Track>` | displacedStandAloneMuons |  | RECO |
| `vector<reco::Track>` | displacedTracks |  | RECO |
| `edm::Association<vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `edm::Association<vector<reco::GenParticle>` | lostTracksToGenAssociation |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedMuonTrackExtras |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedMuons |  | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEBRecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEERecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedESRecHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | reducedEgamma | reducedHBHEHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HFRecHit,edm::StrictWeakOrdering<HFRecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HORecHit,edm::StrictWeakOrdering<HORecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVertices |  | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedMuonTrackExtras |  | PAT |
| `vector<pat::IsolatedTrack>` | isolatedTracks |  | PAT |
| `vector<pat::Muon>` | slimmedDisplacedMuons |  | PAT |
| `vector<pat::Muon>` | slimmedMuons |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks |  | PAT |
| `vector<pat::PackedCandidate>` | packedPFCandidates |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks | eleTracks | PAT |
| `vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `vector<reco::GsfTrack>` | reducedEgamma | reducedGsfTracks | PAT |
| `vector<reco::TrackExtra>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `vector<reco::TrackExtra>` | slimmedMuonTrackExtras |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVertices |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedKshortVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedLambdaVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedSecondaryVertices |  | PAT |

## 2023 data

- dataset: `/Muon0/Run2023C-22Sep2023_v4-v1/MINIAOD`
- file: `/store/data/Run2023C/Muon0/MINIAOD/22Sep2023_v4-v1/50000/9431c306-045f-4a5f-9841-a433b4637005.root` (2137 events)
- process history: LHC CMSSW_13_0_6 -> HLT CMSSW_13_0_6 -> RECO CMSSW_13_0_6 -> PAT CMSSW_13_0_13
- global tags: HLT `130X_dataRun3_HLT_v2`, RECO `130X_dataRun3_Prompt_v3`, PAT `130X_dataRun3_PromptAnalysis_v1`
- products in file: 106; relevant below: 44

| type | label | instance | process |
|---|---|---|---|
| `BXVector<l1t::Muon>` | gmtStage2Digis | Muon | RECO |
| `reco::BeamSpot` | offlineBeamSpot |  | RECO |
| `reco::CSCHaloData` | CSCHaloData |  | RECO |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | RECO |
| `vector<reco::Conversion>` | gsfTracksOpenConversions | gsfTracksOpenConversions | RECO |
| `vector<reco::Track>` | displacedGlobalMuons |  | RECO |
| `vector<reco::Track>` | displacedStandAloneMuons |  | RECO |
| `vector<reco::Track>` | displacedTracks |  | RECO |
| `edm::Association<vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedMuonTrackExtras |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedMuons |  | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEBRecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEERecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedESRecHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | reducedEgamma | reducedHBHEHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HFRecHit,edm::StrictWeakOrdering<HFRecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HORecHit,edm::StrictWeakOrdering<HORecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVertices |  | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedMuonTrackExtras |  | PAT |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | PAT |
| `vector<pat::IsolatedTrack>` | isolatedTracks |  | PAT |
| `vector<pat::Muon>` | slimmedDisplacedMuons |  | PAT |
| `vector<pat::Muon>` | slimmedMuons |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks |  | PAT |
| `vector<pat::PackedCandidate>` | packedPFCandidates |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks | eleTracks | PAT |
| `vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `vector<reco::GsfTrack>` | reducedEgamma | reducedGsfTracks | PAT |
| `vector<reco::TrackExtra>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `vector<reco::TrackExtra>` | slimmedMuonTrackExtras |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVertices |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedKshortVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedLambdaVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedSecondaryVertices |  | PAT |

## 2023 mc

- dataset: `/HTo2LongLivedTo2mu2jets_MH-1000_MFF-150_CTau-1000mm_TuneCP5_13p6TeV_pythia8/Run3Summer23MiniAODv4-130X_mcRun3_2023_realistic_v15-v2/MINIAODSIM`
- file: `/store/mc/Run3Summer23MiniAODv4/HTo2LongLivedTo2mu2jets_MH-1000_MFF-150_CTau-1000mm_TuneCP5_13p6TeV_pythia8/MINIAODSIM/130X_mcRun3_2023_realistic_v15-v2/2580000/4db6cb7f-0163-4edf-85b4-0c8da40cefeb.root` (2000 events)
- process history: SIM CMSSW_13_0_25 -> HLT CMSSW_13_0_25 -> RECO CMSSW_13_0_25 -> PAT CMSSW_13_0_25
- global tags: SIM `130X_mcRun3_2023_realistic_v15`, HLT `130X_mcRun3_2023_realistic_v15`, RECO `130X_mcRun3_2023_realistic_v15`, PAT `130X_mcRun3_2023_realistic_v15`
- products in file: 117; relevant below: 44

| type | label | instance | process |
|---|---|---|---|
| `BXVector<l1t::Muon>` | gmtStage2Digis | Muon | RECO |
| `reco::BeamSpot` | offlineBeamSpot |  | RECO |
| `reco::CSCHaloData` | CSCHaloData |  | RECO |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | RECO |
| `vector<reco::Conversion>` | gsfTracksOpenConversions | gsfTracksOpenConversions | RECO |
| `vector<reco::Track>` | displacedGlobalMuons |  | RECO |
| `vector<reco::Track>` | displacedStandAloneMuons |  | RECO |
| `vector<reco::Track>` | displacedTracks |  | RECO |
| `edm::Association<vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `edm::Association<vector<reco::GenParticle>` | lostTracksToGenAssociation |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedMuonTrackExtras |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedMuons |  | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEBRecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEERecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedESRecHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | reducedEgamma | reducedHBHEHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HFRecHit,edm::StrictWeakOrdering<HFRecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HORecHit,edm::StrictWeakOrdering<HORecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVertices |  | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedMuonTrackExtras |  | PAT |
| `vector<pat::IsolatedTrack>` | isolatedTracks |  | PAT |
| `vector<pat::Muon>` | slimmedDisplacedMuons |  | PAT |
| `vector<pat::Muon>` | slimmedMuons |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks |  | PAT |
| `vector<pat::PackedCandidate>` | packedPFCandidates |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks | eleTracks | PAT |
| `vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `vector<reco::GsfTrack>` | reducedEgamma | reducedGsfTracks | PAT |
| `vector<reco::TrackExtra>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `vector<reco::TrackExtra>` | slimmedMuonTrackExtras |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVertices |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedKshortVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedLambdaVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedSecondaryVertices |  | PAT |

## 2022 data

- dataset: `/Muon/Run2022D-22Sep2023-v1/MINIAOD`
- file: `/store/data/Run2022D/Muon/MINIAOD/22Sep2023-v1/2520000/c6f0b3be-d1b6-4042-b8b9-b953aadc6b95.root` (23903 events)
- process history: LHC CMSSW_12_4_6 -> HLT CMSSW_12_4_6 -> RECO CMSSW_12_4_14_patch1 -> PAT CMSSW_13_0_13
- global tags: HLT `124X_dataRun3_HLT_v4`, RECO `124X_dataRun3_v15`, PAT `130X_dataRun3_v2`
- products in file: 106; relevant below: 44

| type | label | instance | process |
|---|---|---|---|
| `BXVector<l1t::Muon>` | gmtStage2Digis | Muon | RECO |
| `reco::BeamSpot` | offlineBeamSpot |  | RECO |
| `reco::CSCHaloData` | CSCHaloData |  | RECO |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | RECO |
| `vector<reco::Conversion>` | gsfTracksOpenConversions | gsfTracksOpenConversions | RECO |
| `vector<reco::Track>` | displacedGlobalMuons |  | RECO |
| `vector<reco::Track>` | displacedStandAloneMuons |  | RECO |
| `vector<reco::Track>` | displacedTracks |  | RECO |
| `edm::Association<vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedMuonTrackExtras |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedMuons |  | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEBRecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEERecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedESRecHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | reducedEgamma | reducedHBHEHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HFRecHit,edm::StrictWeakOrdering<HFRecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HORecHit,edm::StrictWeakOrdering<HORecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVertices |  | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedMuonTrackExtras |  | PAT |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | PAT |
| `vector<pat::IsolatedTrack>` | isolatedTracks |  | PAT |
| `vector<pat::Muon>` | slimmedDisplacedMuons |  | PAT |
| `vector<pat::Muon>` | slimmedMuons |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks |  | PAT |
| `vector<pat::PackedCandidate>` | packedPFCandidates |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks | eleTracks | PAT |
| `vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `vector<reco::GsfTrack>` | reducedEgamma | reducedGsfTracks | PAT |
| `vector<reco::TrackExtra>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `vector<reco::TrackExtra>` | slimmedMuonTrackExtras |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVertices |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedKshortVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedLambdaVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedSecondaryVertices |  | PAT |

## 2022 mc

- dataset: `/HTo2LongLivedTo2mu2jets_MH-1000_MFF-150_CTau-1000mm_TuneCP5_13p6TeV_pythia8/Run3Summer22EEMiniAODv4-130X_mcRun3_2022_realistic_postEE_v6-v2/MINIAODSIM`
- file: `/store/mc/Run3Summer22EEMiniAODv4/HTo2LongLivedTo2mu2jets_MH-1000_MFF-150_CTau-1000mm_TuneCP5_13p6TeV_pythia8/MINIAODSIM/130X_mcRun3_2022_realistic_postEE_v6-v2/2540000/99936a42-146a-4627-8f58-ba32ac3f9569.root` (19170 events)
- process history: SIM CMSSW_12_4_11_patch3 -> HLT CMSSW_12_4_11_patch3 -> RECO CMSSW_12_4_11_patch3 -> PAT CMSSW_13_0_13
- global tags: SIM `124X_mcRun3_2022_realistic_postEE_v1`, HLT `124X_mcRun3_2022_realistic_postEE_v1`, RECO `124X_mcRun3_2022_realistic_postEE_v1`, PAT `130X_mcRun3_2022_realistic_postEE_v6`
- products in file: 117; relevant below: 44

| type | label | instance | process |
|---|---|---|---|
| `BXVector<l1t::Muon>` | gmtStage2Digis | Muon | RECO |
| `reco::BeamSpot` | offlineBeamSpot |  | RECO |
| `reco::CSCHaloData` | CSCHaloData |  | RECO |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | RECO |
| `vector<reco::Conversion>` | gsfTracksOpenConversions | gsfTracksOpenConversions | RECO |
| `vector<reco::Track>` | displacedGlobalMuons |  | RECO |
| `vector<reco::Track>` | displacedStandAloneMuons |  | RECO |
| `vector<reco::Track>` | displacedTracks |  | RECO |
| `edm::Association<vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `edm::Association<vector<reco::GenParticle>` | lostTracksToGenAssociation |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedMuonTrackExtras |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedDisplacedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedMuons |  | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEBRecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEERecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedESRecHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | reducedEgamma | reducedHBHEHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HFRecHit,edm::StrictWeakOrdering<HFRecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HORecHit,edm::StrictWeakOrdering<HORecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVertices |  | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedMuonTrackExtras |  | PAT |
| `vector<pat::IsolatedTrack>` | isolatedTracks |  | PAT |
| `vector<pat::Muon>` | slimmedDisplacedMuons |  | PAT |
| `vector<pat::Muon>` | slimmedMuons |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks |  | PAT |
| `vector<pat::PackedCandidate>` | packedPFCandidates |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks | eleTracks | PAT |
| `vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `vector<reco::GsfTrack>` | reducedEgamma | reducedGsfTracks | PAT |
| `vector<reco::TrackExtra>` | slimmedDisplacedMuonTrackExtras |  | PAT |
| `vector<reco::TrackExtra>` | slimmedMuonTrackExtras |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVertices |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVerticesWithBS |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedKshortVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedLambdaVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedSecondaryVertices |  | PAT |

## 2018 data

- dataset: `/DoubleMuon/Run2018D-UL2018_MiniAODv2-v1/MINIAOD`
- file: `/store/data/Run2018D/DoubleMuon/MINIAOD/UL2018_MiniAODv2-v1/40000/9F3B77F2-4BC0-714A-8505-ADD6172C8148.root` (8139 events)
- process history: LHC CMSSW_10_1_9_patch1 -> HLT CMSSW_10_1_9_patch1 -> RECO CMSSW_10_6_4_patch1 -> PAT CMSSW_10_6_20
- global tags: HLT `101X_dataRun2_HLT_v7`, RECO `106X_dataRun2_v26`, PAT `106X_dataRun2_v33`
- products in file: 101; relevant below: 33

| type | label | instance | process |
|---|---|---|---|
| `BXVector<l1t::Muon>` | gmtStage2Digis | Muon | RECO |
| `reco::BeamSpot` | offlineBeamSpot |  | RECO |
| `reco::CSCHaloData` | CSCHaloData |  | RECO |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | RECO |
| `vector<l1extra::L1MuonParticle>` | l1extraParticles |  | RECO |
| `vector<reco::Conversion>` | gsfTracksOpenConversions | gsfTracksOpenConversions | RECO |
| `vector<reco::Track>` | displacedStandAloneMuons |  | RECO |
| `edm::Association<vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedMuonTrackExtras |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedMuons |  | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEBRecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEERecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedESRecHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | reducedEgamma | reducedHBHEHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HFRecHit,edm::StrictWeakOrdering<HFRecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HORecHit,edm::StrictWeakOrdering<HORecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVertices |  | PAT |
| `edm::ValueMap<pat::HcalDepthEnergyFractions>` | packedPFCandidates | hcalDepthEnergyFractions | PAT |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | PAT |
| `vector<pat::IsolatedTrack>` | isolatedTracks |  | PAT |
| `vector<pat::Muon>` | slimmedMuons |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks |  | PAT |
| `vector<pat::PackedCandidate>` | packedPFCandidates |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks | eleTracks | PAT |
| `vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `vector<reco::GsfTrack>` | reducedEgamma | reducedGsfTracks | PAT |
| `vector<reco::TrackExtra>` | slimmedMuonTrackExtras |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedKshortVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedLambdaVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedSecondaryVertices |  | PAT |

## 2018 mc

- dataset: `/DYJetsToMuMu_M-50_TuneCP5_13TeV-amcatnloFXFX-pythia8/RunIISummer20UL18MiniAODv2-106X_upgrade2018_realistic_v16_L1v1-v2/MINIAODSIM`
- file: `/store/mc/RunIISummer20UL18MiniAODv2/DYJetsToMuMu_M-50_TuneCP5_13TeV-amcatnloFXFX-pythia8/MINIAODSIM/106X_upgrade2018_realistic_v16_L1v1-v2/130000/15B7ADE1-6E5D-9A40-A60F-EA7874DD14E7.root` (2007 events)
- process history: GEN CMSSW_10_6_48 -> SIM CMSSW_10_6_47 -> DIGI2RAW CMSSW_10_6_47 -> HLT CMSSW_10_2_20_UL -> RECO CMSSW_10_6_47 -> PAT CMSSW_10_6_47_patch1
- global tags: GEN `106X_upgrade2018_realistic_v4`, SIM `106X_upgrade2018_realistic_v11_L1v1`, DIGI2RAW `106X_upgrade2018_realistic_v11_L1v1`, HLT `102X_upgrade2018_realistic_v15`, RECO `106X_upgrade2018_realistic_v11_L1v1`, PAT `106X_upgrade2018_realistic_v16_L1v1`
- products in file: 115; relevant below: 34

| type | label | instance | process |
|---|---|---|---|
| `BXVector<l1t::Muon>` | gmtStage2Digis | Muon | RECO |
| `reco::BeamSpot` | offlineBeamSpot |  | RECO |
| `reco::CSCHaloData` | CSCHaloData |  | RECO |
| `vector<CTPPSLocalTrackLite>` | ctppsLocalTrackLiteProducer |  | RECO |
| `vector<l1extra::L1MuonParticle>` | l1extraParticles |  | RECO |
| `vector<reco::Conversion>` | gsfTracksOpenConversions | gsfTracksOpenConversions | RECO |
| `vector<reco::Track>` | displacedStandAloneMuons |  | RECO |
| `edm::Association<vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `edm::OwnVector<TrackingRecHit,edm::ClonePolicy<TrackingRecHit>` | slimmedMuonTrackExtras |  | PAT |
| `edm::RangeMap<CSCDetId,edm::OwnVector<CSCSegment,edm::ClonePolicy<CSCSegment>` | slimmedMuons |  | PAT |
| `edm::RangeMap<DTChamberId,edm::OwnVector<DTRecSegment4D,edm::ClonePolicy<DTRecSegment4D>` | slimmedMuons |  | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEBRecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedEERecHits | PAT |
| `edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit>` | reducedEgamma | reducedESRecHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | reducedEgamma | reducedHBHEHits | PAT |
| `edm::SortedCollection<HBHERecHit,edm::StrictWeakOrdering<HBHERecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HFRecHit,edm::StrictWeakOrdering<HFRecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::SortedCollection<HORecHit,edm::StrictWeakOrdering<HORecHit>` | slimmedHcalRecHits | reducedHcalRecHits | PAT |
| `edm::ValueMap<float>` | offlineSlimmedPrimaryVertices |  | PAT |
| `edm::ValueMap<pat::HcalDepthEnergyFractions>` | packedPFCandidates | hcalDepthEnergyFractions | PAT |
| `edmNew::DetSetVector<SiPixelCluster>` | slimmedMuonTrackExtras |  | PAT |
| `edmNew::DetSetVector<SiStripCluster>` | slimmedMuonTrackExtras |  | PAT |
| `vector<pat::IsolatedTrack>` | isolatedTracks |  | PAT |
| `vector<pat::Muon>` | slimmedMuons |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks |  | PAT |
| `vector<pat::PackedCandidate>` | packedPFCandidates |  | PAT |
| `vector<pat::PackedCandidate>` | lostTracks | eleTracks | PAT |
| `vector<reco::DeDxHitInfo>` | isolatedTracks |  | PAT |
| `vector<reco::GsfTrack>` | reducedEgamma | reducedGsfTracks | PAT |
| `vector<reco::TrackExtra>` | slimmedMuonTrackExtras |  | PAT |
| `vector<reco::Vertex>` | offlineSlimmedPrimaryVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedKshortVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedLambdaVertices |  | PAT |
| `vector<reco::VertexCompositePtrCandidate>` | slimmedSecondaryVertices |  | PAT |
