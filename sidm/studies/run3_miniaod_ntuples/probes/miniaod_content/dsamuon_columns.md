# DSAMuon columns: what central Run 3 MiniAOD stores

Population: the first 2000 events of one file per sample (`results/files_selected.txt`). Run 3 files: 2022
MiniAODv4 (data, 2022EE MC), 2023 MiniAODv4 (data, MC), 2024 MINIv6NANOv15 data, 2024 PromptReco data, 2024
Summer24 MiniAODv6 MC. MC is `HTo2LongLivedTo2Mu2Jets` MH-1000 MFF-150 ctau 1000 mm. Numbers are from
`results/probe_summary.md`; intervals are Wilson 68%. "DSA track" = an entry of `displacedStandAloneMuons`.
Column definitions are those of the EXO nano configuration in CMSSW_16_0_10 (`custom_exo_cff.py`:
`simpleTrackFlatTableProducer` on `displacedStandAloneMuons` plus `DSAMuonTableProducer`).

Facts the table rests on:
- Every Run 3 file stores `vector<reco::Track> displacedStandAloneMuons` (process RECO). Its TrackExtra is not
  stored (0/6306 tracks in 2024 data, 0/6780 in 2024 MC; zero in every file). The covariance and the hit
  pattern are part of reco::Track and are stored for every track.
- RecHits of a DSA track are reachable only when it is the standalone track of a standalone-only
  `slimmedDisplacedMuons` entry (TrackExtra in `slimmedDisplacedMuonTrackExtras`), and for those only above about
  4.5 GeV: 0/19 below 3.5 GeV, 46/220 at 3.5-5 GeV, 254/270 above 5 GeV in 2024 data (1874/1876 above 5 GeV in
  2024 MC). The standalone track of a global-type displaced muon has none (0/2709 in 2024 data, 0/1571 in 2024 MC).
- Every DSA track passing pT > 10 GeV, abs(eta) < 2.4 and the displaced ID is the standalone track of a
  `slimmedDisplacedMuons` entry (2024 data 1359/1359, 2024 MC 2433/2433, 2023 1266/1266 and 2194/2194,
  2022 1348/1348 and 2209/2209). RecHits are reachable for 44/1359 = 0.032 [0.028, 0.038] (2024 data),
  1296/2433 = 0.533 [0.523, 0.543] (2024 MC), 16/1266 and 1263/2194 (2023), 31/1348 and 1397/2209 (2022).
- Chamber matches (`matches()`, with the local x, y of every segment match) are stored for every `slimmedMuons`
  and `slimmedDisplacedMuons` entry; the segment objects only for muons with pT > 50 GeV.

| column | definition in the nano step | from standard MiniAOD | measured |
|---|---|---|---|
| pt, ptErr, eta, etaErr, phi, phiErr, charge, dxy, dz, vx, vy, vz, chi2, ndof, normChi2 | reco::Track methods | exact: same stored track | stored for every DSA track; event-by-event identity with the AOD collection not tested here |
| trkNumPlanes, trkNumHits, trkNumDTHits, trkNumCSCHits | `hitPattern()`: muonStationsWithValidHits, numberOfValidMuon[DT,CSC]Hits | exact | stored for every DSA track |
| displacedID | DT+CSC valid hits > 12, (CSC hits > 0 or DT hits > 18), normChi2 < 2.5, ptErr/pt < 1 | exact | inputs stored for every track |
| dzPV, dzPVErr, dxyPVTraj(Err), dxyPVSigned(Err), ip3DPVSigned(Err) | track or TransientTrack (covariance, field) with the first `offlineSlimmedPrimaryVertices` | computable in cmsRun from stored inputs | covariance positive for 100% of tracks; values not recomputed here (unverified) |
| nDTSegments | valid DT recHits of the track (needs TrackExtra; 0 without it) | exact where recHits are reachable; otherwise approximated by `hitPattern().dtStationsWithValidHits()` | on tracks with recHits the two are equal in 100% (300/300 2024 data, 1925/1925 2024 MC, 6799/6799 over all Run 3 files) |
| nCSCSegments | in CMSSW_16_0_10 the counter tests DT twice, so it equals nDTSegments | the correct CSC count where recHits are reachable; otherwise approximated by `cscStationsWithValidHits()` | station count equals the CSC count in 0.957 [0.943, 0.967] (287/300, 2024 data), 0.964 (1856/1925, 2024 MC), 93-97% in all files; when different it is 1-3 lower |
| nSegments | nDT + nCSC | as the two above | as above |
| muonMatch1..5, muonMatch1idx..5idx, muonDTMatch1..3, muonCSCMatch1..3 (+idx) | per valid DT/CSC recHit of the DSA track, a segment match of one of the first five PAT muons in the same chamber with local x, y equal within 1e-6 cm | exact where recHits are reachable (the PAT-muon side is fully stored); otherwise approximated by the same count formed from the displaced muon's own segment matches flagged BestInChamberByDR and BelongsToTrackByDR | on tracks with recHits: approximation equals the exact muonMatch1 in 0.823 [0.800, 0.844] (247/300, 2024 data), 0.794 (1528/1925, 2024 MC), 76-82% in all files; muonMatch1 > 0 agrees in 91-97%; the analysis thresholds muonMatch1 / nSegments >= 0.34 and >= 1 (with muonMatch1 >= 1) give the same decision in 0.927 [0.910, 0.940] (278/300) and 0.947 [0.932, 0.958] (284/300) in 2024 data and in 0.967 and 0.964 (1861/1925, 1855/1925) in 2024 MC when both numerator and denominator come from stored information (arbitrated matches over station counts; 90-97% in all files, `results/probe_summary.md` B6b) |
| outerEta, outerPhi | TrackExtra outer state; -999 without it | only where recHits are reachable | see the note below |
| trkNumPixelHits | not a DSAMuon column of the EXO nano (LLPNanoAOD column; the sidm processor sets it to 0 for DSA muons) | `hitPattern().numberOfValidPixelHits()` (0 for a standalone track) | not measured |

Notes for the selection in `sidm/definitions/cuts.py`:
- Population of every agreement figure above: standalone-only `slimmedDisplacedMuons` with pT > 4.5 GeV, the only DSA
  tracks whose recHits are stored. In 2024 data 1315 of the 1359 DSA tracks passing the analysis cuts have no stored
  recHits; among all DSA tracks identical to a displaced muon's standalone track, 2709 belong to global-type and 509 to
  standalone-only displaced muons. For tracks without recHits the approximation is not checked here; checking it
  needs the AOD.
- The default cross-cleaning ("all") uses the segment-match count, nSegments, and `dR_outer`, the distance
  between the outer positions of the DSA track and of the matched PF muon. The PF-muon side in the EXO nano
  is the outer state of `combinedMuon()` for global muons; that TrackExtra is stored for 19/3944 = 0.005 global
  `slimmedMuons` in 2024 data and 61/2068 = 0.029 in 2024 MC (0.3-4% in all Run 3 files). So `dR_outer` cannot
  be formed from stored outer states for most pairs. Whether the outermost matched segment position (local x, y
  plus the muon geometry in cmsRun) is an adequate substitute was not tested.
- A DSA track with no `slimmedMuons` entry within dR < 0.3 still shares segments with one (exact
  muonMatch1 > 0) in 56/144 = 0.39 (2024 data) and 571/1015 = 0.56 (2024 MC): distance is not a substitute for
  the segment match.

2018 UL MiniAODv2: `displacedStandAloneMuons` is stored without TrackExtra (0/6581 data, 0/4802 MC) and there is
no `slimmedDisplacedMuons`; the track and hit-pattern columns are exact, the segment, match and outer-position
columns have no stored route.
