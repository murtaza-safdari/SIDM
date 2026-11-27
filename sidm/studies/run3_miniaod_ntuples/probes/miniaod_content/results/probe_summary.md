# Part B: per-object probe of the muon products in central MiniAOD

Produced by `probe_muons.py` (FWLite, CMSSW_15_0_22) on the first 2000 events of each file listed in `files_selected.txt`; tables by `summarize_probe.py`. Fractions: k/n with the 68% Wilson interval.

## B1. Products present and multiplicities (mean per event)

| file | events | slimmedMuons | slimmedDisplacedMuons | displacedStandAloneMuons | displacedGlobalMuons | displacedTracks | extras:slimmedDisplacedMuonTrackExtras |
|---|---|---|---|---|---|---|---|
| 2024_data | 2000 | 7.18 | 2.24 | 3.15 | 1.58 | 5.02 | 1.63 |
| 2024_data_prompt | 2000 | 7.09 | 2.19 | 3.11 | 1.56 | 4.99 | 1.60 |
| 2024_data_prompt_run383033 | 2000 | 0.92 | 1.11 | 1.48 | 0.00 | 0.00 | 1.08 |
| 2024_mc | 2000 | 4.74 | 2.16 | 3.39 | 0.93 | 2.37 | 1.72 |
| 2023_data | 2000 | 6.15 | 2.10 | 2.84 | 1.56 | 4.47 | 1.60 |
| 2023_mc | 2000 | 5.45 | 2.23 | 3.73 | 0.89 | 2.66 | 1.73 |
| 2022_data | 2000 | 5.91 | 1.99 | 2.67 | 1.52 | 4.37 | 1.56 |
| 2022_mc | 2000 | 4.29 | 2.09 | 3.47 | 0.75 | 1.94 | 1.72 |
| 2018_data | 2000 | 5.78 | absent | 3.29 | absent | absent | absent |
| 2018_mc | 2000 | 3.90 | absent | 2.40 | absent | absent | absent |

Segment collections stored with the muons (DT 4D / CSC segments, sum over events): 
- 2024_data: cscseg:slimmedDisplacedMuons 536, cscseg:slimmedMuons 571, dtseg:slimmedDisplacedMuons 553, dtseg:slimmedMuons 488, hits:slimmedDisplacedMuonTrackExtras 53154, hits:slimmedMuonTrackExtras 57112
- 2024_data_prompt: cscseg:slimmedDisplacedMuons 539, cscseg:slimmedMuons 556, dtseg:slimmedDisplacedMuons 447, dtseg:slimmedMuons 464, hits:slimmedDisplacedMuonTrackExtras 53123, hits:slimmedMuonTrackExtras 56195
- 2024_data_prompt_run383033: cscseg:slimmedDisplacedMuons 25, cscseg:slimmedMuons 199, dtseg:slimmedDisplacedMuons 1742, dtseg:slimmedMuons 533, hits:slimmedDisplacedMuonTrackExtras 12773, hits:slimmedMuonTrackExtras 6586
- 2024_mc: cscseg:slimmedDisplacedMuons 2285, cscseg:slimmedMuons 1156, dtseg:slimmedDisplacedMuons 5463, dtseg:slimmedMuons 2548, hits:slimmedDisplacedMuonTrackExtras 35456, hits:slimmedMuonTrackExtras 32888
- 2023_data: cscseg:slimmedDisplacedMuons 586, cscseg:slimmedMuons 553, dtseg:slimmedDisplacedMuons 554, dtseg:slimmedMuons 532, hits:slimmedDisplacedMuonTrackExtras 53939, hits:slimmedMuonTrackExtras 56940
- 2023_mc: cscseg:slimmedDisplacedMuons 2307, cscseg:slimmedMuons 995, dtseg:slimmedDisplacedMuons 5651, dtseg:slimmedMuons 2622, hits:slimmedDisplacedMuonTrackExtras 35979, hits:slimmedMuonTrackExtras 34987
- 2022_data: cscseg:slimmedDisplacedMuons 679, cscseg:slimmedMuons 662, dtseg:slimmedDisplacedMuons 546, dtseg:slimmedMuons 592, hits:slimmedDisplacedMuonTrackExtras 53116, hits:slimmedMuonTrackExtras 56672
- 2022_mc: cscseg:slimmedDisplacedMuons 2168, cscseg:slimmedMuons 1110, dtseg:slimmedDisplacedMuons 6174, dtseg:slimmedMuons 2872, hits:slimmedDisplacedMuonTrackExtras 34903, hits:slimmedMuonTrackExtras 34833
- 2018_data: cscseg:slimmedMuons 446, dtseg:slimmedMuons 497, hits:slimmedMuonTrackExtras 1880
- 2018_mc: cscseg:slimmedMuons 1057, dtseg:slimmedMuons 969, hits:slimmedMuonTrackExtras 55651

## B2. pT and |eta| by muon type (to read off thresholds)

| file | collection:type | n | min pT | 1% | 50% | frac pT<3.5 | frac pT<5 | max abs(eta) |
|---|---|---|---|---|---|---|---|---|
| 2024_data | displacedGlobalMuons | 3154 | 0.04 | 1.66 | 11.8 | 0.171 | 0.276 | 2.85 |
| 2024_data | displacedStandAloneMuons | 6306 | 0.08 | 0.79 | 7.8 | 0.279 | 0.395 | 4.87 |
| 2024_data | displacedTracks | 10046 | 0.01 | 1.53 | 3.6 | 0.485 | 0.592 | 3.86 |
| 2024_data | slimmedDisplacedMuons:global | 2709 | 1.96 | 2.26 | 16.2 | 0.049 | 0.171 | 2.49 |
| 2024_data | slimmedDisplacedMuons:standalone_only | 509 | 2.11 | 2.29 | 5.1 | 0.037 | 0.470 | 3.64 |
| 2024_data | slimmedDisplacedMuons:tracker_not_global | 1268 | 0.97 | 2.01 | 4.4 | 0.166 | 0.580 | 2.69 |
| 2024_data | slimmedMuons:global | 3944 | 0.74 | 1.01 | 7.6 | 0.314 | 0.405 | 2.76 |
| 2024_data | slimmedMuons:other | 449 | 3.07 | 3.33 | 16.1 | 0.024 | 0.094 | 1.79 |
| 2024_data | slimmedMuons:standalone_only | 670 | 3.01 | 3.08 | 5.5 | 0.052 | 0.372 | 5.93 |
| 2024_data | slimmedMuons:tracker_not_global | 9293 | 0.59 | 0.74 | 1.2 | 0.926 | 0.965 | 2.68 |
| 2024_data_prompt | displacedGlobalMuons | 3115 | 0.28 | 1.75 | 11.5 | 0.177 | 0.283 | 2.53 |
| 2024_data_prompt | displacedStandAloneMuons | 6216 | 0.02 | 0.81 | 7.5 | 0.288 | 0.408 | 5.90 |
| 2024_data_prompt | displacedTracks | 9985 | 0.02 | 1.43 | 3.5 | 0.496 | 0.599 | 4.90 |
| 2024_data_prompt | slimmedDisplacedMuons:global | 2675 | 1.22 | 2.14 | 15.9 | 0.055 | 0.179 | 2.55 |
| 2024_data_prompt | slimmedDisplacedMuons:standalone_only | 477 | 1.79 | 2.20 | 5.1 | 0.021 | 0.480 | 3.87 |
| 2024_data_prompt | slimmedDisplacedMuons:tracker_not_global | 1238 | 1.75 | 2.01 | 4.5 | 0.167 | 0.576 | 2.56 |
| 2024_data_prompt | slimmedMuons:global | 3829 | 0.04 | 1.01 | 7.7 | 0.320 | 0.402 | 3.45 |
| 2024_data_prompt | slimmedMuons:other | 428 | 3.03 | 3.30 | 17.5 | 0.030 | 0.075 | 1.76 |
| 2024_data_prompt | slimmedMuons:standalone_only | 716 | 3.02 | 3.09 | 5.6 | 0.068 | 0.384 | 5.26 |
| 2024_data_prompt | slimmedMuons:tracker_not_global | 9206 | 0.64 | 0.74 | 1.2 | 0.925 | 0.966 | 2.68 |
| 2024_data_prompt_run383033 | displacedStandAloneMuons | 2951 | 0.30 | 0.75 | 41.7 | 0.067 | 0.103 | 5.26 |
| 2024_data_prompt_run383033 | slimmedDisplacedMuons:standalone_only | 2211 | 3.51 | 4.03 | 59.9 | 0.000 | 0.029 | 4.76 |
| 2024_data_prompt_run383033 | slimmedMuons:standalone_only | 1846 | 1.33 | 3.06 | 9.8 | 0.045 | 0.204 | 4.99 |
| 2024_mc | displacedGlobalMuons | 1861 | 0.04 | 1.14 | 40.9 | 0.240 | 0.324 | 5.07 |
| 2024_mc | displacedStandAloneMuons | 6780 | 0.10 | 0.84 | 12.8 | 0.201 | 0.278 | 4.53 |
| 2024_mc | displacedTracks | 4734 | 0.03 | 1.71 | 3.3 | 0.533 | 0.634 | 2.78 |
| 2024_mc | slimmedDisplacedMuons:global | 1571 | 1.20 | 2.07 | 58.9 | 0.128 | 0.227 | 2.54 |
| 2024_mc | slimmedDisplacedMuons:standalone_only | 2080 | 2.09 | 3.62 | 67.3 | 0.004 | 0.098 | 3.19 |
| 2024_mc | slimmedDisplacedMuons:tracker_not_global | 678 | 1.58 | 2.01 | 4.0 | 0.298 | 0.683 | 2.48 |
| 2024_mc | slimmedMuons:global | 2068 | 0.07 | 1.01 | 3.6 | 0.491 | 0.580 | 2.90 |
| 2024_mc | slimmedMuons:other | 97 | 3.39 | 3.39 | 19.2 | 0.062 | 0.237 | 1.76 |
| 2024_mc | slimmedMuons:standalone_only | 2619 | 3.04 | 3.21 | 14.7 | 0.020 | 0.141 | 5.59 |
| 2024_mc | slimmedMuons:tracker_not_global | 4690 | 0.65 | 0.73 | 1.2 | 0.924 | 0.967 | 2.49 |
| 2023_data | displacedGlobalMuons | 3112 | 0.32 | 1.76 | 14.4 | 0.138 | 0.243 | 3.70 |
| 2023_data | displacedStandAloneMuons | 5679 | 0.14 | 0.85 | 8.9 | 0.246 | 0.358 | 4.34 |
| 2023_data | displacedTracks | 8932 | 0.01 | 1.53 | 4.3 | 0.429 | 0.536 | 3.79 |
| 2023_data | slimmedDisplacedMuons:global | 2773 | 1.70 | 2.17 | 18.1 | 0.045 | 0.162 | 2.46 |
| 2023_data | slimmedDisplacedMuons:standalone_only | 377 | 1.91 | 2.40 | 4.9 | 0.029 | 0.509 | 4.14 |
| 2023_data | slimmedDisplacedMuons:tracker_not_global | 1053 | 0.82 | 2.02 | 4.7 | 0.132 | 0.527 | 2.58 |
| 2023_data | slimmedMuons:global | 3680 | 0.74 | 1.02 | 10.2 | 0.246 | 0.341 | 2.74 |
| 2023_data | slimmedMuons:other | 411 | 3.13 | 3.38 | 18.6 | 0.019 | 0.090 | 1.87 |
| 2023_data | slimmedMuons:standalone_only | 595 | 3.01 | 3.11 | 5.6 | 0.042 | 0.358 | 5.89 |
| 2023_data | slimmedMuons:tracker_not_global | 7605 | 0.55 | 0.73 | 1.2 | 0.926 | 0.964 | 2.49 |
| 2023_mc | displacedGlobalMuons | 1775 | 0.02 | 1.22 | 21.2 | 0.274 | 0.362 | 5.15 |
| 2023_mc | displacedStandAloneMuons | 7457 | 0.12 | 0.97 | 11.8 | 0.199 | 0.279 | 4.32 |
| 2023_mc | displacedTracks | 5319 | 0.06 | 1.66 | 3.1 | 0.568 | 0.675 | 3.01 |
| 2023_mc | slimmedDisplacedMuons:global | 1406 | 1.31 | 2.02 | 53.8 | 0.115 | 0.236 | 2.46 |
| 2023_mc | slimmedDisplacedMuons:standalone_only | 2182 | 2.06 | 3.56 | 84.2 | 0.004 | 0.111 | 3.12 |
| 2023_mc | slimmedDisplacedMuons:tracker_not_global | 871 | 1.12 | 2.01 | 4.1 | 0.255 | 0.635 | 2.50 |
| 2023_mc | slimmedMuons:global | 2126 | 0.09 | 1.01 | 3.6 | 0.487 | 0.583 | 2.74 |
| 2023_mc | slimmedMuons:other | 91 | 3.03 | 3.03 | 11.8 | 0.143 | 0.253 | 1.68 |
| 2023_mc | slimmedMuons:standalone_only | 2817 | 3.02 | 3.23 | 12.7 | 0.023 | 0.148 | 6.60 |
| 2023_mc | slimmedMuons:tracker_not_global | 5866 | 0.63 | 0.73 | 1.2 | 0.916 | 0.962 | 2.50 |
| 2022_data | displacedGlobalMuons | 3035 | 0.04 | 1.55 | 17.4 | 0.138 | 0.232 | 2.55 |
| 2022_data | displacedStandAloneMuons | 5349 | 0.12 | 0.77 | 9.7 | 0.253 | 0.355 | 4.44 |
| 2022_data | displacedTracks | 8740 | 0.02 | 1.59 | 3.7 | 0.475 | 0.581 | 4.27 |
| 2022_data | slimmedDisplacedMuons:global | 2694 | 1.06 | 2.27 | 22.6 | 0.039 | 0.146 | 2.44 |
| 2022_data | slimmedDisplacedMuons:standalone_only | 335 | 2.02 | 2.40 | 5.4 | 0.018 | 0.436 | 4.43 |
| 2022_data | slimmedDisplacedMuons:tracker_not_global | 954 | 1.57 | 2.01 | 4.7 | 0.134 | 0.540 | 2.49 |
| 2022_data | slimmedMuons:global | 3521 | 0.06 | 1.03 | 12.2 | 0.238 | 0.322 | 2.87 |
| 2022_data | slimmedMuons:other | 351 | 1.30 | 3.03 | 15.2 | 0.040 | 0.091 | 2.21 |
| 2022_data | slimmedMuons:standalone_only | 580 | 3.02 | 3.13 | 5.6 | 0.045 | 0.353 | 5.25 |
| 2022_data | slimmedMuons:tracker_not_global | 7362 | 0.66 | 0.73 | 1.2 | 0.921 | 0.962 | 2.49 |
| 2022_mc | displacedGlobalMuons | 1492 | 0.02 | 1.43 | 38.5 | 0.215 | 0.311 | 5.02 |
| 2022_mc | displacedStandAloneMuons | 6940 | 0.09 | 1.03 | 12.3 | 0.180 | 0.264 | 5.00 |
| 2022_mc | displacedTracks | 3875 | 0.13 | 1.76 | 3.5 | 0.501 | 0.621 | 3.14 |
| 2022_mc | slimmedDisplacedMuons:global | 1246 | 1.89 | 2.09 | 67.2 | 0.087 | 0.214 | 2.87 |
| 2022_mc | slimmedDisplacedMuons:standalone_only | 2323 | 1.97 | 3.67 | 94.1 | 0.001 | 0.096 | 3.22 |
| 2022_mc | slimmedDisplacedMuons:tracker_not_global | 620 | 1.48 | 2.00 | 4.1 | 0.276 | 0.634 | 2.59 |
| 2022_mc | slimmedMuons:global | 1760 | 0.08 | 1.01 | 4.3 | 0.426 | 0.530 | 2.73 |
| 2022_mc | slimmedMuons:other | 144 | 3.25 | 3.41 | 16.1 | 0.014 | 0.146 | 2.22 |
| 2022_mc | slimmedMuons:standalone_only | 2914 | 3.02 | 3.25 | 13.9 | 0.023 | 0.142 | 7.58 |
| 2022_mc | slimmedMuons:tracker_not_global | 3752 | 0.68 | 0.73 | 1.2 | 0.903 | 0.954 | 2.59 |
| 2018_data | displacedStandAloneMuons | 6581 | 0.06 | 1.00 | 8.7 | 0.233 | 0.343 | 4.37 |
| 2018_data | slimmedMuons:global | 4726 | 0.76 | 1.04 | 8.8 | 0.227 | 0.323 | 2.79 |
| 2018_data | slimmedMuons:other | 472 | 3.15 | 3.38 | 13.0 | 0.021 | 0.117 | 1.80 |
| 2018_data | slimmedMuons:standalone_only | 669 | 3.02 | 3.11 | 6.0 | 0.039 | 0.342 | 5.18 |
| 2018_data | slimmedMuons:tracker_not_global | 5683 | 0.65 | 0.73 | 1.2 | 0.891 | 0.939 | 2.61 |
| 2018_mc | displacedStandAloneMuons | 4802 | 0.05 | 1.07 | 12.9 | 0.219 | 0.272 | 5.22 |
| 2018_mc | slimmedMuons:global | 3274 | 1.00 | 1.04 | 32.0 | 0.166 | 0.179 | 2.74 |
| 2018_mc | slimmedMuons:other | 105 | 3.16 | 3.27 | 18.9 | 0.038 | 0.152 | 1.75 |
| 2018_mc | slimmedMuons:standalone_only | 362 | 1.85 | 3.07 | 5.3 | 0.091 | 0.439 | 5.08 |
| 2018_mc | slimmedMuons:tracker_not_global | 4053 | 0.67 | 0.73 | 1.1 | 0.944 | 0.974 | 2.63 |

## B3. Standalone track of pat::Muon entries: reachability, covariance, hit pattern, TrackExtra

`reachable` = standAloneMuon() (else outerTrack()) non-null and available; `cov` = all five diagonal covariance elements positive; `muon hits` = hitPattern().numberOfValidMuonHits() > 0; `extra` = TrackExtra available, so that recHits can be read; `held in` = the TrackExtra found at the same key in that collection.

| file | collection:type | n | reachable | cov | muon hits | extra available | extra held in slimmedDisplacedMuonTrackExtras | extra held in slimmedMuonTrackExtras | innerTrack extra | globalTrack extra |
|---|---|---|---|---|---|---|---|---|---|---|
| 2024_data | slimmedMuons:global | 3944 | 1.000 [1.000, 1.000] (3944/3944) | 1.000 [1.000, 1.000] (3944/3944) | 0.945 [0.941, 0.949] (3728/3944) | 0.000 [0.000, 0.000] (0/3944) | - | - | 0.604 [0.596, 0.611] (2381/3944) | 0.005 [0.004, 0.006] (19/3944) |
| 2024_data | slimmedMuons:tracker_not_global | 9293 | 0.020 [0.019, 0.022] (189/9293) | 1.000 [0.995, 1.000] (189/189) | 0.577 [0.540, 0.612] (109/189) | 0.000 [-0.000, 0.005] (0/189) | - | - | 0.042 [0.040, 0.044] (386/9293) | - |
| 2024_data | slimmedMuons:standalone_only | 670 | 1.000 [0.999, 1.000] (670/670) | 1.000 [0.999, 1.000] (670/670) | 0.679 [0.661, 0.697] (455/670) | 0.799 [0.783, 0.814] (535/670) | 0.000 [0.000, 0.002] (0/535) | 1.000 [0.998, 1.000] (535/535) | 0.143 [0.056, 0.319] (1/7) | - |
| 2024_data | slimmedMuons:other | 449 | 0.000 [0.000, 0.002] (0/449) | - | - | - | - | - | 0.927 [0.913, 0.938] (416/449) | - |
| 2024_data | slimmedDisplacedMuons:global | 2709 | 1.000 [1.000, 1.000] (2709/2709) | 1.000 [1.000, 1.000] (2709/2709) | 0.979 [0.976, 0.981] (2651/2709) | 0.000 [0.000, 0.000] (0/2709) | - | - | 0.862 [0.856, 0.869] (2336/2709) | 0.000 [0.000, 0.001] (1/2709) |
| 2024_data | slimmedDisplacedMuons:tracker_not_global | 1268 | 0.265 [0.253, 0.278] (336/1268) | 1.000 [0.997, 1.000] (336/336) | 0.634 [0.607, 0.660] (213/336) | 0.000 [0.000, 0.003] (0/336) | - | - | 0.482 [0.468, 0.496] (611/1268) | - |
| 2024_data | slimmedDisplacedMuons:standalone_only | 509 | 1.000 [0.998, 1.000] (509/509) | 1.000 [0.998, 1.000] (509/509) | 0.972 [0.964, 0.979] (495/509) | 0.589 [0.567, 0.611] (300/509) | 1.000 [0.997, 1.000] (300/300) | 0.000 [0.000, 0.003] (0/300) | 0.410 [0.335, 0.490] (16/39) | - |
| 2024_data_prompt | slimmedMuons:global | 3829 | 1.000 [1.000, 1.000] (3829/3829) | 1.000 [1.000, 1.000] (3829/3829) | 0.949 [0.945, 0.953] (3634/3829) | 0.000 [0.000, 0.000] (0/3829) | - | - | 0.606 [0.599, 0.614] (2322/3829) | 0.004 [0.003, 0.005] (15/3829) |
| 2024_data_prompt | slimmedMuons:tracker_not_global | 9206 | 0.022 [0.021, 0.024] (206/9206) | 1.000 [0.995, 1.000] (206/206) | 0.534 [0.499, 0.568] (110/206) | 0.005 [0.002, 0.013] (1/206) | 0.000 [0.000, 0.500] (0/1) | 1.000 [0.500, 1.000] (1/1) | 0.040 [0.038, 0.042] (367/9206) | - |
| 2024_data_prompt | slimmedMuons:standalone_only | 716 | 1.000 [0.999, 1.000] (716/716) | 1.000 [0.999, 1.000] (716/716) | 0.672 [0.654, 0.689] (481/716) | 0.744 [0.728, 0.760] (533/716) | 0.000 [0.000, 0.002] (0/533) | 1.000 [0.998, 1.000] (533/533) | 0.333 [0.177, 0.537] (2/6) | - |
| 2024_data_prompt | slimmedMuons:other | 428 | 0.000 [-0.000, 0.002] (0/428) | - | - | - | - | - | 0.935 [0.922, 0.946] (400/428) | - |
| 2024_data_prompt | slimmedDisplacedMuons:global | 2675 | 1.000 [1.000, 1.000] (2675/2675) | 1.000 [1.000, 1.000] (2675/2675) | 0.985 [0.983, 0.988] (2636/2675) | 0.000 [0.000, 0.000] (0/2675) | - | - | 0.856 [0.850, 0.863] (2291/2675) | 0.000 [0.000, 0.000] (0/2675) |
| 2024_data_prompt | slimmedDisplacedMuons:tracker_not_global | 1238 | 0.271 [0.258, 0.283] (335/1238) | 1.000 [0.997, 1.000] (335/335) | 0.675 [0.649, 0.700] (226/335) | 0.000 [0.000, 0.003] (0/335) | - | - | 0.494 [0.479, 0.508] (611/1238) | - |
| 2024_data_prompt | slimmedDisplacedMuons:standalone_only | 477 | 1.000 [0.998, 1.000] (477/477) | 1.000 [0.998, 1.000] (477/477) | 0.987 [0.981, 0.992] (471/477) | 0.589 [0.566, 0.611] (281/477) | 1.000 [0.996, 1.000] (281/281) | 0.000 [0.000, 0.004] (0/281) | 0.478 [0.377, 0.581] (11/23) | - |
| 2024_data_prompt_run383033 | slimmedMuons:standalone_only | 1846 | 1.000 [0.999, 1.000] (1846/1846) | 1.000 [0.999, 1.000] (1846/1846) | 0.790 [0.780, 0.799] (1458/1846) | 0.858 [0.849, 0.865] (1583/1846) | 0.000 [0.000, 0.001] (0/1583) | 1.000 [0.999, 1.000] (1583/1583) | - | - |
| 2024_data_prompt_run383033 | slimmedDisplacedMuons:standalone_only | 2211 | 1.000 [1.000, 1.000] (2211/2211) | 1.000 [1.000, 1.000] (2211/2211) | 1.000 [1.000, 1.000] (2211/2211) | 0.979 [0.975, 0.982] (2164/2211) | 1.000 [1.000, 1.000] (2164/2164) | 0.000 [0.000, 0.000] (0/2164) | - | - |
| 2024_mc | slimmedMuons:standalone_only | 2619 | 1.000 [1.000, 1.000] (2619/2619) | 1.000 [1.000, 1.000] (2619/2619) | 0.835 [0.828, 0.842] (2187/2619) | 0.905 [0.899, 0.910] (2369/2619) | 0.000 [0.000, 0.000] (0/2369) | 1.000 [1.000, 1.000] (2369/2369) | 0.000 [0.000, 0.200] (0/4) | - |
| 2024_mc | slimmedMuons:tracker_not_global | 4690 | 0.042 [0.040, 0.045] (199/4690) | 1.000 [0.995, 1.000] (199/199) | 0.764 [0.732, 0.793] (152/199) | 0.005 [0.002, 0.013] (1/199) | 0.000 [0.000, 0.500] (0/1) | 1.000 [0.500, 1.000] (1/1) | 0.041 [0.038, 0.044] (191/4690) | - |
| 2024_mc | slimmedMuons:global | 2068 | 1.000 [1.000, 1.000] (2068/2068) | 1.000 [1.000, 1.000] (2068/2068) | 0.922 [0.916, 0.928] (1907/2068) | 0.000 [0.000, 0.001] (1/2068) | 0.000 [0.000, 0.500] (0/1) | 1.000 [0.500, 1.000] (1/1) | 0.321 [0.311, 0.331] (664/2068) | 0.029 [0.026, 0.033] (61/2068) |
| 2024_mc | slimmedMuons:other | 97 | 0.000 [0.000, 0.010] (0/97) | - | - | - | - | - | 0.794 [0.750, 0.832] (77/97) | - |
| 2024_mc | slimmedDisplacedMuons:standalone_only | 2080 | 1.000 [1.000, 1.000] (2080/2080) | 1.000 [1.000, 1.000] (2080/2080) | 0.999 [0.997, 0.999] (2077/2080) | 0.925 [0.920, 0.931] (1925/2080) | 1.000 [0.999, 1.000] (1925/1925) | 0.000 [0.000, 0.001] (0/1925) | 0.125 [0.064, 0.230] (2/16) | - |
| 2024_mc | slimmedDisplacedMuons:global | 1571 | 1.000 [0.999, 1.000] (1571/1571) | 1.000 [0.999, 1.000] (1571/1571) | 0.982 [0.978, 0.985] (1542/1571) | 0.000 [0.000, 0.001] (0/1571) | - | - | 0.727 [0.716, 0.738] (1142/1571) | 0.069 [0.063, 0.075] (108/1571) |
| 2024_mc | slimmedDisplacedMuons:tracker_not_global | 678 | 0.459 [0.440, 0.478] (311/678) | 1.000 [0.997, 1.000] (311/311) | 0.772 [0.747, 0.795] (240/311) | 0.000 [0.000, 0.003] (0/311) | - | - | 0.385 [0.366, 0.404] (261/678) | - |
| 2023_data | slimmedMuons:global | 3680 | 1.000 [1.000, 1.000] (3680/3680) | 1.000 [1.000, 1.000] (3680/3680) | 0.951 [0.947, 0.954] (3498/3680) | 0.000 [0.000, 0.000] (0/3680) | - | - | 0.670 [0.662, 0.678] (2466/3680) | 0.003 [0.002, 0.004] (12/3680) |
| 2023_data | slimmedMuons:tracker_not_global | 7605 | 0.019 [0.018, 0.021] (148/7605) | 1.000 [0.993, 1.000] (148/148) | 0.480 [0.439, 0.521] (71/148) | 0.000 [0.000, 0.007] (0/148) | - | - | 0.042 [0.040, 0.044] (319/7605) | - |
| 2023_data | slimmedMuons:other | 411 | 0.000 [0.000, 0.002] (0/411) | - | - | - | - | - | 0.915 [0.900, 0.928] (376/411) | - |
| 2023_data | slimmedMuons:standalone_only | 595 | 1.000 [0.998, 1.000] (595/595) | 1.000 [0.998, 1.000] (595/595) | 0.652 [0.632, 0.671] (388/595) | 0.802 [0.785, 0.818] (477/595) | 0.000 [0.000, 0.002] (0/477) | 1.000 [0.998, 1.000] (477/477) | 0.200 [0.079, 0.421] (1/5) | - |
| 2023_data | slimmedDisplacedMuons:global | 2773 | 1.000 [1.000, 1.000] (2773/2773) | 1.000 [1.000, 1.000] (2773/2773) | 0.981 [0.978, 0.984] (2721/2773) | 0.000 [0.000, 0.000] (0/2773) | - | - | 0.869 [0.862, 0.875] (2409/2773) | 0.000 [0.000, 0.000] (0/2773) |
| 2023_data | slimmedDisplacedMuons:tracker_not_global | 1053 | 0.253 [0.239, 0.266] (266/1053) | 1.000 [0.996, 1.000] (266/266) | 0.688 [0.659, 0.716] (183/266) | 0.000 [-0.000, 0.004] (0/266) | - | - | 0.534 [0.518, 0.549] (562/1053) | - |
| 2023_data | slimmedDisplacedMuons:standalone_only | 377 | 1.000 [0.997, 1.000] (377/377) | 1.000 [0.997, 1.000] (377/377) | 0.987 [0.979, 0.991] (372/377) | 0.597 [0.571, 0.622] (225/377) | 1.000 [0.996, 1.000] (225/225) | 0.000 [0.000, 0.004] (0/225) | 0.333 [0.240, 0.442] (7/21) | - |
| 2023_mc | slimmedMuons:standalone_only | 2817 | 1.000 [1.000, 1.000] (2817/2817) | 1.000 [1.000, 1.000] (2817/2817) | 0.802 [0.795, 0.810] (2260/2817) | 0.902 [0.896, 0.907] (2540/2817) | 0.000 [0.000, 0.000] (0/2540) | 1.000 [1.000, 1.000] (2540/2540) | 0.333 [0.136, 0.614] (1/3) | - |
| 2023_mc | slimmedMuons:tracker_not_global | 5866 | 0.038 [0.035, 0.040] (220/5866) | 1.000 [0.995, 1.000] (220/220) | 0.618 [0.585, 0.650] (136/220) | 0.000 [0.000, 0.005] (0/220) | - | - | 0.044 [0.042, 0.047] (260/5866) | - |
| 2023_mc | slimmedMuons:global | 2126 | 1.000 [1.000, 1.000] (2126/2126) | 1.000 [1.000, 1.000] (2126/2126) | 0.910 [0.904, 0.916] (1935/2126) | 0.000 [0.000, 0.000] (0/2126) | - | - | 0.262 [0.252, 0.271] (556/2126) | 0.042 [0.038, 0.046] (89/2126) |
| 2023_mc | slimmedMuons:other | 91 | 0.000 [0.000, 0.011] (0/91) | - | - | - | - | - | 0.758 [0.711, 0.800] (69/91) | - |
| 2023_mc | slimmedDisplacedMuons:standalone_only | 2182 | 1.000 [1.000, 1.000] (2182/2182) | 1.000 [1.000, 1.000] (2182/2182) | 0.997 [0.996, 0.998] (2176/2182) | 0.904 [0.897, 0.910] (1972/2182) | 1.000 [0.999, 1.000] (1972/1972) | 0.000 [0.000, 0.001] (0/1972) | 0.500 [0.400, 0.600] (12/24) | - |
| 2023_mc | slimmedDisplacedMuons:global | 1406 | 1.000 [0.999, 1.000] (1406/1406) | 1.000 [0.999, 1.000] (1406/1406) | 0.972 [0.968, 0.976] (1367/1406) | 0.000 [0.000, 0.001] (0/1406) | - | - | 0.634 [0.621, 0.647] (892/1406) | 0.157 [0.148, 0.167] (221/1406) |
| 2023_mc | slimmedDisplacedMuons:tracker_not_global | 871 | 0.434 [0.417, 0.451] (378/871) | 1.000 [0.997, 1.000] (378/378) | 0.722 [0.699, 0.745] (273/378) | 0.000 [-0.000, 0.003] (0/378) | - | - | 0.419 [0.402, 0.436] (365/871) | - |
| 2022_data | slimmedMuons:global | 3521 | 1.000 [1.000, 1.000] (3521/3521) | 1.000 [1.000, 1.000] (3521/3521) | 0.945 [0.941, 0.948] (3326/3521) | 0.002 [0.001, 0.003] (7/3521) | 0.000 [0.000, 0.125] (0/7) | 1.000 [0.875, 1.000] (7/7) | 0.685 [0.677, 0.693] (2412/3521) | 0.004 [0.003, 0.005] (14/3521) |
| 2022_data | slimmedMuons:tracker_not_global | 7362 | 0.027 [0.025, 0.029] (200/7362) | 1.000 [0.995, 1.000] (200/200) | 0.495 [0.460, 0.530] (99/200) | 0.000 [0.000, 0.005] (0/200) | - | - | 0.046 [0.044, 0.049] (342/7362) | - |
| 2022_data | slimmedMuons:other | 351 | 0.000 [0.000, 0.003] (0/351) | - | - | - | - | - | 0.926 [0.911, 0.939] (325/351) | - |
| 2022_data | slimmedMuons:standalone_only | 580 | 1.000 [0.998, 1.000] (580/580) | 1.000 [0.998, 1.000] (580/580) | 0.655 [0.635, 0.675] (380/580) | 0.781 [0.763, 0.798] (453/580) | 0.000 [0.000, 0.002] (0/453) | 1.000 [0.998, 1.000] (453/453) | 0.400 [0.261, 0.557] (4/10) | - |
| 2022_data | slimmedDisplacedMuons:global | 2694 | 1.000 [1.000, 1.000] (2694/2694) | 1.000 [1.000, 1.000] (2694/2694) | 0.986 [0.983, 0.988] (2655/2694) | 0.000 [0.000, 0.000] (0/2694) | - | - | 0.880 [0.873, 0.886] (2370/2694) | 0.000 [0.000, 0.001] (1/2694) |
| 2022_data | slimmedDisplacedMuons:tracker_not_global | 954 | 0.244 [0.231, 0.258] (233/954) | 1.000 [0.996, 1.000] (233/233) | 0.682 [0.651, 0.712] (159/233) | 0.000 [0.000, 0.004] (0/233) | - | - | 0.543 [0.527, 0.559] (518/954) | - |
| 2022_data | slimmedDisplacedMuons:standalone_only | 335 | 1.000 [0.997, 1.000] (335/335) | 1.000 [0.997, 1.000] (335/335) | 0.985 [0.977, 0.990] (330/335) | 0.648 [0.621, 0.673] (217/335) | 1.000 [0.995, 1.000] (217/217) | 0.000 [0.000, 0.005] (0/217) | 0.444 [0.333, 0.561] (8/18) | - |
| 2022_mc | slimmedMuons:standalone_only | 2914 | 1.000 [1.000, 1.000] (2914/2914) | 1.000 [1.000, 1.000] (2914/2914) | 0.821 [0.813, 0.828] (2391/2914) | 0.899 [0.894, 0.905] (2621/2914) | 0.000 [0.000, 0.000] (0/2621) | 1.000 [1.000, 1.000] (2621/2621) | 0.800 [0.579, 0.921] (4/5) | - |
| 2022_mc | slimmedMuons:tracker_not_global | 3752 | 0.059 [0.056, 0.063] (223/3752) | 1.000 [0.996, 1.000] (223/223) | 0.632 [0.599, 0.664] (141/223) | 0.000 [0.000, 0.004] (0/223) | - | - | 0.056 [0.052, 0.060] (209/3752) | - |
| 2022_mc | slimmedMuons:global | 1760 | 1.000 [0.999, 1.000] (1760/1760) | 1.000 [0.999, 1.000] (1760/1760) | 0.907 [0.900, 0.914] (1596/1760) | 0.002 [0.001, 0.003] (3/1760) | 0.000 [0.000, 0.250] (0/3) | 1.000 [0.750, 1.000] (3/3) | 0.289 [0.278, 0.300] (508/1760) | 0.032 [0.028, 0.036] (56/1760) |
| 2022_mc | slimmedMuons:other | 144 | 0.000 [0.000, 0.007] (0/144) | - | - | - | - | - | 0.868 [0.837, 0.894] (125/144) | - |
| 2022_mc | slimmedDisplacedMuons:standalone_only | 2323 | 1.000 [1.000, 1.000] (2323/2323) | 1.000 [1.000, 1.000] (2323/2323) | 0.998 [0.997, 0.999] (2318/2323) | 0.930 [0.924, 0.935] (2160/2323) | 1.000 [1.000, 1.000] (2160/2160) | 0.000 [0.000, 0.000] (0/2160) | 0.600 [0.443, 0.739] (6/10) | - |
| 2022_mc | slimmedDisplacedMuons:tracker_not_global | 620 | 0.473 [0.453, 0.493] (293/620) | 1.000 [0.997, 1.000] (293/293) | 0.771 [0.746, 0.795] (226/293) | 0.000 [0.000, 0.003] (0/293) | - | - | 0.437 [0.417, 0.457] (271/620) | - |
| 2022_mc | slimmedDisplacedMuons:global | 1246 | 1.000 [0.999, 1.000] (1246/1246) | 1.000 [0.999, 1.000] (1246/1246) | 0.982 [0.977, 0.985] (1223/1246) | 0.000 [0.000, 0.001] (0/1246) | - | - | 0.617 [0.603, 0.631] (769/1246) | 0.189 [0.179, 0.201] (236/1246) |
| 2018_data | slimmedMuons:global | 4726 | 1.000 [1.000, 1.000] (4726/4726) | 1.000 [1.000, 1.000] (4726/4726) | 0.949 [0.945, 0.952] (4483/4726) | 0.002 [0.002, 0.003] (10/4726) | 0.000 [0.000, 0.091] (0/10) | 1.000 [0.909, 1.000] (10/10) | 0.000 [0.000, 0.000] (0/4726) | 0.000 [0.000, 0.000] (0/4726) |
| 2018_data | slimmedMuons:tracker_not_global | 5683 | 0.031 [0.029, 0.033] (175/5683) | 1.000 [0.994, 1.000] (175/175) | 0.491 [0.454, 0.529] (86/175) | 0.000 [0.000, 0.006] (0/175) | - | - | 0.000 [0.000, 0.000] (0/5683) | - |
| 2018_data | slimmedMuons:standalone_only | 669 | 1.000 [0.999, 1.000] (669/669) | 1.000 [0.999, 1.000] (669/669) | 0.698 [0.680, 0.716] (467/669) | 0.782 [0.765, 0.797] (523/669) | 0.000 [0.000, 0.002] (0/523) | 1.000 [0.998, 1.000] (523/523) | 0.000 [0.000, 0.100] (0/9) | - |
| 2018_data | slimmedMuons:other | 472 | 0.000 [0.000, 0.002] (0/472) | - | - | - | - | - | 0.000 [0.000, 0.002] (0/472) | - |
| 2018_mc | slimmedMuons:tracker_not_global | 4053 | 0.050 [0.047, 0.054] (203/4053) | 1.000 [0.995, 1.000] (203/203) | 0.507 [0.472, 0.542] (103/203) | 0.000 [0.000, 0.005] (0/203) | - | - | 0.030 [0.028, 0.033] (123/4053) | - |
| 2018_mc | slimmedMuons:global | 3274 | 1.000 [1.000, 1.000] (3274/3274) | 1.000 [1.000, 1.000] (3274/3274) | 0.969 [0.966, 0.972] (3172/3274) | 0.001 [0.001, 0.002] (4/3274) | 0.000 [0.000, 0.200] (0/4) | 1.000 [0.800, 1.000] (4/4) | 0.819 [0.813, 0.826] (2683/3274) | 0.001 [0.001, 0.002] (4/3274) |
| 2018_mc | slimmedMuons:standalone_only | 362 | 1.000 [0.997, 1.000] (362/362) | 1.000 [0.997, 1.000] (362/362) | 0.727 [0.702, 0.749] (263/362) | 0.677 [0.652, 0.701] (245/362) | 0.000 [0.000, 0.004] (0/245) | 1.000 [0.996, 1.000] (245/245) | 0.600 [0.383, 0.784] (3/5) | - |
| 2018_mc | slimmedMuons:other | 105 | 0.000 [0.000, 0.009] (0/105) | - | - | - | - | - | 0.857 [0.820, 0.888] (90/105) | - |

### B3b. TrackExtra of the standalone track by muon pT, standalone-only displaced muons

| file | 0-3.5 | 3.5-5 | 5-10 | 10-20 | 20-30 | 30-50 | 50-100 | >100 |
|---|---|---|---|---|---|---|---|---|
| 2024_data | 0/19 | 46/220 | 171/176 | 36/38 | 10/13 | 15/19 | 16/16 | 6/8 |
| 2024_data_prompt | 0/10 | 42/219 | 147/152 | 41/43 | 15/15 | 15/15 | 13/14 | 8/9 |
| 2024_data_prompt_run383033 | 0/0 | 19/66 | 95/95 | 186/186 | 220/220 | 320/320 | 658/658 | 666/666 |
| 2024_mc | 0/9 | 51/195 | 183/184 | 121/121 | 124/125 | 216/216 | 425/425 | 805/805 |
| 2023_data | 0/11 | 48/182 | 127/131 | 29/30 | 8/8 | 3/3 | 2/2 | 8/10 |
| 2023_mc | 0/9 | 45/234 | 208/214 | 134/137 | 109/110 | 150/150 | 328/328 | 998/1000 |
| 2022_data | 0/6 | 36/140 | 116/118 | 35/38 | 9/10 | 11/12 | 5/6 | 5/5 |
| 2022_mc | 0/2 | 66/222 | 211/213 | 114/116 | 87/87 | 174/175 | 390/390 | 1118/1118 |

### B3c. Valid recHits of standalone tracks with an available TrackExtra (sum over tracks)

- 2024_data slimmedMuons:standalone_only: invalid:CSC 40, invalid:DT 313, invalid:GEM 4, invalid:RPC 179, mu:CSC 131, mu:DT 592, mu:GEM 9, mu:RPC 560
- 2024_data slimmedDisplacedMuons:standalone_only: invalid:CSC 13, invalid:DT 16, invalid:GEM 6, invalid:RPC 6, mu:CSC 309, mu:DT 513, mu:GEM 37, mu:RPC 577
- 2024_data_prompt slimmedMuons:tracker_not_global: invalid:CSC 2
- 2024_data_prompt slimmedMuons:standalone_only: invalid:CSC 58, invalid:DT 304, invalid:GEM 6, invalid:RPC 184, mu:CSC 146, mu:DT 579, mu:GEM 20, mu:RPC 462
- 2024_data_prompt slimmedDisplacedMuons:standalone_only: invalid:CSC 21, invalid:DT 15, invalid:RPC 1, mu:CSC 247, mu:DT 535, mu:GEM 50, mu:RPC 524
- 2024_data_prompt_run383033 slimmedMuons:standalone_only: invalid:CSC 490, invalid:DT 591, invalid:GEM 5, invalid:RPC 336, mu:CSC 251, mu:DT 2132, mu:GEM 17, mu:RPC 2764
- 2024_data_prompt_run383033 slimmedDisplacedMuons:standalone_only: invalid:CSC 15, invalid:DT 236, invalid:RPC 17, mu:CSC 256, mu:DT 6202, mu:GEM 17, mu:RPC 6030
- 2024_mc slimmedMuons:standalone_only: invalid:CSC 165, invalid:DT 983, invalid:GEM 3, invalid:RPC 922, mu:CSC 1517, mu:DT 3401, mu:GEM 38, mu:RPC 6981
- 2024_mc slimmedMuons:tracker_not_global: mu:CSC 3, mu:GEM 2, mu:RPC 2
- 2024_mc slimmedMuons:global: mu:CSC 4, mu:RPC 3
- 2024_mc slimmedDisplacedMuons:standalone_only: invalid:CSC 59, invalid:DT 104, invalid:GEM 1, invalid:RPC 19, mu:CSC 1842, mu:DT 3991, mu:GEM 222, mu:RPC 6846
- 2023_data slimmedMuons:standalone_only: invalid:CSC 44, invalid:DT 290, invalid:RPC 162, mu:CSC 136, mu:DT 497, mu:GEM 4, mu:RPC 421
- 2023_data slimmedDisplacedMuons:standalone_only: invalid:CSC 14, invalid:DT 13, invalid:GEM 4, invalid:RPC 1, mu:CSC 259, mu:DT 350, mu:GEM 51, mu:RPC 325
- 2023_mc slimmedMuons:standalone_only: invalid:CSC 150, invalid:DT 1036, invalid:GEM 2, invalid:RPC 1147, mu:CSC 1237, mu:DT 3770, mu:GEM 28, mu:RPC 7287
- 2023_mc slimmedDisplacedMuons:standalone_only: invalid:CSC 55, invalid:DT 110, invalid:RPC 25, mu:CSC 1713, mu:DT 4206, mu:GEM 137, mu:RPC 7256
- 2022_data slimmedMuons:global: invalid:DT 2, mu:CSC 2, mu:DT 12, mu:GEM 1, mu:RPC 10
- 2022_data slimmedMuons:standalone_only: invalid:CSC 53, invalid:DT 256, invalid:GEM 7, invalid:RPC 170, mu:CSC 102, mu:DT 475, mu:GEM 7, mu:RPC 468
- 2022_data slimmedDisplacedMuons:standalone_only: invalid:CSC 11, invalid:DT 19, invalid:GEM 2, invalid:RPC 1, mu:CSC 173, mu:DT 413, mu:GEM 24, mu:RPC 471
- 2022_mc slimmedMuons:standalone_only: invalid:CSC 173, invalid:DT 1011, invalid:GEM 1, invalid:RPC 1154, mu:CSC 1466, mu:DT 3785, mu:GEM 41, mu:RPC 7689
- 2022_mc slimmedMuons:global: invalid:DT 1, mu:DT 6, mu:RPC 4
- 2022_mc slimmedDisplacedMuons:standalone_only: invalid:CSC 71, invalid:DT 127, invalid:RPC 28, mu:CSC 1920, mu:DT 4552, mu:GEM 142, mu:RPC 8059
- 2018_data slimmedMuons:global: invalid:DT 1, invalid:RPC 1, mu:DT 38, mu:RPC 43
- 2018_data slimmedMuons:standalone_only: invalid:CSC 31, invalid:DT 280, invalid:RPC 188, mu:CSC 111, mu:DT 601, mu:RPC 669
- 2018_mc slimmedMuons:global: invalid:DT 2, mu:DT 12, mu:RPC 18
- 2018_mc slimmedMuons:standalone_only: invalid:CSC 50, invalid:DT 98, invalid:RPC 90, mu:CSC 129, mu:DT 252, mu:RPC 428

## B4. Chamber and segment matches stored on pat::Muon

`segment refs available` = segment matches whose DT/CSC segment Ref resolves in this file (segments are stored only for muons above the slimmer's `segmentsMuonSelection`); the local x, y of every segment match are stored regardless.

| file | collection:type | n | matches valid | >=1 segment match | mean matched stations | segment refs non-null | segment refs available |
|---|---|---|---|---|---|---|---|
| 2024_data | slimmedMuons:global | 3944 | 1.000 [1.000, 1.000] (3944/3944) | 0.867 [0.861, 0.872] (3418/3944) | 2.46 | 13587 | 0.068 [0.066, 0.070] (925/13587) |
| 2024_data | slimmedMuons:tracker_not_global | 9293 | 1.000 [1.000, 1.000] (9293/9293) | 1.000 [1.000, 1.000] (9293/9293) | 1.08 | 18259 | 0.009 [0.009, 0.010] (173/18259) |
| 2024_data | slimmedMuons:standalone_only | 670 | 1.000 [0.999, 1.000] (670/670) | 0.758 [0.741, 0.774] (508/670) | 1.49 | 1288 | 0.104 [0.096, 0.113] (134/1288) |
| 2024_data | slimmedMuons:other | 449 | 1.000 [0.998, 1.000] (449/449) | 0.621 [0.598, 0.644] (279/449) | 0.00 | 918 | 0.117 [0.106, 0.128] (107/918) |
| 2024_data | slimmedDisplacedMuons:global | 2709 | 1.000 [1.000, 1.000] (2709/2709) | 0.983 [0.980, 0.985] (2662/2709) | 3.02 | 11107 | 0.090 [0.087, 0.093] (997/11107) |
| 2024_data | slimmedDisplacedMuons:tracker_not_global | 1268 | 1.000 [0.999, 1.000] (1268/1268) | 1.000 [0.999, 1.000] (1268/1268) | 1.37 | 3474 | 0.108 [0.103, 0.114] (376/3474) |
| 2024_data | slimmedDisplacedMuons:standalone_only | 509 | 1.000 [0.998, 1.000] (509/509) | 0.790 [0.771, 0.807] (402/509) | 1.92 | 1445 | 0.045 [0.040, 0.051] (65/1445) |
| 2024_data_prompt | slimmedMuons:global | 3829 | 1.000 [1.000, 1.000] (3829/3829) | 0.878 [0.872, 0.883] (3361/3829) | 2.49 | 13422 | 0.068 [0.066, 0.071] (918/13422) |
| 2024_data_prompt | slimmedMuons:tracker_not_global | 9206 | 1.000 [1.000, 1.000] (9206/9206) | 1.000 [1.000, 1.000] (9206/9206) | 1.09 | 18149 | 0.010 [0.010, 0.011] (190/18149) |
| 2024_data_prompt | slimmedMuons:standalone_only | 716 | 1.000 [0.999, 1.000] (716/716) | 0.806 [0.791, 0.820] (577/716) | 1.59 | 1393 | 0.064 [0.058, 0.071] (89/1393) |
| 2024_data_prompt | slimmedMuons:other | 428 | 1.000 [0.998, 1.000] (428/428) | 0.706 [0.683, 0.727] (302/428) | 0.00 | 1032 | 0.149 [0.138, 0.161] (154/1032) |
| 2024_data_prompt | slimmedDisplacedMuons:global | 2675 | 1.000 [1.000, 1.000] (2675/2675) | 0.983 [0.981, 0.985] (2630/2675) | 3.02 | 11085 | 0.082 [0.080, 0.085] (914/11085) |
| 2024_data_prompt | slimmedDisplacedMuons:tracker_not_global | 1238 | 1.000 [0.999, 1.000] (1238/1238) | 1.000 [0.999, 1.000] (1238/1238) | 1.38 | 3358 | 0.097 [0.092, 0.103] (327/3358) |
| 2024_data_prompt | slimmedDisplacedMuons:standalone_only | 477 | 1.000 [0.998, 1.000] (477/477) | 0.761 [0.741, 0.780] (363/477) | 1.96 | 1243 | 0.047 [0.042, 0.054] (59/1243) |
| 2024_data_prompt_run383033 | slimmedMuons:standalone_only | 1846 | 1.000 [0.999, 1.000] (1846/1846) | 0.751 [0.741, 0.761] (1387/1846) | 1.93 | 4597 | 0.164 [0.159, 0.170] (756/4597) |
| 2024_data_prompt_run383033 | slimmedDisplacedMuons:standalone_only | 2211 | 1.000 [1.000, 1.000] (2211/2211) | 0.485 [0.474, 0.495] (1072/2211) | 1.30 | 3323 | 0.532 [0.523, 0.540] (1767/3323) |
| 2024_mc | slimmedMuons:standalone_only | 2619 | 1.000 [1.000, 1.000] (2619/2619) | 0.880 [0.874, 0.886] (2305/2619) | 2.36 | 8875 | 0.203 [0.199, 0.207] (1800/8875) |
| 2024_mc | slimmedMuons:tracker_not_global | 4690 | 1.000 [1.000, 1.000] (4690/4690) | 1.000 [1.000, 1.000] (4690/4690) | 1.11 | 9057 | 0.013 [0.012, 0.014] (118/9057) |
| 2024_mc | slimmedMuons:global | 2068 | 1.000 [1.000, 1.000] (2068/2068) | 0.706 [0.696, 0.716] (1461/2068) | 1.69 | 5196 | 0.358 [0.352, 0.365] (1862/5196) |
| 2024_mc | slimmedMuons:other | 97 | 1.000 [0.990, 1.000] (97/97) | 0.485 [0.434, 0.535] (47/97) | 0.00 | 119 | 0.353 [0.311, 0.398] (42/119) |
| 2024_mc | slimmedDisplacedMuons:standalone_only | 2080 | 1.000 [1.000, 1.000] (2080/2080) | 0.848 [0.840, 0.855] (1763/2080) | 2.56 | 7122 | 0.617 [0.611, 0.622] (4392/7122) |
| 2024_mc | slimmedDisplacedMuons:global | 1571 | 1.000 [0.999, 1.000] (1571/1571) | 0.938 [0.932, 0.944] (1474/1571) | 2.68 | 5730 | 0.577 [0.570, 0.583] (3306/5730) |
| 2024_mc | slimmedDisplacedMuons:tracker_not_global | 678 | 1.000 [0.999, 1.000] (678/678) | 1.000 [0.999, 1.000] (678/678) | 1.35 | 1636 | 0.133 [0.124, 0.141] (217/1636) |
| 2023_data | slimmedMuons:global | 3680 | 1.000 [1.000, 1.000] (3680/3680) | 0.902 [0.897, 0.907] (3321/3680) | 2.62 | 13250 | 0.075 [0.073, 0.077] (991/13250) |
| 2023_data | slimmedMuons:tracker_not_global | 7605 | 1.000 [1.000, 1.000] (7605/7605) | 1.000 [1.000, 1.000] (7605/7605) | 1.09 | 14170 | 0.010 [0.009, 0.011] (143/14170) |
| 2023_data | slimmedMuons:other | 411 | 1.000 [0.998, 1.000] (411/411) | 0.676 [0.653, 0.699] (278/411) | 0.00 | 958 | 0.141 [0.130, 0.153] (135/958) |
| 2023_data | slimmedMuons:standalone_only | 595 | 1.000 [0.998, 1.000] (595/595) | 0.790 [0.773, 0.806] (470/595) | 1.49 | 1166 | 0.055 [0.049, 0.062] (64/1166) |
| 2023_data | slimmedDisplacedMuons:global | 2773 | 1.000 [1.000, 1.000] (2773/2773) | 0.986 [0.984, 0.988] (2734/2773) | 3.01 | 11402 | 0.095 [0.092, 0.098] (1082/11402) |
| 2023_data | slimmedDisplacedMuons:tracker_not_global | 1053 | 1.000 [0.999, 1.000] (1053/1053) | 1.000 [0.999, 1.000] (1053/1053) | 1.49 | 2966 | 0.117 [0.111, 0.123] (346/2966) |
| 2023_data | slimmedDisplacedMuons:standalone_only | 377 | 1.000 [0.997, 1.000] (377/377) | 0.796 [0.774, 0.816] (300/377) | 1.86 | 943 | 0.025 [0.021, 0.031] (24/943) |
| 2023_mc | slimmedMuons:standalone_only | 2817 | 1.000 [1.000, 1.000] (2817/2817) | 0.858 [0.851, 0.864] (2416/2817) | 2.23 | 9574 | 0.191 [0.187, 0.195] (1831/9574) |
| 2023_mc | slimmedMuons:tracker_not_global | 5866 | 1.000 [1.000, 1.000] (5866/5866) | 1.000 [1.000, 1.000] (5866/5866) | 1.10 | 11733 | 0.012 [0.011, 0.013] (141/11733) |
| 2023_mc | slimmedMuons:global | 2126 | 1.000 [1.000, 1.000] (2126/2126) | 0.683 [0.672, 0.693] (1451/2126) | 1.59 | 5205 | 0.333 [0.327, 0.340] (1734/5205) |
| 2023_mc | slimmedMuons:other | 91 | 1.000 [0.989, 1.000] (91/91) | 0.429 [0.378, 0.481] (39/91) | 0.00 | 103 | 0.379 [0.332, 0.427] (39/103) |
| 2023_mc | slimmedDisplacedMuons:standalone_only | 2182 | 1.000 [1.000, 1.000] (2182/2182) | 0.838 [0.830, 0.846] (1829/2182) | 2.52 | 7554 | 0.662 [0.656, 0.667] (4998/7554) |
| 2023_mc | slimmedDisplacedMuons:global | 1406 | 1.000 [0.999, 1.000] (1406/1406) | 0.914 [0.906, 0.921] (1285/1406) | 2.53 | 5184 | 0.559 [0.552, 0.566] (2898/5184) |
| 2023_mc | slimmedDisplacedMuons:tracker_not_global | 871 | 1.000 [0.999, 1.000] (871/871) | 1.000 [0.999, 1.000] (871/871) | 1.34 | 2332 | 0.159 [0.152, 0.167] (371/2332) |
| 2022_data | slimmedMuons:global | 3521 | 1.000 [1.000, 1.000] (3521/3521) | 0.901 [0.896, 0.906] (3173/3521) | 2.65 | 12763 | 0.087 [0.085, 0.090] (1115/12763) |
| 2022_data | slimmedMuons:tracker_not_global | 7362 | 1.000 [1.000, 1.000] (7362/7362) | 1.000 [1.000, 1.000] (7362/7362) | 1.09 | 13996 | 0.015 [0.014, 0.016] (214/13996) |
| 2022_data | slimmedMuons:other | 351 | 1.000 [0.997, 1.000] (351/351) | 0.601 [0.575, 0.627] (211/351) | 0.00 | 699 | 0.183 [0.169, 0.198] (128/699) |
| 2022_data | slimmedMuons:standalone_only | 580 | 1.000 [0.998, 1.000] (580/580) | 0.762 [0.744, 0.779] (442/580) | 1.44 | 1053 | 0.089 [0.081, 0.098] (94/1053) |
| 2022_data | slimmedDisplacedMuons:global | 2694 | 1.000 [1.000, 1.000] (2694/2694) | 0.987 [0.984, 0.989] (2658/2694) | 3.05 | 10921 | 0.105 [0.102, 0.108] (1146/10921) |
| 2022_data | slimmedDisplacedMuons:tracker_not_global | 954 | 1.000 [0.999, 1.000] (954/954) | 1.000 [0.999, 1.000] (954/954) | 1.45 | 2702 | 0.113 [0.107, 0.119] (306/2702) |
| 2022_data | slimmedDisplacedMuons:standalone_only | 335 | 1.000 [0.997, 1.000] (335/335) | 0.806 [0.783, 0.827] (270/335) | 2.03 | 899 | 0.030 [0.025, 0.036] (27/899) |
| 2022_mc | slimmedMuons:standalone_only | 2914 | 1.000 [1.000, 1.000] (2914/2914) | 0.862 [0.856, 0.868] (2512/2914) | 2.28 | 10209 | 0.205 [0.201, 0.209] (2093/10209) |
| 2022_mc | slimmedMuons:tracker_not_global | 3752 | 1.000 [1.000, 1.000] (3752/3752) | 1.000 [1.000, 1.000] (3752/3752) | 1.10 | 7018 | 0.015 [0.014, 0.016] (105/7018) |
| 2022_mc | slimmedMuons:global | 1760 | 1.000 [0.999, 1.000] (1760/1760) | 0.708 [0.697, 0.719] (1246/1760) | 1.73 | 4602 | 0.402 [0.395, 0.409] (1850/4602) |
| 2022_mc | slimmedMuons:other | 144 | 1.000 [0.993, 1.000] (144/144) | 0.431 [0.390, 0.472] (62/144) | 0.00 | 211 | 0.389 [0.356, 0.423] (82/211) |
| 2022_mc | slimmedDisplacedMuons:standalone_only | 2323 | 1.000 [1.000, 1.000] (2323/2323) | 0.841 [0.833, 0.849] (1954/2323) | 2.52 | 8141 | 0.684 [0.679, 0.690] (5572/8141) |
| 2022_mc | slimmedDisplacedMuons:tracker_not_global | 620 | 1.000 [0.998, 1.000] (620/620) | 1.000 [0.998, 1.000] (620/620) | 1.30 | 1482 | 0.148 [0.139, 0.157] (219/1482) |
| 2022_mc | slimmedDisplacedMuons:global | 1246 | 1.000 [0.999, 1.000] (1246/1246) | 0.941 [0.934, 0.948] (1173/1246) | 2.66 | 4841 | 0.558 [0.550, 0.565] (2699/4841) |
| 2018_data | slimmedMuons:global | 4726 | 1.000 [1.000, 1.000] (4726/4726) | 0.916 [0.912, 0.920] (4331/4726) | 2.78 | 18349 | 0.041 [0.040, 0.043] (757/18349) |
| 2018_data | slimmedMuons:tracker_not_global | 5683 | 1.000 [1.000, 1.000] (5683/5683) | 1.000 [1.000, 1.000] (5683/5683) | 1.15 | 10555 | 0.017 [0.016, 0.018] (180/10555) |
| 2018_data | slimmedMuons:standalone_only | 669 | 1.000 [0.999, 1.000] (669/669) | 0.792 [0.776, 0.807] (530/669) | 1.51 | 1246 | 0.122 [0.113, 0.132] (152/1246) |
| 2018_data | slimmedMuons:other | 472 | 1.000 [0.998, 1.000] (472/472) | 0.669 [0.648, 0.691] (316/472) | 0.00 | 1025 | 0.092 [0.083, 0.101] (94/1025) |
| 2018_mc | slimmedMuons:tracker_not_global | 4053 | 1.000 [1.000, 1.000] (4053/4053) | 1.000 [1.000, 1.000] (4053/4053) | 1.08 | 5972 | 0.014 [0.012, 0.015] (82/5972) |
| 2018_mc | slimmedMuons:global | 3274 | 1.000 [1.000, 1.000] (3274/3274) | 0.934 [0.930, 0.938] (3058/3274) | 3.05 | 12040 | 0.165 [0.162, 0.168] (1986/12040) |
| 2018_mc | slimmedMuons:standalone_only | 362 | 1.000 [0.997, 1.000] (362/362) | 0.859 [0.840, 0.876] (311/362) | 1.84 | 792 | 0.038 [0.032, 0.045] (30/792) |
| 2018_mc | slimmedMuons:other | 105 | 1.000 [0.991, 1.000] (105/105) | 0.705 [0.658, 0.747] (74/105) | 0.00 | 247 | 0.227 [0.201, 0.254] (56/247) |

## B5. displacedStandAloneMuons (reco::Track) and its link to slimmedDisplacedMuons

`identical` = the track equals the standalone track (standAloneMuon() or outerTrack()) of a slimmedDisplacedMuons entry in charge and in pT (relative 1e-4), eta and phi (1e-4). `recHits reachable` = that standalone track has an available TrackExtra.

| file | n | cov | extra available | muon hits | identical to a displaced muon's standalone track | recHits reachable (of all) | not identical, slimmedMuons within dR<0.1 | not identical, displaced standalone track within dR<0.05 |
|---|---|---|---|---|---|---|---|---|
| 2024_data | 6306 | 1.000 [1.000, 1.000] (6306/6306) | 0.000 [0.000, 0.000] (0/6306) | 0.902 [0.898, 0.905] (5686/6306) | 0.564 [0.557, 0.570] (3554/6306) | 0.048 [0.045, 0.050] (300/6306) | 0.048 [0.044, 0.053] (133/2752) | 0.001 [0.001, 0.002] (3/2752) |
| 2024_data_prompt | 6216 | 1.000 [1.000, 1.000] (6216/6216) | 0.000 [0.000, 0.000] (0/6216) | 0.914 [0.911, 0.918] (5683/6216) | 0.561 [0.555, 0.567] (3487/6216) | 0.045 [0.043, 0.048] (281/6216) | 0.051 [0.047, 0.055] (139/2729) | 0.001 [0.000, 0.001] (2/2729) |
| 2024_data_prompt_run383033 | 2951 | 1.000 [1.000, 1.000] (2951/2951) | 0.000 [0.000, 0.000] (0/2951) | 0.955 [0.951, 0.958] (2817/2951) | 0.749 [0.741, 0.757] (2211/2951) | 0.733 [0.725, 0.741] (2164/2951) | 0.023 [0.018, 0.029] (17/740) | 0.023 [0.018, 0.029] (17/740) |
| 2024_mc | 6780 | 1.000 [1.000, 1.000] (6780/6780) | 0.000 [0.000, 0.000] (0/6780) | 0.940 [0.937, 0.943] (6372/6780) | 0.584 [0.578, 0.590] (3962/6780) | 0.284 [0.278, 0.289] (1925/6780) | 0.035 [0.031, 0.038] (98/2818) | 0.001 [0.001, 0.002] (4/2818) |
| 2023_data | 5679 | 1.000 [1.000, 1.000] (5679/5679) | 0.000 [0.000, 0.000] (0/5679) | 0.911 [0.907, 0.915] (5173/5679) | 0.602 [0.595, 0.608] (3416/5679) | 0.040 [0.037, 0.042] (225/5679) | 0.046 [0.041, 0.050] (103/2263) | 0.001 [0.000, 0.002] (2/2263) |
| 2023_mc | 7457 | 1.000 [1.000, 1.000] (7457/7457) | 0.000 [0.000, 0.000] (0/7457) | 0.923 [0.920, 0.926] (6882/7457) | 0.532 [0.526, 0.538] (3966/7457) | 0.264 [0.259, 0.270] (1972/7457) | 0.037 [0.034, 0.041] (130/3491) | 0.001 [0.000, 0.002] (3/3491) |
| 2022_data | 5349 | 1.000 [1.000, 1.000] (5349/5349) | 0.000 [0.000, 0.000] (0/5349) | 0.914 [0.910, 0.918] (4890/5349) | 0.610 [0.603, 0.616] (3262/5349) | 0.041 [0.038, 0.043] (217/5349) | 0.044 [0.039, 0.048] (91/2087) | 0.001 [0.001, 0.003] (3/2087) |
| 2022_mc | 6940 | 1.000 [1.000, 1.000] (6940/6940) | 0.000 [0.000, 0.000] (0/6940) | 0.932 [0.929, 0.935] (6470/6940) | 0.556 [0.551, 0.562] (3862/6940) | 0.311 [0.306, 0.317] (2160/6940) | 0.026 [0.024, 0.029] (81/3078) | 0.001 [0.000, 0.001] (2/3078) |
| 2018_data | 6581 | 1.000 [1.000, 1.000] (6581/6581) | 0.000 [0.000, 0.000] (0/6581) | 0.929 [0.926, 0.932] (6114/6581) | 0.000 [0.000, 0.000] (0/6581) | 0.000 [0.000, 0.000] (0/6581) | 0.437 [0.431, 0.443] (2874/6581) | 0.000 [0.000, 0.000] (0/6581) |
| 2018_mc | 4802 | 1.000 [1.000, 1.000] (4802/4802) | 0.000 [0.000, 0.000] (0/4802) | 0.931 [0.927, 0.935] (4471/4802) | 0.000 [0.000, 0.000] (0/4802) | 0.000 [0.000, 0.000] (0/4802) | 0.528 [0.520, 0.535] (2534/4802) | 0.000 [0.000, 0.000] (0/4802) |

### B5b. By DSA pT: identical to a displaced muon's standalone track / recHits reachable / total

| file | 0-3.5 | 3.5-5 | 5-10 | 10-20 | 20-30 | 30-50 | 50-100 | >100 |
|---|---|---|---|---|---|---|---|---|
| 2024_data | 199 / 0 / 1759 | 591 / 46 / 733 | 739 / 171 / 1020 | 832 / 36 / 1583 | 415 / 10 / 424 | 441 / 15 / 446 | 219 / 16 / 220 | 118 / 6 / 121 |
| 2024_data_prompt | 202 / 0 / 1789 | 617 / 42 / 746 | 709 / 147 / 985 | 783 / 41 / 1495 | 423 / 15 / 432 | 426 / 15 / 433 | 232 / 13 / 236 | 95 / 8 / 100 |
| 2024_data_prompt_run383033 | 0 / 0 / 197 | 66 / 19 / 107 | 95 / 95 / 254 | 186 / 186 / 466 | 220 / 220 / 239 | 320 / 320 / 332 | 658 / 658 / 676 | 666 / 666 / 680 |
| 2024_mc | 89 / 0 / 1364 | 303 / 51 / 523 | 300 / 183 / 734 | 394 / 121 / 1206 | 226 / 124 / 249 | 422 / 216 / 443 | 843 / 425 / 856 | 1385 / 805 / 1405 |
| 2023_data | 220 / 0 / 1400 | 528 / 48 / 635 | 721 / 127 / 979 | 807 / 29 / 1510 | 371 / 8 / 374 | 413 / 3 / 418 | 230 / 2 / 232 | 126 / 8 / 131 |
| 2023_mc | 97 / 0 / 1482 | 350 / 45 / 598 | 345 / 208 / 981 | 458 / 134 / 1569 | 196 / 109 / 228 | 297 / 150 / 338 | 590 / 328 / 613 | 1633 / 998 / 1648 |
| 2022_data | 206 / 0 / 1354 | 446 / 36 / 545 | 604 / 116 / 827 | 727 / 35 / 1323 | 439 / 9 / 452 | 491 / 11 / 493 | 236 / 5 / 237 | 113 / 5 / 118 |
| 2022_mc | 81 / 0 / 1248 | 334 / 66 / 583 | 315 / 211 / 875 | 373 / 114 / 1377 | 166 / 87 / 195 | 289 / 174 / 316 | 614 / 390 / 639 | 1690 / 1118 / 1707 |
| 2018_data | 0 / 0 / 1533 | 0 / 0 / 727 | 0 / 0 / 1353 | 0 / 0 / 1750 | 0 / 0 / 501 | 0 / 0 / 436 | 0 / 0 / 208 | 0 / 0 / 73 |
| 2018_mc | 0 / 0 / 1052 | 0 / 0 / 255 | 0 / 0 / 443 | 0 / 0 / 1051 | 0 / 0 / 567 | 0 / 0 / 866 | 0 / 0 / 437 | 0 / 0 / 131 |

### B5c. DSA tracks passing the analysis object cuts that need no cross-cleaning (pT > 10 GeV, abs(eta) < 2.4, displaced ID)

| file | n | identical to a displaced muon's standalone track | recHits reachable | not identical: nearest slimmedMuons dR < 0.1 / 0.1-0.3 / > 0.3 |
|---|---|---|---|---|
| 2024_data | 1359 | 1.000 [0.999, 1.000] (1359/1359) | 0.032 [0.028, 0.038] (44/1359) | 0 / 0 / 0 |
| 2024_data_prompt | 1337 | 1.000 [0.999, 1.000] (1337/1337) | 0.040 [0.035, 0.046] (54/1337) | 0 / 0 / 0 |
| 2024_data_prompt_run383033 | 1474 | 1.000 [0.999, 1.000] (1474/1474) | 1.000 [0.999, 1.000] (1474/1474) | 0 / 0 / 0 |
| 2024_mc | 2433 | 1.000 [1.000, 1.000] (2433/2433) | 0.533 [0.523, 0.543] (1296/2433) | 0 / 0 / 0 |
| 2023_data | 1266 | 1.000 [0.999, 1.000] (1266/1266) | 0.013 [0.010, 0.016] (16/1266) | 0 / 0 / 0 |
| 2023_mc | 2194 | 1.000 [1.000, 1.000] (2194/2194) | 0.576 [0.565, 0.586] (1263/2194) | 0 / 0 / 0 |
| 2022_data | 1348 | 1.000 [0.999, 1.000] (1348/1348) | 0.023 [0.019, 0.027] (31/1348) | 0 / 0 / 0 |
| 2022_mc | 2209 | 1.000 [1.000, 1.000] (2209/2209) | 0.632 [0.622, 0.643] (1397/2209) | 0 / 0 / 0 |
| 2018_data | 1660 | 0.000 [0.000, 0.001] (0/1660) | 0.000 [0.000, 0.001] (0/1660) | 1532 / 102 / 26 |
| 2018_mc | 2091 | 0.000 [0.000, 0.000] (0/2091) | 0.000 [0.000, 0.000] (0/2091) | 2040 / 45 / 6 |

By pT (identical / recHits reachable / n):

| file | 10-20 | 20-30 | 30-50 | 50-100 | >100 |
|---|---|---|---|---|---|
| 2024_data | 448 / 14 / 448 | 345 / 4 / 345 | 379 / 11 / 379 | 157 / 13 / 157 | 30 / 2 / 30 |
| 2024_data_prompt | 428 / 20 / 428 | 356 / 10 / 356 | 343 / 9 / 343 | 175 / 11 / 175 | 35 / 4 / 35 |
| 2024_data_prompt_run383033 | 116 / 116 / 116 | 161 / 161 / 161 | 253 / 253 / 253 | 522 / 522 / 522 | 422 / 422 / 422 |
| 2024_mc | 151 / 75 / 151 | 171 / 93 / 171 | 338 / 167 / 338 | 717 / 349 / 717 | 1056 / 612 / 1056 |
| 2023_data | 448 / 8 / 448 | 296 / 4 / 296 | 332 / 0 / 332 | 160 / 1 / 160 | 30 / 3 / 30 |
| 2023_mc | 135 / 73 / 135 | 139 / 76 / 139 | 214 / 109 / 214 | 499 / 277 / 499 | 1207 / 728 / 1207 |
| 2022_data | 399 / 11 / 399 | 353 / 6 / 353 | 391 / 9 / 391 | 169 / 3 / 169 | 36 / 2 / 36 |
| 2022_mc | 135 / 73 / 135 | 116 / 63 / 116 | 221 / 138 / 221 | 499 / 316 / 499 | 1238 / 807 / 1238 |
| 2018_data | 0 / 0 / 681 | 0 / 0 / 416 | 0 / 0 / 375 | 0 / 0 / 161 | 0 / 0 / 27 |
| 2018_mc | 0 / 0 / 361 | 0 / 0 / 504 | 0 / 0 / 778 | 0 / 0 / 383 | 0 / 0 / 65 |

### B5d. Is a DSA track far from every slimmedMuons entry free of shared segments? (tracks with recHits, exact muonMatch1)

Fraction with exact muonMatch1 > 0, by the distance (at the reference point) to the nearest slimmedMuons entry.

| file | all: dR<0.1 | 0.1-0.3 | >0.3 | analysis cuts: dR<0.1 | 0.1-0.3 | >0.3 |
|---|---|---|---|---|---|---|
| 2024_data | 0.836 [0.788, 0.874] (61/73) | 0.699 [0.646, 0.747] (58/83) | 0.389 [0.349, 0.430] (56/144) | 0.833 [0.729, 0.903] (15/18) | 0.667 [0.463, 0.823] (4/6) | 0.350 [0.253, 0.461] (7/20) |
| 2024_data_prompt | 0.867 [0.823, 0.901] (65/75) | 0.742 [0.683, 0.793] (46/62) | 0.451 [0.410, 0.493] (65/144) | 0.818 [0.723, 0.886] (18/22) | 0.750 [0.500, 0.900] (3/4) | 0.464 [0.373, 0.558] (13/28) |
| 2024_data_prompt_run383033 | 0.578 [0.531, 0.623] (67/116) | 0.770 [0.743, 0.796] (198/257) | 0.371 [0.359, 0.382] (664/1791) | 0.582 [0.526, 0.636] (46/79) | 0.831 [0.801, 0.858] (143/172) | 0.388 [0.375, 0.402] (475/1223) |
| 2024_mc | 0.912 [0.895, 0.926] (310/340) | 0.904 [0.890, 0.915] (515/570) | 0.563 [0.547, 0.578] (571/1015) | 0.918 [0.899, 0.934] (224/244) | 0.927 [0.913, 0.939] (380/410) | 0.589 [0.569, 0.608] (378/642) |
| 2023_data | 0.870 [0.824, 0.905] (60/69) | 0.736 [0.671, 0.792] (39/53) | 0.437 [0.389, 0.486] (45/103) | 0.889 [0.743, 0.957] (8/9) | 0.500 [0.211, 0.789] (1/2) | 1.000 [0.833, 1.000] (5/5) |
| 2023_mc | 0.940 [0.926, 0.952] (315/335) | 0.909 [0.897, 0.920] (579/637) | 0.525 [0.509, 0.541] (525/1000) | 0.968 [0.954, 0.978] (213/220) | 0.933 [0.920, 0.944] (405/434) | 0.571 [0.551, 0.591] (348/609) |
| 2022_data | 0.883 [0.835, 0.919] (53/60) | 0.656 [0.593, 0.714] (40/61) | 0.448 [0.398, 0.499] (43/96) | 0.900 [0.766, 0.961] (9/10) | 0.500 [0.333, 0.667] (4/8) | 0.154 [0.079, 0.278] (2/13) |
| 2022_mc | 0.964 [0.953, 0.972] (376/390) | 0.917 [0.906, 0.927] (639/697) | 0.539 [0.523, 0.554] (578/1073) | 0.974 [0.962, 0.982] (258/265) | 0.940 [0.928, 0.950] (452/481) | 0.570 [0.550, 0.589] (371/651) |

Type of the displaced muon whose standalone track is identical: 
- 2024_data: slimmedDisplacedMuons:global 2709, slimmedDisplacedMuons:tracker_not_global 336, slimmedDisplacedMuons:standalone_only 509
- 2024_data_prompt: slimmedDisplacedMuons:global 2675, slimmedDisplacedMuons:standalone_only 477, slimmedDisplacedMuons:tracker_not_global 335
- 2024_data_prompt_run383033: slimmedDisplacedMuons:standalone_only 2211
- 2024_mc: slimmedDisplacedMuons:standalone_only 2080, slimmedDisplacedMuons:global 1571, slimmedDisplacedMuons:tracker_not_global 311
- 2023_data: slimmedDisplacedMuons:global 2773, slimmedDisplacedMuons:tracker_not_global 266, slimmedDisplacedMuons:standalone_only 377
- 2023_mc: slimmedDisplacedMuons:standalone_only 2182, slimmedDisplacedMuons:global 1406, slimmedDisplacedMuons:tracker_not_global 378
- 2022_data: slimmedDisplacedMuons:global 2694, slimmedDisplacedMuons:standalone_only 335, slimmedDisplacedMuons:tracker_not_global 233
- 2022_mc: slimmedDisplacedMuons:standalone_only 2323, slimmedDisplacedMuons:tracker_not_global 293, slimmedDisplacedMuons:global 1246

DSA tracks with no valid muon hit in the hit pattern, examples (pt, eta, ndof, normalized chi2, all hits): 
- 2024_data: 11.06, 2.15, 3.0, 8.54, 11; 11.35, 2.331, 7.0, 10.25, 16; 12.23, 1.834, 3.0, 13.11, 12
- 2024_data_prompt: 2.69, 0.838, 3.0, 16.58, 8; 11.75, 3.076, 7.0, 15.89, 16; 10.95, -3.924, 3.0, 32.74, 9
- 2024_data_prompt_run383033: 11.8, -0.361, 1.0, 215.64, 12; 15.17, -0.808, 5.0, 51.94, 9; 4.4, -2.549, 3.0, 5.6, 7
- 2024_mc: 11.65, -1.75, 3.0, 120.05, 12; 11.26, 1.742, 5.0, 1.39, 9; 11.37, -2.361, 3.0, 64.04, 11
- 2023_data: 17.0, -0.188, 1.0, 33.65, 7; 15.72, 0.501, 1.0, 72.6, 6; 12.81, 0.864, 3.0, 142.03, 20
- 2023_mc: 11.51, -2.31, 3.0, 24.16, 12; 11.8, -2.029, 3.0, 9.83, 10; 10.95, 2.495, 3.0, 11.91, 12
- 2022_data: 15.15, 0.655, 3.0, 137.91, 7; 10.37, 1.492, 7.0, 20.08, 15; 11.52, 2.07, 3.0, 62.89, 11
- 2022_mc: 10.72, 0.607, 3.0, 10.76, 12; 12.2, 0.165, 3.0, 88.84, 12; 11.27, -0.849, 3.0, 32.69, 11
- 2018_data: 10.77, -1.441, 3.0, 55.36, 10; 11.18, 2.526, 3.0, 56.16, 10; 11.55, -1.872, 3.0, 41.65, 11
- 2018_mc: 11.31, 2.131, 3.0, 14.12, 11; 10.97, 2.577, 3.0, 24.22, 10; 11.69, 1.947, 7.0, 14.96, 16

## B6. Segment counts and the DSA-to-PF-muon shared-segment count from stored information

On DSA tracks identical to a displaced muon's standalone track with recHits reachable:
- `nDT == dtStations`: number of valid DT recHits (segments) equals hitPattern().dtStationsWithValidHits(); same for CSC.
- `muonMatch1 exact`: the DSAMuonTableProducer::getMatches rule applied to the stored recHits and to the segment matches of the first five slimmedMuons.
- `all matches`: the same count formed from the displaced muon's own chamber/segment matches instead of its recHits (no recHits needed); `arbitrated`: only its segment matches flagged BestInChamberByDR and BelongsToTrackByDR.

| file | n | nDT == dtStations | nCSC == cscStations | muonMatch1: all matches == exact | arbitrated == exact | (exact>0) == (arbitrated>0) | exact/nSeg > 2/3 agrees with arbitrated |
|---|---|---|---|---|---|---|---|
| 2024_data | 300 | 1.000 [0.997, 1.000] (300/300) | 0.957 [0.943, 0.967] (287/300) | 0.707 [0.680, 0.732] (212/300) | 0.823 [0.800, 0.844] (247/300) | 0.930 [0.914, 0.943] (279/300) | 0.947 [0.932, 0.958] (284/300) |
| 2024_data_prompt | 281 | 1.000 [0.996, 1.000] (281/281) | 0.954 [0.940, 0.965] (268/281) | 0.665 [0.637, 0.693] (187/281) | 0.769 [0.743, 0.793] (216/281) | 0.918 [0.900, 0.933] (258/281) | 0.922 [0.904, 0.936] (259/281) |
| 2024_data_prompt_run383033 | 2164 | 1.000 [1.000, 1.000] (2164/2164) | 0.994 [0.992, 0.995] (2151/2164) | 0.733 [0.723, 0.742] (1586/2164) | 0.750 [0.741, 0.759] (1623/2164) | 0.874 [0.867, 0.881] (1892/2164) | 0.878 [0.870, 0.884] (1899/2164) |
| 2024_mc | 1925 | 1.000 [0.999, 1.000] (1925/1925) | 0.964 [0.960, 0.968] (1856/1925) | 0.633 [0.622, 0.644] (1219/1925) | 0.794 [0.784, 0.803] (1528/1925) | 0.965 [0.960, 0.969] (1857/1925) | 0.968 [0.964, 0.972] (1863/1925) |
| 2023_data | 225 | 1.000 [0.996, 1.000] (225/225) | 0.933 [0.915, 0.948] (210/225) | 0.649 [0.616, 0.680] (146/225) | 0.756 [0.726, 0.783] (170/225) | 0.907 [0.885, 0.924] (204/225) | 0.924 [0.905, 0.940] (208/225) |
| 2023_mc | 1972 | 1.000 [0.999, 1.000] (1972/1972) | 0.971 [0.967, 0.975] (1915/1972) | 0.623 [0.612, 0.634] (1229/1972) | 0.782 [0.773, 0.792] (1543/1972) | 0.961 [0.957, 0.966] (1896/1972) | 0.959 [0.955, 0.964] (1892/1972) |
| 2022_data | 217 | 1.000 [0.995, 1.000] (217/217) | 0.972 [0.959, 0.981] (211/217) | 0.700 [0.669, 0.731] (152/217) | 0.797 [0.769, 0.823] (173/217) | 0.926 [0.907, 0.942] (201/217) | 0.931 [0.912, 0.946] (202/217) |
| 2022_mc | 2160 | 1.000 [1.000, 1.000] (2160/2160) | 0.967 [0.963, 0.970] (2088/2160) | 0.590 [0.580, 0.601] (1275/2160) | 0.766 [0.757, 0.775] (1654/2160) | 0.959 [0.955, 0.963] (2072/2160) | 0.950 [0.945, 0.954] (2052/2160) |

### B6b. The cross-cleaning thresholds of the analysis on muonMatch1 / nSegments

Same tracks as B6. `exact` = fraction with muonMatch1 >= 1 and muonMatch1 / nSegments at or above the threshold, both from recHits (CSC segments counted correctly). Agreement of that decision when muonMatch1 is replaced by the arbitrated count, with nSegments from recHits (`recHit den.`) or from hitPattern dtStationsWithValidHits + cscStationsWithValidHits (`station den.`, needs no recHits). `analysis cuts` = the subset with pT > 10 GeV, abs(eta) < 2.4, displaced ID.

| file | group | n | frac >= 0.34: exact | agree, recHit den. | agree, station den. | frac >= 1: exact | agree, recHit den. | agree, station den. |
|---|---|---|---|---|---|---|---|---|
| 2024_data | all with recHits | 300 | 0.550 [0.521, 0.579] (165/300) | 0.930 [0.914, 0.943] (279/300) | 0.927 [0.910, 0.940] (278/300) | 0.383 [0.356, 0.412] (115/300) | 0.950 [0.936, 0.961] (285/300) | 0.947 [0.932, 0.958] (284/300) |
| 2024_data | analysis cuts | 44 | 0.568 [0.493, 0.641] (25/44) | 0.955 [0.912, 0.977] (42/44) | 0.955 [0.912, 0.977] (42/44) | 0.500 [0.425, 0.575] (22/44) | 0.955 [0.912, 0.977] (42/44) | 0.955 [0.912, 0.977] (42/44) |
| 2024_data_prompt | all with recHits | 281 | 0.591 [0.561, 0.620] (166/281) | 0.922 [0.904, 0.936] (259/281) | 0.915 [0.896, 0.930] (257/281) | 0.484 [0.454, 0.514] (136/281) | 0.918 [0.900, 0.933] (258/281) | 0.918 [0.900, 0.933] (258/281) |
| 2024_data_prompt | analysis cuts | 54 | 0.593 [0.525, 0.657] (32/54) | 0.926 [0.882, 0.954] (50/54) | 0.926 [0.882, 0.954] (50/54) | 0.537 [0.469, 0.604] (29/54) | 0.944 [0.904, 0.968] (51/54) | 0.944 [0.904, 0.968] (51/54) |
| 2024_data_prompt_run383033 | all with recHits | 2164 | 0.395 [0.385, 0.406] (855/2164) | 0.868 [0.860, 0.875] (1878/2164) | 0.868 [0.860, 0.875] (1878/2164) | 0.280 [0.270, 0.289] (605/2164) | 0.890 [0.884, 0.897] (1927/2164) | 0.890 [0.884, 0.897] (1927/2164) |
| 2024_data_prompt_run383033 | analysis cuts | 1474 | 0.410 [0.397, 0.423] (604/1474) | 0.866 [0.857, 0.875] (1277/1474) | 0.866 [0.857, 0.875] (1277/1474) | 0.287 [0.275, 0.299] (423/1474) | 0.896 [0.888, 0.904] (1321/1474) | 0.896 [0.888, 0.904] (1321/1474) |
| 2024_mc | all with recHits | 1925 | 0.674 [0.663, 0.684] (1297/1925) | 0.968 [0.964, 0.972] (1863/1925) | 0.967 [0.962, 0.971] (1861/1925) | 0.583 [0.572, 0.594] (1122/1925) | 0.966 [0.961, 0.970] (1859/1925) | 0.964 [0.959, 0.968] (1855/1925) |
| 2024_mc | analysis cuts | 1296 | 0.705 [0.692, 0.718] (914/1296) | 0.975 [0.970, 0.979] (1263/1296) | 0.975 [0.970, 0.979] (1263/1296) | 0.632 [0.618, 0.645] (819/1296) | 0.972 [0.967, 0.976] (1260/1296) | 0.971 [0.966, 0.976] (1259/1296) |
| 2023_data | all with recHits | 225 | 0.591 [0.558, 0.623] (133/225) | 0.907 [0.885, 0.924] (204/225) | 0.902 [0.881, 0.920] (203/225) | 0.449 [0.416, 0.482] (101/225) | 0.920 [0.900, 0.936] (207/225) | 0.916 [0.895, 0.932] (206/225) |
| 2023_data | analysis cuts | 16 | 0.812 [0.698, 0.891] (13/16) | 0.938 [0.848, 0.976] (15/16) | 0.938 [0.848, 0.976] (15/16) | 0.688 [0.564, 0.789] (11/16) | 0.875 [0.770, 0.936] (14/16) | 0.875 [0.770, 0.936] (14/16) |
| 2023_mc | all with recHits | 1972 | 0.674 [0.664, 0.685] (1330/1972) | 0.965 [0.960, 0.968] (1902/1972) | 0.964 [0.960, 0.968] (1901/1972) | 0.584 [0.573, 0.595] (1152/1972) | 0.961 [0.956, 0.965] (1895/1972) | 0.959 [0.955, 0.964] (1892/1972) |
| 2023_mc | analysis cuts | 1263 | 0.716 [0.703, 0.728] (904/1263) | 0.977 [0.972, 0.981] (1234/1263) | 0.977 [0.972, 0.981] (1234/1263) | 0.643 [0.629, 0.656] (812/1263) | 0.971 [0.966, 0.976] (1227/1263) | 0.971 [0.966, 0.976] (1227/1263) |
| 2022_data | all with recHits | 217 | 0.576 [0.542, 0.609] (125/217) | 0.926 [0.907, 0.942] (201/217) | 0.926 [0.907, 0.942] (201/217) | 0.419 [0.386, 0.453] (91/217) | 0.931 [0.912, 0.946] (202/217) | 0.931 [0.912, 0.946] (202/217) |
| 2022_data | analysis cuts | 31 | 0.452 [0.365, 0.541] (14/31) | 0.968 [0.919, 0.988] (30/31) | 0.968 [0.919, 0.988] (30/31) | 0.419 [0.335, 0.509] (13/31) | 0.968 [0.919, 0.988] (30/31) | 0.968 [0.919, 0.988] (30/31) |
| 2022_mc | all with recHits | 2160 | 0.701 [0.691, 0.711] (1515/2160) | 0.960 [0.955, 0.964] (2073/2160) | 0.960 [0.955, 0.964] (2073/2160) | 0.612 [0.601, 0.622] (1321/2160) | 0.954 [0.949, 0.958] (2061/2160) | 0.952 [0.947, 0.956] (2056/2160) |
| 2022_mc | analysis cuts | 1397 | 0.736 [0.724, 0.747] (1028/1397) | 0.971 [0.966, 0.975] (1356/1397) | 0.971 [0.966, 0.975] (1356/1397) | 0.666 [0.654, 0.679] (931/1397) | 0.962 [0.957, 0.967] (1344/1397) | 0.961 [0.955, 0.966] (1342/1397) |

Difference (arbitrated - exact) of muonMatch1: 
- 2024_data: 0: 247, 1: 26, 2: 4, -1: 12, -2: 6, -3: 5
- 2024_data_prompt: 0: 216, 1: 35, 2: 4, -1: 10, -2: 13, -3: 2, -4: 1
- 2024_data_prompt_run383033: 0: 1623, 1: 157, 2: 18, -1: 116, -2: 134, -3: 92, -4: 24
- 2024_mc: 0: 1528, 1: 285, 2: 21, 3: 1, -1: 55, -2: 24, -3: 10, -4: 1
- 2023_data: 0: 170, 1: 32, -1: 12, -2: 5, -3: 5, -4: 1
- 2023_mc: 0: 1543, 1: 305, 2: 19, -1: 68, -2: 26, -3: 7, -4: 4
- 2022_data: 0: 173, 1: 25, 2: 2, -1: 10, -2: 2, -3: 4, -4: 1
- 2022_mc: 0: 1654, 1: 349, 2: 26, -1: 73, -2: 36, -3: 19, -4: 3
