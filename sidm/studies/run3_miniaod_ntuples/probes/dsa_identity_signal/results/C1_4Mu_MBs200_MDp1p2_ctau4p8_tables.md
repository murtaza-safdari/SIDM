# DSA comparison: results/C1_4Mu_MBs200_MDp1p2_ctau4p8

events: {'aod': 300, 'nano': 300, 'mini_miniv6': 300, 'mini_mini16': 300, 'common': 300}

## C0: AOD displacedStandAloneMuons -> EXONanoAOD DSAMuon (identity)

- retrieved: 1279/1279 = 1.0000 (-0.0014 +0.0000); nano rows 1279, nano rows with no AOD track 0; DSAMuon_idx equal to AOD index: 1279
- AOD DSA tracks used as the standalone track of an AOD displacedMuons entry: 1279/1279 = 1.0000 (-0.0014 +0.0000)
- predicted PAT-filter decision (CMSSW_15_0_20 DisplacedMuonFilterProducer logic): {'keep': 1018, 'drop:inner&SA_pt<3.5': 70, 'drop:SAonly_nseg<2': 88, 'drop:SAonly_pt<3.5': 103}

## miniv6: MiniAOD recoTracks displacedStandAloneMuons, denominator AOD DSA: 1279/1279 = 1.0000 (-0.0014 +0.0000)
## miniv6: MiniAOD recoTracks displacedStandAloneMuons, denominator nano DSAMuon rows: 1279/1279 = 1.0000 (-0.0014 +0.0000)
- loose-only (dR<0.05, not identical) for pat: 0

| pt bin | MiniAOD recoTracks displacedStandAloneMuons retrieved |
|---|---|
| [0, 5) | 264/264 = 1.0000 (-0.0069 +0.0000) |
| [5, 10) | 151/151 = 1.0000 (-0.0121 +0.0000) |
| [10, 20) | 254/254 = 1.0000 (-0.0072 +0.0000) |
| [20, 30) | 107/107 = 1.0000 (-0.0171 +0.0000) |
| [30, 50) | 171/171 = 1.0000 (-0.0107 +0.0000) |
| [50, 100) | 257/257 = 1.0000 (-0.0071 +0.0000) |
| [100, inf) | 75/75 = 1.0000 (-0.0242 +0.0000) |

| abseta bin | MiniAOD recoTracks displacedStandAloneMuons retrieved |
|---|---|
| [0, 0.9) | 569/569 = 1.0000 (-0.0032 +0.0000) |
| [0.9, 1.2) | 170/170 = 1.0000 (-0.0108 +0.0000) |
| [1.2, 2.4) | 509/509 = 1.0000 (-0.0036 +0.0000) |
| [2.4, inf) | 31/31 = 1.0000 (-0.0577 +0.0000) |

| lxy bin | MiniAOD recoTracks displacedStandAloneMuons retrieved |
|---|---|
| [0, 1) | 34/34 = 1.0000 (-0.0527 +0.0000) |
| [1, 5) | 117/117 = 1.0000 (-0.0156 +0.0000) |
| [5, 10) | 132/132 = 1.0000 (-0.0139 +0.0000) |
| [10, 20) | 166/166 = 1.0000 (-0.0110 +0.0000) |
| [20, 40) | 209/209 = 1.0000 (-0.0088 +0.0000) |
| [40, 70) | 137/137 = 1.0000 (-0.0133 +0.0000) |
| [70, 100) | 44/44 = 1.0000 (-0.0410 +0.0000) |
| [100, 200) | 32/32 = 1.0000 (-0.0559 +0.0000) |
| [200, 400) | 1/1 = 1.0000 (-0.8413 +0.0000) |
| [400, inf) | – |

| segment sharing with PF muon | MiniAOD recoTracks displacedStandAloneMuons retrieved |
|---|---|
| muonMatch1 == 0 | 407/407 = 1.0000 (-0.0045 +0.0000) |
| muonMatch1 > 0 | 872/872 = 1.0000 (-0.0021 +0.0000) |
| muonMatch1/max(nDTSeg+ceil(CSChits/6),1) > 2/3 | 820/820 = 1.0000 (-0.0022 +0.0000) |

## miniv6: MiniAOD slimmedDisplacedMuons outer track, denominator AOD DSA: 1018/1279 = 0.7959 (-0.0119 +0.0114)
## miniv6: MiniAOD slimmedDisplacedMuons outer track, denominator nano DSAMuon rows: 1018/1279 = 0.7959 (-0.0119 +0.0114)
- loose-only (dR<0.05, not identical) for pat: 0

| pt bin | MiniAOD slimmedDisplacedMuons outer track retrieved |
|---|---|
| [0, 5) | 83/264 = 0.3144 (-0.0297 +0.0312) |
| [5, 10) | 139/151 = 0.9205 (-0.0285 +0.0221) |
| [10, 20) | 186/254 = 0.7323 (-0.0307 +0.0287) |
| [20, 30) | 107/107 = 1.0000 (-0.0171 +0.0000) |
| [30, 50) | 171/171 = 1.0000 (-0.0107 +0.0000) |
| [50, 100) | 257/257 = 1.0000 (-0.0071 +0.0000) |
| [100, inf) | 75/75 = 1.0000 (-0.0242 +0.0000) |

| abseta bin | MiniAOD slimmedDisplacedMuons outer track retrieved |
|---|---|
| [0, 0.9) | 517/569 = 0.9086 (-0.0137 +0.0122) |
| [0.9, 1.2) | 154/170 = 0.9059 (-0.0280 +0.0226) |
| [1.2, 2.4) | 337/509 = 0.6621 (-0.0223 +0.0216) |
| [2.4, inf) | 10/31 = 0.3226 (-0.0916 +0.1050) |

| lxy bin | MiniAOD slimmedDisplacedMuons outer track retrieved |
|---|---|
| [0, 1) | 34/34 = 1.0000 (-0.0527 +0.0000) |
| [1, 5) | 117/117 = 1.0000 (-0.0156 +0.0000) |
| [5, 10) | 128/132 = 0.9697 (-0.0233 +0.0144) |
| [10, 20) | 163/166 = 0.9819 (-0.0173 +0.0098) |
| [20, 40) | 209/209 = 1.0000 (-0.0088 +0.0000) |
| [40, 70) | 137/137 = 1.0000 (-0.0133 +0.0000) |
| [70, 100) | 44/44 = 1.0000 (-0.0410 +0.0000) |
| [100, 200) | 32/32 = 1.0000 (-0.0559 +0.0000) |
| [200, 400) | 1/1 = 1.0000 (-0.8413 +0.0000) |
| [400, inf) | – |

| segment sharing with PF muon | MiniAOD slimmedDisplacedMuons outer track retrieved |
|---|---|
| muonMatch1 == 0 | 172/407 = 0.4226 (-0.0255 +0.0259) |
| muonMatch1 > 0 | 846/872 = 0.9702 (-0.0069 +0.0058) |
| muonMatch1/max(nDTSeg+ceil(CSChits/6),1) > 2/3 | 809/820 = 0.9866 (-0.0053 +0.0040) |

### miniv6: AOD DSA tracks NOT retrieved in slimmedDisplacedMuons, by cause (261)

- in_AOD_displacedMuons:drop:SAonly_pt<3.5:mm1=0: 95
- in_AOD_displacedMuons:drop:SAonly_nseg<2:mm1=0: 80
- in_AOD_displacedMuons:drop:inner&SA_pt<3.5:mm1=0: 60
- in_AOD_displacedMuons:drop:inner&SA_pt<3.5:mm1>0: 10
- in_AOD_displacedMuons:drop:SAonly_pt<3.5:mm1>0: 8
- in_AOD_displacedMuons:drop:SAonly_nseg<2:mm1>0: 8

- check of the predicted filter: predicted keep 1018, of which retrieved 1018; predicted drop retrieved: 0
- pT of not-retrieved tracks (sorted, first 40): [0.22, 0.25, 0.36, 0.38, 0.38, 0.39, 0.47, 0.61, 0.66, 0.75, 0.76, 0.77, 0.93, 0.94, 0.95, 1.03, 1.06, 1.07, 1.1, 1.14, 1.14, 1.14, 1.16, 1.17, 1.21, 1.21, 1.21, 1.24, 1.26, 1.27, 1.3, 1.31, 1.32, 1.36, 1.36, 1.39, 1.4, 1.42, 1.42, 1.43]
- min pT of retrieved tracks: 0.9841037276957451

### miniv6: reverse (MiniAOD objects without an identical AOD DSA track)

- mini_dsa_tracks: 1279
- pat: 1101
- pat_no_outer_track:TK: 83
- pat_outer_is_aod_dsa:GLSA:standAloneMuon: 41
- pat_outer_is_aod_dsa:GLTKSA:standAloneMuon: 690
- pat_outer_is_aod_dsa:SA:standAloneMuon: 252
- pat_outer_is_aod_dsa:TKSA:standAloneMuon: 35

### miniv6: signal muons (gen muons from the dark photon)

- gen muons: 1200; with a matched AOD DSA track (dR<0.2): 872/1200 = 0.7267 (-0.0135 +0.0131)
- matched DSA track retrieved in slimmedDisplacedMuons (identity): 865/872 = 0.9920 (-0.0043 +0.0030)
- matched DSA track retrieved in MiniAOD recoTracks displacedStandAloneMuons: 872/872 = 1.0000 (-0.0021 +0.0000)
- gen muons with any slimmedDisplacedMuons within dR<0.2: 1026/1200 = 0.8550 (-0.0109 +0.0103)

| gen Lxy [cm] | gen mu | with AOD DSA | DSA retrieved in slimmedDisplacedMuons | DSA retrieved in recoTracks DSA | any slimmedDisplacedMuon dR<0.2 |
|---|---|---|---|---|---|
| [0, 1) | 44 | 34/44 = 0.7727 (-0.0809 +0.0665) | 34/34 = 1.0000 (-0.0527 +0.0000) | 34/34 = 1.0000 (-0.0527 +0.0000) | 38/44 = 0.8636 (-0.0726 +0.0527) |
| [1, 5) | 170 | 117/170 = 0.6882 (-0.0396 +0.0372) | 117/117 = 1.0000 (-0.0156 +0.0000) | 117/117 = 1.0000 (-0.0156 +0.0000) | 136/170 = 0.8000 (-0.0355 +0.0316) |
| [5, 10) | 182 | 132/182 = 0.7253 (-0.0371 +0.0344) | 128/132 = 0.9697 (-0.0233 +0.0144) | 132/132 = 1.0000 (-0.0139 +0.0000) | 160/182 = 0.8791 (-0.0292 +0.0246) |
| [10, 20) | 222 | 166/222 = 0.7477 (-0.0325 +0.0301) | 163/166 = 0.9819 (-0.0173 +0.0098) | 166/166 = 1.0000 (-0.0110 +0.0000) | 196/222 = 0.8829 (-0.0257 +0.0219) |
| [20, 40) | 270 | 209/270 = 0.7741 (-0.0283 +0.0262) | 209/209 = 1.0000 (-0.0088 +0.0000) | 209/209 = 1.0000 (-0.0088 +0.0000) | 244/270 = 0.9037 (-0.0215 +0.0182) |
| [40, 70) | 184 | 137/184 = 0.7446 (-0.0362 +0.0333) | 137/137 = 1.0000 (-0.0133 +0.0000) | 137/137 = 1.0000 (-0.0133 +0.0000) | 159/184 = 0.8641 (-0.0301 +0.0258) |
| [70, 100) | 70 | 44/70 = 0.6286 (-0.0664 +0.0624) | 44/44 = 1.0000 (-0.0410 +0.0000) | 44/44 = 1.0000 (-0.0410 +0.0000) | 49/70 = 0.7000 (-0.0647 +0.0583) |
| [100, 200) | 52 | 32/52 = 0.6154 (-0.0788 +0.0738) | 32/32 = 1.0000 (-0.0559 +0.0000) | 32/32 = 1.0000 (-0.0559 +0.0000) | 42/52 = 0.8077 (-0.0706 +0.0569) |
| [200, 400) | 6 | 1/6 = 0.1667 (-0.1383 +0.2874) | 1/1 = 1.0000 (-0.8413 +0.0000) | 1/1 = 1.0000 (-0.8413 +0.0000) | 2/6 = 0.3333 (-0.2119 +0.2820) |
| [400, inf) | 0 | – | – | – | – |

## mini16: MiniAOD recoTracks displacedStandAloneMuons, denominator AOD DSA: 1279/1279 = 1.0000 (-0.0014 +0.0000)
## mini16: MiniAOD recoTracks displacedStandAloneMuons, denominator nano DSAMuon rows: 1279/1279 = 1.0000 (-0.0014 +0.0000)
- loose-only (dR<0.05, not identical) for pat: 0

| pt bin | MiniAOD recoTracks displacedStandAloneMuons retrieved |
|---|---|
| [0, 5) | 264/264 = 1.0000 (-0.0069 +0.0000) |
| [5, 10) | 151/151 = 1.0000 (-0.0121 +0.0000) |
| [10, 20) | 254/254 = 1.0000 (-0.0072 +0.0000) |
| [20, 30) | 107/107 = 1.0000 (-0.0171 +0.0000) |
| [30, 50) | 171/171 = 1.0000 (-0.0107 +0.0000) |
| [50, 100) | 257/257 = 1.0000 (-0.0071 +0.0000) |
| [100, inf) | 75/75 = 1.0000 (-0.0242 +0.0000) |

| abseta bin | MiniAOD recoTracks displacedStandAloneMuons retrieved |
|---|---|
| [0, 0.9) | 569/569 = 1.0000 (-0.0032 +0.0000) |
| [0.9, 1.2) | 170/170 = 1.0000 (-0.0108 +0.0000) |
| [1.2, 2.4) | 509/509 = 1.0000 (-0.0036 +0.0000) |
| [2.4, inf) | 31/31 = 1.0000 (-0.0577 +0.0000) |

| lxy bin | MiniAOD recoTracks displacedStandAloneMuons retrieved |
|---|---|
| [0, 1) | 34/34 = 1.0000 (-0.0527 +0.0000) |
| [1, 5) | 117/117 = 1.0000 (-0.0156 +0.0000) |
| [5, 10) | 132/132 = 1.0000 (-0.0139 +0.0000) |
| [10, 20) | 166/166 = 1.0000 (-0.0110 +0.0000) |
| [20, 40) | 209/209 = 1.0000 (-0.0088 +0.0000) |
| [40, 70) | 137/137 = 1.0000 (-0.0133 +0.0000) |
| [70, 100) | 44/44 = 1.0000 (-0.0410 +0.0000) |
| [100, 200) | 32/32 = 1.0000 (-0.0559 +0.0000) |
| [200, 400) | 1/1 = 1.0000 (-0.8413 +0.0000) |
| [400, inf) | – |

| segment sharing with PF muon | MiniAOD recoTracks displacedStandAloneMuons retrieved |
|---|---|
| muonMatch1 == 0 | 407/407 = 1.0000 (-0.0045 +0.0000) |
| muonMatch1 > 0 | 872/872 = 1.0000 (-0.0021 +0.0000) |
| muonMatch1/max(nDTSeg+ceil(CSChits/6),1) > 2/3 | 820/820 = 1.0000 (-0.0022 +0.0000) |

## mini16: MiniAOD slimmedDisplacedMuons outer track, denominator AOD DSA: 1018/1279 = 0.7959 (-0.0119 +0.0114)
## mini16: MiniAOD slimmedDisplacedMuons outer track, denominator nano DSAMuon rows: 1018/1279 = 0.7959 (-0.0119 +0.0114)
- loose-only (dR<0.05, not identical) for pat: 0

| pt bin | MiniAOD slimmedDisplacedMuons outer track retrieved |
|---|---|
| [0, 5) | 83/264 = 0.3144 (-0.0297 +0.0312) |
| [5, 10) | 139/151 = 0.9205 (-0.0285 +0.0221) |
| [10, 20) | 186/254 = 0.7323 (-0.0307 +0.0287) |
| [20, 30) | 107/107 = 1.0000 (-0.0171 +0.0000) |
| [30, 50) | 171/171 = 1.0000 (-0.0107 +0.0000) |
| [50, 100) | 257/257 = 1.0000 (-0.0071 +0.0000) |
| [100, inf) | 75/75 = 1.0000 (-0.0242 +0.0000) |

| abseta bin | MiniAOD slimmedDisplacedMuons outer track retrieved |
|---|---|
| [0, 0.9) | 517/569 = 0.9086 (-0.0137 +0.0122) |
| [0.9, 1.2) | 154/170 = 0.9059 (-0.0280 +0.0226) |
| [1.2, 2.4) | 337/509 = 0.6621 (-0.0223 +0.0216) |
| [2.4, inf) | 10/31 = 0.3226 (-0.0916 +0.1050) |

| lxy bin | MiniAOD slimmedDisplacedMuons outer track retrieved |
|---|---|
| [0, 1) | 34/34 = 1.0000 (-0.0527 +0.0000) |
| [1, 5) | 117/117 = 1.0000 (-0.0156 +0.0000) |
| [5, 10) | 128/132 = 0.9697 (-0.0233 +0.0144) |
| [10, 20) | 163/166 = 0.9819 (-0.0173 +0.0098) |
| [20, 40) | 209/209 = 1.0000 (-0.0088 +0.0000) |
| [40, 70) | 137/137 = 1.0000 (-0.0133 +0.0000) |
| [70, 100) | 44/44 = 1.0000 (-0.0410 +0.0000) |
| [100, 200) | 32/32 = 1.0000 (-0.0559 +0.0000) |
| [200, 400) | 1/1 = 1.0000 (-0.8413 +0.0000) |
| [400, inf) | – |

| segment sharing with PF muon | MiniAOD slimmedDisplacedMuons outer track retrieved |
|---|---|
| muonMatch1 == 0 | 172/407 = 0.4226 (-0.0255 +0.0259) |
| muonMatch1 > 0 | 846/872 = 0.9702 (-0.0069 +0.0058) |
| muonMatch1/max(nDTSeg+ceil(CSChits/6),1) > 2/3 | 809/820 = 0.9866 (-0.0053 +0.0040) |

### mini16: AOD DSA tracks NOT retrieved in slimmedDisplacedMuons, by cause (261)

- in_AOD_displacedMuons:drop:SAonly_pt<3.5:mm1=0: 95
- in_AOD_displacedMuons:drop:SAonly_nseg<2:mm1=0: 80
- in_AOD_displacedMuons:drop:inner&SA_pt<3.5:mm1=0: 60
- in_AOD_displacedMuons:drop:inner&SA_pt<3.5:mm1>0: 10
- in_AOD_displacedMuons:drop:SAonly_pt<3.5:mm1>0: 8
- in_AOD_displacedMuons:drop:SAonly_nseg<2:mm1>0: 8

- check of the predicted filter: predicted keep 1018, of which retrieved 1018; predicted drop retrieved: 0
- pT of not-retrieved tracks (sorted, first 40): [0.22, 0.25, 0.36, 0.38, 0.38, 0.39, 0.47, 0.61, 0.66, 0.75, 0.76, 0.77, 0.93, 0.94, 0.95, 1.03, 1.06, 1.07, 1.1, 1.14, 1.14, 1.14, 1.16, 1.17, 1.21, 1.21, 1.21, 1.24, 1.26, 1.27, 1.3, 1.31, 1.32, 1.36, 1.36, 1.39, 1.4, 1.42, 1.42, 1.43]
- min pT of retrieved tracks: 0.9841037276957451

### mini16: reverse (MiniAOD objects without an identical AOD DSA track)

- mini_dsa_tracks: 1279
- pat: 1101
- pat_no_outer_track:TK: 83
- pat_outer_is_aod_dsa:GLSA:standAloneMuon: 41
- pat_outer_is_aod_dsa:GLTKSA:standAloneMuon: 690
- pat_outer_is_aod_dsa:SA:standAloneMuon: 252
- pat_outer_is_aod_dsa:TKSA:standAloneMuon: 35

### mini16: signal muons (gen muons from the dark photon)

- gen muons: 1200; with a matched AOD DSA track (dR<0.2): 872/1200 = 0.7267 (-0.0135 +0.0131)
- matched DSA track retrieved in slimmedDisplacedMuons (identity): 865/872 = 0.9920 (-0.0043 +0.0030)
- matched DSA track retrieved in MiniAOD recoTracks displacedStandAloneMuons: 872/872 = 1.0000 (-0.0021 +0.0000)
- gen muons with any slimmedDisplacedMuons within dR<0.2: 1026/1200 = 0.8550 (-0.0109 +0.0103)

| gen Lxy [cm] | gen mu | with AOD DSA | DSA retrieved in slimmedDisplacedMuons | DSA retrieved in recoTracks DSA | any slimmedDisplacedMuon dR<0.2 |
|---|---|---|---|---|---|
| [0, 1) | 44 | 34/44 = 0.7727 (-0.0809 +0.0665) | 34/34 = 1.0000 (-0.0527 +0.0000) | 34/34 = 1.0000 (-0.0527 +0.0000) | 38/44 = 0.8636 (-0.0726 +0.0527) |
| [1, 5) | 170 | 117/170 = 0.6882 (-0.0396 +0.0372) | 117/117 = 1.0000 (-0.0156 +0.0000) | 117/117 = 1.0000 (-0.0156 +0.0000) | 136/170 = 0.8000 (-0.0355 +0.0316) |
| [5, 10) | 182 | 132/182 = 0.7253 (-0.0371 +0.0344) | 128/132 = 0.9697 (-0.0233 +0.0144) | 132/132 = 1.0000 (-0.0139 +0.0000) | 160/182 = 0.8791 (-0.0292 +0.0246) |
| [10, 20) | 222 | 166/222 = 0.7477 (-0.0325 +0.0301) | 163/166 = 0.9819 (-0.0173 +0.0098) | 166/166 = 1.0000 (-0.0110 +0.0000) | 196/222 = 0.8829 (-0.0257 +0.0219) |
| [20, 40) | 270 | 209/270 = 0.7741 (-0.0283 +0.0262) | 209/209 = 1.0000 (-0.0088 +0.0000) | 209/209 = 1.0000 (-0.0088 +0.0000) | 244/270 = 0.9037 (-0.0215 +0.0182) |
| [40, 70) | 184 | 137/184 = 0.7446 (-0.0362 +0.0333) | 137/137 = 1.0000 (-0.0133 +0.0000) | 137/137 = 1.0000 (-0.0133 +0.0000) | 159/184 = 0.8641 (-0.0301 +0.0258) |
| [70, 100) | 70 | 44/70 = 0.6286 (-0.0664 +0.0624) | 44/44 = 1.0000 (-0.0410 +0.0000) | 44/44 = 1.0000 (-0.0410 +0.0000) | 49/70 = 0.7000 (-0.0647 +0.0583) |
| [100, 200) | 52 | 32/52 = 0.6154 (-0.0788 +0.0738) | 32/32 = 1.0000 (-0.0559 +0.0000) | 32/32 = 1.0000 (-0.0559 +0.0000) | 42/52 = 0.8077 (-0.0706 +0.0569) |
| [200, 400) | 6 | 1/6 = 0.1667 (-0.1383 +0.2874) | 1/1 = 1.0000 (-0.8413 +0.0000) | 1/1 = 1.0000 (-0.8413 +0.0000) | 2/6 = 0.3333 (-0.2119 +0.2820) |
| [400, inf) | 0 | – | – | – | – |

