# Rerun checks

Lumi sections 838, 843, 844, 846 of run 1; DSA muons matched by (run, luminosityBlock, event, idx).

| check | result |
|---|---|
| 1. as is vs central | pass: 3973 events matched (0 only as is, 0 only central), 0 with a different DSA muon count; 13240 DSA muons matched of 13240 / 13240; 56 columns compared, columns with differences: none |
| 2. fixed vs as is | pass: 13240 DSA muons matched; 56 columns compared; columns with differences (muons): nCSCSegments (12357), nSegments (12357) |
| 3. fixed: matches above segments | pass: muonMatch1 > nSegments 0, muonDTMatch1 > nDTSegments 0, muonCSCMatch1 > nCSCSegments 0 (as is: 2625, 0, 2630) |
| 4. fixed nCSCSegments vs ceil(trkNumCSCHits / 6) | equal 13127, fixed larger 113, fixed smaller 0 of 13240 |
| 5. nDTSegments + ceil(trkNumCSCHits / 6) vs fixed nSegments | equal 13127, different 113 of 13240; workaround minus fixed: -2: 1, -1: 112, 0: 13127 |

Time of the PAT,NANO:@EXO step (framework job report; cmsRun with 4 threads ran in one-core condor slots, so these are not the times of a 4-core job):

| build | jobs | events | wall [s] | wall per event [s] | CPU per event [s] |
|---|---|---|---|---|---|
| asis | 4 | 3973 | 18696.4 | 4.706 | 4.617 |
| fixed | 4 | 3973 | 15066.9 | 3.792 | 3.695 |

Branches outside the DSAMuon table, as is vs central: 2529 compared on 3973 events, 22 with differences.

| branch | values that differ | events | events with a different length | largest difference | first events (run:lumi:event) |
|---|---|---|---|---|---|
| DeepMETResolutionTune_phi | 2 | 2 | 0 | 0.000488 | 1:843:873264, 1:843:873372 |
| DeepMETResolutionTune_pt | 38 | 38 | 0 | 0.0541 | 1:838:868095, 1:838:868129, 1:838:868568 |
| DeepMETResponseTune_phi | 1 | 1 | 0 | 6.1e-05 | 1:846:876648 |
| DeepMETResponseTune_pt | 33 | 33 | 0 | 0.0156 | 1:838:868128, 1:838:868428, 1:838:868477 |
| JetCHS_disTauTag_score0 | 25307 | 3922 | 0 | 1.31e-06 | 1:838:867977, 1:838:867975, 1:838:867973 |
| JetCHS_disTauTag_score1 | 31984 | 3973 | 0 | 1.31e-06 | 1:838:867977, 1:838:867975, 1:838:867973 |
| Tau_rawDeepTau2018v2p5VSe | 3 | 3 | 0 | 7.63e-06 | 1:843:873264, 1:844:874508, 1:846:876358 |
| Tau_rawDeepTau2018v2p5VSmu | 3 | 3 | 0 | 0.000488 | 1:838:868351, 1:843:873955, 1:846:876622 |
| boostedTau_decayMode | 1 | 1 | 0 | 5 | 1:838:868903 |
| boostedTau_eta | 1 | 1 | 0 | 0.00696 | 1:838:868903 |
| boostedTau_idMVAnewDM2017v2 | 1 | 1 | 0 | 1 | 1:838:868903 |
| boostedTau_leadTkDeltaEta | 1 | 1 | 0 | 0.00696 | 1:838:868903 |
| boostedTau_leadTkDeltaPhi | 1 | 1 | 0 | 0.000977 | 1:838:868903 |
| boostedTau_leadTkPtOverTauPt | 1 | 1 | 0 | 0.0435 | 1:838:868903 |
| boostedTau_mass | 1 | 1 | 0 | 0.333 | 1:838:868903 |
| boostedTau_phi | 1 | 1 | 0 | 0.000977 | 1:838:868903 |
| boostedTau_pt | 1 | 1 | 0 | 2.27 | 1:838:868903 |
| boostedTau_rawBoostedDeepTauRunIIv2p0VSe | 1 | 1 | 0 | 0.0649 | 1:838:868903 |
| boostedTau_rawBoostedDeepTauRunIIv2p0VSjet | 1 | 1 | 0 | 0.0459 | 1:838:868903 |
| boostedTau_rawBoostedDeepTauRunIIv2p0VSmu | 2 | 2 | 0 | 0.00928 | 1:838:868903, 1:843:873723 |
| boostedTau_rawMVAnewDM2017v2 | 1 | 1 | 0 | 0.473 | 1:838:868903 |
| boostedTau_rawMVAoldDM2017v2 | 1 | 1 | 0 | 0.5 | 1:838:868903 |

Branches outside the DSAMuon table, fixed vs as is: 2529 compared on 3973 events, 14 with differences.

| branch | values that differ | events | events with a different length | largest difference | first events (run:lumi:event) |
|---|---|---|---|---|---|
| boostedTau_decayMode | 1 | 1 | 0 | 5 | 1:838:868903 |
| boostedTau_eta | 1 | 1 | 0 | 0.00696 | 1:838:868903 |
| boostedTau_idMVAnewDM2017v2 | 1 | 1 | 0 | 1 | 1:838:868903 |
| boostedTau_leadTkDeltaEta | 1 | 1 | 0 | 0.00696 | 1:838:868903 |
| boostedTau_leadTkDeltaPhi | 1 | 1 | 0 | 0.000977 | 1:838:868903 |
| boostedTau_leadTkPtOverTauPt | 1 | 1 | 0 | 0.0435 | 1:838:868903 |
| boostedTau_mass | 1 | 1 | 0 | 0.333 | 1:838:868903 |
| boostedTau_phi | 1 | 1 | 0 | 0.000977 | 1:838:868903 |
| boostedTau_pt | 1 | 1 | 0 | 2.27 | 1:838:868903 |
| boostedTau_rawBoostedDeepTauRunIIv2p0VSe | 1 | 1 | 0 | 0.0649 | 1:838:868903 |
| boostedTau_rawBoostedDeepTauRunIIv2p0VSjet | 1 | 1 | 0 | 0.0459 | 1:838:868903 |
| boostedTau_rawBoostedDeepTauRunIIv2p0VSmu | 1 | 1 | 0 | 0.00928 | 1:838:868903 |
| boostedTau_rawMVAnewDM2017v2 | 1 | 1 | 0 | 0.473 | 1:838:868903 |
| boostedTau_rawMVAoldDM2017v2 | 1 | 1 | 0 | 0.5 | 1:838:868903 |

Branches outside the DSAMuon table, fixed vs central: 2529 compared on 3973 events, 9 with differences.

| branch | values that differ | events | events with a different length | largest difference | first events (run:lumi:event) |
|---|---|---|---|---|---|
| DeepMETResolutionTune_phi | 2 | 2 | 0 | 0.000488 | 1:843:873264, 1:843:873372 |
| DeepMETResolutionTune_pt | 38 | 38 | 0 | 0.0541 | 1:838:868095, 1:838:868129, 1:838:868568 |
| DeepMETResponseTune_phi | 1 | 1 | 0 | 6.1e-05 | 1:846:876648 |
| DeepMETResponseTune_pt | 33 | 33 | 0 | 0.0156 | 1:838:868128, 1:838:868428, 1:838:868477 |
| JetCHS_disTauTag_score0 | 25307 | 3922 | 0 | 1.31e-06 | 1:838:867977, 1:838:867973, 1:838:867975 |
| JetCHS_disTauTag_score1 | 31984 | 3973 | 0 | 1.31e-06 | 1:838:867977, 1:838:867973, 1:838:867975 |
| Tau_rawDeepTau2018v2p5VSe | 3 | 3 | 0 | 7.63e-06 | 1:843:873264, 1:844:874508, 1:846:876358 |
| Tau_rawDeepTau2018v2p5VSmu | 3 | 3 | 0 | 0.000488 | 1:838:868351, 1:843:873955, 1:846:876622 |
| boostedTau_rawBoostedDeepTauRunIIv2p0VSmu | 1 | 1 | 0 | 2.38e-07 | 1:843:873723 |
