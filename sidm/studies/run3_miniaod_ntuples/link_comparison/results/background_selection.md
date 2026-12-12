# Event selection on the background pairs with two sets of cross-cleaning columns

The 18 background pairs (DY22, DY23, TT22, QCD22) through the SidmProcessor twice: once with the reference's cross-cleaning columns (the LLPNanoAOD file of the pair, matched to our DSA muons) and once with ours (the scaled windows). Both runs read our ntuple, the same events and objects; they differ in the 13 DSA cross-cleaning columns and the PF-muon outer directions only. Simulation only. Counts are raw events (no weights).

Files (bg_selection_files.py, its build_info.json): 18 pairs; of 251,542 DSA muons of ours 0 have no reference DSA muon on run:lumi:event and pT, eta, phi (0 with more than one candidate), 0 events are missing in the reference, and in 0 events the PF muons are not the same rows. Per-muon decisions computed from the files equal those of the per-muon tables on all 64,781 muons (differ: reference 0, ours 0); truth duplicates removed: ours 62,247, reference 62,266 of 62,786.

Checks: all 8 logs end with RESULT: OK; per sample the two runs read the same number of events (DY22 9,925, DY23 20,127, TT22 57,318, QCD22 59,012), the same columns apart from the alias sources, and printed the same warnings:

- `<site-packages>/coffea/nanoevents/schemas/nanoaod.py:264: RuntimeWarning: Missing cross-reference index for Muon_dsaMatch1idx => DSAMuon`
- `<site-packages>/coffea/nanoevents/schemas/nanoaod.py:264: RuntimeWarning: Missing cross-reference index for Muon_dsaMatch2idx => DSAMuon`
- `<site-packages>/coffea/nanoevents/schemas/nanoaod.py:264: RuntimeWarning: Missing cross-reference index for Muon_dsaMatch3idx => DSAMuon`
- `<site-packages>/coffea/nanoevents/schemas/nanoaod.py:264: RuntimeWarning: Missing cross-reference index for Muon_dsaMatch4idx => DSAMuon`
- `<site-packages>/coffea/nanoevents/schemas/nanoaod.py:264: RuntimeWarning: Missing cross-reference index for Muon_dsaMatch5idx => DSAMuon`
- `Warning: Muon_dsaMatch* not in this sample; muons.good_matched_dsa_muons not built`
- `Warning: Unable to apply MVANonIsoWPL for electrons. Skipping. Error message: no field named 'mvaFall17V2noIso_WPL'`
- `Warning: bs not found in this sample. Skipping.`
- `Warning: met not found in this sample. Skipping.`
- `Warning: rho_PFIso not found in this sample. Skipping.`
- `Warning: the fill function of a histogram with the name muon_numOverlapSegments_goodMatchedDSAMuons could not be evaluated and will be skipped (AttributeError("no field named 'good_matched_dsa_muons'"`
- `Warning: the fill function of a histogram with the name muon_numOverlapSegments_matchedDSAMuons could not be evaluated and will be skipped (AttributeError("no field named 'dsaMatch1'"))`

Command lines (`run_bg_selection.sh`; <RUNNER> is `jobs/bg_selection/audit_bg.py`, <FILES> the output of `bg_selection_files.py`, <RUNS> the output directory):

```
nice -n 19 python <RUNNER> --flavour ref_pix --phomap run3 --event-lists --sample DYJetsToLL_M50 --year 2022 --out <RUNS>/DY22_ref_pix <FILES>/DY22_0.root <FILES>/DY22_1.root
nice -n 19 python <RUNNER> --flavour g_pix --phomap run3 --event-lists --sample DYJetsToLL_M50 --year 2022 --out <RUNS>/DY22_g_pix <FILES>/DY22_0.root <FILES>/DY22_1.root
nice -n 19 python <RUNNER> --flavour ref_pix --phomap run3 --event-lists --sample DYJetsToLL_M50 --year 2023 --out <RUNS>/DY23_ref_pix <FILES>/DY23_0.root <FILES>/DY23_1.root <FILES>/DY23_2.root <FILES>/DY23_3.root
nice -n 19 python <RUNNER> --flavour g_pix --phomap run3 --event-lists --sample DYJetsToLL_M50 --year 2023 --out <RUNS>/DY23_g_pix <FILES>/DY23_0.root <FILES>/DY23_1.root <FILES>/DY23_2.root <FILES>/DY23_3.root
nice -n 19 python <RUNNER> --flavour ref_pix --phomap run3 --event-lists --sample TTJets --year 2022 --out <RUNS>/TT22_ref_pix <FILES>/TT22_0.root <FILES>/TT22_1.root <FILES>/TT22_2.root <FILES>/TT22_3.root <FILES>/TT22_4.root <FILES>/TT22_5.root
nice -n 19 python <RUNNER> --flavour g_pix --phomap run3 --event-lists --sample TTJets --year 2022 --out <RUNS>/TT22_g_pix <FILES>/TT22_0.root <FILES>/TT22_1.root <FILES>/TT22_2.root <FILES>/TT22_3.root <FILES>/TT22_4.root <FILES>/TT22_5.root
nice -n 19 python <RUNNER> --flavour ref_pix --phomap run3 --event-lists --sample QCD_Pt50To80 --year 2022 --out <RUNS>/QCD22_ref_pix <FILES>/QCD22_0.root <FILES>/QCD22_1.root <FILES>/QCD22_2.root <FILES>/QCD22_3.root <FILES>/QCD22_4.root <FILES>/QCD22_5.root
nice -n 19 python <RUNNER> --flavour g_pix --phomap run3 --event-lists --sample QCD_Pt50To80 --year 2022 --out <RUNS>/QCD22_g_pix <FILES>/QCD22_0.root <FILES>/QCD22_1.root <FILES>/QCD22_2.root <FILES>/QCD22_3.root <FILES>/QCD22_4.root <FILES>/QCD22_5.root
```

## Raw events per channel (last cutflow row), reference / ours

| channel | DY22 | DY23 | TT22 | QCD22 | sum |
|---|---|---|---|---|---|
| base | 827 / 827 | 1,629 / 1,629 | 2,921 / 2,920 | 1 / 1 | 5,378 / 5,377 |
| 4mu | 0 / 0 | 0 / 0 | 1 / 1 | 0 / 0 | 1 / 1 |
| 2mu2e | 0 / 0 | 0 / 0 | 29 / 30 | 0 / 0 | 29 / 30 |
| base_sr | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 4mu_sr | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 2mu2e_sr | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |

## Cutflows, summed over the four samples, reference / ours (rows where the two differ in bold)

base:

| row | reference | ours |
|---|---|---|
| None | 146,382 | 146,382 |
| pass triggers | 8,148 | 8,148 |
| PV filter | 8,148 | 8,148 |
| pass flags | 8,145 | 8,145 |
| **>=2 muons (pf or dsa) pT > 26 GeV** | 6,300 | 6,299 |
| **all cosAlpha(mu, mu) > -0.99** | 6,204 | 6,203 |
| **>=2 LJs** | 5,378 | 5,377 |

4mu:

| row | reference | ours |
|---|---|---|
| None | 146,382 | 146,382 |
| pass triggers | 8,148 | 8,148 |
| PV filter | 8,148 | 8,148 |
| pass flags | 8,145 | 8,145 |
| **>=2 muons (pf or dsa) pT > 26 GeV** | 6,300 | 6,299 |
| **all cosAlpha(mu, mu) > -0.99** | 6,204 | 6,203 |
| **>=2 LJs** | 5,378 | 5,377 |
| 4mu | 1 | 1 |

2mu2e:

| row | reference | ours |
|---|---|---|
| None | 146,382 | 146,382 |
| pass triggers | 8,148 | 8,148 |
| PV filter | 8,148 | 8,148 |
| pass flags | 8,145 | 8,145 |
| **>=2 muons (pf or dsa) pT > 26 GeV** | 6,300 | 6,299 |
| **all cosAlpha(mu, mu) > -0.99** | 6,204 | 6,203 |
| **>=2 LJs** | 5,378 | 5,377 |
| **2mu2e** | 29 | 30 |

base_sr:

| row | reference | ours |
|---|---|---|
| None | 146,382 | 146,382 |
| pass triggers | 8,148 | 8,148 |
| PV filter | 8,148 | 8,148 |
| pass flags | 8,145 | 8,145 |
| **>=2 muons (pf or dsa) pT > 26 GeV** | 6,300 | 6,299 |
| **all cosAlpha(mu, mu) > -0.99** | 6,204 | 6,203 |
| **>=2 LJs** | 5,378 | 5,377 |
| LJ-LJ dPhi > 2 | 0 | 0 |

4mu_sr:

| row | reference | ours |
|---|---|---|
| None | 146,382 | 146,382 |
| pass triggers | 8,148 | 8,148 |
| PV filter | 8,148 | 8,148 |
| pass flags | 8,145 | 8,145 |
| **>=2 muons (pf or dsa) pT > 26 GeV** | 6,300 | 6,299 |
| **all cosAlpha(mu, mu) > -0.99** | 6,204 | 6,203 |
| **>=2 LJs** | 5,378 | 5,377 |
| LJ-LJ dPhi > 2 | 0 | 0 |
| 4mu | 0 | 0 |

2mu2e_sr:

| row | reference | ours |
|---|---|---|
| None | 146,382 | 146,382 |
| pass triggers | 8,148 | 8,148 |
| PV filter | 8,148 | 8,148 |
| pass flags | 8,145 | 8,145 |
| **>=2 muons (pf or dsa) pT > 26 GeV** | 6,300 | 6,299 |
| **all cosAlpha(mu, mu) > -0.99** | 6,204 | 6,203 |
| **>=2 LJs** | 5,378 | 5,377 |
| LJ-LJ dPhi > 2 | 0 | 0 |
| 2mu2e | 0 | 0 |

## Lepton jets of the selected events by content, reference / ours

Muon content of every lepton jet of the selected events (no muon: electrons or photons only). Summed over the four samples. The event lists agree with the last cutflow row of every run.

| channel | events | lepton jets | PF only | PF and DSA | DSA only | no muon |
|---|---|---|---|---|---|---|
| base | 5,378 / 5,377 | 11,279 / 11,277 | 10,712 / 10,712 | 42 / 40 | 30 / 30 | 495 / 495 |
| 4mu | 1 / 1 | 3 / 3 | 2 / 2 | 1 / 1 | 0 / 0 | 0 / 0 |
| 2mu2e | 29 / 30 | 76 / 79 | 40 / 41 | 5 / 6 | 1 / 1 | 30 / 31 |
| base_sr | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 4mu_sr | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 2mu2e_sr | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |

## Events whose selection differs

Every (event, channel) whose selection differs. DSA muons whose decision differs: index, pT [GeV], eta, the decision of each (ref / ours: keep or remove), truth class of the per-muon tables (duplicate, distinct, unmatched; for a duplicate its no-match class). Lepton jets: (PF muons, DSA muons) per lepton jet in each run (— not selected).

| sample | channel | run:lumi:event | moves | DSA muons whose decision differs | lepton jets, reference | lepton jets, ours |
|---|---|---|---|---|---|---|
| TT22 | base | 1:9580:6696389 | reference only (ours loses it) | 0: 27.7, -1.07, keep / remove, duplicate (all partners matched) | (1,0) (1,1) | — |
| TT22 | 2mu2e | 1:34114:23845261 | ours only (ours gains it) | 4: 15.7, 0.80, remove / keep, unmatched | — | (0,0) (1,1) (1,0) |

By cause:

| channel | moves | DSA muons whose decision differs | events |
|---|---|---|---|
| base | reference only (ours loses it) | ours removes a muon labelled duplicate | 1 |
| 2mu2e | ours only (ours gains it) | ours keeps a muon labelled unmatched | 1 |

