# v2 against miniaod: era conditions (criteria B1-B6)

Written by `compare_productions.py --old v2 --new miniaod` in this directory; uncertainty definitions and the counting rule in its docstring. Criteria: README, section "Third production".

## Verdict

| era | B1 provenance | B2 sqrt(s) medians | B3 beam spot | B4 HLT branches |
|---|---|---|---|---|
| 2022 | PASS: processes SIM, HLT, RECO, NANO, SIDMNANO; SIDMNANO CMSSW_16_0_10 130X_mcRun3_2022_realistic_v5 | PASS: differences 0.03, 0.00 GeV (step 34) | PASS: SIM: ok | PASS: 754 vs 754 |
| 2022EE | PASS: processes SIM, HLT, RECO, NANO, SIDMNANO; SIDMNANO CMSSW_16_0_10 130X_mcRun3_2022_realistic_postEE_v6 | PASS: differences 0.03, 0.00 GeV (step 34) | PASS: SIM: ok | PASS: 616 vs 616 |
| 2023 | PASS: processes SIM, HLT, RECO, NANO, SIDMNANO; SIDMNANO CMSSW_16_0_10 130X_mcRun3_2023_realistic_v15 | PASS: differences 0.01, 0.00 GeV (step 34) | PASS: SIM: ok | PASS: 689 vs 689 |
| 2023BPix | PASS: processes SIM, HLT, RECO, NANO, SIDMNANO; SIDMNANO CMSSW_16_0_10 130X_mcRun3_2023_realistic_postBPix_v6 | PASS: differences 0.03, 0.00 GeV (step 34) | PASS: SIM: ok | PASS: 689 vs 689 |
| 2024 | PASS: processes SIM, HLT, RECO, NANO, SIDMNANO; SIDMNANO CMSSW_16_0_10 150X_mcRun3_2024_realistic_v2 | PASS: differences 0.02, 0.00 GeV (step 34) | PASS: not applicable (readDB) | PASS: 716 vs 716 |

**B5 (PASS).** 142 counted quantities with an n σ; 9 beyond 2σ (expected 6.5; P(K ≥ 9) = 0.200, required ≥ 0.01); largest |n σ| 3.36 (required < 4). Reduced set, one row per measurement: 8 of 90 beyond 2σ (expected 4.1; P = 0.053, required ≥ 0.01). LJ per-point χ²: geom incl 106.0 / 120 (p = 0.815); real incl 132.7 / 120 (p = 0.202); real excl 125.8 / 120 (p = 0.341).

Beyond 2σ:

| section | quantity | era | v2 | miniaod | n σ |
|---|---|---|---|---|---|
| era_fingerprint.csv | vtx_pull_x | 2023BPix | -2.29 | 1.3 | +2.5 |
| era_fingerprint.csv | frac_events_pass_2018_req | 2024 | 0.5738 | 0.5775 | +2.4 |
| era_fingerprint.csv | genvtx_z_std_cm | 2024 | 3.5875 | 3.6084 | +2.6 |
| regions (v2 bins) | eedp_per-dark-photon.outside_rectangle_avg | 2022 | 0.9485 | 0.953 | +2.0 |
| regions (v2 bins) | ee_non-exclusive.outside_rectangle_avg | 2022 | 0.9392 | 0.9428 | +2.1 |
| regions (v2 bins) | bp_exclusive.rectangle_avg | 2023 | 11.5099 | 11.4238 | -2.0 |
| 2024 tracker regions | bp_fixed_2024_A.mean_layers | 2023 | 13.4805 | 13.5852 | +2.3 |
| gen_comparison_summary.json | lep_abseta.2022_raw.mean | 2022 | 1.28377 | 1.26288 | -3.4 |
| LJ efficiency (real) | 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2022EE | 0.652567 | 0.521909 | -2.0 |

**B6 (PASS).** Known detector effects in miniaod, read over v2's regions (z = difference / combined error):

| comparison | z | required | result |
|---|---|---|---|
| ECAL endcap rectangle: 2022EE - 2022 | -28.9 | < -5 | PASS |
| ECAL endcap rectangle: 2024 - 2022 | -0.6 | abs(z) < 3 | PASS |
| pixel-sector rectangle: 2023BPix - 2023 | -31.7 | < -5 | PASS |
| pixel-sector rectangle: 2024 - 2023 | -30.0 | < -5 | PASS |
| pixel-sector rectangle: 2024 - 2023BPix | +1.3 | abs(z) < 3 | PASS |
| bp_fixed_2024_A: 2024 - 2023 | -14.4 | < -3 | PASS |
| bp_fixed_2024_A: 2024 - 2023BPix | -11.9 | < -3 | PASS |
| bp_fixed_2024_A: 2023BPix - 2023 | -2.5 | abs(z) < 3 | PASS |
| bp_fixed_2024_B: 2024 - 2023 | -6.3 | < -3 | PASS |
| bp_fixed_2024_B: 2024 - 2023BPix | -7.9 | < -3 | PASS |
| bp_fixed_2024_B: 2023BPix - 2023 | +1.4 | abs(z) < 3 | PASS |


## provenance and content (exact)

| quantity | era | v2 | σ | miniaod | σ | miniaod − v2 | n σ | note |
|---|---|---|---|---|---|---|---|---|
| DIGI2RAW_globaltag | 2022 |  |  |  |  |  |  |  |
| DIGI2RAW_release | 2022 |  |  |  |  |  |  |  |
| GEN_globaltag | 2022 |  |  |  |  |  |  |  |
| GEN_release | 2022 |  |  |  |  |  |  |  |
| HLT_DoubleL2Mu10NoVtx_2Cha_CosmicSeed_VetoL3Mu0DxyMax1cm | 2022 | no |  | no |  |  |  |  |
| HLT_DoubleL2Mu_L3Mu16NoVtx_VetoL3Mu0DxyMax0p1cm | 2022 | no |  | no |  |  |  |  |
| HLT_globaltag | 2022 | 124X_mcRun3_2022_realistic_v12 |  | 124X_mcRun3_2022_realistic_v12 |  |  |  |  |
| HLT_hlt_menu | 2022 | /frozen/2022/2e34/v1.2/HLT/V1 |  | /frozen/2022/2e34/v1.2/HLT/V1 |  |  |  |  |
| HLT_release | 2022 | CMSSW_12_4_26 |  | CMSSW_12_4_26 |  |  |  |  |
| NANO_globaltag | 2022 | 130X_mcRun3_2022_realistic_v5 |  | 130X_mcRun3_2022_realistic_v5 |  |  |  |  |
| NANO_release | 2022 | CMSSW_16_0_10 |  | CMSSW_16_0_10 |  |  |  |  |
| PAT_globaltag | 2022 |  |  |  |  |  |  |  |
| PAT_release | 2022 |  |  |  |  |  |  |  |
| RECO_globaltag | 2022 | 124X_mcRun3_2022_realistic_v12 |  | 124X_mcRun3_2022_realistic_v12 |  |  |  |  |
| RECO_release | 2022 | CMSSW_12_4_26 |  | CMSSW_12_4_26 |  |  |  |  |
| SIDMNANO_globaltag | 2022 |  |  | 130X_mcRun3_2022_realistic_v5 |  |  |  | new process |
| SIDMNANO_release | 2022 |  |  | CMSSW_16_0_10 |  |  |  | new process |
| SIM_comEnergy_GeV | 2022 | 13600.0 |  | 13600.0 |  | 0 |  |  |
| SIM_globaltag | 2022 | 124X_mcRun3_2022_realistic_v12 |  | 124X_mcRun3_2022_realistic_v12 |  |  |  |  |
| SIM_release | 2022 | CMSSW_12_4_26 |  | CMSSW_12_4_26 |  |  |  |  |
| SIM_vtxsmear_X0_Y0_Z0_SigmaZ_cm | 2022 | 0.100629/-0.014995/1.29815/3.8 |  | 0.100629/-0.014995/1.29815/3.8 |  |  |  |  |
| SIM_vtxsmear_readDB | 2022 | false |  | false |  |  |  |  |
| n_hlt_branches | 2022 | 754 |  | 754 |  | 0 |  |  |
| DIGI2RAW_globaltag | 2022EE |  |  |  |  |  |  |  |
| DIGI2RAW_release | 2022EE |  |  |  |  |  |  |  |
| GEN_globaltag | 2022EE |  |  |  |  |  |  |  |
| GEN_release | 2022EE |  |  |  |  |  |  |  |
| HLT_DoubleL2Mu10NoVtx_2Cha_CosmicSeed_VetoL3Mu0DxyMax1cm | 2022EE | yes |  | yes |  |  |  |  |
| HLT_DoubleL2Mu_L3Mu16NoVtx_VetoL3Mu0DxyMax0p1cm | 2022EE | yes |  | yes |  |  |  |  |
| HLT_globaltag | 2022EE | 124X_mcRun3_2022_realistic_postEE_v1 |  | 124X_mcRun3_2022_realistic_postEE_v1 |  |  |  |  |
| HLT_hlt_menu | 2022EE | /frozen/2022/2e34/v1.4/HLT/V1 |  | /frozen/2022/2e34/v1.4/HLT/V1 |  |  |  |  |
| HLT_release | 2022EE | CMSSW_12_4_26 |  | CMSSW_12_4_26 |  |  |  |  |
| NANO_globaltag | 2022EE | 130X_mcRun3_2022_realistic_postEE_v6 |  | 130X_mcRun3_2022_realistic_postEE_v6 |  |  |  |  |
| NANO_release | 2022EE | CMSSW_16_0_10 |  | CMSSW_16_0_10 |  |  |  |  |
| PAT_globaltag | 2022EE |  |  |  |  |  |  |  |
| PAT_release | 2022EE |  |  |  |  |  |  |  |
| RECO_globaltag | 2022EE | 124X_mcRun3_2022_realistic_postEE_v1 |  | 124X_mcRun3_2022_realistic_postEE_v1 |  |  |  |  |
| RECO_release | 2022EE | CMSSW_12_4_26 |  | CMSSW_12_4_26 |  |  |  |  |
| SIDMNANO_globaltag | 2022EE |  |  | 130X_mcRun3_2022_realistic_postEE_v6 |  |  |  | new process |
| SIDMNANO_release | 2022EE |  |  | CMSSW_16_0_10 |  |  |  | new process |
| SIM_comEnergy_GeV | 2022EE | 13600.0 |  | 13600.0 |  | 0 |  |  |
| SIM_globaltag | 2022EE | 124X_mcRun3_2022_realistic_postEE_v1 |  | 124X_mcRun3_2022_realistic_postEE_v1 |  |  |  |  |
| SIM_release | 2022EE | CMSSW_12_4_26 |  | CMSSW_12_4_26 |  |  |  |  |
| SIM_vtxsmear_X0_Y0_Z0_SigmaZ_cm | 2022EE | 0.100629/-0.014995/1.29815/3.8 |  | 0.100629/-0.014995/1.29815/3.8 |  |  |  |  |
| SIM_vtxsmear_readDB | 2022EE | false |  | false |  |  |  |  |
| n_hlt_branches | 2022EE | 616 |  | 616 |  | 0 |  |  |
| DIGI2RAW_globaltag | 2023 |  |  |  |  |  |  |  |
| DIGI2RAW_release | 2023 |  |  |  |  |  |  |  |
| GEN_globaltag | 2023 |  |  |  |  |  |  |  |
| GEN_release | 2023 |  |  |  |  |  |  |  |
| HLT_DoubleL2Mu10NoVtx_2Cha_CosmicSeed_VetoL3Mu0DxyMax1cm | 2023 | yes |  | yes |  |  |  |  |
| HLT_DoubleL2Mu_L3Mu16NoVtx_VetoL3Mu0DxyMax0p1cm | 2023 | yes |  | yes |  |  |  |  |
| HLT_globaltag | 2023 | 130X_mcRun3_2023_realistic_v15 |  | 130X_mcRun3_2023_realistic_v15 |  |  |  |  |
| HLT_hlt_menu | 2023 | /frozen/2023/2e34/v1.2/HLT/V2 |  | /frozen/2023/2e34/v1.2/HLT/V2 |  |  |  |  |
| HLT_release | 2023 | CMSSW_13_0_25 |  | CMSSW_13_0_25 |  |  |  |  |
| NANO_globaltag | 2023 | 130X_mcRun3_2023_realistic_v15 |  | 130X_mcRun3_2023_realistic_v15 |  |  |  |  |
| NANO_release | 2023 | CMSSW_16_0_10 |  | CMSSW_16_0_10 |  |  |  |  |
| PAT_globaltag | 2023 |  |  |  |  |  |  |  |
| PAT_release | 2023 |  |  |  |  |  |  |  |
| RECO_globaltag | 2023 | 130X_mcRun3_2023_realistic_v15 |  | 130X_mcRun3_2023_realistic_v15 |  |  |  |  |
| RECO_release | 2023 | CMSSW_13_0_25 |  | CMSSW_13_0_25 |  |  |  |  |
| SIDMNANO_globaltag | 2023 |  |  | 130X_mcRun3_2023_realistic_v15 |  |  |  | new process |
| SIDMNANO_release | 2023 |  |  | CMSSW_16_0_10 |  |  |  | new process |
| SIM_comEnergy_GeV | 2023 | 13600.0 |  | 13600.0 |  | 0 |  |  |
| SIM_globaltag | 2023 | 130X_mcRun3_2023_realistic_v15 |  | 130X_mcRun3_2023_realistic_v15 |  |  |  |  |
| SIM_release | 2023 | CMSSW_13_0_25 |  | CMSSW_13_0_25 |  |  |  |  |
| SIM_vtxsmear_X0_Y0_Z0_SigmaZ_cm | 2023 | 0.0458532/-0.016966/-0.074992/3.6 |  | 0.0458532/-0.016966/-0.074992/3.6 |  |  |  |  |
| SIM_vtxsmear_readDB | 2023 | false |  | false |  |  |  |  |
| n_hlt_branches | 2023 | 689 |  | 689 |  | 0 |  |  |
| DIGI2RAW_globaltag | 2023BPix |  |  |  |  |  |  |  |
| DIGI2RAW_release | 2023BPix |  |  |  |  |  |  |  |
| GEN_globaltag | 2023BPix |  |  |  |  |  |  |  |
| GEN_release | 2023BPix |  |  |  |  |  |  |  |
| HLT_DoubleL2Mu10NoVtx_2Cha_CosmicSeed_VetoL3Mu0DxyMax1cm | 2023BPix | yes |  | yes |  |  |  |  |
| HLT_DoubleL2Mu_L3Mu16NoVtx_VetoL3Mu0DxyMax0p1cm | 2023BPix | yes |  | yes |  |  |  |  |
| HLT_globaltag | 2023BPix | 130X_mcRun3_2023_realistic_postBPix_v6 |  | 130X_mcRun3_2023_realistic_postBPix_v6 |  |  |  |  |
| HLT_hlt_menu | 2023BPix | /frozen/2023/2e34/v1.2/HLT/V2 |  | /frozen/2023/2e34/v1.2/HLT/V2 |  |  |  |  |
| HLT_release | 2023BPix | CMSSW_13_0_25 |  | CMSSW_13_0_25 |  |  |  |  |
| NANO_globaltag | 2023BPix | 130X_mcRun3_2023_realistic_postBPix_v6 |  | 130X_mcRun3_2023_realistic_postBPix_v6 |  |  |  |  |
| NANO_release | 2023BPix | CMSSW_16_0_10 |  | CMSSW_16_0_10 |  |  |  |  |
| PAT_globaltag | 2023BPix |  |  |  |  |  |  |  |
| PAT_release | 2023BPix |  |  |  |  |  |  |  |
| RECO_globaltag | 2023BPix | 130X_mcRun3_2023_realistic_postBPix_v6 |  | 130X_mcRun3_2023_realistic_postBPix_v6 |  |  |  |  |
| RECO_release | 2023BPix | CMSSW_13_0_25 |  | CMSSW_13_0_25 |  |  |  |  |
| SIDMNANO_globaltag | 2023BPix |  |  | 130X_mcRun3_2023_realistic_postBPix_v6 |  |  |  | new process |
| SIDMNANO_release | 2023BPix |  |  | CMSSW_16_0_10 |  |  |  | new process |
| SIM_comEnergy_GeV | 2023BPix | 13600.0 |  | 13600.0 |  | 0 |  |  |
| SIM_globaltag | 2023BPix | 130X_mcRun3_2023_realistic_postBPix_v6 |  | 130X_mcRun3_2023_realistic_postBPix_v6 |  |  |  |  |
| SIM_release | 2023BPix | CMSSW_13_0_25 |  | CMSSW_13_0_25 |  |  |  |  |
| SIM_vtxsmear_X0_Y0_Z0_SigmaZ_cm | 2023BPix | 0.0458532/-0.016966/-0.074992/3.6 |  | 0.0458532/-0.016966/-0.074992/3.6 |  |  |  |  |
| SIM_vtxsmear_readDB | 2023BPix | false |  | false |  |  |  |  |
| n_hlt_branches | 2023BPix | 689 |  | 689 |  | 0 |  |  |
| DIGI2RAW_globaltag | 2024 |  |  |  |  |  |  |  |
| DIGI2RAW_release | 2024 |  |  |  |  |  |  |  |
| GEN_globaltag | 2024 |  |  |  |  |  |  |  |
| GEN_release | 2024 |  |  |  |  |  |  |  |
| HLT_DoubleL2Mu10NoVtx_2Cha_CosmicSeed_VetoL3Mu0DxyMax1cm | 2024 | yes |  | yes |  |  |  |  |
| HLT_DoubleL2Mu_L3Mu16NoVtx_VetoL3Mu0DxyMax0p1cm | 2024 | yes |  | yes |  |  |  |  |
| HLT_globaltag | 2024 | 140X_mcRun3_2024_realistic_v26 |  | 140X_mcRun3_2024_realistic_v26 |  |  |  |  |
| HLT_hlt_menu | 2024 | /frozen/2024/2e34/v1.4/HLT/V1 |  | /frozen/2024/2e34/v1.4/HLT/V1 |  |  |  |  |
| HLT_release | 2024 | CMSSW_14_0_25 |  | CMSSW_14_0_25 |  |  |  |  |
| NANO_globaltag | 2024 | 150X_mcRun3_2024_realistic_v2 |  | 150X_mcRun3_2024_realistic_v2 |  |  |  |  |
| NANO_release | 2024 | CMSSW_16_0_10 |  | CMSSW_16_0_10 |  |  |  |  |
| PAT_globaltag | 2024 |  |  |  |  |  |  |  |
| PAT_release | 2024 |  |  |  |  |  |  |  |
| RECO_globaltag | 2024 | 140X_mcRun3_2024_realistic_v26 |  | 140X_mcRun3_2024_realistic_v26 |  |  |  |  |
| RECO_release | 2024 | CMSSW_14_0_25 |  | CMSSW_14_0_25 |  |  |  |  |
| SIDMNANO_globaltag | 2024 |  |  | 150X_mcRun3_2024_realistic_v2 |  |  |  | new process |
| SIDMNANO_release | 2024 |  |  | CMSSW_16_0_10 |  |  |  | new process |
| SIM_comEnergy_GeV | 2024 | 13600.0 |  | 13600.0 |  | 0 |  |  |
| SIM_globaltag | 2024 | 140X_mcRun3_2024_realistic_v26 |  | 140X_mcRun3_2024_realistic_v26 |  |  |  |  |
| SIM_release | 2024 | CMSSW_14_0_25 |  | CMSSW_14_0_25 |  |  |  |  |
| SIM_vtxsmear_X0_Y0_Z0_SigmaZ_cm | 2024 | 0/0/0/0 |  | 0/0/0/0 |  |  |  |  |
| SIM_vtxsmear_readDB | 2024 | true |  | true |  |  |  |  |
| n_hlt_branches | 2024 | 716 |  | 716 |  | 0 |  |  |

## era_fingerprint.csv

| quantity | era | v2 | σ | miniaod | σ | miniaod − v2 | n σ | note |
|---|---|---|---|---|---|---|---|---|
| sqrt_s_frac_below_tail_cut | 2022 | 0.025 | 0.000349106 | 0.02535 | 0.000351478 | 0.00035 | +0.7 |  |
| frac_events_pass_2018_req | 2022 | 0.5736 | 0.00110585 | 0.5762 | 0.00110497 | 0.0026 | +1.7 |  |
| sqrt_s_frac_below_tail_cut_after_2018_req | 2022 | 9e-05 | 2.8008e-05 | 8e-05 | 2.63467e-05 | -1e-05 | -0.3 |  |
| lhe_frac_with_outgoing_parton_tail | 2022 | 0.0 | 0 | 0.0 | 0 | 0 |  | 0 in both: not counted |
| lhe_frac_with_outgoing_parton_core | 2022 | 0.0 | 0 | 0.0 | 0 | 0 |  | 0 in both: not counted |
| pileup_nTrueInt_mean | 2022 | 37.45 | 0.021019 | 37.47 | 0.0210414 | 0.02 | +0.7 |  |
| pileup_nTrueInt_std | 2022 | 9.4 | 0.0148627 | 9.41 | 0.0148785 | 0.01 | +0.5 |  |
| genvtx_z_mean_cm | 2022 | 1.2948 | 0.00848275 | 1.3015 | 0.00847693 | 0.0067 | +0.6 |  |
| genvtx_z_std_cm | 2022 | 3.7936 | 0.00599821 | 3.791 | 0.0059941 | -0.0026 | -0.3 |  |
| pv_z_std_cm | 2022 | 3.736 | 0.00590713 | 3.724 | 0.00588816 | -0.012 | -1.4 |  |
| vtx_pull_x | 2022 | 0.23 | 1 | 0.26 | 1 | 0.03 | +0.0 | pull against VtxSmeared |
| vtx_pull_y | 2022 | -0.31 | 1 | -0.35 | 1 | -0.04 | -0.0 | pull against VtxSmeared |
| vtx_pull_z0 | 2022 | -0.4 | 1 | 0.39 | 1 | 0.79 | +0.6 | repeats the GenVtx z mean or width: not counted |
| vtx_pull_sigmaz | 2022 | -1.07 | 1 | -1.5 | 1 | -0.43 | -0.3 | repeats the GenVtx z mean or width: not counted |
| genvtx_x_mean_cm | 2022 | 0.10063 |  | 0.10063 |  | 0 |  | stored precision |
| genvtx_y_mean_cm | 2022 | -0.015 |  | -0.015 |  | 0 |  | stored precision |
| sqrt_s_median_GeV | 2022 | 13597.23 |  | 13597.2 |  | -0.03 |  | stored precision |
| sqrt_s_lhe_median_GeV | 2022 | 13599.76 |  | 13599.76 |  | 0 |  | stored precision |
| m35_over_lhe_sqrt_shat_median_tail | 2022 | 1.01273 |  | 1.01285 |  | 0.00012 |  | stored precision |
| m35_over_lhe_sqrt_shat_median_core | 2022 | 1.00027 |  | 1.00027 |  | 0 |  | stored precision |
| sqrt_s_frac_below_tail_cut | 2022EE | 0.02473 | 0.000347264 | 0.02453 | 0.000345892 | -0.0002 | -0.4 |  |
| frac_events_pass_2018_req | 2022EE | 0.575 | 0.00110538 | 0.5763 | 0.00110494 | 0.0013 | +0.8 |  |
| sqrt_s_frac_below_tail_cut_after_2018_req | 2022EE | 8e-05 | 2.63742e-05 | 9e-05 | 2.79423e-05 | 1e-05 | +0.3 |  |
| lhe_frac_with_outgoing_parton_tail | 2022EE | 0.0 | 0 | 0.0 | 0 | 0 |  | 0 in both: not counted |
| lhe_frac_with_outgoing_parton_core | 2022EE | 0.0 | 0 | 0.0 | 0 | 0 |  | 0 in both: not counted |
| pileup_nTrueInt_mean | 2022EE | 37.43 | 0.0210638 | 37.45 | 0.021019 | 0.02 | +0.7 |  |
| pileup_nTrueInt_std | 2022EE | 9.42 | 0.0148943 | 9.4 | 0.0148627 | -0.02 | -1.0 |  |
| genvtx_z_mean_cm | 2022EE | 1.3007 | 0.0084946 | 1.301 | 0.00848208 | 0.0003 | +0.0 |  |
| genvtx_z_std_cm | 2022EE | 3.7989 | 0.00600659 | 3.7933 | 0.00599773 | -0.0056 | -0.7 |  |
| pv_z_std_cm | 2022EE | 3.734 | 0.00590397 | 3.731 | 0.00589923 | -0.003 | -0.4 |  |
| vtx_pull_x | 2022EE | -1.3 | 1 | -1.38 | 1 | -0.08 | -0.1 | pull against VtxSmeared |
| vtx_pull_y | 2022EE | -1.1 | 1 | -0.41 | 1 | 0.69 | +0.5 | pull against VtxSmeared |
| vtx_pull_z0 | 2022EE | 0.3 | 1 | 0.34 | 1 | 0.04 | +0.0 | repeats the GenVtx z mean or width: not counted |
| vtx_pull_sigmaz | 2022EE | -0.18 | 1 | -1.12 | 1 | -0.94 | -0.7 | repeats the GenVtx z mean or width: not counted |
| genvtx_x_mean_cm | 2022EE | 0.10063 |  | 0.10063 |  | 0 |  | stored precision |
| genvtx_y_mean_cm | 2022EE | -0.015 |  | -0.015 |  | 0 |  | stored precision |
| sqrt_s_median_GeV | 2022EE | 13597.22 |  | 13597.19 |  | -0.03 |  | stored precision |
| sqrt_s_lhe_median_GeV | 2022EE | 13599.76 |  | 13599.76 |  | 0 |  | stored precision |
| m35_over_lhe_sqrt_shat_median_tail | 2022EE | 1.01262 |  | 1.01262 |  | 0 |  | stored precision |
| m35_over_lhe_sqrt_shat_median_core | 2022EE | 1.00027 |  | 1.00027 |  | 0 |  | stored precision |
| sqrt_s_frac_below_tail_cut | 2023 | 0.02499 | 0.000349038 | 0.02521 | 0.000350531 | 0.00022 | +0.4 |  |
| frac_events_pass_2018_req | 2023 | 0.5764 | 0.00110491 | 0.5755 | 0.00110521 | -0.0009 | -0.6 |  |
| sqrt_s_frac_below_tail_cut_after_2018_req | 2023 | 0.00011 | 3.08884e-05 | 6e-05 | 2.2831e-05 | -5e-05 | -1.3 |  |
| lhe_frac_with_outgoing_parton_tail | 2023 | 0.0 | 0 | 0.0 | 0 | 0 |  | 0 in both: not counted |
| lhe_frac_with_outgoing_parton_core | 2023 | 0.0 | 0 | 0.0 | 0 | 0 |  | 0 in both: not counted |
| pileup_nTrueInt_mean | 2023 | 50.9 | 0.0254912 | 50.9 | 0.0255583 | 0 | +0.0 |  |
| pileup_nTrueInt_std | 2023 | 11.4 | 0.018025 | 11.43 | 0.0180724 | 0.03 | +1.2 |  |
| genvtx_z_mean_cm | 2023 | -0.0932 | 0.00806639 | -0.0753 | 0.00805946 | 0.0179 | +1.6 |  |
| genvtx_z_std_cm | 2023 | 3.6074 | 0.0057038 | 3.6043 | 0.0056989 | -0.0031 | -0.4 |  |
| pv_z_std_cm | 2023 | 3.526 | 0.0055751 | 3.533 | 0.00558616 | 0.007 | +0.9 |  |
| vtx_pull_x | 2023 | -2.16 | 1 | -0.21 | 1 | 1.95 | +1.4 | pull against VtxSmeared |
| vtx_pull_y | 2023 | -0.97 | 1 | -3.34 | 1 | -2.37 | -1.7 | pull against VtxSmeared |
| vtx_pull_z0 | 2023 | -2.25 | 1 | -0.04 | 1 | 2.21 | +1.6 | repeats the GenVtx z mean or width: not counted |
| vtx_pull_sigmaz | 2023 | 1.3 | 1 | 0.75 | 1 | -0.55 | -0.4 | repeats the GenVtx z mean or width: not counted |
| genvtx_x_mean_cm | 2023 | 0.04585 |  | 0.04585 |  | 0 |  | stored precision |
| genvtx_y_mean_cm | 2023 | -0.01697 |  | -0.01697 |  | 0 |  | stored precision |
| sqrt_s_median_GeV | 2023 | 13597.22 |  | 13597.23 |  | 0.01 |  | stored precision |
| sqrt_s_lhe_median_GeV | 2023 | 13599.76 |  | 13599.76 |  | 0 |  | stored precision |
| m35_over_lhe_sqrt_shat_median_tail | 2023 | 1.01279 |  | 1.01268 |  | -0.00011 |  | stored precision |
| m35_over_lhe_sqrt_shat_median_core | 2023 | 1.00027 |  | 1.00027 |  | 0 |  | stored precision |
| sqrt_s_frac_below_tail_cut | 2023BPix | 0.02493 | 0.000348629 | 0.02503 | 0.00034931 | 0.0001 | +0.2 |  |
| frac_events_pass_2018_req | 2023BPix | 0.5759 | 0.00110508 | 0.5753 | 0.00110528 | -0.0006 | -0.4 |  |
| sqrt_s_frac_below_tail_cut_after_2018_req | 2023BPix | 6e-05 | 2.28231e-05 | 3e-05 | 1.6147e-05 | -3e-05 | -1.1 |  |
| lhe_frac_with_outgoing_parton_tail | 2023BPix | 0.0 | 0 | 0.0 | 0 | 0 |  | 0 in both: not counted |
| lhe_frac_with_outgoing_parton_core | 2023BPix | 0.0 | 0 | 0.0 | 0 | 0 |  | 0 in both: not counted |
| pileup_nTrueInt_mean | 2023BPix | 51.39 | 0.0272129 | 51.34 | 0.0272577 | -0.05 | -1.3 |  |
| pileup_nTrueInt_std | 2023BPix | 12.17 | 0.0192425 | 12.19 | 0.0192741 | 0.02 | +0.7 |  |
| genvtx_z_mean_cm | 2023BPix | -0.0759 | 0.00806103 | -0.068 | 0.00804984 | 0.0079 | +0.7 |  |
| genvtx_z_std_cm | 2023BPix | 3.605 | 0.00570001 | 3.6 | 0.0056921 | -0.005 | -0.6 |  |
| pv_z_std_cm | 2023BPix | 3.525 | 0.00557351 | 3.528 | 0.00557826 | 0.003 | +0.4 |  |
| vtx_pull_x | 2023BPix | -2.29 | 1 | 1.3 | 1 | 3.59 | +2.5 | pull against VtxSmeared |
| vtx_pull_y | 2023BPix | 1.0 | 1 | 1.24 | 1 | 0.24 | +0.2 | pull against VtxSmeared |
| vtx_pull_z0 | 2023BPix | -0.11 | 1 | 0.87 | 1 | 0.98 | +0.7 | repeats the GenVtx z mean or width: not counted |
| vtx_pull_sigmaz | 2023BPix | 0.87 | 1 | -0.0 | 1 | -0.87 | -0.6 | repeats the GenVtx z mean or width: not counted |
| genvtx_x_mean_cm | 2023BPix | 0.04585 |  | 0.04586 |  | 1e-05 |  | stored precision |
| genvtx_y_mean_cm | 2023BPix | -0.01696 |  | -0.01696 |  | 0 |  | stored precision |
| sqrt_s_median_GeV | 2023BPix | 13597.18 |  | 13597.21 |  | 0.03 |  | stored precision |
| sqrt_s_lhe_median_GeV | 2023BPix | 13599.76 |  | 13599.76 |  | 0 |  | stored precision |
| m35_over_lhe_sqrt_shat_median_tail | 2023BPix | 1.01291 |  | 1.01282 |  | -9e-05 |  | stored precision |
| m35_over_lhe_sqrt_shat_median_core | 2023BPix | 1.00027 |  | 1.00027 |  | 0 |  | stored precision |
| sqrt_s_frac_below_tail_cut | 2024 | 0.02508 | 0.00034965 | 0.025 | 0.000349106 | -8e-05 | -0.2 |  |
| frac_events_pass_2018_req | 2024 | 0.5738 | 0.00110579 | 0.5775 | 0.00110452 | 0.0037 | +2.4 |  |
| sqrt_s_frac_below_tail_cut_after_2018_req | 2024 | 8e-05 | 2.64017e-05 | 3e-05 | 1.61162e-05 | -5e-05 | -1.6 |  |
| lhe_frac_with_outgoing_parton_tail | 2024 | 0.0 | 0 | 0.0 | 0 | 0 |  | 0 in both: not counted |
| lhe_frac_with_outgoing_parton_core | 2024 | 0.0 | 0 | 0.0 | 0 | 0 |  | 0 in both: not counted |
| pileup_nTrueInt_mean | 2024 | 45.42 | 0.0213321 | 45.44 | 0.0212874 | 0.02 | +0.7 |  |
| pileup_nTrueInt_std | 2024 | 9.54 | 0.0150841 | 9.52 | 0.0150524 | -0.02 | -0.9 |  |
| genvtx_z_mean_cm | 2024 | 0.4131 | 0.00802189 | 0.4117 | 0.00806863 | -0.0014 | -0.1 |  |
| genvtx_z_std_cm | 2024 | 3.5875 | 0.00567234 | 3.6084 | 0.00570538 | 0.0209 | +2.6 |  |
| pv_z_std_cm | 2024 | 3.524 | 0.00557193 | 3.532 | 0.00558458 | 0.008 | +1.0 |  |
| vtx_pull_x | 2024 | 13622.06 |  | 13610.93 |  | -11.13 |  | not applicable (readDB): not counted |
| vtx_pull_y | 2024 | -7946.83 |  | -7945.96 |  | 0.87 |  | not applicable (readDB): not counted |
| vtx_pull_z0 | 2024 | 51.5 |  | 51.03 |  | -0.47 |  | not applicable (readDB): not counted |
| vtx_pull_sigmaz | 2024 | 632.46 |  | 632.46 |  | 0 |  | not applicable (readDB): not counted |
| genvtx_x_mean_cm | 2024 | 0.02847 |  | 0.02847 |  | 0 |  | stored precision |
| genvtx_y_mean_cm | 2024 | -0.01657 |  | -0.01657 |  | 0 |  | stored precision |
| sqrt_s_median_GeV | 2024 | 13597.23 |  | 13597.21 |  | -0.02 |  | stored precision |
| sqrt_s_lhe_median_GeV | 2024 | 13599.76 |  | 13599.76 |  | 0 |  | stored precision |
| m35_over_lhe_sqrt_shat_median_tail | 2024 | 1.01258 |  | 1.01277 |  | 0.00019 |  | stored precision |
| m35_over_lhe_sqrt_shat_median_core | 2024 | 1.00027 |  | 1.00027 |  | 0 |  | stored precision |

## regions (v2 bins)

| quantity | era | v2 | σ | miniaod | σ | miniaod − v2 | n σ | note |
|---|---|---|---|---|---|---|---|---|
| eedp_per-dark-photon.flagged_avg | 2022 | 0.9707 | 0.00870885 | 0.9669 | 0.00940265 | -0.0038 | -0.3 |  |
| eedp_per-dark-photon.flagged_avg | 2022EE | 0.1462 | 0.0180531 | 0.172 | 0.0195663 | 0.0258 | +1.0 | v2's value selected on its own fluctuations: not counted |
| eedp_per-dark-photon.flagged_avg | 2024 | 0.9434 | 0.0119969 | 0.9571 | 0.0101826 | 0.0137 | +0.9 |  |
| eedp_per-dark-photon.rectangle_avg | 2022 | 0.9493 | 0.00917292 | 0.9625 | 0.00802827 | 0.0132 | +1.1 |  |
| eedp_per-dark-photon.rectangle_avg | 2022EE | 0.3506 | 0.0194961 | 0.3358 | 0.0201743 | -0.0148 | -0.5 | v2's value selected on its own fluctuations: not counted |
| eedp_per-dark-photon.rectangle_avg | 2024 | 0.9335 | 0.0105665 | 0.9561 | 0.00826126 | 0.0226 | +1.7 |  |
| eedp_per-dark-photon.outside_rectangle_avg | 2022 | 0.9485 | 0.00161891 | 0.953 | 0.00155277 | 0.0045 | +2.0 |  |
| eedp_per-dark-photon.outside_rectangle_avg | 2022EE | 0.9487 | 0.00160593 | 0.9517 | 0.00156525 | 0.003 | +1.3 |  |
| eedp_per-dark-photon.outside_rectangle_avg | 2024 | 0.9512 | 0.00157899 | 0.9521 | 0.00156162 | 0.0009 | +0.4 |  |
| ee_exclusive.flagged_avg | 2022 | 0.625 | 0.0176541 | 0.6325 | 0.0172518 | 0.0075 | +0.3 |  |
| ee_exclusive.flagged_avg | 2022EE | 0.0407 | 0.00704348 | 0.0469 | 0.00762913 | 0.0062 | +0.6 | v2's value selected on its own fluctuations: not counted |
| ee_exclusive.flagged_avg | 2024 | 0.5977 | 0.0174133 | 0.6069 | 0.0171726 | 0.0092 | +0.4 |  |
| ee_exclusive.rectangle_avg | 2022 | 0.6075 | 0.0143744 | 0.6324 | 0.0142989 | 0.0249 | +1.2 |  |
| ee_exclusive.rectangle_avg | 2022EE | 0.1696 | 0.0110377 | 0.1769 | 0.0112916 | 0.0073 | +0.5 | v2's value selected on its own fluctuations: not counted |
| ee_exclusive.rectangle_avg | 2024 | 0.5995 | 0.0143192 | 0.6108 | 0.0138684 | 0.0113 | +0.6 |  |
| ee_exclusive.outside_rectangle_avg | 2022 | 0.591 | 0.00249116 | 0.5904 | 0.00249204 | -0.0006 | -0.2 |  |
| ee_exclusive.outside_rectangle_avg | 2022EE | 0.5877 | 0.00247869 | 0.5906 | 0.00248767 | 0.0029 | +0.8 |  |
| ee_exclusive.outside_rectangle_avg | 2024 | 0.589 | 0.00249616 | 0.5886 | 0.00249175 | -0.0004 | -0.1 |  |
| ee_non-exclusive.flagged_avg | 2022 | 0.9535 | 0.00655461 | 0.9485 | 0.00682718 | -0.005 | -0.5 |  |
| ee_non-exclusive.flagged_avg | 2022EE | 0.1963 | 0.0123225 | 0.2185 | 0.0127102 | 0.0222 | +1.3 | v2's value selected on its own fluctuations: not counted |
| ee_non-exclusive.flagged_avg | 2024 | 0.9313 | 0.00781344 | 0.9385 | 0.0071723 | 0.0072 | +0.7 |  |
| ee_non-exclusive.rectangle_avg | 2022 | 0.9501 | 0.00527783 | 0.9586 | 0.00487923 | 0.0085 | +1.2 |  |
| ee_non-exclusive.rectangle_avg | 2022EE | 0.4606 | 0.0121356 | 0.4504 | 0.0123158 | -0.0102 | -0.6 | v2's value selected on its own fluctuations: not counted |
| ee_non-exclusive.rectangle_avg | 2024 | 0.9413 | 0.00581154 | 0.9465 | 0.00539619 | 0.0052 | +0.7 |  |
| ee_non-exclusive.outside_rectangle_avg | 2022 | 0.9392 | 0.00121942 | 0.9428 | 0.00118491 | 0.0036 | +2.1 |  |
| ee_non-exclusive.outside_rectangle_avg | 2022EE | 0.9415 | 0.00118979 | 0.9444 | 0.00116662 | 0.0029 | +1.7 |  |
| ee_non-exclusive.outside_rectangle_avg | 2024 | 0.9425 | 0.00118818 | 0.943 | 0.00118161 | 0.0005 | +0.3 |  |
| bp_exclusive.flagged_avg | 2023 | 11.4082 | 0.0292171 | 11.353 | 0.0299865 | -0.0552 | -1.3 |  |
| bp_exclusive.flagged_avg | 2023BPix | 9.9006 | 0.0320861 | 9.9328 | 0.0310951 | 0.0322 | +0.7 | v2's value selected on its own fluctuations: not counted |
| bp_exclusive.flagged_avg | 2024 | 9.9582 | 0.0334214 | 9.9956 | 0.0319588 | 0.0374 | +0.8 |  |
| bp_exclusive.rectangle_avg | 2023 | 11.5099 | 0.0295157 | 11.4238 | 0.030005 | -0.0861 | -2.0 |  |
| bp_exclusive.rectangle_avg | 2023BPix | 10.0215 | 0.0333356 | 10.0341 | 0.0320457 | 0.0126 | +0.3 | v2's value selected on its own fluctuations: not counted |
| bp_exclusive.rectangle_avg | 2024 | 10.0718 | 0.0343248 | 10.0951 | 0.0325954 | 0.0233 | +0.5 |  |
| bp_exclusive.outside_rectangle_avg | 2023 | 12.2866 | 0.00529018 | 12.2826 | 0.00530442 | -0.004 | -0.5 |  |
| bp_exclusive.outside_rectangle_avg | 2023BPix | 12.2674 | 0.00530191 | 12.2743 | 0.00526901 | 0.0069 | +0.9 |  |
| bp_exclusive.outside_rectangle_avg | 2024 | 12.2611 | 0.00522981 | 12.2489 | 0.0052439 | -0.0122 | -1.6 |  |
| bp_exclusive.pf_eff_flagged | 2023 | 0.9505 | 0.00404891 | 0.9416 | 0.0045813 | -0.0089 | -1.5 |  |
| bp_exclusive.pf_eff_flagged | 2023BPix | 0.8871 | 0.00620292 | 0.8896 | 0.00606267 | 0.0025 | +0.3 | selected bins: not counted |
| bp_exclusive.pf_eff_flagged | 2024 | 0.8976 | 0.00602742 | 0.8901 | 0.00593727 | -0.0075 | -0.9 |  |
| bp_exclusive.pf_eff_rectangle | 2023 | 0.951 | 0.00391453 | 0.9425 | 0.00444085 | -0.0085 | -1.4 |  |
| bp_exclusive.pf_eff_rectangle | 2023BPix | 0.8884 | 0.00603299 | 0.8911 | 0.00589548 | 0.0027 | +0.3 | selected bins: not counted |
| bp_exclusive.pf_eff_rectangle | 2024 | 0.8983 | 0.00586706 | 0.8913 | 0.00576511 | -0.007 | -0.9 |  |
| bp_non-exclusive.flagged_avg | 2023 | 11.3831 | 0.028854 | 11.339 | 0.0296054 | -0.0441 | -1.1 |  |
| bp_non-exclusive.flagged_avg | 2023BPix | 9.8833 | 0.0311596 | 9.9035 | 0.0303581 | 0.0202 | +0.5 | v2's value selected on its own fluctuations: not counted |
| bp_non-exclusive.flagged_avg | 2024 | 9.9336 | 0.0325659 | 9.9835 | 0.0312135 | 0.0499 | +1.1 |  |
| bp_non-exclusive.rectangle_avg | 2023 | 11.4836 | 0.0291543 | 11.4118 | 0.0296303 | -0.0718 | -1.7 |  |
| bp_non-exclusive.rectangle_avg | 2023BPix | 9.998 | 0.0323968 | 10.0027 | 0.0313007 | 0.0047 | +0.1 | v2's value selected on its own fluctuations: not counted |
| bp_non-exclusive.rectangle_avg | 2024 | 10.0434 | 0.0334452 | 10.0845 | 0.0318412 | 0.0411 | +0.9 |  |
| bp_non-exclusive.outside_rectangle_avg | 2023 | 12.2683 | 0.00523994 | 12.2656 | 0.00525331 | -0.0027 | -0.4 |  |
| bp_non-exclusive.outside_rectangle_avg | 2023BPix | 12.2468 | 0.00524947 | 12.2561 | 0.00521635 | 0.0093 | +1.3 |  |
| bp_non-exclusive.outside_rectangle_avg | 2024 | 12.243 | 0.00518123 | 12.2297 | 0.00519576 | -0.0133 | -1.8 |  |
| bp_non-exclusive.pf_eff_flagged | 2023 | 0.9735 | 0.00299813 | 0.966 | 0.0035406 | -0.0075 | -1.6 |  |
| bp_non-exclusive.pf_eff_flagged | 2023BPix | 0.9381 | 0.00472316 | 0.9345 | 0.00478621 | -0.0036 | -0.5 | selected bins: not counted |
| bp_non-exclusive.pf_eff_flagged | 2024 | 0.9455 | 0.00451304 | 0.9351 | 0.00467649 | -0.0104 | -1.6 |  |
| bp_non-exclusive.pf_eff_rectangle | 2023 | 0.9734 | 0.00291795 | 0.9665 | 0.00343253 | -0.0069 | -1.5 |  |
| bp_non-exclusive.pf_eff_rectangle | 2023BPix | 0.938 | 0.00462055 | 0.9352 | 0.00465889 | -0.0028 | -0.4 | selected bins: not counted |
| bp_non-exclusive.pf_eff_rectangle | 2024 | 0.9461 | 0.00438341 | 0.9355 | 0.0045497 | -0.0106 | -1.7 |  |

## 2024 tracker regions

| quantity | era | v2 | σ | miniaod | σ | miniaod − v2 | n σ | note |
|---|---|---|---|---|---|---|---|---|
| bp_fixed_2024_A.mean_layers | 2023 | 13.4805 | 0.0318 | 13.5852 | 0.0315 | 0.1047 | +2.3 |  |
| bp_fixed_2024_A.pf_eff | 2023 | 0.9549 | 0.0036 | 0.9547 | 0.0036 | -0.0002 | -0.0 |  |
| bp_fixed_2024_A.mean_layers | 2023BPix | 13.5526 | 0.0298 | 13.4743 | 0.0313 | -0.0783 | -1.8 |  |
| bp_fixed_2024_A.pf_eff | 2023BPix | 0.9528 | 0.0037 | 0.9529 | 0.0037 | 0.0001 | +0.0 |  |
| bp_fixed_2024_A.mean_layers | 2024 | 13.0461 | 0.0322 | 12.949 | 0.0309 | -0.0971 | -2.2 | region chosen on v2's 2024 maps: not counted |
| bp_fixed_2024_A.pf_eff | 2024 | 0.9146 | 0.0048 | 0.9139 | 0.0048 | -0.0007 | -0.1 | region chosen on v2's 2024 maps: not counted |
| bp_fixed_2024_B.mean_layers | 2023 | 13.8176 | 0.0496 | 13.8191 | 0.0538 | 0.0015 | +0.0 |  |
| bp_fixed_2024_B.pf_eff | 2023 | 0.9473 | 0.0056 | 0.9412 | 0.0058 | -0.0061 | -0.8 |  |
| bp_fixed_2024_B.mean_layers | 2023BPix | 13.9734 | 0.0505 | 13.9185 | 0.0501 | -0.0549 | -0.8 |  |
| bp_fixed_2024_B.pf_eff | 2023BPix | 0.9566 | 0.0053 | 0.9532 | 0.0052 | -0.0034 | -0.5 |  |
| bp_fixed_2024_B.mean_layers | 2024 | 13.3512 | 0.0523 | 13.3376 | 0.0536 | -0.0136 | -0.2 | region chosen on v2's 2024 maps: not counted |
| bp_fixed_2024_B.pf_eff | 2024 | 0.9478 | 0.0055 | 0.9523 | 0.0055 | 0.0045 | +0.6 | region chosen on v2's 2024 maps: not counted |

## gen_comparison_summary.json

| quantity | era | v2 | σ | miniaod | σ | miniaod − v2 | n σ | note |
|---|---|---|---|---|---|---|---|---|
| pass_fraction.2022 | 2022 | 0.58292 | 0.00450115 | 0.58417 | 0.00449922 | 0.00125 | +0.2 |  |
| lep_pt.2022_raw.mean | 2022 | 40.3633 | 0.13525 | 40.4848 | 0.13531 | 0.12148 | +0.6 |  |
| lep_pt.2022_filter.mean | 2022 | 43.8696 | 0.16919 | 44.0578 | 0.16851 | 0.18821 | +0.8 |  |
| lep_pt.2018_raw.mean | 2018 | 43.9077 |  | 43.9077 |  | 0 |  | same files |
| lep_pt.2018_filter.mean | 2018 | 43.9119 |  | 43.9119 |  | 0 |  | same files |
| lep_abseta.2022_raw.mean | 2022 | 1.28377 | 0.00441 | 1.26288 | 0.00438 | -0.02089 | -3.4 |  |
| lep_abseta.2022_filter.mean | 2022 | 0.96108 | 0.00381 | 0.95115 | 0.00377 | -0.00993 | -1.9 |  |
| lep_abseta.2018_raw.mean | 2018 | 0.95439 |  | 0.95439 |  | 0 |  | same files |
| lep_abseta.2018_filter.mean | 2018 | 0.95427 |  | 0.95427 |  | 0 |  | same files |
| dp_dR.2022_raw.mean | 2022 | 0.05168 | 0.00036 | 0.05183 | 0.00036 | 0.00015 | +0.3 |  |
| dp_dR.2022_filter.mean | 2022 | 0.03701 | 0.00012 | 0.03676 | 0.00011 | -0.00025 | -1.5 |  |
| dp_dR.2018_raw.mean | 2018 | 0.03695 |  | 0.03695 |  | 0 |  | same files |
| dp_dR.2018_filter.mean | 2018 | 0.03694 |  | 0.03694 |  | 0 |  | same files |
| dp_pt.2022_raw.mean | 2022 | 80.7217 | 0.17377 | 80.9647 | 0.17149 | 0.24309 | +1.0 |  |
| dp_pt.2022_filter.mean | 2022 | 87.735 | 0.19094 | 88.1113 | 0.18228 | 0.37633 | +1.4 |  |
| dp_pt.2018_raw.mean | 2018 | 87.8118 |  | 87.8118 |  | 0 |  | same files |
| dp_pt.2018_filter.mean | 2018 | 87.8202 |  | 87.8202 |  | 0 |  | same files |
| dp_mass.2022_raw.mean | 2022 | 1.20055 | 0.00014 | 1.20078 | 0.00014 | 0.00023 | +1.2 |  |
| dp_mass.2022_filter.mean | 2022 | 1.20051 | 0.00018 | 1.2007 | 0.00018 | 0.00019 | +0.7 |  |
| dp_mass.2018_raw.mean | 2018 | 1.20076 |  | 1.20076 |  | 0 |  | same files |
| dp_mass.2018_filter.mean | 2018 | 1.20076 |  | 1.20076 |  | 0 |  | same files |
| dp_proper_mm.2022_raw.mean | 2022 | 4.82851 | 0.03124 | 4.75461 | 0.03061 | -0.0739 | -1.7 |  |
| dp_proper_mm.2022_filter.mean | 2022 | 4.81964 | 0.04092 | 4.78694 | 0.04027 | -0.0327 | -0.6 |  |
| dp_proper_mm.2018_raw.mean | 2018 | 4.80207 |  | 4.80207 |  | 0 |  | same files |
| dp_proper_mm.2018_filter.mean | 2018 | 4.80229 |  | 4.80229 |  | 0 |  | same files |

## LJ efficiency (geom)

| quantity | era | v2 | σ | miniaod | σ | miniaod − v2 | n σ | note |
|---|---|---|---|---|---|---|---|---|
| 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2022 | -0.0206044 | 0.0073404 | -0.0381929 | 0.00748028 | -0.017588 | -1.7 |  |
| 4Mu_incl_acc: chi2 of per-point Run 3 differences | 2022 |  |  | 11.1 |  |  |  | 12 dof |
| 2Mu2E_incl_acc mean Run 3 - 2018 over 12 points (%) | 2022 | 0.158854 | 0.0253164 | 0.167099 | 0.0252917 | 0.008244 | +0.2 |  |
| 2Mu2E_incl_acc: chi2 of per-point Run 3 differences | 2022 |  |  | 13.5 |  |  |  | 12 dof |
| 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2022EE | -0.0324487 | 0.00744228 | -0.041012 | 0.00751392 | -0.008563 | -0.8 |  |
| 4Mu_incl_acc: chi2 of per-point Run 3 differences | 2022EE |  |  | 11.8 |  |  |  | 12 dof |
| 2Mu2E_incl_acc mean Run 3 - 2018 over 12 points (%) | 2022EE | -0.374062 | 0.0263235 | -0.333025 | 0.026272 | 0.041037 | +1.1 |  |
| 2Mu2E_incl_acc: chi2 of per-point Run 3 differences | 2022EE |  |  | 9 |  |  |  | 12 dof |
| 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2023 | 0.0321095 | 0.00696556 | 0.0129887 | 0.0071026 | -0.019121 | -1.9 |  |
| 4Mu_incl_acc: chi2 of per-point Run 3 differences | 2023 |  |  | 12.9 |  |  |  | 12 dof |
| 2Mu2E_incl_acc mean Run 3 - 2018 over 12 points (%) | 2023 | -0.140993 | 0.0259207 | -0.164423 | 0.0259739 | -0.02343 | -0.6 |  |
| 2Mu2E_incl_acc: chi2 of per-point Run 3 differences | 2023 |  |  | 12.7 |  |  |  | 12 dof |
| 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2023BPix | 0.0162026 | 0.0071009 | 0.0204748 | 0.0070553 | 0.004272 | +0.4 |  |
| 4Mu_incl_acc: chi2 of per-point Run 3 differences | 2023BPix |  |  | 9.6 |  |  |  | 12 dof |
| 2Mu2E_incl_acc mean Run 3 - 2018 over 12 points (%) | 2023BPix | -0.154588 | 0.0259287 | -0.181575 | 0.0259951 | -0.026986 | -0.7 |  |
| 2Mu2E_incl_acc: chi2 of per-point Run 3 differences | 2023BPix |  |  | 8.6 |  |  |  | 12 dof |
| 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2024 | -0.0278292 | 0.00740446 | -0.02983 | 0.00741414 | -0.002001 | -0.2 |  |
| 4Mu_incl_acc: chi2 of per-point Run 3 differences | 2024 |  |  | 4 |  |  |  | 12 dof |
| 2Mu2E_incl_acc mean Run 3 - 2018 over 12 points (%) | 2024 | -0.0113108 | 0.025649 | 0.00515991 | 0.0256052 | 0.016471 | +0.5 |  |
| 2Mu2E_incl_acc: chi2 of per-point Run 3 differences | 2024 |  |  | 12.7 |  |  |  | 12 dof |

## LJ efficiency (real)

| quantity | era | v2 | σ | miniaod | σ | miniaod − v2 | n σ | note |
|---|---|---|---|---|---|---|---|---|
| 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2022 | 0.509946 | 0.0456897 | 0.617308 | 0.045617 | 0.107362 | +1.7 |  |
| 4Mu_incl_acc: chi2 of per-point Run 3 differences | 2022 |  |  | 12.2 |  |  |  | 12 dof |
| 4Mu_excl_acc mean Run 3 - 2018 over 12 points (%) | 2022 | 0.565383 | 0.0491086 | 0.642846 | 0.0490653 | 0.077462 | +1.1 |  |
| 4Mu_excl_acc: chi2 of per-point Run 3 differences | 2022 |  |  | 11.6 |  |  |  | 12 dof |
| 2Mu2E_incl_acc mean Run 3 - 2018 over 12 points (%) | 2022 | 5.07068 | 0.0480802 | 5.0646 | 0.0480575 | -0.006078 | -0.1 |  |
| 2Mu2E_incl_acc: chi2 of per-point Run 3 differences | 2022 |  |  | 11.3 |  |  |  | 12 dof |
| 2Mu2E_excl_acc mean Run 3 - 2018 over 12 points (%) | 2022 | 4.77573 | 0.0508538 | 4.67952 | 0.0508585 | -0.096205 | -1.3 |  |
| 2Mu2E_excl_acc: chi2 of per-point Run 3 differences | 2022 |  |  | 13.8 |  |  |  | 12 dof |
| 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2022EE | 0.652567 | 0.0456169 | 0.521909 | 0.0456842 | -0.130658 | -2.0 |  |
| 4Mu_incl_acc: chi2 of per-point Run 3 differences | 2022EE |  |  | 21.8 |  |  |  | 12 dof |
| 4Mu_excl_acc mean Run 3 - 2018 over 12 points (%) | 2022EE | 0.737826 | 0.0490473 | 0.612764 | 0.0490853 | -0.125062 | -1.8 |  |
| 4Mu_excl_acc: chi2 of per-point Run 3 differences | 2022EE |  |  | 23.9 |  |  |  | 12 dof |
| 2Mu2E_incl_acc mean Run 3 - 2018 over 12 points (%) | 2022EE | 4.71842 | 0.0482349 | 4.69551 | 0.0482688 | -0.022911 | -0.3 |  |
| 2Mu2E_incl_acc: chi2 of per-point Run 3 differences | 2022EE |  |  | 8.1 |  |  |  | 12 dof |
| 2Mu2E_excl_acc mean Run 3 - 2018 over 12 points (%) | 2022EE | 4.52496 | 0.0509206 | 4.44394 | 0.0509718 | -0.081016 | -1.1 |  |
| 2Mu2E_excl_acc: chi2 of per-point Run 3 differences | 2022EE |  |  | 11.1 |  |  |  | 12 dof |
| 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2023 | 1.59431 | 0.044959 | 1.4985 | 0.0450547 | -0.095808 | -1.5 |  |
| 4Mu_incl_acc: chi2 of per-point Run 3 differences | 2023 |  |  | 14.1 |  |  |  | 12 dof |
| 4Mu_excl_acc mean Run 3 - 2018 over 12 points (%) | 2023 | 1.11327 | 0.0488227 | 1.03018 | 0.0488919 | -0.083083 | -1.2 |  |
| 4Mu_excl_acc: chi2 of per-point Run 3 differences | 2023 |  |  | 12.3 |  |  |  | 12 dof |
| 2Mu2E_incl_acc mean Run 3 - 2018 over 12 points (%) | 2023 | 5.56833 | 0.047814 | 5.51142 | 0.0478746 | -0.056903 | -0.8 |  |
| 2Mu2E_incl_acc: chi2 of per-point Run 3 differences | 2023 |  |  | 15 |  |  |  | 12 dof |
| 2Mu2E_excl_acc mean Run 3 - 2018 over 12 points (%) | 2023 | 4.77845 | 0.0508472 | 4.72522 | 0.0508985 | -0.053227 | -0.7 |  |
| 2Mu2E_excl_acc: chi2 of per-point Run 3 differences | 2023 |  |  | 12.5 |  |  |  | 12 dof |
| 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2023BPix | 1.65339 | 0.0449355 | 1.63251 | 0.044951 | -0.020879 | -0.3 |  |
| 4Mu_incl_acc: chi2 of per-point Run 3 differences | 2023BPix |  |  | 9.8 |  |  |  | 12 dof |
| 4Mu_excl_acc mean Run 3 - 2018 over 12 points (%) | 2023BPix | 1.17305 | 0.0488257 | 1.15527 | 0.0488257 | -0.01778 | -0.3 |  |
| 4Mu_excl_acc: chi2 of per-point Run 3 differences | 2023BPix |  |  | 3.9 |  |  |  | 12 dof |
| 2Mu2E_incl_acc mean Run 3 - 2018 over 12 points (%) | 2023BPix | 5.51768 | 0.0478149 | 5.47367 | 0.0478444 | -0.044013 | -0.7 |  |
| 2Mu2E_incl_acc: chi2 of per-point Run 3 differences | 2023BPix |  |  | 9.4 |  |  |  | 12 dof |
| 2Mu2E_excl_acc mean Run 3 - 2018 over 12 points (%) | 2023BPix | 4.78494 | 0.0508227 | 4.72367 | 0.0508518 | -0.06127 | -0.9 |  |
| 2Mu2E_excl_acc: chi2 of per-point Run 3 differences | 2023BPix |  |  | 11.9 |  |  |  | 12 dof |
| 4Mu_incl_acc mean Run 3 - 2018 over 12 points (%) | 2024 | 0.720133 | 0.0455334 | 0.734734 | 0.0454837 | 0.014601 | +0.2 |  |
| 4Mu_incl_acc: chi2 of per-point Run 3 differences | 2024 |  |  | 20.1 |  |  |  | 12 dof |
| 4Mu_excl_acc mean Run 3 - 2018 over 12 points (%) | 2024 | 0.2965 | 0.0491787 | 0.300174 | 0.0491254 | 0.003674 | +0.1 |  |
| 4Mu_excl_acc: chi2 of per-point Run 3 differences | 2024 |  |  | 16.9 |  |  |  | 12 dof |
| 2Mu2E_incl_acc mean Run 3 - 2018 over 12 points (%) | 2024 | 5.16665 | 0.0480223 | 5.20367 | 0.0479691 | 0.037017 | +0.5 |  |
| 2Mu2E_incl_acc: chi2 of per-point Run 3 differences | 2024 |  |  | 10.8 |  |  |  | 12 dof |
| 2Mu2E_excl_acc mean Run 3 - 2018 over 12 points (%) | 2024 | 4.35938 | 0.0509788 | 4.41401 | 0.0509241 | 0.05464 | +0.8 |  |
| 2Mu2E_excl_acc: chi2 of per-point Run 3 differences | 2024 |  |  | 7.8 |  |  |  | 12 dof |
