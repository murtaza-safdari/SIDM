# MiniAOD-route production: sample identity and proper decay lengths

Written by `report_miniaod.py render` from `identity_miniaod.csv.gz` (one row per expected SIDM ntuple of the production's job list; generator branches read by `../v2_census/identity_files.py`). Criteria A1-A6 of the study README, section "Third production". Eras without rows: pending.

## Files (A1-A4)

| era | files expected | read without error | events read / NEV | files failing | A1 | A2 | A3 | A4 |
|---|---|---|---|---|---|---|---|---|
| 2022 | 3264 | 3264 | 2,592,000 / 2,592,000 | 0 | PASS | PASS | PASS | PASS |
| 2022EE | 3264 | 3264 | 2,592,000 / 2,592,000 | 0 | PASS | PASS | PASS | PASS |
| 2023 | 3264 | 3264 | 2,592,000 / 2,592,000 | 0 | PASS | PASS | PASS | PASS |
| 2023BPix | 3264 | 3264 | 2,592,000 / 2,592,000 | 0 | PASS | PASS | PASS | PASS |
| 2024 | 3264 | 3264 | 2,592,000 / 2,592,000 | 0 | PASS | PASS | PASS | PASS |

## Generator record (A2, A3)

Bound state: the first pdgId 35 of each event; dark photons: the pdgId 32 whose mother is the bound state. Masses are stored with 8 mantissa bits; offsets in storage steps of the name's value.

| era | files read | bound-state median - name (steps) | dark-photon median - name (steps) | events with 2 dark photons | events with the channel's daughters | non-lepton dark-photon daughters |
|---|---|---|---|---|---|---|
| 2022 | 3264 | +0 .. +0 | -0 .. +2 (max 0.78%) | 2592000 | 2592000 | 0 |
| 2022EE | 3264 | +0 .. +0 | -0 .. +2 (max 0.78%) | 2592000 | 2592000 | 0 |
| 2023 | 3264 | +0 .. +0 | -0 .. +2 (max 0.78%) | 2592000 | 2592000 | 0 |
| 2023BPix | 3264 | +0 .. +0 | -0 .. +2 (max 0.78%) | 2592000 | 2592000 | 0 |
| 2024 | 3264 | +0 .. +0 | -0 .. +2 (max 0.78%) | 2592000 | 2592000 | 0 |

## Proper decay length per sample (A5, A6)

Mean proper decay length of the dark photons over every chunk of a sample (definition of `../ctau_all_samples.py`); pull = (mean - name's value) / (s / sqrt(n)); against v2 (`../v2_census/results/ctau_v2.csv`, independent events): difference / combined error. Per era: |pull mean| <= 0.27, pull std in [0.81, 1.19], 120 samples; no |pull| >= 4. Full table: `ctau_miniaod.csv`.

| era | samples | pull mean | pull std | largest abs(pull) | ratio mean | A5 | samples in v2 | vs v2: pull mean | pull std | largest abs(pull) | A6 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2022 | 120 | -0.031 | 1.018 | 2.58 | 0.9999 | PASS | 120 | -0.116 | 0.985 | 2.78 | PASS |
| 2022EE | 120 | +0.027 | 0.975 | 3.52 | 1.0006 | PASS | 120 | -0.066 | 1.010 | 2.61 | PASS |
| 2023 | 120 | +0.078 | 1.045 | 2.58 | 1.0010 | PASS | 120 | +0.135 | 0.963 | 2.97 | PASS |
| 2023BPix | 120 | +0.125 | 0.891 | 2.19 | 1.0011 | PASS | 120 | +0.088 | 1.030 | 2.67 | PASS |
| 2024 | 120 | +0.082 | 0.970 | 2.77 | 1.0022 | PASS | 120 | -0.030 | 1.030 | 2.95 | PASS |

Largest |pull| over all eras: 3.52 against the names (PASS), 2.97 against v2 (PASS).

## Decay lengths: repeated seeds and shape (not criteria)

Files sharing their sum of decay lengths with another file, over all eras (two jobs with one seed would): 0 of 16320. An exponential has a standard deviation equal to its mean: z = (s / mean - 1) sqrt(n) per sample, of unit width for an exponential.

| era | samples | z mean | z std | largest abs(z) |
|---|---|---|---|---|
| 2022 | 120 | -0.15 | 1.01 | 3.40 |
| 2022EE | 120 | +0.02 | 0.98 | 2.30 |
| 2023 | 120 | +0.04 | 0.93 | 2.53 |
| 2023BPix | 120 | +0.03 | 1.03 | 2.44 |
| 2024 | 120 | +0.10 | 0.93 | 2.29 |

## Every file: content and era settings (B7)

From `census_miniaod.csv.gz` (`census_miniaod.py`, one row per expected ntuple). Per file: readable to the last basket, checksum, event counts and weights of the Runs tree, release and global tag of every process, HLT menu, comEnergy, beam-spot parameters, sqrt(s), segment count of the displaced standalone muons.

| era | files expected | read | baskets decompressed | DSA muons | branch lists | files failing | B7 |
|---|---|---|---|---|---|---|---|
| 2022 | 3264 | 3264 | 8,705,563 | 8,291,516 | 1 | 0 | PASS |
| 2022EE | 3264 | 3264 | 8,219,914 | 8,288,574 | 1 | 0 | PASS |
| 2023 | 3264 | 3264 | 8,545,563 | 9,014,042 | 1 | 0 | PASS |
| 2023BPix | 3264 | 3264 | 8,545,609 | 9,033,080 | 1 | 0 | PASS |
| 2024 | 3264 | 3264 | 8,658,309 | 8,833,525 | 1 | 0 | PASS |

| era | quantity | mean, all samples | v2 | n sigma | samples | pull std against the era mean | largest abs(pull) | result |
|---|---|---|---|---|---|---|---|---|
| 2022 | true interactions | 37.4609 | 37.45 | +0.5 | 120 | 0.881 | 2.73 | PASS |
| 2022 | generated vertex z (cm) | 1.2990 | 1.2948 | +0.5 | 120 | 0.949 | 2.74 | PASS |
| 2022EE | true interactions | 37.4498 | 37.43 | +0.9 | 120 | 1.098 | 3.03 | PASS |
| 2022EE | generated vertex z (cm) | 1.2982 | 1.3007 | -0.3 | 120 | 1.014 | 3.24 | PASS |
| 2023 | true interactions | 50.9090 | 50.9 | +0.3 | 120 | 0.968 | 2.86 | PASS |
| 2023 | generated vertex z (cm) | -0.0764 | -0.0932 | +2.0 | 120 | 1.006 | 3.08 | PASS |
| 2023BPix | true interactions | 51.3461 | 51.39 | -1.6 | 120 | 1.050 | 2.61 | PASS |
| 2023BPix | generated vertex z (cm) | -0.0739 | -0.0759 | +0.2 | 120 | 0.988 | 2.40 | PASS |
| 2024 | true interactions | 45.4262 | 45.42 | +0.3 | 120 | 0.975 | 2.77 | PASS |
| 2024 | generated vertex z (cm) | 0.4149 | 0.4131 | +0.2 | 120 | 1.087 | 3.16 | PASS |

Listed, not criteria:

| era | quantity | all samples | v2 | largest deviation of a sample |
|---|---|---|---|---|
| 2022 | generated vertex x (cm) | 0.10063 | 0.10063 | 0.00006 |
| 2022 | generated vertex y (cm) | -0.01499 | -0.015 | 0.00005 |
| 2022 | width of the true interactions | 9.406 | 9.4 | 2.3 (in units of width / sqrt(2n)) |
| 2022EE | generated vertex x (cm) | 0.10063 | 0.10063 | 0.00006 |
| 2022EE | generated vertex y (cm) | -0.01500 | -0.015 | 0.00006 |
| 2022EE | width of the true interactions | 9.400 | 9.42 | 2.3 (in units of width / sqrt(2n)) |
| 2023 | generated vertex x (cm) | 0.04585 | 0.04585 | 0.00006 |
| 2023 | generated vertex y (cm) | -0.01697 | -0.01697 | 0.00005 |
| 2023 | width of the true interactions | 11.422 | 11.4 | 2.2 (in units of width / sqrt(2n)) |
| 2023BPix | generated vertex x (cm) | 0.04585 | 0.04585 | 0.00005 |
| 2023BPix | generated vertex y (cm) | -0.01697 | -0.01696 | 0.00006 |
| 2023BPix | width of the true interactions | 12.181 | 12.17 | 3.4 (in units of width / sqrt(2n)) |
| 2024 | generated vertex x (cm) | 0.02847 | 0.02847 | 0.00005 |
| 2024 | generated vertex y (cm) | -0.01658 | -0.01657 | 0.00005 |
| 2024 | width of the true interactions | 9.536 | 9.54 | 2.5 (in units of width / sqrt(2n)) |

## Verdict

| era | A1 | A2 | A3 | A4 | A5 | A6 | B7 |
|---|---|---|---|---|---|---|---|
| 2022 | PASS | PASS | PASS | PASS | PASS | PASS | PASS |
| 2022EE | PASS | PASS | PASS | PASS | PASS | PASS | PASS |
| 2023 | PASS | PASS | PASS | PASS | PASS | PASS | PASS |
| 2023BPix | PASS | PASS | PASS | PASS | PASS | PASS | PASS |
| 2024 | PASS | PASS | PASS | PASS | PASS | PASS | PASS |
