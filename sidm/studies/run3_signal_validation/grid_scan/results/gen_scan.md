# Generator scan of the whole grid

Written by `gen_scan.py report` from `gen_scan.json.gz` (jobs: `gen_scan_job.py`, code commit 8ea72b92): the generator record of every file of the 120 points in both productions and five eras, 32,640 files, 12,960,000 events of v2 and 12,960,000 of this production. No table has a criterion: the scan was added after B8 and B9 were read, to follow the acceptance of the 2018 generator filter (the denominator of B8 and B9) through the grid. Every event holds one bound state, two dark photons with two daughters each and exactly four leptons that the filter counts.

Notation. *kin*: the four leptons pass the filter's pT and |η| cuts. *acc*: they also start inside its volume (ρ < 740 cm, |z| < 960 cm), which is the whole filter. Averages are over the 12 mass points of a channel and nominal decay length, with the eras pooled at each point. n σ: difference over its error.

## Decays inside the volume against the exponential law

For a dark photon of momentum p and mass m, P = 1 - exp(-s m / (p cτ)) is the probability to decay before the wall of the volume; s is its path from the production vertex to the wall and cτ the value in the sample's name. Compared on the events of each sample: the number of dark photons decaying inside with the sum of P (error sqrt(Σ P (1 - P))), the number of events passing the filter with the sum of kin × P1 × P2, and the mean proper decay length d m / p with cτ. The lepton cuts enter only through kin, which is taken from the same events.

| channel | decay length [cm] | v2: dark photons inside, observed - expected | n σ | events in acc, observed - expected | n σ | mean proper decay length / cτ - 1 [%] | this production: dark photons inside, observed - expected | n σ | events in acc, observed - expected | n σ | mean proper decay length / cτ - 1 [%] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4Mu | 0.4 | 240000 - 240000 = +0 | - | 93589 - 93589 = +0 | - | +0.39 ± 0.20 | 240000 - 240000 = +0 | - | 93283 - 93283 = +0 | - | +0.11 ± 0.20 |
| 4Mu | 4 | 240000 - 240000 = +0 | - | 93291 - 93291 = +0 | - | -0.25 ± 0.20 | 240000 - 240000 = +0 | - | 93264 - 93264 = +0 | - | +0.15 ± 0.20 |
| 4Mu | 40 | 11965455 - 11965617 = -162 | -1.0 | 4667002 - 4667007 = -5 | -0.1 | -0.00 ± 0.03 | 11965804 - 11965731 = +73 | +0.4 | 4668884 - 4668999 = -115 | -3.3 | -0.01 ± 0.03 |
| 4Mu | 200 | 222783 - 222794 = -11 | -0.1 | 85266 - 85218 = +48 | +0.6 | -0.01 ± 0.20 | 222652 - 222826 = -174 | -1.6 | 85234 - 85337 = -103 | -1.3 | +0.10 ± 0.20 |
| 4Mu | 400 | 190822 - 190715 = +107 | +0.6 | 63469 - 63315 = +154 | +1.1 | -0.00 ± 0.20 | 190678 - 190620 = +58 | +0.3 | 63444 - 63279 = +165 | +1.2 | +0.13 ± 0.20 |
| 2Mu2E | 0.4 | 240000 - 240000 = +0 | - | 90213 - 90213 = +0 | - | +0.25 ± 0.20 | 240000 - 240000 = +0 | - | 90106 - 90106 = +0 | - | +0.28 ± 0.20 |
| 2Mu2E | 4 | 240000 - 240000 = +0 | - | 90162 - 90162 = +0 | - | +0.46 ± 0.20 | 240000 - 240000 = +0 | - | 89907 - 89907 = +0 | - | +0.01 ± 0.20 |
| 2Mu2E | 40 | 11965411 - 11965518 = -107 | -0.6 | 4504661 - 4504607 = +54 | +1.6 | +0.02 ± 0.03 | 11965412 - 11965477 = -65 | -0.4 | 4504212 - 4504216 = -4 | -0.1 | +0.03 ± 0.03 |
| 2Mu2E | 200 | 222679 - 222658 = +21 | +0.2 | 82348 - 82268 = +80 | +1.0 | +0.11 ± 0.20 | 222229 - 222432 = -203 | -1.8 | 81426 - 81641 = -215 | -2.7 | -0.03 ± 0.20 |
| 2Mu2E | 400 | 190342 - 190537 = -195 | -1.1 | 60971 - 61090 = -119 | -0.9 | +0.01 ± 0.20 | 190470 - 190510 = -40 | -0.2 | 61054 - 60987 = +67 | +0.5 | +0.19 ± 0.20 |

The 12 values of n σ for the dark photons: mean -0.43, χ² = 9.2 / 12, p = 0.689. No n σ where the variance of the count is below 10, since few decays outside the volume are expected there; dark photons that decay outside, observed (expected): 4Mu 0.4 cm v2 0 (0.00); 4Mu 0.4 cm this production 0 (0.00); 4Mu 4 cm v2 0 (0.10); 4Mu 4 cm this production 0 (0.11); 2Mu2E 0.4 cm v2 0 (0.00); 2Mu2E 0.4 cm this production 0 (0.00); 2Mu2E 4 cm v2 0 (0.11); 2Mu2E 4 cm this production 0 (0.09).

The n σ of the events in acc, per production: v2 χ² = 5.9 / 6, p = 0.439, largest in size +1.6; this production χ² = 21.3 / 6, p = 0.00163, largest in size -3.3. An event in acc that is missing here is an event with the lepton kinematics and a decay outside the volume beyond the expected number. Events with the lepton kinematics and a decay outside, observed (expected, relative difference), where the events in acc are at least 2.5σ from the expectation: 4Mu 40 cm this production 1,358 (1,243, +9.2%); 2Mu2E 200 cm this production 8,161 (7,946, +2.7%).

These sets in parts: events in acc, observed - expected, in brackets n σ.

| set | 2022 | 2022EE | 2023 | 2023BPix | 2024 | MDp 0.25 GeV | MDp 1.2 GeV | MDp 5 GeV | MBs 200 GeV | MBs 500 GeV | MBs 800 GeV | MBs 1000 GeV | chunks of 500 events | chunks of 1,000 events |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4Mu 40 cm this production | -34 (-2.2) | -42 (-2.7) | +0 (+0.0) | -18 (-1.2) | -20 (-1.3) | -73 (-3.4) | -36 (-1.8) | -6 (-0.3) | -72 (-3.4) | -46 (-2.5) | -5 (-0.3) | +8 (+0.6) | -51 (-3.2) | -64 (-2.1) |
| 2Mu2E 200 cm this production | -43 (-1.2) | -11 (-0.3) | -36 (-1.0) | -50 (-1.4) | -76 (-2.1) | -27 (-0.6) | -125 (-2.7) | -64 (-1.4) | -102 (-2.7) | -46 (-1.1) | -53 (-1.3) | -14 (-0.3) | -215 (-2.7) | - |

## Acceptance against the expectation from the 40 cm samples

The kinematics of an event do not depend on the lifetime, and the 40 cm samples hold 50 times the events of the others. Each event of a 40 cm sample, weighted with kin × P1 × P2 at the cτ of another sample of the same masses, gives the acceptance expected there. The two productions are pooled for the expectation; their kin fractions at 40 cm, all events: 4Mu 77.80% in v2 and 77.84% in this production (+1.4 σ); 2Mu2E 75.10% in v2 and 75.09% in this production (-0.3 σ). Observed - expected in percentage points; the error combines the binomial error of the observed sample at the expected value with the error of the expectation. acc / kin has no n σ where fewer than 10 events with the kinematics are expected to have a decay outside.

| channel | decay length [cm] | expected acc [%] | v2: acc | n σ | kin | n σ | acc / kin | n σ | this production: acc | n σ | kin | n σ | acc / kin | n σ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4Mu | 0.4 | 77.82 | +0.17 ± 0.12 | +1.5 | +0.17 ± 0.12 | +1.5 | +0.00 ± 0.00 | - | -0.08 ± 0.12 | -0.7 | -0.08 ± 0.12 | -0.7 | +0.00 ± 0.00 | - |
| 4Mu | 4 | 77.82 | -0.08 ± 0.12 | -0.7 | -0.08 ± 0.12 | -0.7 | +0.00 ± 0.00 | - | -0.10 ± 0.12 | -0.9 | -0.10 ± 0.12 | -0.9 | +0.00 ± 0.00 | - |
| 4Mu | 200 | 70.97 | +0.08 ± 0.13 | +0.7 | +0.03 ± 0.12 | +0.3 | +0.04 ± 0.10 | +0.5 | +0.06 ± 0.13 | +0.4 | +0.15 ± 0.12 | +1.3 | -0.12 ± 0.09 | -1.3 |
| 4Mu | 400 | 52.76 | +0.13 ± 0.14 | +0.9 | -0.05 ± 0.12 | -0.4 | +0.17 ± 0.16 | +1.1 | +0.11 ± 0.14 | +0.8 | -0.01 ± 0.12 | -0.1 | +0.13 ± 0.16 | +0.8 |
| 2Mu2E | 0.4 | 75.09 | +0.08 ± 0.12 | +0.7 | +0.08 ± 0.12 | +0.7 | +0.00 ± 0.00 | - | -0.01 ± 0.12 | -0.0 | -0.01 ± 0.12 | -0.0 | +0.00 ± 0.00 | - |
| 2Mu2E | 4 | 75.09 | +0.04 ± 0.12 | +0.3 | +0.04 ± 0.12 | +0.3 | +0.00 ± 0.00 | - | -0.17 ± 0.12 | -1.4 | -0.17 ± 0.12 | -1.4 | +0.00 ± 0.00 | - |
| 2Mu2E | 200 | 68.44 | +0.18 ± 0.13 | +1.4 | +0.13 ± 0.12 | +1.0 | +0.06 ± 0.10 | +0.7 | -0.59 ± 0.13 | -4.5 | -0.44 ± 0.12 | -3.6 | -0.27 ± 0.10 | -2.8 |
| 2Mu2E | 400 | 50.82 | -0.01 ± 0.14 | -0.0 | +0.15 ± 0.12 | +1.2 | -0.15 ± 0.16 | -1.0 | +0.06 ± 0.14 | +0.4 | -0.04 ± 0.12 | -0.3 | +0.12 ± 0.16 | +0.8 |

The 16 values of n σ for kin: χ² = 24.0 / 16, p = 0.0898, largest |n σ| 3.6.

kin of every sample against the expectation of its masses, one term per point and era:

| production | 0.4 cm: χ² / dof | p | 4 cm: χ² / dof | p | 200 cm: χ² / dof | p | 400 cm: χ² / dof | p | all four: χ² / dof | p |
|---|---|---|---|---|---|---|---|---|---|---|
| v2 | 97.3 / 120 | 0.936 | 105.4 / 120 | 0.826 | 92.1 / 120 | 0.973 | 132.3 / 120 | 0.208 | 427.2 / 480 | 0.96 |
| this production | 132.2 / 120 | 0.211 | 120.0 / 120 | 0.483 | 153.4 / 120 | 0.0215 | 110.0 / 120 | 0.733 | 515.5 / 480 | 0.127 |

kin of the 12 samples of a channel, decay length and era taken together, against the expectation: 80 values of n σ. The largest in size is -4.97 (this production, 2Mu2E, 200 cm, 2024: -1.35 ± 0.27 percentage points); a value of this size among 80 has a probability of at most 5.4e-05 (the sum of the single probabilities). The other 79 have a standard deviation of 1.01 (0.96 expected for normal values once the largest of 80 is left out), and the largest of them in size is +2.60. Sum of the n σ of a production over the square root of their number: v2 +1.39, this production -2.03.

### 2Mu2E at 200 cm: observed - expected [percentage points], in brackets n σ

| production | quantity | 2022 | 2022EE | 2023 | 2023BPix | 2024 | five eras |
|---|---|---|---|---|---|---|---|
| v2 | kin | +0.51 (+1.9) | +0.22 (+0.8) | +0.04 (+0.1) | +0.09 (+0.3) | -0.23 (-0.8) | +0.13 (+1.0) |
| v2 | acc / kin | +0.31 (+1.5) | -0.13 (-0.6) | -0.08 (-0.4) | +0.22 (+1.0) | -0.01 (-0.1) | +0.06 (+0.7) |
| v2 | acc | +0.71 (+2.4) | +0.08 (+0.3) | +0.02 (+0.1) | +0.31 (+1.1) | -0.23 (-0.8) | +0.18 (+1.4) |
| this production | kin | -0.25 (-0.9) | -0.11 (-0.4) | -0.28 (-1.0) | -0.20 (-0.7) | -1.35 (-5.0) | -0.44 (-3.6) |
| this production | acc / kin | -0.24 (-1.1) | -0.07 (-0.3) | -0.25 (-1.2) | -0.34 (-1.6) | -0.46 (-2.1) | -0.27 (-2.8) |
| this production | acc | -0.37 (-1.3) | -0.16 (-0.5) | -0.44 (-1.5) | -0.44 (-1.5) | -1.54 (-5.2) | -0.59 (-4.5) |

kin at the 12 mass points (MBs / MDp [GeV]), five eras, n σ against the expectation:

| production | 200 / 0.25 | 200 / 1.2 | 200 / 5 | 500 / 0.25 | 500 / 1.2 | 500 / 5 | 800 / 0.25 | 800 / 1.2 | 800 / 5 | 1000 / 0.25 | 1000 / 1.2 | 1000 / 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| v2 | -0.4 | +0.5 | +1.1 | +0.6 | +0.1 | -0.2 | +1.3 | -1.4 | -0.3 | +1.4 | +0.5 | +0.6 |
| this production | -0.4 | -1.4 | -1.8 | -1.7 | -2.0 | -1.8 | -0.7 | +0.7 | -0.1 | -0.2 | -1.6 | -1.1 |

## Generator quantities of the other samples against the 40 cm samples of the same masses

n σ of (sample - 40 cm sample of the same masses in the same production), averaged over the 12 mass points with the eras pooled. Initial state: the fraction of events with incoming partons \|id1\|, \|id2\| = 4,4. The other columns are means over events of the quantities defined in `gen_scan_job.py`; their errors come from the spread over events.

| channel | decay length [cm] | production | kin | initial state | bound state pT [GeV] | bound state \|y\| | dark photon pT [GeV] | dark photon \|η\| | ΔR of a dark photon's daughters | lepton pT [GeV] | smallest lepton pT [GeV] | largest lepton \|η\| |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4Mu | 0.4 | v2 | +1.6 | +0.1 | -1.4 | -0.9 | +0.4 | -1.1 | -0.5 | +0.5 | +2.0 | -1.0 |
| 4Mu | 0.4 | this production | -0.9 | -0.1 | -0.7 | +0.5 | -1.0 | +0.8 | +1.0 | -0.9 | -1.4 | +0.6 |
| 4Mu | 4 | v2 | -0.5 | -1.0 | -1.1 | +0.7 | -0.1 | +0.4 | -0.0 | -0.2 | +0.9 | +0.7 |
| 4Mu | 4 | this production | -1.0 | -0.6 | +1.3 | +2.0 | -0.2 | +1.5 | -1.3 | -0.1 | +0.7 | +1.3 |
| 4Mu | 200 | v2 | +0.4 | +1.1 | +0.4 | -1.1 | +0.2 | -1.5 | -0.9 | +0.1 | +0.3 | -1.1 |
| 4Mu | 200 | this production | +1.2 | +1.8 | -0.5 | -0.8 | +1.0 | -1.1 | -0.7 | +1.1 | +2.0 | -0.7 |
| 4Mu | 400 | v2 | -0.3 | +1.0 | -1.5 | -0.4 | -0.3 | +0.9 | +1.8 | -0.2 | +2.2 | +0.1 |
| 4Mu | 400 | this production | -0.2 | +1.0 | -1.3 | +0.2 | +1.9 | -0.8 | +0.0 | +2.0 | +1.6 | -0.8 |
| 2Mu2E | 0.4 | v2 | +0.7 | +0.2 | +0.0 | +1.0 | +0.9 | +0.2 | -0.2 | +0.9 | +0.7 | -0.3 |
| 2Mu2E | 0.4 | this production | -0.0 | +0.2 | -1.3 | +1.0 | -2.3 | +2.1 | +0.2 | -2.4 | -0.8 | +2.0 |
| 2Mu2E | 4 | v2 | +0.3 | -1.2 | -2.0 | -1.3 | -0.7 | -1.9 | -1.0 | -0.7 | +1.1 | -1.1 |
| 2Mu2E | 4 | this production | -1.4 | -0.3 | -2.1 | +0.3 | -0.8 | -0.2 | +1.1 | -0.8 | -1.1 | +0.7 |
| 2Mu2E | 200 | v2 | +1.0 | +0.0 | +1.3 | +0.3 | -0.2 | +0.9 | +0.8 | -0.4 | +1.0 | +0.2 |
| 2Mu2E | 200 | this production | -3.6 | -0.3 | +0.6 | +3.0 | -0.6 | +2.1 | +0.1 | -0.6 | -0.8 | +2.6 |
| 2Mu2E | 400 | v2 | +1.2 | -0.4 | -0.4 | +0.2 | +2.1 | -0.8 | -0.4 | +1.8 | +1.4 | -0.9 |
| 2Mu2E | 400 | this production | -0.3 | -0.2 | -0.5 | -0.0 | +1.0 | -0.7 | +0.1 | +1.0 | -1.1 | -0.4 |

Of these 160 values, 13 are beyond 2σ and 2 beyond 3σ (7.3 and 0.4 expected for independent values; the quantities of a row share events and are correlated).

## Chunks of the 40 cm points

A 40 cm point has 120 chunks; chunks 0 to 3 are the files that the lepton-jet scan of B9 reads. kin fraction [%], mean of the 12 points with the eras pooled; a class against the other chunks of the same samples in n σ.

| channel | production | events per chunk in the classes | chunks 0-3 | chunks 4-39 | chunks 40-119 | all | 0-3 against the rest: n σ | 4-39 against the rest: n σ | 40-119 against the rest: n σ |
|---|---|---|---|---|---|---|---|---|---|
| 4Mu | v2 | 500, 500, 1000 | 78.09 ± 0.12 | 77.75 ± 0.04 | 77.81 ± 0.02 | 77.80 | +2.5 | -1.5 | +0.6 |
| 4Mu | this production | 500, 500, 1000 | 77.80 ± 0.12 | 77.77 ± 0.04 | 77.85 ± 0.02 | 77.84 | -0.3 | -1.8 | +1.8 |
| 2Mu2E | v2 | 500, 500, 1000 | 74.98 ± 0.12 | 75.11 ± 0.04 | 75.10 ± 0.02 | 75.10 | -1.0 | +0.3 | +0.1 |
| 2Mu2E | this production | 500, 500, 1000 | 74.95 ± 0.12 | 75.01 ± 0.04 | 75.11 ± 0.02 | 75.09 | -1.2 | -2.2 | +2.5 |

## Chunks of 500 and of 1,000 events

Chunks 0 to 39 of a 40 cm point and all chunks of the other points hold 500 events, chunks 40 to 119 of a 40 cm point 1,000. The chunks of 500 events against the chunks of 1,000 events of the 40 cm point of the same masses in the same production, eras pooled: mean difference over the 12 mass points, and its n σ. kin in percentage points; cuts: the four leptons pass that cut alone.

| channel | production | chunks | kin: difference | n σ | \|η\| cut: n σ | pT cut: n σ | initial state: n σ | bound state \|y\|: difference | bound state pT [GeV]: n σ | bound state \|y\|: n σ | dark photon pT [GeV]: n σ | dark photon \|η\|: n σ | ΔR of a dark photon's daughters: n σ | lepton pT [GeV]: n σ | smallest lepton pT [GeV]: n σ | largest lepton \|η\|: n σ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4Mu | v2 | 40 cm, chunks 0 to 39 | -0.023 ± 0.041 | -0.6 | -0.4 | +0.4 | +2.6 | +0.0010 ± 0.0006 | -0.2 | +1.6 | +0.9 | +1.0 | -1.2 | +0.9 | -0.2 | +0.7 |
| 4Mu | v2 | 0.4, 4, 200 and 400 cm | +0.031 ± 0.061 | +0.5 | +0.5 | +1.3 | +0.9 | -0.0006 ± 0.0010 | -1.8 | -0.6 | +0.2 | -0.5 | +0.0 | +0.2 | +2.6 | -0.5 |
| 4Mu | v2 | all chunks of 500 events | -0.008 ± 0.036 | -0.2 | -0.1 | +0.9 | +2.6 | +0.0006 ± 0.0006 | -1.0 | +1.0 | +0.9 | +0.6 | -1.0 | +0.8 | +1.1 | +0.3 |
| 4Mu | this production | 40 cm, chunks 0 to 39 | -0.075 ± 0.041 | -1.8 | -1.6 | -1.1 | +0.8 | +0.0008 ± 0.0006 | +0.5 | +1.3 | +1.9 | -0.3 | -0.1 | +2.0 | +2.6 | -0.3 |
| 4Mu | this production | 0.4, 4, 200 and 400 cm | -0.042 ± 0.061 | -0.7 | -1.4 | -0.1 | +1.1 | +0.0011 ± 0.0010 | -0.5 | +1.1 | +1.1 | +0.2 | -0.5 | +1.3 | +1.7 | +0.2 |
| 4Mu | this production | all chunks of 500 events | -0.066 ± 0.036 | -1.8 | -2.0 | -1.0 | +1.2 | +0.0009 ± 0.0006 | +0.1 | +1.6 | +2.1 | -0.1 | -0.3 | +2.2 | +2.9 | -0.2 |
| 2Mu2E | v2 | 40 cm, chunks 0 to 39 | -0.004 ± 0.043 | -0.1 | -0.2 | +0.1 | +0.8 | -0.0006 ± 0.0006 | -0.1 | -1.0 | -1.3 | +0.9 | +0.6 | -0.8 | -0.9 | +0.8 |
| 2Mu2E | v2 | 0.4, 4, 200 and 400 cm | +0.096 ± 0.064 | +1.5 | +1.6 | +0.1 | -0.6 | -0.0000 ± 0.0010 | -0.5 | -0.0 | +0.8 | -0.6 | -0.3 | +0.7 | +1.9 | -0.9 |
| 2Mu2E | v2 | all chunks of 500 events | +0.025 ± 0.038 | +0.7 | +0.7 | +0.2 | +0.3 | -0.0004 ± 0.0006 | -0.3 | -0.8 | -0.6 | +0.5 | +0.3 | -0.3 | +0.1 | +0.2 |
| 2Mu2E | this production | 40 cm, chunks 0 to 39 | -0.107 ± 0.043 | -2.5 | -3.0 | +0.3 | +1.9 | +0.0024 ± 0.0006 | +0.1 | +3.7 | -0.4 | +2.7 | +0.0 | -0.2 | +0.4 | +2.9 |
| 2Mu2E | this production | 0.4, 4, 200 and 400 cm | -0.182 ± 0.064 | -2.9 | -2.6 | -1.8 | -0.0 | +0.0025 ± 0.0010 | -1.5 | +2.6 | -1.4 | +1.9 | +0.7 | -1.4 | -1.7 | +2.7 |
| 2Mu2E | this production | all chunks of 500 events | -0.129 ± 0.038 | -3.4 | -3.7 | -0.6 | +1.5 | +0.0024 ± 0.0006 | -0.6 | +4.3 | -1.0 | +3.1 | +0.4 | -0.9 | -0.5 | +3.7 |

The four rows of chunks 0 to 39 compare the two chunk sizes within the same samples. They hold 48 values of n σ; the largest in size is +3.7 (2Mu2E, this production, bound state \|y\|). One value of this size among 48 has a probability of at most 0.0089 (the sum of the single probabilities, an upper limit whatever the correlations; the quantities of a row share events). The rows of the other decay lengths and of all chunks contain the 2Mu2E samples of 2024 at 200 cm, the set that the section above singles out in this production; the 2Mu2E rows are repeated without these samples at the end of this section.

Both productions ran the same gridpacks with the same request sizes, so a dependence of the events on the size of the request would show in both. The differences of the rows of chunks 0 to 39 and of all chunks of 500 events, averaged over the two productions, and this production - v2. The mean estimates the effect of the request size only if the two productions differ in their seeds alone; its error is multiplied by the n σ of their difference where that is above 1:

| channel | chunks | quantity | mean of the two productions | n σ | this production - v2 | n σ |
|---|---|---|---|---|---|---|
| 4Mu | 40 cm, chunks 0 to 39 | kin [points] | -0.049 ± 0.029 | -1.7 | -0.052 ± 0.058 | -0.9 |
| 4Mu | 40 cm, chunks 0 to 39 | bound state \|y\| | +0.0009 ± 0.0005 | +2.0 | -0.0002 ± 0.0009 | -0.2 |
| 4Mu | all chunks of 500 events | kin [points] | -0.037 ± 0.029 | -1.3 | -0.058 ± 0.051 | -1.1 |
| 4Mu | all chunks of 500 events | bound state \|y\| | +0.0007 ± 0.0004 | +1.8 | +0.0003 ± 0.0008 | +0.4 |
| 2Mu2E | 40 cm, chunks 0 to 39 | kin [points] | -0.055 ± 0.052 | -1.1 | -0.104 ± 0.061 | -1.7 |
| 2Mu2E | 40 cm, chunks 0 to 39 | bound state \|y\| | +0.0009 ± 0.0015 | +0.6 | +0.0030 ± 0.0009 | +3.3 |
| 2Mu2E | all chunks of 500 events | kin [points] | -0.052 ± 0.077 | -0.7 | -0.153 ± 0.053 | -2.9 |
| 2Mu2E | all chunks of 500 events | bound state \|y\| | +0.0010 ± 0.0014 | +0.7 | +0.0029 ± 0.0008 | +3.6 |

This production - v2 within a chunk size, mean over the 12 mass points, eras pooled:

| channel | chunks | events per chunk | kin: difference | n σ | \|η\| cut: n σ | pT cut: n σ | bound state \|y\|: difference | n σ | largest lepton \|η\|: n σ |
|---|---|---|---|---|---|---|---|---|---|
| 4Mu | 40 cm, chunks 40 to 119 | 1,000 | +0.044 ± 0.026 | +1.7 | +1.7 | +1.5 | -0.0002 ± 0.0004 | -0.4 | -1.1 |
| 4Mu | 40 cm, chunks 0 to 39 | 500 | -0.008 ± 0.052 | -0.2 | -0.1 | -0.4 | -0.0004 ± 0.0008 | -0.5 | -1.4 |
| 4Mu | 0.4, 4, 200 and 400 cm | 500 | -0.029 ± 0.082 | -0.4 | -0.8 | -0.5 | +0.0015 ± 0.0013 | +1.1 | +0.2 |
| 4Mu | all chunks of 500 events | 500 | -0.014 ± 0.044 | -0.3 | -0.5 | -0.7 | +0.0001 ± 0.0007 | +0.2 | -1.1 |
| 2Mu2E | 40 cm, chunks 40 to 119 | 1,000 | +0.014 ± 0.027 | +0.5 | +1.1 | -0.3 | +0.0001 ± 0.0004 | +0.2 | -0.0 |
| 2Mu2E | 40 cm, chunks 0 to 39 | 500 | -0.089 ± 0.054 | -1.6 | -1.7 | +0.0 | +0.0031 ± 0.0008 | +3.8 | +1.6 |
| 2Mu2E | 0.4, 4, 200 and 400 cm | 500 | -0.263 ± 0.086 | -3.1 | -2.8 | -1.5 | +0.0026 ± 0.0013 | +2.0 | +2.7 |
| 2Mu2E | all chunks of 500 events | 500 | -0.139 ± 0.046 | -3.0 | -3.0 | -0.8 | +0.0030 ± 0.0007 | +4.3 | +2.8 |

Per era, all chunks of 500 events of the era against its own chunks of 1,000 events, n σ:

| channel | production | quantity | 2022 | 2022EE | 2023 | 2023BPix | 2024 |
|---|---|---|---|---|---|---|---|
| 4Mu | v2 | kin | +2.1 | -1.8 | +0.6 | -1.5 | +0.1 |
| 4Mu | v2 | bound state \|y\| | -0.7 | +0.9 | +0.1 | -0.2 | +2.2 |
| 4Mu | this production | kin | -1.6 | -1.2 | +0.2 | -0.9 | -0.5 |
| 4Mu | this production | bound state \|y\| | -0.1 | -1.4 | +1.2 | +2.4 | +1.3 |
| 2Mu2E | v2 | kin | +0.8 | -0.1 | -0.2 | +0.1 | +0.9 |
| 2Mu2E | v2 | bound state \|y\| | +0.3 | -0.2 | -1.2 | +0.2 | -0.8 |
| 2Mu2E | this production | kin | -0.6 | -0.1 | -1.5 | -2.3 | -3.2 |
| 2Mu2E | this production | bound state \|y\| | +0.8 | +1.3 | +1.2 | +3.7 | +2.6 |

### The 2Mu2E rows without the samples of 2024 at 200 cm

The 48 chunks of the 2Mu2E samples of 2024 at 200 cm are left out, in both productions. Differences as in the first table of this section; the last table is this production - v2.

| production | chunks | kin: difference | n σ | \|η\| cut: n σ | pT cut: n σ | bound state \|y\|: difference | n σ |
|---|---|---|---|---|---|---|---|
| v2 | 0.4, 4, 200 and 400 cm | +0.113 ± 0.065 | +1.7 | +1.7 | +0.3 | +0.0001 ± 0.0010 | +0.1 |
| v2 | all chunks of 500 events | +0.028 ± 0.038 | +0.8 | +0.7 | +0.2 | -0.0004 ± 0.0006 | -0.7 |
| v2 | 2024 alone, all chunks of 500 events | +0.092 ± 0.087 | +1.1 | +1.5 | +0.6 | -0.0010 ± 0.0013 | -0.8 |
| this production | 0.4, 4, 200 and 400 cm | -0.120 ± 0.065 | -1.8 | -1.8 | -1.3 | +0.0020 ± 0.0010 | +2.0 |
| this production | all chunks of 500 events | -0.111 ± 0.038 | -2.9 | -3.3 | -0.4 | +0.0023 ± 0.0006 | +4.0 |
| this production | 2024 alone, all chunks of 500 events | -0.183 ± 0.087 | -2.1 | -2.1 | -0.9 | +0.0027 ± 0.0013 | +2.1 |

| chunks | this production - v2, kin: difference | n σ | bound state \|y\|: difference | n σ |
|---|---|---|---|---|
| 0.4, 4, 200 and 400 cm | -0.218 ± 0.088 | -2.5 | +0.0020 ± 0.0013 | +1.5 |
| all chunks of 500 events | -0.125 ± 0.046 | -2.7 | +0.0028 ± 0.0007 | +4.0 |

## Spread between chunks and between eras

If the events of a sample are independent draws, the counts of its chunks scatter binomially around the sample's fraction: χ² = Σ (k - n f)² / (n f (1 - f)) over the chunks of each point and era, with one degree of freedom less than chunks per sample. The same between the five eras of a point: neither kin nor acc depends on the era. p: probability of a larger χ².

| production | points | kin, between chunks: χ² / dof | p | acc, between chunks | p | kin, between eras | p | acc, between eras | p |
|---|---|---|---|---|---|---|---|---|---|
| v2 | 40 cm (120 chunks) | 14084.3 / 14280 | 0.877 | 14096.2 / 14280 | 0.862 | 99.6 / 96 | 0.381 | 99.2 / 96 | 0.392 |
| v2 | 0.4 cm (4 chunks) | 358.5 / 360 | 0.512 | 358.5 / 360 | 0.512 | 80.5 / 96 | 0.872 | 80.5 / 96 | 0.872 |
| v2 | 4 cm (4 chunks) | 309.8 / 360 | 0.974 | 309.8 / 360 | 0.974 | 87.8 / 96 | 0.712 | 87.8 / 96 | 0.712 |
| v2 | 200 cm (4 chunks) | 383.4 / 360 | 0.19 | 364.8 / 360 | 0.42 | 77.0 / 96 | 0.923 | 78.8 / 96 | 0.899 |
| v2 | 400 cm (4 chunks) | 332.7 / 360 | 0.846 | 370.9 / 360 | 0.334 | 98.2 / 96 | 0.418 | 123.3 / 96 | 0.0319 |
| v2 | all 120 | 15468.8 / 15720 | 0.922 | 15500.3 / 15720 | 0.893 | 443.1 / 480 | 0.885 | 469.6 / 480 | 0.625 |
| v2 | all without the 12 2Mu2E points at 200 cm | 15284.1 / 15540 | 0.927 | 15321.9 / 15540 | 0.892 | 412.4 / 432 | 0.743 | 428.6 / 432 | 0.537 |
| v2 | the 60 4Mu points | 7712.1 / 7860 | 0.881 | 7725.0 / 7860 | 0.859 | 216.7 / 240 | 0.857 | 221.4 / 240 | 0.8 |
| v2 | the 60 2Mu2E points | 7756.7 / 7860 | 0.795 | 7775.4 / 7860 | 0.749 | 226.4 / 240 | 0.727 | 248.2 / 240 | 0.345 |
| this production | 40 cm (120 chunks) | 14251.5 / 14280 | 0.565 | 14257.4 / 14280 | 0.552 | 122.6 / 96 | 0.0347 | 124.1 / 96 | 0.0285 |
| this production | 0.4 cm (4 chunks) | 319.2 / 360 | 0.94 | 319.2 / 360 | 0.94 | 119.4 / 96 | 0.0531 | 119.4 / 96 | 0.0531 |
| this production | 4 cm (4 chunks) | 342.6 / 360 | 0.736 | 342.6 / 360 | 0.736 | 98.2 / 96 | 0.42 | 98.2 / 96 | 0.42 |
| this production | 200 cm (4 chunks) | 369.3 / 360 | 0.356 | 399.7 / 360 | 0.0731 | 117.9 / 96 | 0.064 | 122.2 / 96 | 0.0369 |
| this production | 400 cm (4 chunks) | 346.0 / 360 | 0.693 | 352.6 / 360 | 0.599 | 86.9 / 96 | 0.737 | 104.9 / 96 | 0.252 |
| this production | all 120 | 15628.7 / 15720 | 0.696 | 15671.6 / 15720 | 0.606 | 545.0 / 480 | 0.0211 | 568.7 / 480 | 0.00322 |
| this production | all without the 12 2Mu2E points at 200 cm | 15444.1 / 15540 | 0.706 | 15467.5 / 15540 | 0.658 | 482.2 / 432 | 0.0475 | 504.9 / 432 | 0.00877 |
| this production | the 60 4Mu points | 7762.0 / 7860 | 0.782 | 7769.5 / 7860 | 0.764 | 295.9 / 240 | 0.00803 | 295.7 / 240 | 0.00819 |
| this production | the 60 2Mu2E points | 7866.6 / 7860 | 0.477 | 7902.1 / 7860 | 0.367 | 249.1 / 240 | 0.33 | 272.9 / 240 | 0.0708 |

Two chunks with the same events would have the same counts and the same sums of the decay probabilities over their events. Among 28,787 chunks of the two productions together, 0 have the counts and sums of another chunk of their point, in any era of either production; the 3,853 chunks in which nearly every decay is inside the volume are left out, because their sums do not tell chunks apart. Among the chunks tested, no file holds the events of another, within a production or in both. The test reads the events after the parton shower, so it would not see two chunks that share their LHE events and differ in the shower; `lhe_passes.md` tests the LHE record of the chunks of the 40 cm points.

## The two productions point by point

At every point and era, this production - v2 in units of the combined error (fractions: binomial with the pooled fraction; means: from the spread over events). χ² over the points and eras, 600 terms unless the row says otherwise: a point and era is a term of a fraction if the two productions together have at least 10 events that pass and 10 that fail (nearly every decay is inside at the short decay lengths). Common shift: the sum of the n σ over the square root of their number, every point and era with the same weight. Weighted: the mean of the differences with the weights 1/σ², over its error; it tests one absolute shift at all points, and the 24 points at 40 cm, which hold 93% of the events, dominate it. The ΔR of a dark photon's daughters is listed per channel.

| quantity | χ² / dof | p | common shift: n σ | weighted: n σ | largest \|n σ\| of a point and era | mean over the points: v2 | this production |
|---|---|---|---|---|---|---|---|
| kin [%] | 592.6 / 600 | 0.578 | -1.82 | -0.07 | 3.03 | 76.503 | 76.389 |
| four leptons with pT > 4 GeV [%] | 522.7 / 547 | 0.766 | -1.46 | -0.19 | 3.56 | 89.597 | 89.549 |
| four leptons with \|η\| < 2.4 [%] | 564.5 / 600 | 0.848 | -1.57 | +0.47 | 3.10 | 83.473 | 83.367 |
| acc [%] | 635.5 / 600 | 0.153 | -2.08 | -0.21 | 3.03 | 70.229 | 70.098 |
| both dark photons decay inside [%] | 365.2 / 360 | 0.414 | -1.49 | -0.45 | 2.87 | 89.807 | 89.754 |
| initial state \|id1\|, \|id2\| = 4,4 [%] | 620.7 / 600 | 0.271 | +0.75 | +0.59 | 3.38 | 98.434 | 98.442 |
| bound state pT [GeV] | 604.8 / 600 | 0.437 | -0.43 | -0.95 | 3.35 | 53.4844 | 53.4650 |
| bound state \|y\| | 596.0 / 600 | 0.538 | +2.36 | +1.34 | 2.89 | 0.8629 | 0.8645 |
| dark photon pT [GeV] | 612.5 / 600 | 0.353 | +0.15 | +1.63 | 3.26 | 248.6832 | 248.6442 |
| dark photon \|η\| | 590.6 / 600 | 0.6 | +1.25 | +0.19 | 3.40 | 1.1142 | 1.1153 |
| ΔR of a dark photon's daughters, 4Mu | 290.6 / 300 | 0.641 | -0.64 | -1.30 | 3.59 | 0.0482 | 0.0482 |
| ΔR of a dark photon's daughters, 2Mu2E | 321.3 / 300 | 0.191 | +0.94 | -0.77 | 3.34 | 0.0505 | 0.0506 |
| lepton pT [GeV] | 602.7 / 600 | 0.461 | +0.30 | +1.67 | 3.21 | 123.2596 | 123.2482 |
| smallest lepton pT [GeV] | 566.0 / 600 | 0.837 | -2.46 | -0.89 | 2.79 | 42.6492 | 42.5520 |
| largest lepton \|η\| | 570.7 / 600 | 0.799 | +1.49 | -0.12 | 2.98 | 1.5709 | 1.5729 |

Initial states of the incoming partons over both productions: 4,4: 98.44%, 3,3: 1.53%, 1,1: 0.02%, 2,2: 0.01%.
