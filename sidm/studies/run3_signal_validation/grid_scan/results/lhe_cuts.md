# The lepton cuts on the LHE record

Written by `lhe_cuts.py report` from `lhe_cuts.json.gz` (code commit 8a56e726) and `gen_scan.json.gz`: 2Mu2E, both productions, every file of the 200 cm points in the five eras and of the 40 cm points of 2024, 2,640,000 events. No criterion; added after the generator scan was read, to place the low lepton acceptance of the 2Mu2E samples of 2024 at 200 cm in this production before or after the parton shower.

*LHE record*: the four leptons as MadGraph wrote them, where the bound state has no transverse momentum. *After the shower*: the leptons that the generator scan reads, in the same files. Cuts: pT > 4 GeV and |η| < 2.4 for all four leptons. The lepton kinematics do not depend on the lifetime or the era, so the 40 cm samples of 2024 of the same production and masses (100,000 events per mass point) give the expectation for the 200 cm samples (2,000 events per mass point and era). Differences in percentage points, mean over the 12 mass points; n σ: difference over its binomial error. The 40 cm samples of 2024 are the one reference of the five eras of a production: its error, 0.038 and 0.038 percentage points for both cuts on the LHE record (v2 and this production), is part of the error of each of the five rows.

## The 200 cm samples against the 40 cm samples

| production | era | LHE record, \|η\| cut | n σ | pT cut | n σ | both cuts | n σ | after the shower, \|η\| cut | n σ | pT cut | n σ | both cuts | n σ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| v2 | 2022 | +0.13 ± 0.24 | +0.5 | +0.17 ± 0.20 | +0.8 | +0.32 ± 0.27 | +1.2 | +0.28 ± 0.24 | +1.1 | +0.16 ± 0.21 | +0.8 | +0.56 ± 0.27 | +2.0 |
| v2 | 2022EE | -0.17 ± 0.24 | -0.7 | +0.37 ± 0.20 | +1.8 | +0.14 ± 0.27 | +0.5 | -0.07 ± 0.24 | -0.3 | +0.33 ± 0.21 | +1.6 | +0.26 ± 0.27 | +1.0 |
| v2 | 2023 | +0.29 ± 0.24 | +1.2 | -0.25 ± 0.20 | -1.2 | +0.22 ± 0.27 | +0.8 | +0.24 ± 0.24 | +1.0 | -0.21 ± 0.21 | -1.0 | +0.08 ± 0.27 | +0.3 |
| v2 | 2023BPix | -0.03 ± 0.24 | -0.1 | +0.11 ± 0.20 | +0.6 | +0.08 ± 0.27 | +0.3 | +0.04 ± 0.24 | +0.2 | +0.15 ± 0.21 | +0.7 | +0.14 ± 0.27 | +0.5 |
| v2 | 2024 | +0.06 ± 0.24 | +0.3 | -0.24 ± 0.20 | -1.2 | -0.19 ± 0.27 | -0.7 | +0.01 ± 0.24 | +0.1 | -0.12 ± 0.21 | -0.6 | -0.18 ± 0.27 | -0.7 |
| this production | 2022 | -0.37 ± 0.24 | -1.5 | +0.00 ± 0.20 | +0.0 | -0.34 ± 0.27 | -1.3 | -0.24 ± 0.24 | -1.0 | -0.02 ± 0.21 | -0.1 | -0.28 ± 0.27 | -1.0 |
| this production | 2022EE | -0.13 ± 0.24 | -0.5 | -0.07 ± 0.20 | -0.4 | -0.07 ± 0.27 | -0.2 | -0.10 ± 0.24 | -0.4 | +0.01 ± 0.21 | +0.1 | -0.15 ± 0.27 | -0.5 |
| this production | 2023 | -0.20 ± 0.24 | -0.8 | -0.12 ± 0.20 | -0.6 | -0.22 ± 0.27 | -0.8 | -0.27 ± 0.24 | -1.1 | -0.14 ± 0.21 | -0.7 | -0.32 ± 0.27 | -1.2 |
| this production | 2023BPix | +0.03 ± 0.24 | +0.1 | +0.01 ± 0.20 | +0.0 | -0.10 ± 0.27 | -0.4 | -0.03 ± 0.24 | -0.1 | -0.16 ± 0.21 | -0.8 | -0.23 ± 0.27 | -0.8 |
| this production | 2024 | -1.02 ± 0.24 | -4.2 | -0.48 ± 0.20 | -2.4 | -1.33 ± 0.27 | -4.8 | -0.99 ± 0.24 | -4.1 | -0.55 ± 0.21 | -2.7 | -1.38 ± 0.27 | -5.1 |

### The reference by chunk size

The 200 cm samples are chunks of 500 events; the 40 cm samples hold chunks 0 to 39 of 500 events and chunks 40 to 119 of 1,000 events. Both cuts on the LHE record, the 200 cm samples of an era against the 40 cm samples of 2024 restricted to chunks of one size; percentage points, in brackets n σ. Last column: the events of the 200 cm samples that pass and, in brackets, the number expected from chunks 0 to 39.

| production | era | reference: all chunks | reference: chunks 0 to 39 (500 events each) | reference: chunks 40 to 119 (1,000 events each) | events that pass (expected) |
|---|---|---|---|---|---|
| v2 | 2022 | +0.32 ± 0.27 (+1.2) | +0.29 ± 0.28 (+1.0) | +0.33 ± 0.27 (+1.2) | 18,093 (18,024) |
| v2 | 2022EE | +0.14 ± 0.27 (+0.5) | +0.11 ± 0.28 (+0.4) | +0.15 ± 0.27 (+0.5) | 18,050 (18,024) |
| v2 | 2023 | +0.22 ± 0.27 (+0.8) | +0.19 ± 0.28 (+0.7) | +0.23 ± 0.27 (+0.8) | 18,070 (18,024) |
| v2 | 2023BPix | +0.08 ± 0.27 (+0.3) | +0.05 ± 0.28 (+0.2) | +0.09 ± 0.27 (+0.3) | 18,036 (18,024) |
| v2 | 2024 | -0.19 ± 0.27 (-0.7) | -0.22 ± 0.28 (-0.8) | -0.18 ± 0.27 (-0.6) | 17,972 (18,024) |
| this production | 2022 | -0.34 ± 0.27 (-1.3) | -0.16 ± 0.28 (-0.6) | -0.39 ± 0.27 (-1.4) | 17,957 (17,995) |
| this production | 2022EE | -0.07 ± 0.27 (-0.2) | +0.12 ± 0.28 (+0.4) | -0.11 ± 0.27 (-0.4) | 18,023 (17,995) |
| this production | 2023 | -0.22 ± 0.27 (-0.8) | -0.04 ± 0.28 (-0.1) | -0.27 ± 0.27 (-1.0) | 17,986 (17,995) |
| this production | 2023BPix | -0.10 ± 0.27 (-0.4) | +0.09 ± 0.28 (+0.3) | -0.14 ± 0.27 (-0.5) | 18,016 (17,995) |
| this production | 2024 | -1.33 ± 0.27 (-4.8) | -1.14 ± 0.28 (-4.0) | -1.37 ± 0.27 (-5.0) | 17,721 (17,995) |

Against chunks 0 to 39, the request size of the 200 cm samples, this production's set of 2024 lies at -4.0σ. A value of this size has a probability of 6.2e-05, and one such value among the 80 sets of the generator scan (channel, decay length, era, production) a probability of at most 5.0e-03 (the sum of the single probabilities, an upper limit whatever the correlations).

The 48 chunks of a set on the LHE record, each against the 40 cm sample of its mass point: the fraction that passes both cuts in units of the chunk's binomial error, and the mean bound-state |y| in units of its error in the chunk. The error of the 40 cm sample is left out; it adds 2% to the variance of the sum of the 48 n σ over √48.

| production | era | both cuts: sum of the 48 n σ / √48 | standard deviation | smallest | largest | mass points below the expectation | events that pass | expected | \|y\|: sum of the 48 n σ / √48 |
|---|---|---|---|---|---|---|---|---|---|
| v2 | 2022 | +1.3 | 1.06 | -3.3 | +1.9 | 5 of 12 | 18,093 | 18,017 | -1.0 |
| v2 | 2022EE | +0.5 | 1.10 | -2.0 | +1.8 | 5 of 12 | 18,050 | 18,017 | +0.9 |
| v2 | 2023 | +0.9 | 1.00 | -1.9 | +2.8 | 5 of 12 | 18,070 | 18,017 | +0.8 |
| v2 | 2023BPix | +0.2 | 1.05 | -2.0 | +2.2 | 7 of 12 | 18,036 | 18,017 | -0.1 |
| v2 | 2024 | -0.7 | 0.94 | -2.1 | +1.7 | 8 of 12 | 17,972 | 18,017 | -0.1 |
| this production | 2022 | -1.4 | 1.03 | -2.8 | +2.1 | 8 of 12 | 17,957 | 18,039 | +0.3 |
| this production | 2022EE | -0.3 | 1.09 | -2.7 | +2.7 | 6 of 12 | 18,023 | 18,039 | +1.9 |
| this production | 2023 | -0.9 | 1.06 | -3.0 | +1.9 | 7 of 12 | 17,986 | 18,039 | +1.3 |
| this production | 2023BPix | -0.3 | 0.92 | -2.0 | +2.1 | 8 of 12 | 18,016 | 18,039 | +0.5 |
| this production | 2024 | -4.6 | 1.01 | -2.6 | +2.0 | 11 of 12 | 17,721 | 18,039 | +2.3 |

Fraction of the events of the 40 cm samples of 2024 that pass both cuts, LHE record and after the shower: v2 75.07% and 75.05%; this production 75.16% and 75.13%.

## Chunks of 500 and of 1,000 events in the 40 cm samples of 2024

Chunks 0 to 39 (500 events each) against chunks 40 to 119 (1,000 events each) of the same sample, mean over the 12 mass points.

| production | LHE record, both cuts | n σ | after the shower, both cuts | n σ | bound state \|y\| | n σ |
|---|---|---|---|---|---|---|
| v2 | +0.04 ± 0.10 | +0.4 | +0.04 ± 0.10 | +0.4 | -0.0007 ± 0.0015 | -0.5 |
| this production | -0.23 ± 0.10 | -2.4 | -0.23 ± 0.10 | -2.4 | +0.0024 ± 0.0015 | +1.6 |
