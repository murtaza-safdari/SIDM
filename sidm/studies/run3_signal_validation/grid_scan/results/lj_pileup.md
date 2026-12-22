# Real-selection lepton-jet efficiency against pileup at 200 and 400 cm

Written by `lj_pileup.py report` from `lj_pileup.json.gz` (code commit b03684df): the events of B9 at the 48 points per era with a nominal decay length of 200 or 400 cm, both productions, 583,212 events in the acceptance of the 2018 generator filter. No criterion; added after B9 was read, because the efficiencies of the eras differ at these decay lengths (tables of `grid_scan.md`).

*all*: the inclusive efficiency of the real selection as in B9 (4Mu: at least two muon lepton jets; 2Mu2E: at least one muon lepton jet and one e/gamma lepton jet matched to a generated electron). *matched*: the same with only the muon lepton jets within ΔR < 0.4 of a generated muon from a dark photon counted. Efficiencies in %, both productions together, in bins of the number of true interactions; errors binomial.


## 4Mu, 200 cm

| era | mean true interactions | all, < 30 | all, 30-40 | all, 40-50 | all, 50-60 | all, > 60 | all, every event | matched, < 30 | matched, 30-40 | matched, 40-50 | matched, 50-60 | matched, > 60 | matched, every event |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2022 | 37.5 | 21.1 ± 0.5 | 23.4 ± 0.4 | 25.6 ± 0.4 | 29.9 ± 0.8 | 25.7 ± 4.3 | 24.2 ± 0.2 | 18.9 ± 0.4 | 20.9 ± 0.4 | 23.3 ± 0.4 | 27.4 ± 0.8 | 24.8 ± 4.2 | 21.8 ± 0.2 |
| 2022EE | 37.4 | 21.2 ± 0.5 | 23.4 ± 0.4 | 26.2 ± 0.4 | 29.8 ± 0.8 | - | 24.4 ± 0.2 | 19.1 ± 0.4 | 21.2 ± 0.4 | 23.8 ± 0.4 | 27.1 ± 0.8 | - | 22.1 ± 0.2 |
| 2023 | 50.9 | 22.5 ± 1.2 | 23.2 ± 0.6 | 25.7 ± 0.5 | 28.1 ± 0.4 | 31.1 ± 0.5 | 27.2 ± 0.2 | 21.2 ± 1.2 | 21.3 ± 0.6 | 23.2 ± 0.5 | 25.3 ± 0.4 | 28.5 ± 0.5 | 24.7 ± 0.2 |
| 2023BPix | 51.3 | 19.8 ± 1.0 | 22.4 ± 0.6 | 25.1 ± 0.5 | 28.5 ± 0.4 | 31.2 ± 0.5 | 27.1 ± 0.2 | 17.5 ± 0.9 | 20.3 ± 0.5 | 22.7 ± 0.5 | 25.8 ± 0.4 | 28.5 ± 0.5 | 24.6 ± 0.2 |
| 2024 | 45.4 | 21.2 ± 0.8 | 23.4 ± 0.5 | 25.1 ± 0.4 | 27.3 ± 0.4 | 30.1 ± 1.7 | 25.4 ± 0.2 | 19.3 ± 0.8 | 21.2 ± 0.5 | 22.6 ± 0.4 | 24.6 ± 0.4 | 26.5 ± 1.7 | 22.9 ± 0.2 |
| five eras | 44.5 | 21.1 ± 0.3 | 23.2 ± 0.2 | 25.6 ± 0.2 | 28.2 ± 0.2 | 31.1 ± 0.3 | 25.7 ± 0.1 | 19.0 ± 0.3 | 21.0 ± 0.2 | 23.2 ± 0.2 | 25.5 ± 0.2 | 28.4 ± 0.3 | 23.2 ± 0.1 |

## 4Mu, 400 cm

| era | mean true interactions | all, < 30 | all, 30-40 | all, 40-50 | all, 50-60 | all, > 60 | all, every event | matched, < 30 | matched, 30-40 | matched, 40-50 | matched, 50-60 | matched, > 60 | matched, every event |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2022 | 37.4 | 11.7 ± 0.4 | 13.6 ± 0.4 | 17.0 ± 0.4 | 18.4 ± 0.8 | - | 14.7 ± 0.2 | 10.1 ± 0.4 | 11.5 ± 0.3 | 15.1 ± 0.4 | 16.0 ± 0.8 | - | 12.8 ± 0.2 |
| 2022EE | 37.4 | 12.3 ± 0.4 | 14.4 ± 0.4 | 16.5 ± 0.4 | 18.9 ± 0.8 | - | 15.0 ± 0.2 | 10.8 ± 0.4 | 12.1 ± 0.4 | 14.4 ± 0.4 | 16.6 ± 0.8 | - | 12.9 ± 0.2 |
| 2023 | 50.8 | 14.1 ± 1.1 | 13.3 ± 0.5 | 16.8 ± 0.5 | 18.6 ± 0.4 | 20.0 ± 0.5 | 17.5 ± 0.2 | 12.5 ± 1.1 | 11.4 ± 0.5 | 14.5 ± 0.5 | 16.1 ± 0.4 | 17.5 ± 0.5 | 15.2 ± 0.2 |
| 2023BPix | 51.5 | 13.8 ± 1.0 | 14.3 ± 0.6 | 16.2 ± 0.5 | 19.4 ± 0.4 | 21.6 ± 0.5 | 18.3 ± 0.2 | 11.9 ± 1.0 | 12.1 ± 0.5 | 13.9 ± 0.5 | 16.8 ± 0.4 | 18.6 ± 0.5 | 15.7 ± 0.2 |
| 2024 | 45.4 | 11.4 ± 0.7 | 13.9 ± 0.5 | 16.1 ± 0.4 | 18.2 ± 0.4 | 20.2 ± 1.8 | 16.1 ± 0.2 | 9.8 ± 0.7 | 11.9 ± 0.5 | 13.4 ± 0.4 | 15.7 ± 0.4 | 17.7 ± 1.7 | 13.8 ± 0.2 |
| five eras | 44.5 | 12.1 ± 0.3 | 13.9 ± 0.2 | 16.5 ± 0.2 | 18.7 ± 0.2 | 20.9 ± 0.4 | 16.3 ± 0.1 | 10.6 ± 0.2 | 11.8 ± 0.2 | 14.3 ± 0.2 | 16.2 ± 0.2 | 18.1 ± 0.3 | 14.1 ± 0.1 |

## 2Mu2E, 200 cm

| era | mean true interactions | all, < 30 | all, 30-40 | all, 40-50 | all, 50-60 | all, > 60 | all, every event | matched, < 30 | matched, 30-40 | matched, 40-50 | matched, 50-60 | matched, > 60 | matched, every event |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2022 | 37.5 | 21.8 ± 0.5 | 23.2 ± 0.4 | 24.0 ± 0.4 | 24.4 ± 0.8 | - | 23.2 ± 0.2 | 20.9 ± 0.5 | 22.2 ± 0.4 | 22.9 ± 0.4 | 23.7 ± 0.8 | - | 22.3 ± 0.2 |
| 2022EE | 37.4 | 21.5 ± 0.5 | 22.9 ± 0.4 | 24.0 ± 0.4 | 25.0 ± 0.8 | - | 23.2 ± 0.2 | 20.7 ± 0.5 | 21.9 ± 0.4 | 22.8 ± 0.4 | 24.0 ± 0.8 | - | 22.1 ± 0.2 |
| 2023 | 50.9 | 21.5 ± 1.2 | 22.9 ± 0.6 | 23.5 ± 0.5 | 24.7 ± 0.4 | 26.2 ± 0.5 | 24.4 ± 0.2 | 20.7 ± 1.2 | 22.1 ± 0.6 | 22.4 ± 0.5 | 23.6 ± 0.4 | 24.8 ± 0.5 | 23.3 ± 0.2 |
| 2023BPix | 51.3 | 21.5 ± 1.0 | 21.9 ± 0.6 | 23.6 ± 0.5 | 25.1 ± 0.4 | 26.5 ± 0.5 | 24.5 ± 0.2 | 20.4 ± 1.0 | 21.0 ± 0.6 | 22.5 ± 0.5 | 24.0 ± 0.4 | 25.3 ± 0.5 | 23.4 ± 0.2 |
| 2024 | 45.4 | 21.9 ± 0.8 | 21.8 ± 0.5 | 23.1 ± 0.4 | 24.0 ± 0.4 | 26.0 ± 1.8 | 23.1 ± 0.2 | 20.7 ± 0.8 | 20.9 ± 0.5 | 22.0 ± 0.4 | 23.0 ± 0.4 | 25.4 ± 1.7 | 22.1 ± 0.2 |
| five eras | 44.5 | 21.7 ± 0.3 | 22.7 ± 0.2 | 23.7 ± 0.2 | 24.6 ± 0.2 | 26.3 ± 0.3 | 23.7 ± 0.1 | 20.8 ± 0.3 | 21.7 ± 0.2 | 22.5 ± 0.2 | 23.5 ± 0.2 | 25.1 ± 0.3 | 22.6 ± 0.1 |

## 2Mu2E, 400 cm

| era | mean true interactions | all, < 30 | all, 30-40 | all, 40-50 | all, 50-60 | all, > 60 | all, every event | matched, < 30 | matched, 30-40 | matched, 40-50 | matched, 50-60 | matched, > 60 | matched, every event |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2022 | 37.4 | 11.4 ± 0.4 | 11.7 ± 0.4 | 12.9 ± 0.4 | 14.6 ± 0.8 | - | 12.3 ± 0.2 | 10.7 ± 0.4 | 11.0 ± 0.3 | 12.1 ± 0.4 | 13.4 ± 0.7 | - | 11.5 ± 0.2 |
| 2022EE | 37.5 | 11.4 ± 0.4 | 12.2 ± 0.4 | 13.2 ± 0.4 | 14.3 ± 0.8 | - | 12.5 ± 0.2 | 10.7 ± 0.4 | 11.3 ± 0.3 | 12.5 ± 0.4 | 13.4 ± 0.7 | - | 11.7 ± 0.2 |
| 2023 | 50.9 | 9.6 ± 1.0 | 12.3 ± 0.5 | 13.0 ± 0.4 | 14.3 ± 0.4 | 14.8 ± 0.5 | 13.6 ± 0.2 | 8.6 ± 0.9 | 11.4 ± 0.5 | 12.0 ± 0.4 | 13.3 ± 0.4 | 13.9 ± 0.5 | 12.6 ± 0.2 |
| 2023BPix | 51.4 | 12.6 ± 1.0 | 12.5 ± 0.5 | 12.6 ± 0.5 | 14.6 ± 0.4 | 15.3 ± 0.4 | 13.9 ± 0.2 | 11.3 ± 0.9 | 11.9 ± 0.5 | 11.5 ± 0.4 | 13.7 ± 0.4 | 14.3 ± 0.4 | 13.0 ± 0.2 |
| 2024 | 45.5 | 11.5 ± 0.7 | 12.9 ± 0.5 | 13.2 ± 0.4 | 14.1 ± 0.4 | 12.4 ± 1.5 | 13.3 ± 0.2 | 10.5 ± 0.7 | 12.2 ± 0.5 | 12.4 ± 0.4 | 13.1 ± 0.4 | 11.8 ± 1.4 | 12.5 ± 0.2 |
| five eras | 44.6 | 11.4 ± 0.3 | 12.2 ± 0.2 | 13.0 ± 0.2 | 14.3 ± 0.2 | 14.9 ± 0.3 | 13.1 ± 0.1 | 10.6 ± 0.2 | 11.4 ± 0.2 | 12.2 ± 0.2 | 13.3 ± 0.2 | 14.0 ± 0.3 | 12.3 ± 0.1 |

A bin with fewer than 100 events is not shown.

## Do the eras agree at equal pileup?

χ² of one common efficiency for the five eras, over all events (4 degrees of freedom) and within each bin of true interactions (bins of an era with at least 100 events). p: probability of a larger χ².

| channel | decay length [cm] | all, every event: χ² / dof | p | all, within pileup bins | p | matched, every event | p | matched, within pileup bins | p |
|---|---|---|---|---|---|---|---|---|---|
| 4Mu | 200 | 153.5 / 4 | 3.6e-32 | 26.9 / 19 | 0.11 | 144.4 / 4 | 3.2e-30 | 32.3 / 19 | 0.029 |
| 4Mu | 400 | 179.8 / 4 | 8.1e-38 | 25.9 / 18 | 0.1 | 146.7 / 4 | 1e-30 | 28.6 / 18 | 0.054 |
| 2Mu2E | 200 | 34.2 / 4 | 6.9e-07 | 14.1 / 18 | 0.72 | 30.3 / 4 | 4.3e-06 | 13.7 / 18 | 0.75 |
| 2Mu2E | 400 | 43.7 / 4 | 7.5e-09 | 14.9 / 18 | 0.67 | 36.4 / 4 | 2.4e-07 | 16.7 / 18 | 0.55 |

## The eras at the mean pileup of each bin

No criterion; added after the results above were read, because the mean number of true interactions within a bin differs between the eras, so that the χ² within pileup bins compares them at nearly but not exactly equal pileup. The efficiency of each era in each bin of true interactions (the bins of the χ² above) is fitted with a weighted least-squares straight line against that era's mean number of true interactions in the bin, with binomial errors: (i) one line for all eras, (ii) a common slope with an intercept of its own for each era.

Decrease: χ² of (i) minus χ² of (ii), for the 4 added parameters; p: probability of a larger decrease. Offsets: the intercept of each era in (ii) minus the mean of the five intercepts weighted by the summed weights of the era's points, in percentage points; with the common slope, the difference of two offsets is the difference of the two eras at equal pileup.

| channel | decay length [cm] | muon lepton jets | (i) one line: χ² / ndf | (ii) one intercept per era: χ² / ndf | decrease of χ² | p | offset, 2022 | offset, 2022EE | offset, 2023 | offset, 2023BPix | offset, 2024 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4Mu | 200 | all | 34.4 / 22 | 21.3 / 18 | 13.0 | 0.011 | +0.34 | +0.59 | -0.11 | -0.35 | -0.51 |
| 4Mu | 200 | matched | 39.2 / 22 | 26.0 / 18 | 13.2 | 0.01 | +0.29 | +0.55 | -0.01 | -0.33 | -0.53 |
| 4Mu | 400 | all | 28.3 / 21 | 20.2 / 17 | 8.0 | 0.09 | -0.03 | +0.33 | -0.25 | +0.34 | -0.38 |
| 4Mu | 400 | matched | 37.6 / 21 | 28.5 / 17 | 9.1 | 0.06 | +0.08 | +0.34 | -0.17 | +0.22 | -0.48 |
| 2Mu2E | 200 | all | 17.0 / 21 | 6.0 / 17 | 11.0 | 0.026 | +0.40 | +0.30 | -0.08 | +0.00 | -0.63 |
| 2Mu2E | 200 | matched | 16.6 / 21 | 5.4 / 17 | 11.2 | 0.025 | +0.45 | +0.25 | -0.08 | -0.02 | -0.61 |
| 2Mu2E | 400 | all | 17.0 / 21 | 15.1 / 17 | 1.9 | 0.75 | -0.17 | +0.05 | -0.15 | +0.15 | +0.12 |
| 2Mu2E | 400 | matched | 19.0 / 21 | 16.4 / 17 | 2.6 | 0.63 | -0.13 | +0.14 | -0.22 | +0.11 | +0.12 |

Sum of the decreases over the four combinations of channel and decay length (16 added parameters): all, 34.0 (p = 0.0054); matched, 36.0 (p = 0.0029). The two sums share their events.

Mean number of true interactions of all samples in the bins 50-60 and > 60: 2022 53.0 and 61.9, 2022EE 53.0 and 61.8, 2023 55.2 and 65.1, 2023BPix 55.4 and 65.4, 2024 53.9 and 61.9.

## Slope against pileup

Weighted straight-line fit of the efficiency against the mean number of true interactions of the five bins, eras pooled: percentage points per 10 interactions. *Within eras*: one slope with an offset of its own for each era, so that a difference between the eras cannot enter it.

| channel | decay length [cm] | muon lepton jets | all samples | all samples, within eras | v2 | this production | MDp 0.25 GeV | MDp 1.2 GeV | MDp 5 GeV | MBs 200 GeV | MBs 500 GeV | MBs 800 GeV | MBs 1000 GeV |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4Mu | 200 | all | +2.51 ± 0.09 | +2.64 ± 0.10 | +2.51 ± 0.13 | +2.51 ± 0.13 | +2.49 ± 0.15 | +2.42 ± 0.16 | +2.62 ± 0.17 | +3.86 ± 0.21 | +2.59 ± 0.18 | +2.19 ± 0.17 | +1.79 ± 0.16 |
| 4Mu | 200 | matched | +2.31 ± 0.09 | +2.43 ± 0.10 | +2.27 ± 0.12 | +2.36 ± 0.12 | +2.29 ± 0.14 | +2.22 ± 0.15 | +2.43 ± 0.16 | +3.62 ± 0.21 | +2.47 ± 0.17 | +1.93 ± 0.16 | +1.63 ± 0.16 |
| 4Mu | 400 | all | +2.28 ± 0.09 | +2.31 ± 0.10 | +2.47 ± 0.12 | +2.09 ± 0.12 | +2.01 ± 0.14 | +2.35 ± 0.15 | +2.48 ± 0.16 | +3.52 ± 0.22 | +2.44 ± 0.18 | +1.75 ± 0.16 | +1.79 ± 0.15 |
| 4Mu | 400 | matched | +2.00 ± 0.08 | +2.05 ± 0.10 | +2.20 ± 0.12 | +1.80 ± 0.12 | +1.70 ± 0.13 | +2.06 ± 0.14 | +2.26 ± 0.16 | +3.26 ± 0.21 | +2.10 ± 0.17 | +1.47 ± 0.15 | +1.55 ± 0.14 |
| 2Mu2E | 200 | all | +1.10 ± 0.09 | +1.18 ± 0.10 | +1.14 ± 0.13 | +1.05 ± 0.13 | +1.13 ± 0.15 | +1.03 ± 0.16 | +1.13 ± 0.15 | +1.41 ± 0.21 | +1.04 ± 0.18 | +0.94 ± 0.17 | +1.09 ± 0.17 |
| 2Mu2E | 200 | matched | +1.02 ± 0.09 | +1.11 ± 0.10 | +1.05 ± 0.12 | +0.99 ± 0.13 | +1.04 ± 0.15 | +0.97 ± 0.16 | +1.06 ± 0.15 | +1.36 ± 0.21 | +0.95 ± 0.18 | +0.87 ± 0.17 | +1.00 ± 0.16 |
| 2Mu2E | 400 | all | +0.96 ± 0.08 | +0.95 ± 0.10 | +0.98 ± 0.12 | +0.93 ± 0.12 | +0.85 ± 0.14 | +1.03 ± 0.15 | +1.00 ± 0.14 | +0.78 ± 0.20 | +1.02 ± 0.16 | +1.04 ± 0.15 | +0.93 ± 0.15 |
| 2Mu2E | 400 | matched | +0.89 ± 0.08 | +0.91 ± 0.09 | +0.92 ± 0.11 | +0.86 ± 0.11 | +0.72 ± 0.14 | +1.03 ± 0.14 | +0.93 ± 0.14 | +0.78 ± 0.20 | +0.99 ± 0.16 | +1.02 ± 0.15 | +0.75 ± 0.15 |
