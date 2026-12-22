# Muon objects near generated muons at 200 and 400 cm, against pileup and the place of the decay

Written by `lj_pileup_muons.py report` from `lj_pileup_muons.json.gz` (code commit 22a06290): the events of `lj_pileup.md`, both productions. Unit: the positive muon of each dark photon that decays to muons, in events inside the acceptance of the 2018 generator filter, 880,625 muons. No criterion; added after B9 was read, to find where the rise of the lepton-jet efficiency with pileup comes from.

A muon object is *near* if it lies within ΔR < 0.4 of the generated muon. PF muon and DSA muon: the muon objects of the real selection (PF: loose ID, pT > 5 GeV; DSA: pT > 10 GeV, displaced ID, and fewer than 34% of its segments shared with its best-matched muon of the Muon collection, whether or not that muon passes the PF selection; both |η| < 2.4). Vertex: where the dark photon decays; ρ is the transverse radius, and *outside the tracker* means ρ ≥ 110 cm or |z| ≥ 280 cm, where a muon leaves no hit in the silicon tracker. Fractions in %, errors binomial, both productions together.


## Generated muons with a PF muon near, in bins of the number of true interactions

| vertex | generated muons | < 30 | 30-40 | 40-50 | 50-60 | > 60 | all | slope [points per 10 interactions] |
|---|---|---|---|---|---|---|---|---|
| ρ < 10 cm | 47,561 | 99.2 ± 0.1 | 99.1 ± 0.1 | 98.9 ± 0.1 | 99.0 ± 0.1 | 98.7 ± 0.2 | 99.0 ± 0.0 | -0.10 ± 0.04 |
| ρ 10-60 cm | 198,099 | 88.3 ± 0.2 | 88.1 ± 0.1 | 88.2 ± 0.1 | 87.7 ± 0.2 | 87.8 ± 0.2 | 88.0 ± 0.1 | -0.16 ± 0.06 |
| ρ 60-110 cm | 135,441 | 11.5 ± 0.2 | 14.9 ± 0.2 | 18.9 ± 0.2 | 22.9 ± 0.2 | 28.0 ± 0.4 | 18.9 ± 0.1 | +4.05 ± 0.09 |
| outside the tracker, ρ < 300 cm | 326,259 | 3.3 ± 0.1 | 6.2 ± 0.1 | 9.4 ± 0.1 | 12.5 ± 0.1 | 16.8 ± 0.2 | 9.4 ± 0.1 | +3.23 ± 0.04 |
| outside the tracker, ρ ≥ 300 cm | 173,265 | 2.1 ± 0.1 | 3.8 ± 0.1 | 6.0 ± 0.1 | 8.2 ± 0.1 | 10.7 ± 0.2 | 6.0 ± 0.1 | +2.13 ± 0.04 |

## Generated muons with a DSA muon near, in bins of the number of true interactions

| vertex | generated muons | < 30 | 30-40 | 40-50 | 50-60 | > 60 | all | slope [points per 10 interactions] |
|---|---|---|---|---|---|---|---|---|
| ρ < 10 cm | 47,561 | 5.2 ± 0.3 | 6.1 ± 0.2 | 6.8 ± 0.2 | 6.6 ± 0.2 | 7.2 ± 0.4 | 6.4 ± 0.1 | +0.45 ± 0.09 |
| ρ 10-60 cm | 198,099 | 18.5 ± 0.2 | 20.1 ± 0.2 | 20.8 ± 0.2 | 21.7 ± 0.2 | 23.2 ± 0.3 | 20.8 ± 0.1 | +1.07 ± 0.08 |
| ρ 60-110 cm | 135,441 | 21.3 ± 0.3 | 22.5 ± 0.2 | 25.2 ± 0.2 | 26.5 ± 0.2 | 29.6 ± 0.4 | 24.8 ± 0.1 | +2.05 ± 0.10 |
| outside the tracker, ρ < 300 cm | 326,259 | 15.3 ± 0.2 | 17.1 ± 0.1 | 18.4 ± 0.1 | 19.8 ± 0.1 | 21.3 ± 0.2 | 18.3 ± 0.1 | +1.49 ± 0.06 |
| outside the tracker, ρ ≥ 300 cm | 173,265 | 4.9 ± 0.1 | 5.8 ± 0.1 | 6.4 ± 0.1 | 7.3 ± 0.1 | 8.0 ± 0.2 | 6.5 ± 0.1 | +0.77 ± 0.05 |

## Generated muons with a PF or DSA muon near, in bins of the number of true interactions

| vertex | generated muons | < 30 | 30-40 | 40-50 | 50-60 | > 60 | all | slope [points per 10 interactions] |
|---|---|---|---|---|---|---|---|---|
| ρ < 10 cm | 47,561 | 99.5 ± 0.1 | 99.4 ± 0.1 | 99.2 ± 0.1 | 99.2 ± 0.1 | 98.9 ± 0.1 | 99.3 ± 0.0 | -0.11 ± 0.03 |
| ρ 10-60 cm | 198,099 | 91.4 ± 0.2 | 91.2 ± 0.1 | 91.5 ± 0.1 | 91.5 ± 0.1 | 91.5 ± 0.2 | 91.4 ± 0.1 | +0.06 ± 0.05 |
| ρ 60-110 cm | 135,441 | 27.7 ± 0.3 | 31.0 ± 0.3 | 35.5 ± 0.2 | 39.1 ± 0.3 | 44.4 ± 0.4 | 35.2 ± 0.1 | +4.16 ± 0.11 |
| outside the tracker, ρ < 300 cm | 326,259 | 17.2 ± 0.2 | 20.9 ± 0.1 | 24.3 ± 0.1 | 27.6 ± 0.2 | 31.6 ± 0.3 | 24.1 ± 0.1 | +3.57 ± 0.06 |
| outside the tracker, ρ ≥ 300 cm | 173,265 | 6.6 ± 0.2 | 8.7 ± 0.1 | 11.0 ± 0.1 | 13.6 ± 0.2 | 16.2 ± 0.3 | 11.1 ± 0.1 | +2.43 ± 0.06 |

A bin with fewer than 100 muons is not shown; a slope needs three bins with at least 10 muons with and 10 without the object.

## The PF muons near the generated muons

Of the generated muons with a PF muon near, the nearest one. A track that points to the primary vertex has |dz| far below 0.5 cm; the last two columns give the fraction of generated muons with a DSA muon near, among those with and without a PF muon near.

| vertex | with a PF muon near | global [%] | with pixel hits [%] | mean number of tracker layers | \|dz\| > 0.5 cm [%] | inner-track pT below half the generated pT [%] | DSA muon near, with a PF muon [%] | without [%] |
|---|---|---|---|---|---|---|---|---|
| ρ < 10 cm | 47,081 | 89.6 ± 0.1 | 96.9 ± 0.1 | 12.0 | 12.6 ± 0.2 | 5.1 ± 0.1 | 6.2 ± 0.1 | 27.3 ± 2.0 |
| ρ 10-60 cm | 174,403 | 96.5 ± 0.0 | 21.2 ± 0.1 | 8.3 | 58.1 ± 0.1 | 12.8 ± 0.1 | 19.8 ± 0.1 | 28.2 ± 0.3 |
| ρ 60-110 cm | 25,618 | 99.1 ± 0.1 | 38.7 ± 0.3 | 5.9 | 88.9 ± 0.2 | 36.1 ± 0.3 | 45.1 ± 0.3 | 20.1 ± 0.1 |
| outside the tracker, ρ < 300 cm | 30,514 | 99.2 ± 0.1 | 61.3 ± 0.3 | 5.6 | 94.5 ± 0.1 | 51.6 ± 0.3 | 38.0 ± 0.3 | 16.3 ± 0.1 |
| outside the tracker, ρ ≥ 300 cm | 10,382 | 99.5 ± 0.1 | 61.1 ± 0.5 | 5.5 | 95.5 ± 0.2 | 58.1 ± 0.5 | 22.9 ± 0.4 | 5.4 ± 0.1 |

## The eras at equal pileup

No criterion; added after the results above were read. For the fraction of generated muons with a PF muon near and the fraction with a DSA muon near, in each vertex class: χ² of one common fraction for the five eras within each bin of true interactions (bins of an era with at least 100 muons), summed over the bins. p: probability of a larger χ².

| vertex | PF muon: χ² / dof | p | DSA muon: χ² / dof | p |
|---|---|---|---|---|
| ρ < 10 cm | 14.5 / 18 | 0.69 | 12.3 / 18 | 0.83 |
| ρ 10-60 cm | 39.5 / 20 | 0.0058 | 31.5 / 20 | 0.049 |
| ρ 60-110 cm | 47.7 / 18 | 0.00017 | 21.6 / 18 | 0.25 |
| outside the tracker, ρ < 300 cm | 100.4 / 20 | 1.1e-12 | 22.5 / 20 | 0.31 |
| outside the tracker, ρ ≥ 300 cm | 50.9 / 18 | 5.6e-05 | 19.6 / 18 | 0.36 |

Generated muons with a PF muon near, outside the tracker, ρ < 300 cm, per era:

| era | < 30 | 30-40 | 40-50 | 50-60 | > 60 | all |
|---|---|---|---|---|---|---|
| 2022 | 3.3 ± 0.1 | 6.5 ± 0.2 | 10.1 ± 0.2 | 12.9 ± 0.4 | 17.9 ± 2.9 | 7.5 ± 0.1 |
| 2022EE | 3.3 ± 0.1 | 6.6 ± 0.2 | 9.8 ± 0.2 | 13.9 ± 0.5 | 20.0 ± 3.3 | 7.5 ± 0.1 |
| 2023 | 3.7 ± 0.4 | 5.9 ± 0.2 | 9.1 ± 0.2 | 12.6 ± 0.2 | 16.6 ± 0.3 | 11.3 ± 0.1 |
| 2023BPix | 3.3 ± 0.3 | 5.6 ± 0.2 | 8.9 ± 0.2 | 12.9 ± 0.2 | 17.0 ± 0.3 | 11.6 ± 0.1 |
| 2024 | 3.3 ± 0.2 | 5.6 ± 0.2 | 8.9 ± 0.2 | 11.5 ± 0.2 | 14.6 ± 1.0 | 8.9 ± 0.1 |
| five eras | 3.3 ± 0.1 | 6.2 ± 0.1 | 9.4 ± 0.1 | 12.5 ± 0.1 | 16.8 ± 0.2 | 9.4 ± 0.1 |

## The two productions

Fractions over all pileup, and this production - v2 in units of the binomial error of the pooled fraction. χ²: the same difference in every bin of true interactions and vertex class with at least 10 muons with and 10 without the object in the two productions together.

| vertex | PF muon: v2 [%] | this production [%] | n σ | DSA muon: v2 [%] | this production [%] | n σ | PF or DSA muon: v2 [%] | this production [%] | n σ |
|---|---|---|---|---|---|---|---|---|---|
| ρ < 10 cm | 98.92 | 99.07 | +1.6 | 6.48 | 6.40 | -0.3 | 99.24 | 99.30 | +0.8 |
| ρ 10-60 cm | 87.98 | 88.10 | +0.8 | 20.98 | 20.62 | -2.0 | 91.37 | 91.45 | +0.7 |
| ρ 60-110 cm | 18.76 | 19.07 | +1.5 | 24.81 | 24.87 | +0.2 | 35.15 | 35.30 | +0.6 |
| outside the tracker, ρ < 300 cm | 9.31 | 9.39 | +0.8 | 18.40 | 18.25 | -1.1 | 24.18 | 24.07 | -0.7 |
| outside the tracker, ρ ≥ 300 cm | 6.04 | 5.95 | -0.8 | 6.60 | 6.30 | -2.5 | 11.19 | 10.95 | -1.6 |

- PF muon: χ² = 18.3 / 25, p = 0.828
- DSA muon: χ² = 33.1 / 25, p = 0.129
- PF or DSA muon: χ² = 19.2 / 25, p = 0.785

The veto of the DSA muon reads `DSAMuon_muonMatch1`, which the two ntuples define differently: v2 stores the number of segments that the central algorithm finds shared with the muon, this production the count of the SIDM ntuple's geometric definition (branch description in the file). The segment count in the denominator is v2's definition in both. Before the veto (a DSA muon with pT, |η| and the ID near), and the fraction of those generated muons that keep a DSA muon near after it:

| vertex | before the veto: v2 [%] | this production [%] | n σ | of these, after the veto: v2 [%] | this production [%] | n σ |
|---|---|---|---|---|---|---|
| ρ < 10 cm | 78.42 | 78.39 | -0.1 | 8.26 | 8.16 | -0.3 |
| ρ 10-60 cm | 76.21 | 76.28 | +0.4 | 27.52 | 27.03 | -2.2 |
| ρ 60-110 cm | 75.63 | 75.76 | +0.5 | 32.80 | 32.82 | +0.1 |
| outside the tracker, ρ < 300 cm | 61.43 | 61.36 | -0.4 | 29.95 | 29.75 | -1.0 |
| outside the tracker, ρ ≥ 300 cm | 36.06 | 35.76 | -1.3 | 18.31 | 17.62 | -2.2 |
| all | 62.86 | 62.81 | -0.5 | 27.04 | 26.76 | -2.4 |
