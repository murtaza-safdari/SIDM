# Position test of the generator's unweighting

Written by `pos_scan.py report` from `pos_scan.json.gz` (code commit 778f8b9d), `lhe_passes.json.gz` and `unwgt_sequence.py`. The test, its two differences D and E and their readings were fixed in the README of the study on 2026-12-22, before the scan of this page was run. Every number here is from the LHE record: the events whose four leptons pass pT > 4 GeV, |η| < 2.4 and both (*kin*), and the rapidity |y| of the bound state, as `lhe_cuts.py` takes them. The position of an event is its event number, which is its place in the gridpack's LHE file (README).

Read: 32,640 files of the two productions in the five eras, binned by 20 positions. Every file numbers its events from 1 to its number of events, each once. The sums of a file over its positions equal the row of an earlier scan of the LHE record in all 18,960 comparisons of this production and 16,080 comparisons of v2 (`lhe_passes_events.json.gz`, `lhe_passes_weights.json.gz`, `lhe_cuts.json.gz`; counts equal, sums of |y| within 0.005).

## What the sequence predicts

`unwgt_sequence.py` reproduces the values against which MadEvent accepts its points, the same in every run. Inputs, gridpack 2Mu2E MBs-500 MDp-1.2: the mean of w / (10 twgt) over the non-zero points of pass 1 is 0.2524 (1009.6 summed over the 4,000 points, from the logs of the 7 independent first passes) and 2.466 times that of later passes; the relative spread of the weights is 0.495 ± 0.027 (scatter of the cross sections of 200 runs of 500 events). Check: the first passes wrote 0.9618 ± 0.0041 of that sum, the sequence gives 0.9647 (gamma) and 0.9646 (log-normal), and independent values give 1.000 ± 0.010; the third passes wrote 0.9976 ± 0.0042 of theirs, against 1.0023 and 1.0024. Predicted variance of the number of events of pass 1: 267 and 256, against 692 for independent values.

Differences in the mean weight of the events, in percent of the mean weight of an exact unweighted sample (gamma / log-normal), with the spread of each gridpack and a largest weight of the run of 1.129 times the target (the target, on this page: the weight above which a pass keeps every point, 10 twgt in the code):

| | gridpack run by hand | mean of the 24 gridpacks | smallest and largest of the 24 |
|---|---|---|---|
| positions 1-200 - positions 241-440, chunk of 500 events (D) | +2.18 / +2.50 | +1.72 / +1.90 | +0.70 and +2.58 |
| positions 801-900 - the other positions, chunk of three passes (E) | -2.99 / -3.33 | -2.43 / -2.64 | -3.33 and -0.91 |
| chunk of 500 events - chunk of three passes | +0.18 / +0.26 | +0.10 / +0.16 | -0.03 and +0.27 |

The spread of the weights, over the non-zero points, lies between 0.25 and 0.50 of the mean in the 24 gridpacks. For a largest weight of 1 and of 1.3 times the target the first row of the gridpack run by hand reads +1.97 / +2.14 and +1.84 / +1.96, and the third +0.22 / +0.29 and -0.03 / -0.00.

## D and E

An exact unweighting gives zero in every cell. *First part*, *second part*: positions 1-200 and 241-440 for D, positions 801-900 and the other positions for E. Errors are binomial within the gridpacks, for |y| from its variance. The class of several passes holds an unknown share of runs of two MadEvent jobs (one of the six runs of 1,000 events made by hand, `lhe_passes.md`); their last positions, about 170 of 1,000 in that run, hold events of a first job that stopped after pass 1, and the prediction for E, made for a job of three passes, does not apply to them.

| chunks | number | events, first part | events, second part | kin [points] (n σ) | pT cut [points] (n σ) | \|η\| cut [points] (n σ) | mean \|y\| (n σ) |
|---|---|---|---|---|---|---|---|
| D, v2: chunks of 500 events | 6,720 | 1,344,000 | 1,344,000 | +0.254 ± 0.050 (+5.1) | -0.190 ± 0.035 (-5.4) | +0.420 ± 0.045 (+9.3) | -0.0095 ± 0.0008 (-12.2) |
| D, this production: chunks of 500 events | 6,720 | 1,344,000 | 1,344,000 | +0.208 ± 0.050 (+4.1) | -0.214 ± 0.035 (-6.1) | +0.389 ± 0.045 (+8.6) | -0.0090 ± 0.0008 (-11.6) |
| **D, the two productions together** | 13,440 | 2,688,000 | 2,688,000 | +0.231 ± 0.036 (+6.5) | -0.202 ± 0.025 (-8.1) | +0.404 ± 0.032 (+12.7) | -0.0093 ± 0.0006 (-16.8) |
| **E, this production: chunks of 1,000 events of several passes** | 7,331 | 733,100 | 6,597,900 | -0.137 ± 0.051 (-2.7) | +0.389 ± 0.036 (+10.9) | -0.504 ± 0.046 (-11.0) | +0.0150 ± 0.0008 (+19.0) |
| E, v2: all chunks of 1,000 events (for description) | 9,600 | 960,000 | 8,640,000 | -0.073 ± 0.044 (-1.6) | +0.231 ± 0.031 (+7.5) | -0.315 ± 0.040 (-7.9) | +0.0085 ± 0.0007 (+12.3) |
| E, this production: chunks of 1,000 events of one pass (for description) | 2,126 | 212,600 | 1,913,400 | +0.487 ± 0.093 (+5.3) | +0.062 ± 0.063 (+1.0) | +0.394 ± 0.083 (+4.7) | -0.0092 ± 0.0014 (-6.4) |

**Reading, by the rules fixed in the README.** The four numbers: D in kin +6.5σ, D in |y| -16.8σ, E in kin -2.7σ, E in |y| +19.0σ. D in kin, D in |y|, E in |y| lie beyond 3σ: the stretch of the sequence that accepted the events shapes them. 
Change of kin per percent of mean weight (gamma / log-normal, the predicted differences of the 24 gridpacks averaged): from D +0.134 ± 0.021 / +0.122 ± 0.019 points, from E +0.056 ± 0.021 / +0.052 ± 0.019 points. With the 0.10 / 0.16% between the chunk sizes, a dependence linear in the weight makes +0.0138 ± 0.0021 / +0.0195 ± 0.0030 points (from D) and +0.0058 ± 0.0022 / +0.0084 ± 0.0031 points (from E) of the chunk-size difference in kin, which finding 6 of the README gives as -0.107 ± 0.031 points: -13 to -18% of it from D and -5 to -8% from E. All four numbers have the sign opposite to the one that the README derives for a dependence linear in the weight that made the chunk-size differences (D negative in kin and positive in |y|, E the reverse). 

## For description

No reading was fixed for the tables below.

### D by production, channel, era and dark-photon mass

| chunks | number | events, first part | events, second part | kin [points] (n σ) | pT cut [points] (n σ) | \|η\| cut [points] (n σ) | mean \|y\| (n σ) |
|---|---|---|---|---|---|---|---|
| v2, 4Mu | 3,360 | 672,000 | 672,000 | +0.296 ± 0.070 (+4.3) | -0.133 ± 0.045 (-2.9) | +0.423 ± 0.064 (+6.6) | -0.0094 ± 0.0011 (-8.6) |
| v2, 2Mu2E | 3,360 | 672,000 | 672,000 | +0.212 ± 0.072 (+2.9) | -0.248 ± 0.054 (-4.6) | +0.418 ± 0.064 (+6.5) | -0.0096 ± 0.0011 (-8.7) |
| this production, 4Mu | 3,360 | 672,000 | 672,000 | +0.304 ± 0.070 (+4.4) | -0.127 ± 0.045 (-2.8) | +0.440 ± 0.064 (+6.9) | -0.0087 ± 0.0011 (-7.9) |
| this production, 2Mu2E | 3,360 | 672,000 | 672,000 | +0.111 ± 0.073 (+1.5) | -0.301 ± 0.054 (-5.6) | +0.338 ± 0.064 (+5.3) | -0.0093 ± 0.0011 (-8.5) |
| both, 2022 | 2,688 | 537,600 | 537,600 | +0.199 ± 0.079 (+2.5) | -0.170 ± 0.056 (-3.1) | +0.336 ± 0.071 (+4.7) | -0.0090 ± 0.0012 (-7.3) |
| both, 2022EE | 2,688 | 537,600 | 537,600 | +0.254 ± 0.079 (+3.2) | -0.219 ± 0.056 (-3.9) | +0.459 ± 0.071 (+6.4) | -0.0113 ± 0.0012 (-9.2) |
| both, 2023 | 2,688 | 537,600 | 537,600 | +0.114 ± 0.079 (+1.4) | -0.283 ± 0.056 (-5.1) | +0.316 ± 0.071 (+4.4) | -0.0097 ± 0.0012 (-7.9) |
| both, 2023BPix | 2,688 | 537,600 | 537,600 | +0.342 ± 0.079 (+4.3) | -0.137 ± 0.056 (-2.5) | +0.465 ± 0.071 (+6.5) | -0.0080 ± 0.0012 (-6.5) |
| both, 2024 | 2,688 | 537,600 | 537,600 | +0.244 ± 0.079 (+3.1) | -0.202 ± 0.056 (-3.6) | +0.446 ± 0.072 (+6.2) | -0.0083 ± 0.0012 (-6.8) |
| both, MDp = 0.25 GeV (predicted difference in mean weight +1.15 / +1.19%) | 4,480 | 896,000 | 896,000 | +0.356 ± 0.058 (+6.2) | -0.100 ± 0.029 (-3.4) | +0.428 ± 0.055 (+7.8) | -0.0095 ± 0.0010 (-9.9) |
| both, MDp = 1.2 GeV (predicted difference in mean weight +2.01 / +2.26%) | 4,480 | 896,000 | 896,000 | +0.166 ± 0.062 (+2.7) | -0.266 ± 0.046 (-5.8) | +0.389 ± 0.055 (+7.0) | -0.0097 ± 0.0010 (-10.2) |
| both, MDp = 5 GeV (predicted difference in mean weight +2.00 / +2.25%) | 4,480 | 896,000 | 896,000 | +0.171 ± 0.065 (+2.6) | -0.241 ± 0.051 (-4.7) | +0.397 ± 0.056 (+7.1) | -0.0086 ± 0.0010 (-9.0) |

### E by channel and era, this production's chunks of several passes

| chunks | number | events, first part | events, second part | kin [points] (n σ) | pT cut [points] (n σ) | \|η\| cut [points] (n σ) | mean \|y\| (n σ) |
|---|---|---|---|---|---|---|---|
| 4Mu | 3,807 | 380,700 | 3,426,300 | -0.239 ± 0.069 (-3.4) | +0.283 ± 0.045 (+6.3) | -0.519 ± 0.064 (-8.1) | +0.0153 ± 0.0011 (+13.9) |
| 2Mu2E | 3,524 | 352,400 | 3,171,600 | -0.027 ± 0.075 (-0.4) | +0.504 ± 0.056 (+8.9) | -0.487 ± 0.066 (-7.4) | +0.0147 ± 0.0011 (+12.9) |
| 2022 | 1,475 | 147,500 | 1,327,500 | -0.166 ± 0.113 (-1.5) | +0.350 ± 0.079 (+4.4) | -0.449 ± 0.102 (-4.4) | +0.0156 ± 0.0018 (+8.9) |
| 2022EE | 1,486 | 148,600 | 1,337,400 | +0.057 ± 0.114 (+0.5) | +0.419 ± 0.080 (+5.2) | -0.342 ± 0.102 (-3.3) | +0.0133 ± 0.0018 (+7.6) |
| 2023 | 1,471 | 147,100 | 1,323,900 | -0.129 ± 0.114 (-1.1) | +0.423 ± 0.080 (+5.3) | -0.492 ± 0.102 (-4.8) | +0.0135 ± 0.0018 (+7.7) |
| 2023BPix | 1,456 | 145,600 | 1,310,400 | -0.274 ± 0.114 (-2.4) | +0.339 ± 0.081 (+4.2) | -0.608 ± 0.103 (-5.9) | +0.0169 ± 0.0018 (+9.5) |
| 2024 | 1,443 | 144,300 | 1,298,700 | -0.178 ± 0.115 (-1.5) | +0.413 ± 0.081 (+5.1) | -0.633 ± 0.104 (-6.1) | +0.0157 ± 0.0018 (+8.8) |

### D chunk by chunk

Per chunk of 500 events, (events passing both cuts in the first part) - (in the second part), against the binomial scatter of its sample (the fraction of the sample's chunks of 500 events in the two parts together):

| production | chunks | χ² / chunks | p | mean difference [events of 200] |
|---|---|---|---|---|
| v2 | 6,720 | 6636.8 / 6,720 | 0.76 | +0.507 |
| this production | 6,720 | 6824.7 / 6,720 | 0.18 | +0.416 |

The χ² is taken around zero, so a common shift adds to it; a value near the number of chunks says that the chunks scatter as independent events do.

### By 20 positions, chunks of 500 events

kin and mean |y| of the events at the positions, minus those of all positions of the chunks. *Predicted*: the mean weight of the events at the positions, minus that of an exact sample, in percent, for the gridpack run by hand (mean of the two shapes) and a largest weight of the run of 1 and of 1.129 times the target; the positions shift with the largest weight, which differs from run to run and is not known for a chunk.

| positions | predicted, largest weight 1 [%] | predicted, largest weight 1.129 [%] | kin, both productions [points] | kin, v2 | kin, this production | \|y\|, both productions |
|---|---|---|---|---|---|---|
| 1-20 | +5.08 | +3.31 | -0.006 ± 0.078 | +0.093 ± 0.110 | -0.105 ± 0.110 | -0.0102 ± 0.0012 |
| 21-40 | -2.00 | +1.09 | -0.709 ± 0.078 | -0.752 ± 0.110 | -0.666 ± 0.110 | +0.0189 ± 0.0012 |
| 41-60 | +3.85 | +1.70 | +0.143 ± 0.078 | +0.119 ± 0.110 | +0.166 ± 0.110 | -0.0182 ± 0.0012 |
| 61-80 | +3.02 | +3.03 | +0.504 ± 0.078 | +0.542 ± 0.110 | +0.465 ± 0.110 | -0.0217 ± 0.0012 |
| 81-100 | +1.27 | -0.69 | +0.088 ± 0.078 | +0.116 ± 0.110 | +0.060 ± 0.110 | -0.0022 ± 0.0012 |
| 101-120 | -1.12 | -1.37 | +0.072 ± 0.078 | +0.089 ± 0.110 | +0.054 ± 0.110 | +0.0008 ± 0.0012 |
| 121-140 | -2.02 | +6.56 | +0.299 ± 0.078 | +0.449 ± 0.110 | +0.149 ± 0.110 | -0.0078 ± 0.0012 |
| 141-160 | +6.98 | +2.28 | +0.567 ± 0.078 | +0.574 ± 0.110 | +0.560 ± 0.110 | -0.0285 ± 0.0012 |
| 161-180 | +2.48 | -0.52 | +0.499 ± 0.078 | +0.410 ± 0.110 | +0.588 ± 0.110 | -0.0106 ± 0.0012 |
| 181-200 | +1.59 | -0.99 | +0.265 ± 0.078 | +0.240 ± 0.110 | +0.290 ± 0.110 | -0.0065 ± 0.0012 |
| 201-220 | -0.73 | +0.61 | +0.143 ± 0.078 | +0.222 ± 0.110 | +0.065 ± 0.110 | +0.0025 ± 0.0012 |
| 221-240 | -0.73 | -4.66 | +0.347 ± 0.078 | +0.173 ± 0.110 | +0.521 ± 0.110 | -0.0010 ± 0.0012 |
| 241-260 | -3.36 | -3.97 | -0.053 ± 0.078 | -0.154 ± 0.110 | +0.048 ± 0.110 | +0.0084 ± 0.0012 |
| 261-280 | -7.25 | +1.08 | -0.515 ± 0.078 | -0.530 ± 0.110 | -0.500 ± 0.110 | +0.0225 ± 0.0012 |
| 281-300 | +2.87 | +7.95 | -0.178 ± 0.078 | -0.148 ± 0.110 | -0.209 ± 0.110 | +0.0001 ± 0.0012 |
| 301-320 | +0.92 | +0.57 | +0.239 ± 0.078 | +0.137 ± 0.110 | +0.341 ± 0.110 | -0.0152 ± 0.0012 |
| 321-340 | +7.34 | +0.65 | +0.316 ± 0.078 | +0.447 ± 0.110 | +0.185 ± 0.110 | -0.0290 ± 0.0012 |
| 341-360 | +0.07 | +0.39 | +0.338 ± 0.078 | +0.272 ± 0.110 | +0.404 ± 0.110 | -0.0140 ± 0.0012 |
| 361-380 | +0.02 | -1.54 | -0.182 ± 0.078 | -0.120 ± 0.110 | -0.244 ± 0.110 | +0.0069 ± 0.0012 |
| 381-400 | +2.43 | -3.64 | -0.131 ± 0.078 | -0.243 ± 0.110 | -0.019 ± 0.110 | +0.0013 ± 0.0012 |
| 401-420 | -4.08 | -8.80 | -0.089 ± 0.078 | +0.064 ± 0.110 | -0.242 ± 0.110 | +0.0107 ± 0.0012 |
| 421-440 | -0.58 | -1.90 | -0.331 ± 0.078 | -0.379 ± 0.110 | -0.282 ± 0.110 | +0.0150 ± 0.0012 |
| 441-460 | -4.81 | -5.28 | -0.483 ± 0.078 | -0.397 ± 0.110 | -0.569 ± 0.110 | +0.0263 ± 0.0012 |
| 461-480 | -6.96 | +0.30 | -0.531 ± 0.078 | -0.713 ± 0.110 | -0.349 ± 0.110 | +0.0281 ± 0.0012 |
| 481-500 | -2.57 | +4.40 | -0.610 ± 0.078 | -0.510 ± 0.110 | -0.711 ± 0.110 | +0.0235 ± 0.0012 |

Against no dependence on the position, and with a slope against the predicted mean weight:

| quantity | χ² / 24, no dependence | p | slope against the prediction for largest weight 1 [per percent] | χ² / 23 with it | slope against the prediction for largest weight 1.129 | χ² / 23 with it |
|---|---|---|---|---|---|---|
| kin [points], both productions | 520.3 | 0.000 | +0.063 ± 0.004 (+14.8) | 301.0 | +0.008 ± 0.004 (+1.8) | 516.9 |
| \|y\|, both productions | 4311.0 | 0.000 | -0.0037 ± 0.0001 (-56.5) | 1114.5 | -0.0013 ± 0.0001 (-18.6) | 3963.5 |
| kin [points], v2 | 277.8 | 0.000 | +0.067 ± 0.006 (+11.1) | 154.5 | +0.014 ± 0.006 (+2.2) | 272.9 |
| \|y\|, v2 | 2318.7 | 0.000 | -0.0038 ± 0.0001 (-41.0) | 633.7 | -0.0013 ± 0.0001 (-13.7) | 2131.4 |
| kin [points], this production | 277.0 | 0.000 | +0.059 ± 0.006 (+9.8) | 180.2 | +0.002 ± 0.006 (+0.4) | 276.9 |
| \|y\|, this production | 2020.1 | 0.000 | -0.0036 ± 0.0001 (-38.9) | 506.2 | -0.0012 ± 0.0001 (-12.7) | 1859.3 |

### By 100 positions, chunks of 1,000 events

As above. *Predicted, three passes*: for a chunk whose events come from the third pass of one MadEvent job; *predicted, one pass*: for a chunk that holds all events of a first pass. The scan bins by 20 positions, so these profiles are by 100 positions and not by 50 as the README announced.

| positions | predicted, three passes [%] | kin, this production, several passes [points] | kin, v2, all chunks of 1,000 events | \|y\|, this production, several passes | predicted, one pass [%] | kin, this production, one pass |
|---|---|---|---|---|---|---|
| 1-100 | -1.17 | +0.203 ± 0.046 | +0.131 ± 0.040 | +0.0003 ± 0.0007 | +2.31 | +0.017 ± 0.083 |
| 101-200 | -0.09 | -0.027 ± 0.046 | +0.039 ± 0.040 | +0.0044 ± 0.0007 | +1.55 | +0.216 ± 0.083 |
| 201-300 | +0.40 | +0.053 ± 0.046 | +0.119 ± 0.040 | -0.0017 ± 0.0007 | -2.67 | -0.037 ± 0.083 |
| 301-400 | -0.86 | -0.247 ± 0.046 | -0.183 ± 0.040 | +0.0041 ± 0.0007 | +3.00 | +0.120 ± 0.083 |
| 401-500 | +0.27 | +0.055 ± 0.046 | -0.022 ± 0.040 | -0.0019 ± 0.0007 | -3.61 | -0.365 ± 0.083 |
| 501-600 | -0.90 | -0.174 ± 0.046 | -0.151 ± 0.040 | +0.0046 ± 0.0007 | -0.59 | -0.216 ± 0.083 |
| 601-700 | +0.91 | +0.062 ± 0.046 | +0.023 ± 0.040 | -0.0054 ± 0.0007 | -1.26 | -0.239 ± 0.083 |
| 701-800 | +1.68 | +0.012 ± 0.046 | -0.043 ± 0.040 | -0.0067 ± 0.0007 | +1.35 | +0.119 ± 0.083 |
| 801-900 | -3.04 | -0.123 ± 0.046 | -0.066 ± 0.040 | +0.0135 ± 0.0007 | +1.30 | +0.438 ± 0.083 |
| 901-1000 | +0.86 | +0.186 ± 0.046 | +0.153 ± 0.040 | -0.0113 ± 0.0007 | +2.29 | -0.054 ± 0.083 |

| quantity | χ² / 9, no dependence | p | slope against the prediction [per percent] | χ² / 8 with it |
|---|---|---|---|---|
| kin [points], this production, several passes | 82.5 | 0.000 | +0.048 ± 0.012 (+4.0) | 66.6 |
| \|y\|, this production, several passes | 793.0 | 0.000 | -0.0047 ± 0.0002 (-25.2) | 160.2 |
| kin [points], v2, all chunks of 1,000 events | 67.9 | 0.000 | +0.028 ± 0.010 (+2.7) | 60.6 |
| \|y\|, v2, all chunks of 1,000 events | 502.5 | 0.000 | -0.0028 ± 0.0002 (-17.1) | 208.5 |
| kin [points], this production, one pass | 65.9 | 0.000 | +0.069 ± 0.013 (+5.3) | 37.5 |
| \|y\|, this production, one pass | 585.3 | 0.000 | -0.0045 ± 0.0002 (-22.8) | 66.1 |

## Added after the result was read

The tables of this section were not planned when the test was fixed, and no reading was fixed for them. They describe the dependence on the position that D and E show: the linear reading with another largest weight and for |y|, whether the two productions have the same profile, whether a stretch of the sequence gives the same profile in another request size, how much the profile scatters between stretches, how much the two halves of a chunk of 1,000 events differ, and what is left between the classes of passes on the same stretch.

### The linear reading with a largest weight of 1, and for |y|

The fixed reading took the largest weight of a run as 1.129 times the target. The profiles by 20 positions are closer to the prediction for a largest weight of 1 (table of slopes above), although neither prediction describes them, so the reading is repeated with it, and for the mean |y|. Per percent of mean weight: D and E over their predicted differences in mean weight. Between the chunk sizes: that slope times the predicted difference between a chunk of 500 events and a chunk of three passes. Gamma / log-normal, the 24 gridpacks averaged; the errors are statistical.

| quantity | largest weight | predicted, D [%] | predicted, chunk sizes [%] | per percent, from D | per percent, from E | between the chunk sizes, from D | from E |
|---|---|---|---|---|---|---|---|
| kin [points] | 1.129 | +1.72 / +1.90 | +0.10 / +0.16 | +0.134 ± 0.021 / +0.122 ± 0.019 | +0.056 ± 0.021 / +0.052 ± 0.019 | +0.0138 ± 0.0021 / +0.0195 ± 0.0030 | +0.0058 ± 0.0022 / +0.0084 ± 0.0031 |
| kin [points] | 1 | +1.44 / +1.56 | +0.16 / +0.20 | +0.161 ± 0.025 / +0.148 ± 0.023 | +0.056 ± 0.021 / +0.052 ± 0.019 | +0.0258 ± 0.0040 / +0.0303 ± 0.0047 | +0.0091 ± 0.0034 / +0.0106 ± 0.0040 |
| mean \|y\| | 1.129 | +1.72 / +1.90 | +0.10 / +0.16 | -0.0054 ± 0.0003 / -0.0049 ± 0.0003 | -0.0062 ± 0.0003 / -0.0057 ± 0.0003 | -0.00055 ± 0.00003 / -0.00078 ± 0.00005 | -0.00064 ± 0.00003 / -0.00092 ± 0.00005 |
| mean \|y\| | 1 | +1.44 / +1.56 | +0.16 / +0.20 | -0.0065 ± 0.0004 / -0.0059 ± 0.0004 | -0.0062 ± 0.0003 / -0.0057 ± 0.0003 | -0.00104 ± 0.00006 / -0.00122 ± 0.00007 | -0.00099 ± 0.00005 / -0.00117 ± 0.00006 |

The prediction for E does not depend on the largest weight of a first pass. The chunk-size difference in |y| is +0.0012 ± 0.0005 in the two channels together (`lhe_passes.md`), so in |y| as in kin the linear part has the sign opposite to the difference seen. The slopes from D and from E differ by 2.6 / 2.6σ in kin and 1.7 / 2.0σ in |y| for a largest weight of 1.129, and by 3.2 / 3.2σ and 0.6 / 0.5σ for 1 (gamma / log-normal), so in kin the errors of the table do not cover the choice between D and E. Without the predicted weights: kin changes by -24.9 ± 4.1 points per unit of |y| in D and by -9.1 ± 3.4 in E (2.9σ apart, with the errors of kin and |y| taken as independent; by channel: 2Mu2E -17.1 ± 5.6 and -1.9 ± 5.1, 2.0σ; 4Mu -33.1 ± 6.1 and -15.6 ± 4.7, 2.3σ). If kin and |y| were both linear in the weight, the two numbers would agree in a gridpack whatever the weights of its stretches are. Here the 24 gridpacks are averaged, with equal shares in D and with shares of 3.0 to 4.8% in E, so the comparison is a tension with such a dependence and not a test of it.

### The two productions, position by position

The profile of v2 minus that of this production, by 20 positions, each taken around its own mean. The two productions are separate runs of the same gridpacks, so a profile that the position makes is common to them. The rows of the chunks of 1,000 events take all classes of passes together, which compares like with like only if the two productions hold the same share of one-pass chunks (this production: 22.1%; v2's chunks cannot be classified).

| chunks | quantity | χ² / (bins - 1) | p | largest difference [n σ] |
|---|---|---|---|---|
| 500 events | kin [points] | 34.6 / 24 | 0.07 | -2.3 |
| 500 events | pT cut [points] | 26.5 / 24 | 0.33 | -2.5 |
| 500 events | \|η\| cut [points] | 26.2 / 24 | 0.34 | -2.1 |
| 500 events | mean \|y\| | 27.4 / 24 | 0.29 | -2.2 |
| 1,000 events, all classes | kin [points] | 50.8 / 49 | 0.40 | +2.8 |
| 1,000 events, all classes | pT cut [points] | 45.9 / 49 | 0.60 | +2.3 |
| 1,000 events, all classes | \|η\| cut [points] | 61.6 / 49 | 0.11 | -2.7 |
| 1,000 events, all classes | mean \|y\| | 47.7 / 49 | 0.52 | +2.5 |

### The same stretch in another request size

A chunk of 1,000 events of one pass holds the events of a first pass in their order, so its first 500 positions were accepted against about the stretch that serves a chunk of 500 events; the first 500 positions of a chunk of several passes come from a later pass and another stretch. Their profiles by 20 positions (this production, 2,126 and 7,331 chunks) against that of the chunks of 500 events of the two productions, each around its mean over the 500 positions. *Slope*: of the first profile on the second, with its statistical error from both. *Shifted profiles*: the standard deviation of that slope when the second profile is shifted cyclically by 3 to 22 bins, about what profiles without a common dependence on the position give (shifts of one and two bins are left out: neighbouring bins are related, next table). The χ² are of the first profile against no profile and against the second.

| first 500 positions of | quantity | slope | shifted profiles | χ² / 24, no profile | χ² / 24, the profile of the chunks of 500 events | p of the latter |
|---|---|---|---|---|---|---|
| chunks of one pass | kin [points] | +0.89 ± 0.12 | 0.17 | 109.3 | 37.3 | 0.041 |
| chunks of one pass | pT cut [points] | +1.00 ± 0.08 | 0.26 | 220.7 | 41.6 | 0.014 |
| chunks of one pass | \|η\| cut [points] | +0.98 ± 0.06 | 0.15 | 359.3 | 68.8 | 0.000 |
| chunks of one pass | mean \|y\| | +1.01 ± 0.04 | 0.18 | 868.6 | 120.8 | 0.000 |
| chunks of several passes | kin [points] | -0.07 ± 0.07 | 0.21 | 135.0 | 294.2 | 0.000 |
| chunks of several passes | pT cut [points] | -0.25 ± 0.05 | 0.15 | 442.0 | 824.3 | 0.000 |
| chunks of several passes | \|η\| cut [points] | -0.17 ± 0.04 | 0.13 | 427.7 | 1123.4 | 0.000 |
| chunks of several passes | mean \|y\| | -0.20 ± 0.02 | 0.13 | 1139.6 | 2863.7 | 0.000 |

### Scatter between stretches

The standard deviation of a profile around its mean, beyond what its statistical errors give, by 20 and by 100 positions. If stretches that do not overlap shifted a quantity independently, the value for 100 positions would be that for 20 positions over √5 = 2.24, and the mean over the n positions of a chunk would lie about (the value for 100 positions) / √(n / 100) from that of an exact sample: the last column, an extrapolation.

| chunks | quantity | by 20 positions | by 100 positions | ratio | extrapolated to the mean of a chunk |
|---|---|---|---|---|---|
| 500 events, the two productions | kin [points] | 0.361 | 0.271 | 1.33 | 0.121 |
| 500 events, the two productions | pT cut [points] | 0.358 | 0.311 | 1.15 | 0.139 |
| 500 events, the two productions | \|η\| cut [points] | 0.615 | 0.514 | 1.20 | 0.230 |
| 500 events, the two productions | mean \|y\| | 0.0165 | 0.0135 | 1.23 | 0.0060 |
| 1,000 events of several passes, this production | kin [points] | 0.221 | 0.138 | 1.60 | 0.044 |
| 1,000 events of several passes, this production | pT cut [points] | 0.334 | 0.171 | 1.95 | 0.054 |
| 1,000 events of several passes, this production | \|η\| cut [points] | 0.444 | 0.240 | 1.85 | 0.076 |
| 1,000 events of several passes, this production | mean \|y\| | 0.0130 | 0.0070 | 1.85 | 0.0022 |
| 1,000 events of one pass, this production | kin [points] | 0.359 | 0.221 | 1.63 | 0.070 |
| 1,000 events of one pass, this production | pT cut [points] | 0.361 | 0.251 | 1.44 | 0.079 |
| 1,000 events of one pass, this production | \|η\| cut [points] | 0.574 | 0.398 | 1.44 | 0.126 |
| 1,000 events of one pass, this production | mean \|y\| | 0.0157 | 0.0109 | 1.45 | 0.0034 |
| 1,000 events, v2 | kin [points] | 0.226 | 0.108 | 2.10 | 0.034 |
| 1,000 events, v2 | pT cut [points] | 0.253 | 0.132 | 1.92 | 0.042 |
| 1,000 events, v2 | \|η\| cut [points] | 0.381 | 0.168 | 2.27 | 0.053 |
| 1,000 events, v2 | mean \|y\| | 0.0103 | 0.0048 | 2.14 | 0.0015 |

The ratios are 1.15 to 1.33 in the chunks of 500 events, 1.44 to 1.95 in this production's chunks of 1,000 events and 1.92 to 2.27 in v2's, where the classes of passes are mixed. Where the ratio is below 2.24, stretches of 20 positions next to each other do not shift independently. One reason is known: a position is not a fixed place in the sequence, because the number of values that a run uses up to a given event differs from run to run, which smooths a profile by 20 positions. Whether that accounts for the ratios was not checked. The extrapolation starts from 100 positions for this reason. The values by 100 positions are standard deviations of 5 values in the chunks of 500 events and of 10 in the chunks of 1,000, uncertain by about a third and a quarter. The profiles are taken around their means, so this table does not measure how far the mean of a chunk lies from that of an exact sample.

### The two halves of a chunk of 1,000 events

Positions 1 to 500 minus positions 501 to 1,000: the two halves of a chunk, compared directly. In a chunk of one pass they are adjacent stretches of the length that serves a chunk of 500 events. In a chunk of several passes the events come from a later pass with a higher target, where 500 positions span more than twice as many values of the sequence, and an unknown share of these chunks also holds events of a first job (`lhe_passes.md`). *If independent*: the standard deviation of this difference if stretches of 100 positions shifted independently, √(2/5) of the scatter by 100 positions of the table above. v2's chunks hold both classes of passes.

| chunks of 1,000 events | quantity | first half - second half | n σ | if independent |
|---|---|---|---|---|
| this production, one pass | kin [points] | -0.019 ± 0.056 | -0.3 | 0.140 |
| this production, one pass | pT cut [points] | -0.006 ± 0.038 | -0.1 | 0.159 |
| this production, one pass | \|η\| cut [points] | -0.015 ± 0.050 | -0.3 | 0.252 |
| this production, one pass | mean \|y\| | -0.0004 ± 0.0009 | -0.5 | 0.0069 |
| this production, several passes | kin [points] | +0.015 ± 0.031 | +0.5 | 0.087 |
| this production, several passes | pT cut [points] | +0.072 ± 0.021 | +3.4 | 0.108 |
| this production, several passes | \|η\| cut [points] | -0.042 ± 0.028 | -1.5 | 0.152 |
| this production, several passes | mean \|y\| | +0.0021 ± 0.0005 | +4.4 | 0.0044 |
| v2 | kin [points] | +0.033 ± 0.027 | +1.3 | 0.068 |
| v2 | pT cut [points] | +0.094 ± 0.019 | +5.1 | 0.083 |
| v2 | \|η\| cut [points] | -0.022 ± 0.024 | -0.9 | 0.106 |
| v2 | mean \|y\| | +0.0013 ± 0.0004 | +3.0 | 0.0031 |

The difference is smaller than the value for independent stretches in 11 of the 12 rows (the rows are not independent of each other): halves of 500 positions differ by less than the extrapolation of the table above assumes.

### The classes of passes on the same stretch

`lhe_passes.md` compares the classes over all their positions, where the chunks of one pass and of 500 events hold events of a first pass and the chunks of several passes those of a later pass, accepted against another stretch. Here the first 500 positions of the one-pass chunks are set against the chunks of 500 events, which were accepted against about the same stretch, so that what is left includes what the rule that stops a run after its first pass selects. The comparison depends on how the positions of the two classes line up, which the last table of this section takes up. Differences within each sample of this production (era and mass point), averaged with the weights n1 n0 / (n1 + n0); the chunks of 500 events of a mass point include those of its other decay lengths, which come from the same gridpack. Fractions in percentage points, in brackets n σ.

| quantity | one pass, positions 1-500 - chunks of 500 events | one pass, positions 501-1,000 - chunks of 500 events | several passes - chunks of 500 events | one pass - several passes |
|---|---|---|---|---|
| kin [points] | +0.037 ± 0.046 (+0.8) | +0.058 ± 0.046 (+1.3) | +0.114 ± 0.027 (+4.2) | -0.052 ± 0.033 (-1.6) |
| pT cut [points] | -0.076 ± 0.032 (-2.4) | -0.068 ± 0.032 (-2.2) | +0.043 ± 0.019 (+2.2) | -0.109 ± 0.022 (-4.8) |
| \|η\| cut [points] | +0.107 ± 0.041 (+2.6) | +0.125 ± 0.041 (+3.0) | +0.081 ± 0.025 (+3.3) | +0.045 ± 0.029 (+1.5) |
| mean \|y\| | -0.0032 ± 0.0007 (-4.5) | -0.0029 ± 0.0007 (-4.2) | -0.0012 ± 0.0004 (-2.8) | -0.0019 ± 0.0005 (-3.8) |
| mean \|y\|, 2Mu2E | -0.0049 ± 0.0010 (-5.1) | -0.0045 ± 0.0010 (-4.7) | -0.0016 ± 0.0006 (-2.7) | -0.0031 ± 0.0007 (-4.6) |
| kin, 2Mu2E [points] | +0.081 ± 0.063 (+1.3) | +0.093 ± 0.063 (+1.5) | +0.118 ± 0.040 (+3.0) | -0.026 ± 0.045 (-0.6) |

The second column sets the second half of the one-pass chunks, another stretch, against the same chunks of 500 events. It agrees with the first, as the two halves of the one-pass chunks agree with each other (table above). The last column repeats the comparison of `lhe_passes.md`, one pass against several passes over all positions, and reproduces its numbers.

The chunks of 500 events of the 2Mu2E samples of 2024 include the set at 200 cm whose kin is low (README, finding 6), 4 of the 56 chunks of each sample. Without those 12 samples the three columns that use the chunks of 500 events read:

| quantity | one pass, positions 1-500 - chunks of 500 events | one pass, positions 501-1,000 - chunks of 500 events | several passes - chunks of 500 events |
|---|---|---|---|
| kin [points] | +0.005 ± 0.049 (+0.1) | +0.014 ± 0.049 (+0.3) | +0.101 ± 0.029 (+3.5) |
| kin, 2Mu2E [points] | +0.027 ± 0.071 (+0.4) | +0.014 ± 0.071 (+0.2) | +0.091 ± 0.044 (+2.1) |
| mean \|y\| | -0.0027 ± 0.0008 (-3.5) | -0.0024 ± 0.0008 (-3.2) | -0.0011 ± 0.0004 (-2.5) |
| mean \|y\|, 2Mu2E | -0.0042 ± 0.0011 (-3.9) | -0.0039 ± 0.0011 (-3.6) | -0.0016 ± 0.0007 (-2.3) |

**How the positions line up.** A one-pass run wrote more events in its first pass than an average run, so it used fewer values of the sequence up to a given event, and a chunk of 500 events takes more written events per position if its file holds an event above the target. Position k of a one-pass chunk therefore need not lie at position k of a chunk of 500 events. In this table the content of position s k of the chunks of 500 events is set against position k of the one-pass chunks, the content of 20 positions taken as flat. *χ²*: of the difference in |y| by 20 positions around its mean, 24 degrees of freedom (the bins of a moved profile share events, which it ignores). The emulation gives s = 0.988 for a largest weight of 1 and 0.875 for 1.129: the events that pass 1 writes, spread over 1,000 positions, against 0.986 written events per position times the largest weight.

| s | χ² / 24, \|y\| | mean \|y\| | mean \|y\|, 2Mu2E | pT cut [points] | \|η\| cut [points] | kin [points] |
|---|---|---|---|---|---|---|
| 0.875 (emulation, largest weight 1.129) | 493.6 | +0.0004 ± 0.0007 (+0.5) | -0.0013 ± 0.0010 (-1.3) | -0.008 ± 0.032 (-0.3) | -0.029 ± 0.042 (-0.7) | -0.041 ± 0.047 (-0.9) |
| 0.960 | 106.2 | -0.0023 ± 0.0007 (-3.2) | -0.0041 ± 0.0010 (-4.2) | -0.066 ± 0.032 (-2.1) | +0.070 ± 0.042 (+1.7) | +0.008 ± 0.046 (+0.2) |
| 0.982 (smallest χ²) | 76.7 | -0.0028 ± 0.0007 (-3.9) | -0.0046 ± 0.0010 (-4.7) | -0.071 ± 0.032 (-2.3) | +0.090 ± 0.042 (+2.2) | +0.024 ± 0.046 (+0.5) |
| 0.988 (emulation, largest weight 1) | 78.7 | -0.0029 ± 0.0007 (-4.1) | -0.0047 ± 0.0010 (-4.9) | -0.073 ± 0.032 (-2.3) | +0.096 ± 0.042 (+2.3) | +0.028 ± 0.046 (+0.6) |
| 1.000 (the first column of the table above) | 95.3 | -0.0032 ± 0.0007 (-4.5) | -0.0049 ± 0.0010 (-5.1) | -0.076 ± 0.032 (-2.4) | +0.107 ± 0.041 (+2.6) | +0.037 ± 0.046 (+0.8) |

The χ² is smallest at s = 0.982 ± 0.007 (scan from 0.86 to 1 in steps of 0.005; the error is that of a change of χ² by 1 times √(χ² / 24), because no s makes the difference flat). The positions line up as the emulation gives for a largest weight of 1, and not as for the 1.129 of the fixed reading. At the best alignment and without the 12 samples of 2Mu2E in 2024, the first 500 positions of the one-pass chunks minus the chunks of 500 events: mean |y| -0.0023 ± 0.0008 (-3.0), in 2Mu2E -0.0039 ± 0.0011 (-3.6), pT cut -0.069 ± 0.033 (-2.1) points, kin -0.006 ± 0.049 (-0.1) points. With the alignment for 1.129 the difference in |y| is absent (first row). The difference varies along the chunk at every s, so the two classes differ by more than one shift common to all positions: what is left at the best alignment includes what the stopping rule selects and is not shown to be only that.
