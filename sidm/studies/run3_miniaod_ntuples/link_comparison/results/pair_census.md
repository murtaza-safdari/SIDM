# Census per generated dark photon, without the DSA charge

Dark photons with two final-state muons, both |eta| < 2.4 and pT > 5 GeV. Reconstructed muons are assigned to the nearest dark photon (dR < 0.3 at the vertex to either generated muon, no charge requirement). n_pf: good PF muons; n_dsa: selected DSA muons before the cross-cleaning; n_kept: those a method keeps. Ideal n_kept: (2, k>=1) -> 0, (1, 2) -> 1, (0, k>=1) -> k; (1, 1) undetermined. Methods: hit-based reference (ref), ours (scaled windows), D0 (stored segment matches); D1, D2pp, D3 on the five files only. Intervals 68% Clopper-Pearson.

Checks: on every file the class counts sum to the dark photons in acceptance (five files 1,666, 52 chunks 34,517); DSA muons on which the reference and ours differ: 10 on the five files, 83 on the 52 chunks.

## Classes, summed and per set

At the ideal outcome: Clopper-Pearson, 68% (one-sided upper bound for 0 of n).

| group | class | dark photons | method | at the ideal outcome | n_kept = 0 / 1 / 2 / >2 |
|---|---|---|---|---|---|
| all | (2, k>=1) | 3,207 | ref | 93.55% [93.08, 93.98] (3,000) | 3000 / 189 / 18 / 0 |
| all | (2, k>=1) | 3,207 | ours | 93.58% [93.11, 94.01] (3,001) | 3001 / 188 / 18 / 0 |
| all | (2, k>=1) | 3,207 | D0 | 90.93% [90.39, 91.44] (2,916) | 2916 / 259 / 32 / 0 |
| all | (2, k>=1) | 3,207 | D1 (of 314 with the column) | 92.04% [90.20, 93.58] (289) | 289 / 24 / 1 / 0 |
| all | (2, k>=1) | 3,207 | D2pp (of 314 with the column) | 96.50% [95.12, 97.53] (303) | 303 / 10 / 1 / 0 |
| all | (2, k>=1) | 3,207 | D3 (of 314 with the column) | 91.40% [89.51, 93.00] (287) | 287 / 26 / 1 / 0 |
| all | (1, 2) | 1,983 | ref | 84.22% [83.35, 85.04] (1,670) | 28 / 1670 / 285 / 0 |
| all | (1, 2) | 1,983 | ours | 84.37% [83.51, 85.19] (1,673) | 30 / 1673 / 280 / 0 |
| all | (1, 2) | 1,983 | D0 | 69.19% [68.12, 70.24] (1,372) | 235 / 1372 / 376 / 0 |
| all | (1, 2) | 1,983 | D1 (of 181 with the column) | 68.51% [64.68, 72.12] (124) | 41 / 124 / 16 / 0 |
| all | (1, 2) | 1,983 | D2pp (of 181 with the column) | 13.26% [10.69, 16.28] (24) | 156 / 24 / 1 / 0 |
| all | (1, 2) | 1,983 | D3 (of 181 with the column) | 77.90% [74.38, 81.09] (141) | 20 / 141 / 20 / 0 |
| all | (0, k>=1) | 10,264 | ref | 99.70% [99.63, 99.75] (10,233) | 28 / 7955 / 2278 / 3 |
| all | (0, k>=1) | 10,264 | ours | 99.78% [99.72, 99.82] (10,241) | 17 / 7965 / 2279 / 3 |
| all | (0, k>=1) | 10,264 | D0 | 99.58% [99.51, 99.64] (10,221) | 39 / 7944 / 2278 / 3 |
| all | (0, k>=1) | 10,264 | D1 (of 181 with the column) | 81.77% [78.44, 84.72] (148) | 27 / 123 / 31 / 0 |
| all | (0, k>=1) | 10,264 | D2pp (of 181 with the column) | 79.01% [75.53, 82.13] (143) | 34 / 117 / 30 / 0 |
| all | (0, k>=1) | 10,264 | D3 (of 181 with the column) | 98.34% [96.76, 99.24] (178) | 2 / 140 / 39 / 0 |
| all | (1, 1) | 3,281 | ref | undetermined | 2012 / 1269 / 0 / 0 |
| all | (1, 1) | 3,281 | ours | undetermined | 2039 / 1242 / 0 / 0 |
| all | (1, 1) | 3,281 | D0 | undetermined | 2164 / 1117 / 0 / 0 |
| all | (1, 1) | 3,281 | D1 (of 418 with the column) | undetermined | 336 / 82 / 0 / 0 |
| all | (1, 1) | 3,281 | D2pp (of 418 with the column) | undetermined | 399 / 19 / 0 / 0 |
| all | (1, 1) | 3,281 | D3 (of 418 with the column) | undetermined | 317 / 101 / 0 / 0 |
| all | (any, 0) | 17,439 | | | |
| all | other | 9 | | | |
| five files | (2, k>=1) | 314 | ref | 95.22% [93.69, 96.43] (299) | 299 / 14 / 1 / 0 |
| five files | (2, k>=1) | 314 | ours | 95.22% [93.69, 96.43] (299) | 299 / 14 / 1 / 0 |
| five files | (2, k>=1) | 314 | D0 | 92.68% [90.89, 94.16] (291) | 291 / 22 / 1 / 0 |
| five files | (2, k>=1) | 314 | D1 | 92.04% [90.20, 93.58] (289) | 289 / 24 / 1 / 0 |
| five files | (2, k>=1) | 314 | D2pp | 96.50% [95.12, 97.53] (303) | 303 / 10 / 1 / 0 |
| five files | (2, k>=1) | 314 | D3 | 91.40% [89.51, 93.00] (287) | 287 / 26 / 1 / 0 |
| five files | (1, 2) | 181 | ref | 95.58% [93.47, 97.10] (173) | 2 / 173 / 6 / 0 |
| five files | (1, 2) | 181 | ours | 95.58% [93.47, 97.10] (173) | 2 / 173 / 6 / 0 |
| five files | (1, 2) | 181 | D0 | 78.45% [74.96, 81.61] (142) | 21 / 142 / 18 / 0 |
| five files | (1, 2) | 181 | D1 | 68.51% [64.68, 72.12] (124) | 41 / 124 / 16 / 0 |
| five files | (1, 2) | 181 | D2pp | 13.26% [10.69, 16.28] (24) | 156 / 24 / 1 / 0 |
| five files | (1, 2) | 181 | D3 | 77.90% [74.38, 81.09] (141) | 20 / 141 / 20 / 0 |
| five files | (0, k>=1) | 181 | ref | 98.34% [96.76, 99.24] (178) | 3 / 139 / 39 / 0 |
| five files | (0, k>=1) | 181 | ours | 98.34% [96.76, 99.24] (178) | 3 / 139 / 39 / 0 |
| five files | (0, k>=1) | 181 | D0 | 98.34% [96.76, 99.24] (178) | 3 / 139 / 39 / 0 |
| five files | (0, k>=1) | 181 | D1 | 81.77% [78.44, 84.72] (148) | 27 / 123 / 31 / 0 |
| five files | (0, k>=1) | 181 | D2pp | 79.01% [75.53, 82.13] (143) | 34 / 117 / 30 / 0 |
| five files | (0, k>=1) | 181 | D3 | 98.34% [96.76, 99.24] (178) | 2 / 140 / 39 / 0 |
| five files | (1, 1) | 418 | ref | undetermined | 265 / 153 / 0 / 0 |
| five files | (1, 1) | 418 | ours | undetermined | 269 / 149 / 0 / 0 |
| five files | (1, 1) | 418 | D0 | undetermined | 321 / 97 / 0 / 0 |
| five files | (1, 1) | 418 | D1 | undetermined | 336 / 82 / 0 / 0 |
| five files | (1, 1) | 418 | D2pp | undetermined | 399 / 19 / 0 / 0 |
| five files | (1, 1) | 418 | D3 | undetermined | 317 / 101 / 0 / 0 |
| five files | (any, 0) | 570 | | | |
| five files | other | 2 | | | |
| 52 chunks | (2, k>=1) | 2,893 | ref | 93.36% [92.87, 93.83] (2,701) | 2701 / 175 / 17 / 0 |
| 52 chunks | (2, k>=1) | 2,893 | ours | 93.40% [92.90, 93.86] (2,702) | 2702 / 174 / 17 / 0 |
| 52 chunks | (2, k>=1) | 2,893 | D0 | 90.74% [90.17, 91.28] (2,625) | 2625 / 237 / 31 / 0 |
| 52 chunks | (1, 2) | 1,802 | ref | 83.07% [82.14, 83.97] (1,497) | 26 / 1497 / 279 / 0 |
| 52 chunks | (1, 2) | 1,802 | ours | 83.24% [82.31, 84.13] (1,500) | 28 / 1500 / 274 / 0 |
| 52 chunks | (1, 2) | 1,802 | D0 | 68.26% [67.12, 69.37] (1,230) | 214 / 1230 / 358 / 0 |
| 52 chunks | (0, k>=1) | 10,083 | ref | 99.72% [99.66, 99.77] (10,055) | 25 / 7816 / 2239 / 3 |
| 52 chunks | (0, k>=1) | 10,083 | ours | 99.80% [99.75, 99.85] (10,063) | 14 / 7826 / 2240 / 3 |
| 52 chunks | (0, k>=1) | 10,083 | D0 | 99.60% [99.53, 99.67] (10,043) | 36 / 7805 / 2239 / 3 |
| 52 chunks | (1, 1) | 2,863 | ref | undetermined | 1747 / 1116 / 0 / 0 |
| 52 chunks | (1, 1) | 2,863 | ours | undetermined | 1770 / 1093 / 0 / 0 |
| 52 chunks | (1, 1) | 2,863 | D0 | undetermined | 1843 / 1020 / 0 / 0 |
| 52 chunks | (any, 0) | 16,869 | | | |
| 52 chunks | other | 7 | | | |

## Classes by dark-photon mass

At the ideal outcome: Clopper-Pearson, 68% (one-sided upper bound for 0 of n).

| group | class | dark photons | method | at the ideal outcome | n_kept = 0 / 1 / 2 / >2 |
|---|---|---|---|---|---|
| m(Zd) 0.25 GeV | (2, k>=1) | 611 | ref | 93.13% [91.94, 94.16] (569) | 569 / 39 / 3 / 0 |
| m(Zd) 0.25 GeV | (2, k>=1) | 611 | ours | 93.45% [92.29, 94.46] (571) | 571 / 37 / 3 / 0 |
| m(Zd) 0.25 GeV | (2, k>=1) | 611 | D0 | 89.03% [87.62, 90.31] (544) | 544 / 61 / 6 / 0 |
| m(Zd) 0.25 GeV | (2, k>=1) | 611 | D1 (of 129 with the column) | 90.70% [87.39, 93.28] (117) | 117 / 12 / 0 / 0 |
| m(Zd) 0.25 GeV | (2, k>=1) | 611 | D2pp (of 129 with the column) | 95.35% [92.67, 97.18] (123) | 123 / 6 / 0 / 0 |
| m(Zd) 0.25 GeV | (2, k>=1) | 611 | D3 (of 129 with the column) | 89.92% [86.53, 92.61] (116) | 116 / 13 / 0 / 0 |
| m(Zd) 0.25 GeV | (1, 2) | 687 | ref | 87.77% [86.39, 89.04] (603) | 8 / 603 / 76 / 0 |
| m(Zd) 0.25 GeV | (1, 2) | 687 | ours | 87.92% [86.54, 89.18] (604) | 8 / 604 / 75 / 0 |
| m(Zd) 0.25 GeV | (1, 2) | 687 | D0 | 70.89% [69.05, 72.66] (487) | 93 / 487 / 107 / 0 |
| m(Zd) 0.25 GeV | (1, 2) | 687 | D1 (of 105 with the column) | 69.52% [64.37, 74.26] (73) | 24 / 73 / 8 / 0 |
| m(Zd) 0.25 GeV | (1, 2) | 687 | D2pp (of 105 with the column) | 11.43% [8.27, 15.43] (12) | 93 / 12 / 0 / 0 |
| m(Zd) 0.25 GeV | (1, 2) | 687 | D3 (of 105 with the column) | 77.14% [72.30, 81.41] (81) | 13 / 81 / 11 / 0 |
| m(Zd) 0.25 GeV | (0, k>=1) | 4,402 | ref | 99.66% [99.55, 99.75] (4,387) | 14 / 3703 / 685 / 0 |
| m(Zd) 0.25 GeV | (0, k>=1) | 4,402 | ours | 99.73% [99.62, 99.80] (4,390) | 8 / 3709 / 685 / 0 |
| m(Zd) 0.25 GeV | (0, k>=1) | 4,402 | D0 | 99.48% [99.34, 99.59] (4,379) | 21 / 3696 / 685 / 0 |
| m(Zd) 0.25 GeV | (0, k>=1) | 4,402 | D1 (of 86 with the column) | 81.40% [76.23, 85.74] (70) | 13 / 62 / 11 / 0 |
| m(Zd) 0.25 GeV | (0, k>=1) | 4,402 | D2pp (of 86 with the column) | 80.23% [74.98, 84.69] (69) | 16 / 59 / 11 / 0 |
| m(Zd) 0.25 GeV | (0, k>=1) | 4,402 | D3 (of 86 with the column) | 97.67% [94.69, 99.18] (84) | 1 / 71 / 14 / 0 |
| m(Zd) 0.25 GeV | (1, 1) | 1,205 | ref | undetermined | 725 / 480 / 0 / 0 |
| m(Zd) 0.25 GeV | (1, 1) | 1,205 | ours | undetermined | 740 / 465 / 0 / 0 |
| m(Zd) 0.25 GeV | (1, 1) | 1,205 | D0 | undetermined | 822 / 383 / 0 / 0 |
| m(Zd) 0.25 GeV | (1, 1) | 1,205 | D1 (of 270 with the column) | undetermined | 218 / 52 / 0 / 0 |
| m(Zd) 0.25 GeV | (1, 1) | 1,205 | D2pp (of 270 with the column) | undetermined | 259 / 11 / 0 / 0 |
| m(Zd) 0.25 GeV | (1, 1) | 1,205 | D3 (of 270 with the column) | undetermined | 207 / 63 / 0 / 0 |
| m(Zd) 0.25 GeV | (any, 0) | 8,419 | | | |
| m(Zd) 0.25 GeV | other | 1 | | | |
| m(Zd) 1.2 GeV | (2, k>=1) | 1,888 | ref | 94.70% [94.14, 95.22] (1,788) | 1788 / 92 / 8 / 0 |
| m(Zd) 1.2 GeV | (2, k>=1) | 1,888 | ours | 94.54% [93.97, 95.07] (1,785) | 1785 / 95 / 8 / 0 |
| m(Zd) 1.2 GeV | (2, k>=1) | 1,888 | D0 | 91.90% [91.22, 92.53] (1,735) | 1735 / 138 / 15 / 0 |
| m(Zd) 1.2 GeV | (2, k>=1) | 1,888 | D1 (of 185 with the column) | 92.97% [90.56, 94.86] (172) | 172 / 12 / 1 / 0 |
| m(Zd) 1.2 GeV | (2, k>=1) | 1,888 | D2pp (of 185 with the column) | 97.30% [95.51, 98.46] (180) | 180 / 4 / 1 / 0 |
| m(Zd) 1.2 GeV | (2, k>=1) | 1,888 | D3 (of 185 with the column) | 92.43% [89.96, 94.39] (171) | 171 / 13 / 1 / 0 |
| m(Zd) 1.2 GeV | (1, 2) | 975 | ref | 85.33% [84.11, 86.48] (832) | 17 / 832 / 126 / 0 |
| m(Zd) 1.2 GeV | (1, 2) | 975 | ours | 85.64% [84.43, 86.78] (835) | 17 / 835 / 123 / 0 |
| m(Zd) 1.2 GeV | (1, 2) | 975 | D0 | 70.77% [69.24, 72.25] (690) | 116 / 690 / 169 / 0 |
| m(Zd) 1.2 GeV | (1, 2) | 975 | D1 (of 76 with the column) | 67.11% [60.85, 72.86] (51) | 17 / 51 / 8 / 0 |
| m(Zd) 1.2 GeV | (1, 2) | 975 | D2pp (of 76 with the column) | 15.79% [11.49, 21.13] (12) | 63 / 12 / 1 / 0 |
| m(Zd) 1.2 GeV | (1, 2) | 975 | D3 (of 76 with the column) | 78.95% [73.21, 83.82] (60) | 7 / 60 / 9 / 0 |
| m(Zd) 1.2 GeV | (0, k>=1) | 2,537 | ref | 99.68% [99.53, 99.79] (2,529) | 7 / 1740 / 789 / 1 |
| m(Zd) 1.2 GeV | (0, k>=1) | 2,537 | ours | 99.80% [99.67, 99.89] (2,532) | 3 / 1744 / 789 / 1 |
| m(Zd) 1.2 GeV | (0, k>=1) | 2,537 | D0 | 99.61% [99.44, 99.73] (2,527) | 10 / 1736 / 790 / 1 |
| m(Zd) 1.2 GeV | (0, k>=1) | 2,537 | D1 (of 95 with the column) | 82.11% [77.28, 86.17] (78) | 14 / 61 / 20 / 0 |
| m(Zd) 1.2 GeV | (0, k>=1) | 2,537 | D2pp (of 95 with the column) | 77.89% [72.80, 82.33] (74) | 18 / 58 / 19 / 0 |
| m(Zd) 1.2 GeV | (0, k>=1) | 2,537 | D3 (of 95 with the column) | 98.95% [96.57, 99.82] (94) | 1 / 69 / 25 / 0 |
| m(Zd) 1.2 GeV | (1, 1) | 1,444 | ref | undetermined | 903 / 541 / 0 / 0 |
| m(Zd) 1.2 GeV | (1, 1) | 1,444 | ours | undetermined | 912 / 532 / 0 / 0 |
| m(Zd) 1.2 GeV | (1, 1) | 1,444 | D0 | undetermined | 967 / 477 / 0 / 0 |
| m(Zd) 1.2 GeV | (1, 1) | 1,444 | D1 (of 148 with the column) | undetermined | 118 / 30 / 0 / 0 |
| m(Zd) 1.2 GeV | (1, 1) | 1,444 | D2pp (of 148 with the column) | undetermined | 140 / 8 / 0 / 0 |
| m(Zd) 1.2 GeV | (1, 1) | 1,444 | D3 (of 148 with the column) | undetermined | 110 / 38 / 0 / 0 |
| m(Zd) 1.2 GeV | (any, 0) | 4,306 | | | |
| m(Zd) 1.2 GeV | other | 1 | | | |
| m(Zd) 5.0 GeV | (2, k>=1) | 708 | ref | 90.82% [89.60, 91.91] (643) | 643 / 58 / 7 / 0 |
| m(Zd) 5.0 GeV | (2, k>=1) | 708 | ours | 91.10% [89.90, 92.18] (645) | 645 / 56 / 7 / 0 |
| m(Zd) 5.0 GeV | (2, k>=1) | 708 | D0 | 89.97% [88.71, 91.11] (637) | 637 / 60 / 11 / 0 |
| m(Zd) 5.0 GeV | (1, 2) | 321 | ref | 73.21% [70.51, 75.76] (235) | 3 / 235 / 83 / 0 |
| m(Zd) 5.0 GeV | (1, 2) | 321 | ours | 72.90% [70.19, 75.45] (234) | 5 / 234 / 82 / 0 |
| m(Zd) 5.0 GeV | (1, 2) | 321 | D0 | 60.75% [57.84, 63.59] (195) | 26 / 195 / 100 / 0 |
| m(Zd) 5.0 GeV | (0, k>=1) | 3,325 | ref | 99.76% [99.64, 99.84] (3,317) | 7 / 2512 / 804 / 2 |
| m(Zd) 5.0 GeV | (0, k>=1) | 3,325 | ours | 99.82% [99.71, 99.89] (3,319) | 6 / 2512 / 805 / 2 |
| m(Zd) 5.0 GeV | (0, k>=1) | 3,325 | D0 | 99.70% [99.57, 99.79] (3,315) | 8 / 2512 / 803 / 2 |
| m(Zd) 5.0 GeV | (1, 1) | 632 | ref | undetermined | 384 / 248 / 0 / 0 |
| m(Zd) 5.0 GeV | (1, 1) | 632 | ours | undetermined | 387 / 245 / 0 / 0 |
| m(Zd) 5.0 GeV | (1, 1) | 632 | D0 | undetermined | 375 / 257 / 0 / 0 |
| m(Zd) 5.0 GeV | (any, 0) | 4,714 | | | |
| m(Zd) 5.0 GeV | other | 7 | | | |

## Classes by generated Lxy [cm]

At the ideal outcome: Clopper-Pearson, 68% (one-sided upper bound for 0 of n).

| group | class | dark photons | method | at the ideal outcome | n_kept = 0 / 1 / 2 / >2 |
|---|---|---|---|---|---|
| Lxy 0-1 | (2, k>=1) | 172 | ref | 99.42% [98.09, 99.90] (171) | 171 / 1 / 0 / 0 |
| Lxy 0-1 | (2, k>=1) | 172 | ours | 99.42% [98.09, 99.90] (171) | 171 / 1 / 0 / 0 |
| Lxy 0-1 | (2, k>=1) | 172 | D0 | 94.19% [91.81, 95.97] (162) | 162 / 10 / 0 / 0 |
| Lxy 0-1 | (2, k>=1) | 172 | D1 (of 21 with the column) | 100.00% [91.61, 100.00] (21) | 21 / 0 / 0 / 0 |
| Lxy 0-1 | (2, k>=1) | 172 | D2pp (of 21 with the column) | 100.00% [91.61, 100.00] (21) | 21 / 0 / 0 / 0 |
| Lxy 0-1 | (2, k>=1) | 172 | D3 (of 21 with the column) | 100.00% [91.61, 100.00] (21) | 21 / 0 / 0 / 0 |
| Lxy 0-1 | (1, 2) | 29 | ref | 96.55% [89.06, 99.41] (28) | 1 / 28 / 0 / 0 |
| Lxy 0-1 | (1, 2) | 29 | ours | 96.55% [89.06, 99.41] (28) | 1 / 28 / 0 / 0 |
| Lxy 0-1 | (1, 2) | 29 | D0 | 89.66% [80.61, 95.23] (26) | 2 / 26 / 1 / 0 |
| Lxy 0-1 | (1, 2) | 29 | D1 (of 3 with the column) | 33.33% [5.60, 74.79] (1) | 2 / 1 / 0 / 0 |
| Lxy 0-1 | (1, 2) | 29 | D2pp (of 3 with the column) | 33.33% [5.60, 74.79] (1) | 2 / 1 / 0 / 0 |
| Lxy 0-1 | (1, 2) | 29 | D3 (of 3 with the column) | 100.00% [54.14, 100.00] (3) | 0 / 3 / 0 / 0 |
| Lxy 0-1 | (0, k>=1) | 2 | ref | 100.00% [39.83, 100.00] (2) | 0 / 1 / 1 / 0 |
| Lxy 0-1 | (0, k>=1) | 2 | ours | 100.00% [39.83, 100.00] (2) | 0 / 1 / 1 / 0 |
| Lxy 0-1 | (0, k>=1) | 2 | D0 | 100.00% [39.83, 100.00] (2) | 0 / 1 / 1 / 0 |
| Lxy 0-1 | (1, 1) | 48 | ref | undetermined | 37 / 11 / 0 / 0 |
| Lxy 0-1 | (1, 1) | 48 | ours | undetermined | 39 / 9 / 0 / 0 |
| Lxy 0-1 | (1, 1) | 48 | D0 | undetermined | 39 / 9 / 0 / 0 |
| Lxy 0-1 | (1, 1) | 48 | D1 (of 12 with the column) | undetermined | 11 / 1 / 0 / 0 |
| Lxy 0-1 | (1, 1) | 48 | D2pp (of 12 with the column) | undetermined | 12 / 0 / 0 / 0 |
| Lxy 0-1 | (1, 1) | 48 | D3 (of 12 with the column) | undetermined | 10 / 2 / 0 / 0 |
| Lxy 0-1 | (any, 0) | 85 | | | |
| Lxy 0-1 | other | 2 | | | |
| Lxy 1-10 | (2, k>=1) | 1,110 | ref | 98.47% [98.00, 98.83] (1,093) | 1093 / 17 / 0 / 0 |
| Lxy 1-10 | (2, k>=1) | 1,110 | ours | 98.38% [97.90, 98.76] (1,092) | 1092 / 18 / 0 / 0 |
| Lxy 1-10 | (2, k>=1) | 1,110 | D0 | 96.22% [95.55, 96.79] (1,068) | 1068 / 42 / 0 / 0 |
| Lxy 1-10 | (2, k>=1) | 1,110 | D1 (of 159 with the column) | 93.71% [91.15, 95.64] (149) | 149 / 10 / 0 / 0 |
| Lxy 1-10 | (2, k>=1) | 1,110 | D2pp (of 159 with the column) | 96.86% [94.78, 98.21] (154) | 154 / 5 / 0 / 0 |
| Lxy 1-10 | (2, k>=1) | 1,110 | D3 (of 159 with the column) | 92.45% [89.74, 94.56] (147) | 147 / 12 / 0 / 0 |
| Lxy 1-10 | (1, 2) | 265 | ref | 99.62% [98.76, 99.93] (264) | 0 / 264 / 1 / 0 |
| Lxy 1-10 | (1, 2) | 265 | ours | 99.25% [98.26, 99.73] (263) | 1 / 263 / 1 / 0 |
| Lxy 1-10 | (1, 2) | 265 | D0 | 87.17% [84.78, 89.26] (231) | 23 / 231 / 11 / 0 |
| Lxy 1-10 | (1, 2) | 265 | D1 (of 52 with the column) | 67.31% [59.54, 74.32] (35) | 14 / 35 / 3 / 0 |
| Lxy 1-10 | (1, 2) | 265 | D2pp (of 52 with the column) | 5.77% [2.65, 11.06] (3) | 49 / 3 / 0 / 0 |
| Lxy 1-10 | (1, 2) | 265 | D3 (of 52 with the column) | 78.85% [71.64, 84.77] (41) | 5 / 41 / 6 / 0 |
| Lxy 1-10 | (0, k>=1) | 25 | ref | 100.00% [92.90, 100.00] (25) | 0 / 20 / 5 / 0 |
| Lxy 1-10 | (0, k>=1) | 25 | ours | 100.00% [92.90, 100.00] (25) | 0 / 20 / 5 / 0 |
| Lxy 1-10 | (0, k>=1) | 25 | D0 | 100.00% [92.90, 100.00] (25) | 0 / 20 / 5 / 0 |
| Lxy 1-10 | (0, k>=1) | 25 | D1 (of 7 with the column) | 57.14% [32.36, 79.39] (4) | 3 / 4 / 0 / 0 |
| Lxy 1-10 | (0, k>=1) | 25 | D2pp (of 7 with the column) | 42.86% [20.61, 67.64] (3) | 4 / 3 / 0 / 0 |
| Lxy 1-10 | (0, k>=1) | 25 | D3 (of 7 with the column) | 100.00% [76.87, 100.00] (7) | 0 / 6 / 1 / 0 |
| Lxy 1-10 | (1, 1) | 483 | ref | undetermined | 355 / 128 / 0 / 0 |
| Lxy 1-10 | (1, 1) | 483 | ours | undetermined | 358 / 125 / 0 / 0 |
| Lxy 1-10 | (1, 1) | 483 | D0 | undetermined | 374 / 109 / 0 / 0 |
| Lxy 1-10 | (1, 1) | 483 | D1 (of 100 with the column) | undetermined | 85 / 15 / 0 / 0 |
| Lxy 1-10 | (1, 1) | 483 | D2pp (of 100 with the column) | undetermined | 98 / 2 / 0 / 0 |
| Lxy 1-10 | (1, 1) | 483 | D3 (of 100 with the column) | undetermined | 76 / 24 / 0 / 0 |
| Lxy 1-10 | (any, 0) | 612 | | | |
| Lxy 1-10 | other | 0 | | | |
| Lxy 10-30 | (2, k>=1) | 1,268 | ref | 96.21% [95.60, 96.75] (1,220) | 1220 / 46 / 2 / 0 |
| Lxy 10-30 | (2, k>=1) | 1,268 | ours | 96.14% [95.52, 96.68] (1,219) | 1219 / 47 / 2 / 0 |
| Lxy 10-30 | (2, k>=1) | 1,268 | D0 | 93.53% [92.77, 94.23] (1,186) | 1186 / 78 / 4 / 0 |
| Lxy 10-30 | (2, k>=1) | 1,268 | D1 (of 107 with the column) | 90.65% [86.93, 93.49] (97) | 97 / 10 / 0 / 0 |
| Lxy 10-30 | (2, k>=1) | 1,268 | D2pp (of 107 with the column) | 96.26% [93.40, 98.04] (103) | 103 / 4 / 0 / 0 |
| Lxy 10-30 | (2, k>=1) | 1,268 | D3 (of 107 with the column) | 90.65% [86.93, 93.49] (97) | 97 / 10 / 0 / 0 |
| Lxy 10-30 | (1, 2) | 592 | ref | 97.64% [96.83, 98.26] (578) | 7 / 578 / 7 / 0 |
| Lxy 10-30 | (1, 2) | 592 | ours | 97.64% [96.83, 98.26] (578) | 6 / 578 / 8 / 0 |
| Lxy 10-30 | (1, 2) | 592 | D0 | 77.70% [75.86, 79.45] (460) | 91 / 460 / 41 / 0 |
| Lxy 10-30 | (1, 2) | 592 | D1 (of 82 with the column) | 70.73% [64.85, 76.05] (58) | 20 / 58 / 4 / 0 |
| Lxy 10-30 | (1, 2) | 592 | D2pp (of 82 with the column) | 14.63% [10.63, 19.63] (12) | 70 / 12 / 0 / 0 |
| Lxy 10-30 | (1, 2) | 592 | D3 (of 82 with the column) | 79.27% [73.81, 83.93] (65) | 12 / 65 / 5 / 0 |
| Lxy 10-30 | (0, k>=1) | 96 | ref | 98.96% [96.60, 99.82] (95) | 1 / 61 / 33 / 1 |
| Lxy 10-30 | (0, k>=1) | 96 | ours | 98.96% [96.60, 99.82] (95) | 1 / 61 / 33 / 1 |
| Lxy 10-30 | (0, k>=1) | 96 | D0 | 98.96% [96.60, 99.82] (95) | 1 / 61 / 33 / 1 |
| Lxy 10-30 | (0, k>=1) | 96 | D1 (of 14 with the column) | 42.86% [27.40, 59.54] (6) | 6 / 6 / 2 / 0 |
| Lxy 10-30 | (0, k>=1) | 96 | D2pp (of 14 with the column) | 42.86% [27.40, 59.54] (6) | 6 / 6 / 2 / 0 |
| Lxy 10-30 | (0, k>=1) | 96 | D3 (of 14 with the column) | 100.00% [87.68, 100.00] (14) | 0 / 10 / 4 / 0 |
| Lxy 10-30 | (1, 1) | 1,002 | ref | undetermined | 678 / 324 / 0 / 0 |
| Lxy 10-30 | (1, 1) | 1,002 | ours | undetermined | 679 / 323 / 0 / 0 |
| Lxy 10-30 | (1, 1) | 1,002 | D0 | undetermined | 757 / 245 / 0 / 0 |
| Lxy 10-30 | (1, 1) | 1,002 | D1 (of 177 with the column) | undetermined | 146 / 31 / 0 / 0 |
| Lxy 10-30 | (1, 1) | 1,002 | D2pp (of 177 with the column) | undetermined | 172 / 5 / 0 / 0 |
| Lxy 10-30 | (1, 1) | 1,002 | D3 (of 177 with the column) | undetermined | 139 / 38 / 0 / 0 |
| Lxy 10-30 | (any, 0) | 1,068 | | | |
| Lxy 10-30 | other | 3 | | | |
| Lxy 30-60 | (2, k>=1) | 582 | ref | 84.71% [83.07, 86.22] (493) | 493 / 81 / 8 / 0 |
| Lxy 30-60 | (2, k>=1) | 582 | ours | 85.05% [83.42, 86.55] (495) | 495 / 79 / 8 / 0 |
| Lxy 30-60 | (2, k>=1) | 582 | D0 | 82.47% [80.75, 84.08] (480) | 480 / 91 / 11 / 0 |
| Lxy 30-60 | (2, k>=1) | 582 | D1 (of 27 with the column) | 81.48% [70.89, 89.24] (22) | 22 / 4 / 1 / 0 |
| Lxy 30-60 | (2, k>=1) | 582 | D2pp (of 27 with the column) | 92.59% [83.65, 97.36] (25) | 25 / 1 / 1 / 0 |
| Lxy 30-60 | (2, k>=1) | 582 | D3 (of 27 with the column) | 81.48% [70.89, 89.24] (22) | 22 / 4 / 1 / 0 |
| Lxy 30-60 | (1, 2) | 714 | ref | 83.75% [82.25, 85.15] (598) | 9 / 598 / 107 / 0 |
| Lxy 30-60 | (1, 2) | 714 | ours | 84.17% [82.69, 85.56] (601) | 10 / 601 / 103 / 0 |
| Lxy 30-60 | (1, 2) | 714 | D0 | 68.07% [66.23, 69.85] (486) | 98 / 486 / 130 / 0 |
| Lxy 30-60 | (1, 2) | 714 | D1 (of 43 with the column) | 69.77% [61.17, 77.31] (30) | 5 / 30 / 8 / 0 |
| Lxy 30-60 | (1, 2) | 714 | D2pp (of 43 with the column) | 18.60% [12.44, 26.49] (8) | 34 / 8 / 1 / 0 |
| Lxy 30-60 | (1, 2) | 714 | D3 (of 43 with the column) | 74.42% [66.04, 81.49] (32) | 3 / 32 / 8 / 0 |
| Lxy 30-60 | (0, k>=1) | 450 | ref | 99.33% [98.69, 99.70] (447) | 2 / 290 / 158 / 0 |
| Lxy 30-60 | (0, k>=1) | 450 | ours | 99.33% [98.69, 99.70] (447) | 2 / 290 / 158 / 0 |
| Lxy 30-60 | (0, k>=1) | 450 | D0 | 98.89% [98.14, 99.37] (445) | 3 / 290 / 157 / 0 |
| Lxy 30-60 | (0, k>=1) | 450 | D1 (of 31 with the column) | 67.74% [57.24, 76.91] (21) | 9 / 15 / 7 / 0 |
| Lxy 30-60 | (0, k>=1) | 450 | D2pp (of 31 with the column) | 64.52% [53.95, 73.99] (20) | 11 / 13 / 7 / 0 |
| Lxy 30-60 | (0, k>=1) | 450 | D3 (of 31 with the column) | 100.00% [94.23, 100.00] (31) | 0 / 21 / 10 / 0 |
| Lxy 30-60 | (1, 1) | 1,090 | ref | undetermined | 670 / 420 / 0 / 0 |
| Lxy 30-60 | (1, 1) | 1,090 | ours | undetermined | 681 / 409 / 0 / 0 |
| Lxy 30-60 | (1, 1) | 1,090 | D0 | undetermined | 763 / 327 / 0 / 0 |
| Lxy 30-60 | (1, 1) | 1,090 | D1 (of 117 with the column) | undetermined | 87 / 30 / 0 / 0 |
| Lxy 30-60 | (1, 1) | 1,090 | D2pp (of 117 with the column) | undetermined | 107 / 10 / 0 / 0 |
| Lxy 30-60 | (1, 1) | 1,090 | D3 (of 117 with the column) | undetermined | 85 / 32 / 0 / 0 |
| Lxy 30-60 | (any, 0) | 1,098 | | | |
| Lxy 30-60 | other | 3 | | | |
| Lxy 60-110 | (2, k>=1) | 42 | ref | 35.71% [27.63, 44.57] (15) | 15 / 23 / 4 / 0 |
| Lxy 60-110 | (2, k>=1) | 42 | ours | 35.71% [27.63, 44.57] (15) | 15 / 23 / 4 / 0 |
| Lxy 60-110 | (2, k>=1) | 42 | D0 | 28.57% [21.10, 37.22] (12) | 12 / 20 / 10 / 0 |
| Lxy 60-110 | (1, 2) | 213 | ref | 58.22% [54.57, 61.78] (124) | 5 / 124 / 84 / 0 |
| Lxy 60-110 | (1, 2) | 213 | ours | 57.75% [54.10, 61.32] (123) | 6 / 123 / 84 / 0 |
| Lxy 60-110 | (1, 2) | 213 | D0 | 47.89% [44.25, 51.55] (102) | 11 / 102 / 100 / 0 |
| Lxy 60-110 | (1, 2) | 213 | D1 (of 1 with the column) | 0.00% [0.00, 68.27] (0) | 0 / 0 / 1 / 0 |
| Lxy 60-110 | (1, 2) | 213 | D2pp (of 1 with the column) | 0.00% [0.00, 68.27] (0) | 1 / 0 / 0 / 0 |
| Lxy 60-110 | (1, 2) | 213 | D3 (of 1 with the column) | 0.00% [0.00, 68.27] (0) | 0 / 0 / 1 / 0 |
| Lxy 60-110 | (0, k>=1) | 2,501 | ref | 99.68% [99.52, 99.79] (2,493) | 7 / 1516 / 977 / 1 |
| Lxy 60-110 | (0, k>=1) | 2,501 | ours | 99.72% [99.57, 99.82] (2,494) | 5 / 1518 / 977 / 1 |
| Lxy 60-110 | (0, k>=1) | 2,501 | D0 | 99.60% [99.43, 99.72] (2,491) | 9 / 1513 / 978 / 1 |
| Lxy 60-110 | (0, k>=1) | 2,501 | D1 (of 98 with the column) | 90.82% [86.90, 93.76] (89) | 6 / 73 / 19 / 0 |
| Lxy 60-110 | (0, k>=1) | 2,501 | D2pp (of 98 with the column) | 88.78% [84.63, 92.01] (87) | 9 / 71 / 18 / 0 |
| Lxy 60-110 | (0, k>=1) | 2,501 | D3 (of 98 with the column) | 96.94% [94.05, 98.60] (95) | 2 / 75 / 21 / 0 |
| Lxy 60-110 | (1, 1) | 247 | ref | undetermined | 110 / 137 / 0 / 0 |
| Lxy 60-110 | (1, 1) | 247 | ours | undetermined | 116 / 131 / 0 / 0 |
| Lxy 60-110 | (1, 1) | 247 | D0 | undetermined | 99 / 148 / 0 / 0 |
| Lxy 60-110 | (1, 1) | 247 | D1 (of 12 with the column) | undetermined | 7 / 5 / 0 / 0 |
| Lxy 60-110 | (1, 1) | 247 | D2pp (of 12 with the column) | undetermined | 10 / 2 / 0 / 0 |
| Lxy 60-110 | (1, 1) | 247 | D3 (of 12 with the column) | undetermined | 7 / 5 / 0 / 0 |
| Lxy 60-110 | (any, 0) | 1,276 | | | |
| Lxy 60-110 | other | 1 | | | |
| Lxy 110-1e+09 | (2, k>=1) | 33 | ref | 24.24% [16.32, 34.00] (8) | 8 / 21 / 4 / 0 |
| Lxy 110-1e+09 | (2, k>=1) | 33 | ours | 27.27% [18.96, 37.20] (9) | 9 / 20 / 4 / 0 |
| Lxy 110-1e+09 | (2, k>=1) | 33 | D0 | 24.24% [16.32, 34.00] (8) | 8 / 18 / 7 / 0 |
| Lxy 110-1e+09 | (1, 2) | 170 | ref | 45.88% [41.81, 50.01] (78) | 6 / 78 / 86 / 0 |
| Lxy 110-1e+09 | (1, 2) | 170 | ours | 47.06% [42.97, 51.19] (80) | 6 / 80 / 84 / 0 |
| Lxy 110-1e+09 | (1, 2) | 170 | D0 | 39.41% [35.45, 43.51] (67) | 10 / 67 / 93 / 0 |
| Lxy 110-1e+09 | (0, k>=1) | 7,190 | ref | 99.74% [99.66, 99.80] (7,171) | 18 / 6067 / 1104 / 1 |
| Lxy 110-1e+09 | (0, k>=1) | 7,190 | ours | 99.83% [99.77, 99.88] (7,178) | 9 / 6075 / 1105 / 1 |
| Lxy 110-1e+09 | (0, k>=1) | 7,190 | D0 | 99.62% [99.54, 99.70] (7,163) | 26 / 6059 / 1104 / 1 |
| Lxy 110-1e+09 | (0, k>=1) | 7,190 | D1 (of 31 with the column) | 90.32% [81.80, 95.54] (28) | 3 / 25 / 3 / 0 |
| Lxy 110-1e+09 | (0, k>=1) | 7,190 | D2pp (of 31 with the column) | 87.10% [78.06, 93.17] (27) | 4 / 24 / 3 / 0 |
| Lxy 110-1e+09 | (0, k>=1) | 7,190 | D3 (of 31 with the column) | 100.00% [94.23, 100.00] (31) | 0 / 28 / 3 / 0 |
| Lxy 110-1e+09 | (1, 1) | 411 | ref | undetermined | 162 / 249 / 0 / 0 |
| Lxy 110-1e+09 | (1, 1) | 411 | ours | undetermined | 166 / 245 / 0 / 0 |
| Lxy 110-1e+09 | (1, 1) | 411 | D0 | undetermined | 132 / 279 / 0 / 0 |
| Lxy 110-1e+09 | (any, 0) | 13,300 | | | |
| Lxy 110-1e+09 | other | 0 | | | |

## DSA muons on which the reference and ours differ

Direction: whether our decision moves the pair's kept count toward or away from the ideal outcome. Undetermined (class): the class has no ideal outcome ((1, 1), or no dark photon in acceptance). Undetermined (removing PF muon): a good PF muon whose slot removes the DSA muon, under the method that removes it, is assigned to no dark photon (the class may then miss it). A removing PF muon of the DSA muon's own dark photon is the normal case: the class counts it and the direction stands. Charge label: the charge-based truth label of truth_g3d.py (duplicate / distinct / unmatched).

| set | our decision | class | toward the ideal | away | undetermined (class) | undetermined (removing PF muon) | charge label duplicate / distinct / unmatched |
|---|---|---|---|---|---|---|---|
| five files | ours removes, reference keeps | (1, 1) | 0 | 0 | 7 | 0 | 4 / 3 / 0 |
| five files | ours keeps, reference removes | (1, 1) | 0 | 0 | 3 | 0 | 1 / 2 / 0 |
| 52 chunks | ours removes, reference keeps | (1, 1) | 0 | 0 | 31 | 0 | 8 / 23 / 0 |
| 52 chunks | ours removes, reference keeps | (1, 2) | 8 | 4 | 0 | 0 | 7 / 5 / 0 |
| 52 chunks | ours removes, reference keeps | (2, k>=1) | 5 | 0 | 0 | 0 | 5 / 0 / 0 |
| 52 chunks | ours removes, reference keeps | no dark photon in acceptance | 0 | 0 | 3 | 0 | 0 / 1 / 2 |
| 52 chunks | ours keeps, reference removes | (0, k>=1) | 0 | 0 | 0 | 12 | 0 / 12 / 0 |
| 52 chunks | ours keeps, reference removes | (1, 1) | 0 | 0 | 8 | 0 | 6 / 2 / 0 |
| 52 chunks | ours keeps, reference removes | (1, 2) | 0 | 3 | 0 | 2 | 3 / 2 / 0 |
| 52 chunks | ours keeps, reference removes | (2, k>=1) | 0 | 4 | 0 | 0 | 4 / 0 / 0 |
| 52 chunks | ours keeps, reference removes | no dark photon in acceptance | 0 | 0 | 3 | 0 | 0 / 0 / 3 |

- five files: 10 disagreements, 0 toward the ideal and 0 away. Ours removes a DSA muon the reference keeps in 7: 0 toward, 0 away, 7 undetermined by class, 0 undetermined by the removing PF muon. Ours keeps one the reference removes in 3: 0 toward, 0 away, 3 undetermined by class, 0 undetermined by the removing PF muon.
- 52 chunks: 83 disagreements, 13 toward the ideal and 11 away. Ours removes a DSA muon the reference keeps in 51: 13 toward, 4 away, 34 undetermined by class, 0 undetermined by the removing PF muon. Ours keeps one the reference removes in 32: 0 toward, 7 away, 11 undetermined by class, 14 undetermined by the removing PF muon.
- 52 chunks, the 38 disagreements in a class with an ideal outcome: the removing PF muon is assigned to no dark photon in 14, to the DSA muon's own in 24, to the other dark photon in 0. From the kept count alone, without the removing PF muon (column 'count only' below), they would read 27 toward and 11 away.

What the census does not decide. On the 52 chunks ours removes 51 DSA muons that the reference keeps; 31 of them are in the class (1, 1), which has no ideal outcome, and the charge label calls 23 of those distinct and 8 duplicate. The census therefore does not decide whether the lower 4mu yield of ours comes from duplicates the reference keeps or from siblings ours removes. The event-level section below does not decide it either: it narrows the question to the class (1, 1) DSA muons of the 4mu events whose decision differs, where only the charge label speaks, and that label rests on the DSA muon's reconstructed charge.

Every disagreement. Removing PF muons (of the method that removes): Muon index : shared segments : assigned dark photon (-1 none) : dR to the nearest generated muon : that muon's dark photon. Generated pT and Lxy: of the DSA muon's nearest generated muon.

| set | file | event | DSA index | our decision | class (n_pf, n_dsa) | kept by ref / ours in the pair | direction | count only | charge label | dark photon | removing PF muons | generated pT [GeV] | generated Lxy [cm] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| five files | TA1 | 68 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 7 | 1:3:7:0.00:7 | 119.8 | 21.64 |
| five files | TA1 | 137 | 3 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | duplicate | 5 | 0:3:5:0.05:5 | 142.5 | 29.02 |
| five files | TA1 | 176 | 2 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 2:2:5:0.01:5 | 112.0 | 60.03 |
| five files | TA2 | 43 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 8 | 2:2:8:0.02:8 | 257.0 | 59.84 |
| five files | TA2 | 131 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 5 | 2:4:5:0.00:5 | 74.5 | 6.57 |
| five files | TA2 | 190 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 6 | 1:3:6:0.07:6 | 346.0 | 36.86 |
| five files | TB1 | 189 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 5 | 0:2:5:0.00:5 | 60.8 | 37.77 |
| five files | TP1 | 2 | 3 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | distinct | 7 | 2:1:-1:0.42:7 | 155.0 | 19.52 |
| five files | TP2 | 123 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 5 | 0:2:5:0.00:5 | 241.0 | 53.14 |
| five files | TP2 | 143 | 1 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | distinct | 6 | 0:1:6:0.19:6 | 155.5 | 53.37 |
| 52 chunks | Oa_s001 | 129 | 0 | ours keeps, reference removes | (0, k>=1) = (0, 1) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 4 | 0:2:-1:0.41:4 | 82.8 | 289.11 |
| 52 chunks | Oa_s001 | 175 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 4 | 0:2:4:0.01:4 | 122.2 | 76.10 |
| 52 chunks | Oa_s002 | 262 | 0 | ours keeps, reference removes | (0, k>=1) = (0, 1) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 4 | 0:2:-1:0.58:4 | 113.2 | 215.47 |
| 52 chunks | Oa_s003 | 378 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 4 | 1:2:4:0.02:4 | 85.5 | 34.38 |
| 52 chunks | Ob_s000 | 134 | 2 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | duplicate | 4 | 0:1:4:0.12:4 | 34.1 | 383.66 |
| 52 chunks | Ob_s000 | 195 | 1 | ours keeps, reference removes | (1, 2) = (1, 2) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 4 | 1:1:-1:0.37:4 | 161.5 | 20.16 |
| 52 chunks | Ob_s001 | 270 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 0:2:5:0.01:5 | 81.5 | 53.30 |
| 52 chunks | Ob_s001 | 338 | 1 | ours removes, reference keeps | (1, 2) = (1, 2) | 1 / 0 | away | away | distinct | 4 | 1:2:4:0.01:4 | 66.8 | 33.90 |
| 52 chunks | Ob_s002 | 399 | 0 | ours keeps, reference removes | (0, k>=1) = (0, 1) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 4 | 0:1:-1:0.53:4 | 51.4 | 461.04 |
| 52 chunks | Ob_s004 | 267 | 1 | ours keeps, reference removes | (0, k>=1) = (0, 2) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 4 | 1:1:-1:0.54:4 | 117.8 | 151.94 |
| 52 chunks | Ob_s004 | 476 | 0 | ours keeps, reference removes | (0, k>=1) = (0, 1) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 4 | 0:2:-1:0.54:4 | 115.0 | 174.14 |
| 52 chunks | Oc_h001 | 97 | 1 | ours removes, reference keeps | (2, k>=1) = (2, 1) | 1 / 0 | toward | toward | duplicate | 5 | 2:2:5:0.19:5 | 238.5 | 41.58 |
| 52 chunks | Oc_s000 | 66 | 0 | ours keeps, reference removes | (0, k>=1) = (0, 1) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 4 | 1:2:-1:0.51:4 | 375.0 | 140.33 |
| 52 chunks | Oc_s000 | 80 | 1 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | duplicate | 5 | 0:3:5:0.00:5 | 207.5 | 40.00 |
| 52 chunks | Oc_s001 | 133 | 0 | ours removes, reference keeps | (2, k>=1) = (2, 1) | 1 / 0 | toward | toward | duplicate | 5 | 1:2:5:0.00:5 | 140.0 | 14.30 |
| 52 chunks | Oc_s001 | 196 | 2 | ours removes, reference keeps | (1, 2) = (1, 2) | 2 / 1 | toward | toward | duplicate | 4 | 0:2:4:0.03:4 | 90.5 | 96.81 |
| 52 chunks | Oc_s001 | 373 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 4 | 0:3:4:0.06:4 | 129.0 | 139.38 |
| 52 chunks | Oc_s002 | 93 | 1 | ours removes, reference keeps | (1, 2) = (1, 2) | 1 / 0 | away | away | duplicate | 5 | 1:2:5:0.00:5 | 113.0 | 19.07 |
| 52 chunks | Oc_s002 | 220 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 0:2:5:0.00:5 | 94.0 | 38.19 |
| 52 chunks | Oc_s003 | 349 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 4 | 0:2:4:0.03:4 | 109.2 | 34.22 |
| 52 chunks | Oc_s003 | 492 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 4 | 0:3:4:0.02:4 | 138.0 | 55.01 |
| 52 chunks | Oc_s004 | 16 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 0:2:5:0.00:5 | 339.0 | 35.03 |
| 52 chunks | Od_s000 | 144 | 3 | ours keeps, reference removes | (0, k>=1) = (0, 1) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 4 | 2:2:-1:0.47:4 | 131.0 | 105.73 |
| 52 chunks | Od_s000 | 304 | 2 | ours removes, reference keeps | (1, 2) = (1, 2) | 2 / 1 | toward | toward | duplicate | 4 | 2:3:4:0.01:4 | 462.0 | 40.08 |
| 52 chunks | Od_s000 | 339 | 0 | ours keeps, reference removes | (2, k>=1) = (2, 1) | 0 / 1 | away | away | duplicate | 5 | 0:3:5:0.00:5 | 213.0 | 3.76 |
| 52 chunks | Od_s000 | 350 | 1 | ours keeps, reference removes | no dark photon in acceptance |  | undetermined (class) | undetermined (class) | unmatched | -1 | 2:3:4:0.01:4 | 440.0 | 25.79 |
| 52 chunks | Od_s000 | 378 | 4 | ours removes, reference keeps | (1, 2) = (1, 2) | 2 / 1 | toward | toward | distinct | 7 | 3:2:7:0.04:7 | 488.0 | 35.34 |
| 52 chunks | Od_s000 | 496 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 1:2:5:0.00:5 | 207.0 | 0.63 |
| 52 chunks | Od_s001 | 29 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 8 | 2:2:8:0.00:8 | 192.5 | 8.04 |
| 52 chunks | Od_s001 | 37 | 3 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 5 | 1:3:5:0.08:5 | 130.0 | 41.86 |
| 52 chunks | Od_s001 | 63 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 0:2:5:0.11:5 | 34.5 | 63.83 |
| 52 chunks | Od_s001 | 148 | 2 | ours keeps, reference removes | (2, k>=1) = (2, 2) | 0 / 1 | away | away | duplicate | 7 | 2:2:7:0.01:7 | 466.0 | 13.53 |
| 52 chunks | Od_s001 | 256 | 2 | ours keeps, reference removes | (2, k>=1) = (2, 1) | 0 / 1 | away | away | duplicate | 4 | 1:3:4:0.00:4 | 56.1 | 12.19 |
| 52 chunks | Od_s001 | 457 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 0:2:5:0.00:5 | 87.0 | 22.09 |
| 52 chunks | Od_s001 | 474 | 3 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | duplicate | 5 | 1:3:5:0.00:5 | 308.0 | 9.85 |
| 52 chunks | Od_s002 | 72 | 3 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 4 | 0:4:4:0.00:4 | 72.8 | 7.97 |
| 52 chunks | Od_s002 | 168 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 6 | 1:2:6:0.02:6 | 342.0 | 49.48 |
| 52 chunks | Od_s003 | 21 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 2:3:5:0.00:5 | 147.0 | 0.78 |
| 52 chunks | Od_s003 | 313 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 2:2:5:0.01:5 | 427.0 | 30.90 |
| 52 chunks | Od_s003 | 329 | 4 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 2:1:5:0.01:5 | 349.0 | 60.98 |
| 52 chunks | Od_s003 | 339 | 3 | ours keeps, reference removes | (1, 2) = (1, 2) | 1 / 2 | away | away | duplicate | 5 | 2:2:5:0.17:5 | 86.2 | 29.20 |
| 52 chunks | Od_s004 | 29 | 2 | ours keeps, reference removes | no dark photon in acceptance |  | undetermined (class) | undetermined (class) | unmatched | -1 | 3:4:7:0.00:7 | 50.9 | 3.18 |
| 52 chunks | Od_s004 | 159 | 3 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | duplicate | 5 | 0:3:5:0.03:5 | 196.5 | 39.14 |
| 52 chunks | Od_s004 | 244 | 2 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 4 | 0:3:4:0.02:4 | 282.0 | 107.08 |
| 52 chunks | Od_s004 | 399 | 4 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | duplicate | 4 | 1:1:4:0.11:4 | 63.6 | 35.87 |
| 52 chunks | Oe_s000 | 107 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 4 | 1:4:4:0.00:4 | 348.0 | 5.42 |
| 52 chunks | Oe_s000 | 169 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 4 | 0:2:4:0.00:4 | 315.0 | 24.16 |
| 52 chunks | Oe_s000 | 284 | 1 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | duplicate | 4 | 2:3:4:0.00:4 | 54.8 | 12.19 |
| 52 chunks | Oe_s001 | 99 | 1 | ours removes, reference keeps | (1, 2) = (1, 2) | 1 / 0 | away | away | distinct | 5 | 0:3:5:0.00:5 | 11.1 | 1.56 |
| 52 chunks | Oe_s003 | 193 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 6 | 0:1:6:0.02:6 | 121.2 | 55.22 |
| 52 chunks | Oe_s003 | 283 | 0 | ours removes, reference keeps | no dark photon in acceptance |  | undetermined (class) | undetermined (class) | unmatched | -1 | 0:2:6:0.00:6 | 377.0 | 32.55 |
| 52 chunks | Oe_s003 | 309 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 5 | 1:4:5:0.00:5 | 234.0 | 28.82 |
| 52 chunks | Oe_s003 | 332 | 2 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | distinct | 6 | 2:1:6:0.18:6 | 138.5 | 41.43 |
| 52 chunks | Of_s000 | 475 | 1 | ours removes, reference keeps | (1, 2) = (1, 2) | 2 / 1 | toward | toward | duplicate | 5 | 2:2:5:0.08:5 | 11.8 | 111.82 |
| 52 chunks | Of_s001 | 433 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 4 | 2:4:4:0.04:4 | 62.8 | 72.22 |
| 52 chunks | Of_s002 | 249 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 4 | 1:2:4:0.09:4 | 70.0 | 169.18 |
| 52 chunks | Of_s002 | 389 | 0 | ours removes, reference keeps | (2, k>=1) = (2, 1) | 1 / 0 | toward | toward | duplicate | 7 | 2:3:7:0.03:7 | 33.2 | 200.19 |
| 52 chunks | Of_s003 | 191 | 4 | ours removes, reference keeps | (1, 2) = (1, 2) | 2 / 1 | toward | toward | duplicate | 5 | 2:2:5:0.12:5 | 47.9 | 235.47 |
| 52 chunks | Of_s003 | 347 | 0 | ours keeps, reference removes | (2, k>=1) = (2, 2) | 0 / 1 | away | away | duplicate | 5 | 1:2:5:0.22:5 | 16.1 | 44.35 |
| 52 chunks | Og_s000 | 353 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 7 | 0:2:7:0.00:7 | 75.5 | 36.13 |
| 52 chunks | Og_s001 | 209 | 1 | ours keeps, reference removes | (0, k>=1) = (0, 2) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 4 | 1:2:-1:0.49:4 | 68.2 | 89.68 |
| 52 chunks | Og_s001 | 334 | 1 | ours keeps, reference removes | (1, 2) = (1, 2) | 0 / 1 | undetermined (removing PF muon) | toward | duplicate | 5 | 2:2:-1:0.35:5 | 144.0 | 28.48 |
| 52 chunks | Og_s001 | 379 | 5 | ours keeps, reference removes | (0, k>=1) = (0, 2) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 5 | 2:3:-1:0.59:5 | 94.2 | 127.47 |
| 52 chunks | Og_s002 | 390 | 2 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 7 | 3:1:-1:0.66:7 | 52.5 | 50.38 |
| 52 chunks | Og_s002 | 462 | 0 | ours keeps, reference removes | (1, 2) = (1, 2) | 1 / 2 | away | away | duplicate | 4 | 0:5:4:0.04:4 | 55.1 | 76.77 |
| 52 chunks | Og_s003 | 165 | 3 | ours keeps, reference removes | (0, k>=1) = (0, 2) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 5 | 2:2:-1:0.54:5 | 48.4 | 125.56 |
| 52 chunks | Og_s003 | 450 | 0 | ours removes, reference keeps | (1, 2) = (1, 2) | 2 / 1 | toward | toward | duplicate | 4 | 0:2:4:0.01:4 | 111.5 | 54.08 |
| 52 chunks | Og_s004 | 81 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 6 | 1:2:6:0.03:6 | 103.2 | 238.12 |
| 52 chunks | Og_s004 | 113 | 0 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 4 | 1:4:4:0.04:4 | 111.2 | 63.88 |
| 52 chunks | Oh_h000 | 32 | 3 | ours removes, reference keeps | (2, k>=1) = (2, 2) | 1 / 0 | toward | toward | duplicate | 5 | 0:2:5:0.06:5 | 19.1 | 40.77 |
| 52 chunks | Oh_h000 | 121 | 6 | ours removes, reference keeps | (1, 2) = (1, 2) | 1 / 0 | away | away | distinct | 5 | 2:2:5:0.02:5 | 30.0 | 108.77 |
| 52 chunks | Oh_s000 | 168 | 1 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | distinct | 6 | 1:1:6:0.03:6 | 76.5 | 597.63 |
| 52 chunks | Oh_s001 | 250 | 0 | ours keeps, reference removes | (0, k>=1) = (0, 1) | 0 / 1 | undetermined (removing PF muon) | toward | distinct | 9 | 0:1:-1:0.54:9 | 99.8 | 558.77 |
| 52 chunks | Oh_s002 | 162 | 0 | ours removes, reference keeps | (1, 2) = (1, 2) | 2 / 1 | toward | toward | distinct | 5 | 1:1:5:0.07:5 | 44.0 | 242.33 |
| 52 chunks | Oh_s002 | 350 | 1 | ours keeps, reference removes | (1, 2) = (1, 2) | 1 / 2 | away | away | distinct | 5 | 1:2:5:0.17:5 | 80.2 | 148.68 |
| 52 chunks | Oh_s002 | 372 | 0 | ours removes, reference keeps | (2, k>=1) = (2, 2) | 1 / 0 | toward | toward | duplicate | 5 | 2:2:5:0.00:5 | 229.0 | 36.25 |
| 52 chunks | Oh_s002 | 388 | 0 | ours removes, reference keeps | no dark photon in acceptance |  | undetermined (class) | undetermined (class) | distinct | 4 | 0:2:4:0.06:4 | 239.0 | 308.97 |
| 52 chunks | Oh_s003 | 315 | 2 | ours removes, reference keeps | (1, 1) = (1, 1) | 1 / 0 | undetermined (class) | undetermined (class) | duplicate | 5 | 0:2:5:0.04:5 | 192.5 | 215.39 |
| 52 chunks | Oh_s003 | 333 | 2 | ours keeps, reference removes | no dark photon in acceptance |  | undetermined (class) | undetermined (class) | unmatched | -1 | 0:2:6:0.00:6 | 144.5 | 6.43 |
| 52 chunks | Oh_s004 | 103 | 0 | ours keeps, reference removes | (1, 1) = (1, 1) | 0 / 1 | undetermined (class) | undetermined (class) | distinct | 4 | 1:2:4:0.10:4 | 98.8 | 102.96 |
| 52 chunks | Oh_s004 | 164 | 0 | ours keeps, reference removes | (0, k>=1) = (0, 2) | 1 / 2 | undetermined (removing PF muon) | toward | distinct | 6 | 1:2:-1:0.57:6 | 66.2 | 163.58 |
| 52 chunks | Oh_s004 | 345 | 4 | ours removes, reference keeps | (1, 2) = (1, 2) | 2 / 1 | toward | toward | duplicate | 5 | 1:1:5:0.01:5 | 77.8 | 56.79 |
| 52 chunks | Oh_s004 | 355 | 2 | ours removes, reference keeps | no dark photon in acceptance |  | undetermined (class) | undetermined (class) | unmatched | -1 | 2:1:-1:0.88:4 | 236.0 | 28.59 |

## Charge-based truth labels against the classes (selected DSA muons of dark photons in acceptance)

| class | duplicate | distinct | unmatched |
|---|---|---|---|
| (2, k>=1) | 5,047 | 69 | 4 |
| (1, 2) | 2,015 | 1,947 | 4 |
| (0, k>=1) | 0 | 12,525 | 32 |
| (1, 1) | 2,309 | 971 | 1 |
| other | 15 | 9 | 0 |

In the class (2, k>=1) the charge-based label is duplicate for 5,047 of 5,120 DSA muons.

## Signal events whose 4mu decision differs (event level)

The 52 chunks of frozen_test/out_of_sample (22,400 events) through the processor again, reference (ref: run_proc_alias.py --flavour asprod --nseg-correction on the EXONanoAOD of the chunk) and ours (G2: run_proc_g2.py --prefix G2_ on our diagnostic NANO with the scaled-window friend), with the package of the frozen test and with the package of selection_on_main, as in those runs (tools unchanged, channel list extended by base_sr, 4mu_sr, 2mu2e_sr), the selected events recorded (jobs/oos_events/). The two runs of a chunk read different files (the EXONanoAOD and our NANO), so objects other than the DSA cross-cleaning columns can differ too. DSA muons whose decision differs: those of the census (selected on both sides). Raw events.

| package | channel | events, reference | events, ours | ours loses | ours gains | net (reference - ours) |
|---|---|---|---|---|---|---|
| package of the frozen test | 4mu | 865 | 858 | 9 | 2 | 7 |
| package of the frozen test | 4mu_sr | 852 | 845 | 9 | 2 | 7 |
| package of selection_on_main | 4mu | 686 | 677 | 10 | 1 | 9 |
| package of selection_on_main | 4mu_sr | 611 | 603 | 9 | 1 | 8 |

Check: the 4mu yields equal those of the earlier runs (package of the frozen test 865 / 858, package of selection_on_main 686 / 677); in every run the listed events equal the last cutflow row of each channel.

Every event whose decision differs. DSA muons: index, our decision, census class, direction (and the count-only direction where it differs), removing PF muons (Muon index : shared segments : assigned dark photon : dR to the nearest generated muon : its dark photon), charge label, generated pT [GeV] and Lxy [cm]. Lepton jets: [PF muons, DSA muons, electrons, photons] per lepton jet (— not selected). Truth of the DSA muon (from the EXONanoAOD of the chunk): its pT [GeV], pT error and charge; the good PF muons assigned to its dark photon (pT, charge); the dark photon's two generated muons (pT, charge, dR to the DSA muon at the vertex, the direction truth_g3d.py matches on); pT ratio = pT(DSA) / pT of the generated muon the charge label assigns it (nearest of its charge within dR < 0.3; * when that muon is not of this dark photon); dR diff = dR to the generated muon of the other charge minus dR to the one of the same charge.

Sample: channel, m(Bs), m(Zd), ctau of the chunk's signal point (frozen_test/out_of_sample/oos_follow_{1,2}.txt).

| package | channel | sample | chunk:event | ours | DSA muons whose decision differs | truth of the DSA muon | pT ratio | dR diff | lepton jets, reference | lepton jets, ours |
|---|---|---|---|---|---|---|---|---|---|---|
| frozen | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s000:496 | ours loses it | 1: ours removes, reference keeps, (1, 1), undetermined (class), [1:2:5:0.00:5], distinct, 207.0, 0.63 | DSA 53.2 +- 34.9 (+1); PF 217.7 (-1); generated 207.0 (+1, dR 0.031), 212.0 (-1, dR 0.032) | 0.26 | +0.001 | [[1,1,0,0],[1,1,0,0]] | — |
| frozen | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s001:37 | ours loses it | 3: ours removes, reference keeps, (1, 1), undetermined (class), [1:3:5:0.08:5], duplicate, 130.0, 41.86 | DSA 12.6 +- 4.5 (+1); PF 128.4 (+1); generated 130.0 (+1, dR 0.279), 288.0 (-1, dR 0.283) | 0.10 | +0.004 | [[1,1,0,0],[1,1,0,0]] | — |
| frozen | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s001:457 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [0:2:5:0.00:5], distinct, 87.0, 22.09 | DSA 82.7 +- 45.9 (-1); PF 330.8 (+1); generated 87.0 (-1, dR 0.006), 302.0 (+1, dR 0.012) | 0.95 | +0.006 | [[1,1,0,0],[2,0,0,0]] | — |
| frozen | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:21 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [2:3:5:0.00:5], distinct, 147.0, 0.78 | DSA 13.2 +- 9.7 (+1); PF 143.6 (-1); generated 147.0 (-1, dR 0.220), 379.0 (+1, dR 0.220) | 0.04 | -0.000 | [[2,0,0,0],[1,1,0,0]] | — |
| frozen | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:313 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [2:2:5:0.01:5], distinct, 427.0, 30.90 | DSA 42.5 +- 22.7 (+1); PF 61.7 (-1); generated 427.0 (+1, dR 0.037), 58.4 (-1, dR 0.045) | 0.10 | +0.008 | [[1,1,0,0],[0,2,0,0]] | — |
| frozen | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:329 | ours loses it | 4: ours removes, reference keeps, (1, 1), undetermined (class), [2:1:5:0.01:5], distinct, 349.0, 60.98 | DSA 108.8 +- 57.4 (+1); PF 47.7 (-1); generated 20.5 (-1, dR 0.037), 349.0 (+1, dR 0.024) | 0.31 | +0.013 | [[2,0,0,0],[1,1,0,0]] | — |
| frozen | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s004:159 | ours gains it | 3: ours keeps, reference removes, (1, 1), undetermined (class), [0:3:5:0.03:5], duplicate, 196.5, 39.14 | DSA 25.0 +- 22.4 (+1); PF 416.3 (+1); generated 280.0 (+1, dR 0.283), 196.5 (-1, dR 0.279) | 0.09 | -0.003 | — | [[2,0,0,0],[1,1,0,0]] |
| frozen | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s004:244 | ours loses it | 2: ours removes, reference keeps, (1, 1), undetermined (class), [0:3:4:0.02:4], distinct, 282.0, 107.08 | DSA 10.5 +- 1.1 (+1); PF 46.2 (-1); generated 282.0 (+1, dR 0.222), 184.0 (-1, dR 0.224) | 0.04 | +0.002 | [[1,1,0,1],[1,1,0,0]] | — |
| frozen | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s004:399 | ours gains it | 4: ours keeps, reference removes, (1, 1), undetermined (class), [1:1:4:0.11:4], duplicate, 63.6, 35.87 | DSA 59.9 +- 23.6 (+1); PF 68.4 (+1); generated 63.6 (+1, dR 0.011), 134.0 (-1, dR 0.014) | 0.94 | +0.003 | — | [[1,1,0,0],[1,1,0,0]] |
| frozen | 4mu | 4Mu_1000GeV_5p0GeV_40p0mm | Oe_s003:309 | ours loses it | 1: ours removes, reference keeps, (1, 1), undetermined (class), [1:4:5:0.00:5], distinct, 234.0, 28.82 | DSA 12.1 +- 1.3 (+1); PF 217.0 (-1); generated 235.5 (-1, dR 0.168), 234.0 (+1, dR 0.164) | 0.05 | +0.003 | [[1,1,0,0],[1,1,0,0]] | — |
| frozen | 4mu | 4Mu_500GeV_0p25GeV_4p0mm | Og_s004:113 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [1:4:4:0.04:4], distinct, 111.2, 63.88 | DSA 24.5 +- 14.7 (-1); PF 48.5 (+1); generated 111.2 (+1, dR 0.046), 54.8 (-1, dR 0.046) | 0.45 | +0.000 | [[2,0,0,0],[1,1,0,0]] | — |
| frozen | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s000:496 | ours loses it | 1: ours removes, reference keeps, (1, 1), undetermined (class), [1:2:5:0.00:5], distinct, 207.0, 0.63 | DSA 53.2 +- 34.9 (+1); PF 217.7 (-1); generated 207.0 (+1, dR 0.031), 212.0 (-1, dR 0.032) | 0.26 | +0.001 | [[1,1,0,0],[1,1,0,0]] | — |
| frozen | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s001:37 | ours loses it | 3: ours removes, reference keeps, (1, 1), undetermined (class), [1:3:5:0.08:5], duplicate, 130.0, 41.86 | DSA 12.6 +- 4.5 (+1); PF 128.4 (+1); generated 130.0 (+1, dR 0.279), 288.0 (-1, dR 0.283) | 0.10 | +0.004 | [[1,1,0,0],[1,1,0,0]] | — |
| frozen | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s001:457 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [0:2:5:0.00:5], distinct, 87.0, 22.09 | DSA 82.7 +- 45.9 (-1); PF 330.8 (+1); generated 87.0 (-1, dR 0.006), 302.0 (+1, dR 0.012) | 0.95 | +0.006 | [[1,1,0,0],[2,0,0,0]] | — |
| frozen | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:21 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [2:3:5:0.00:5], distinct, 147.0, 0.78 | DSA 13.2 +- 9.7 (+1); PF 143.6 (-1); generated 147.0 (-1, dR 0.220), 379.0 (+1, dR 0.220) | 0.04 | -0.000 | [[2,0,0,0],[1,1,0,0]] | — |
| frozen | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:313 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [2:2:5:0.01:5], distinct, 427.0, 30.90 | DSA 42.5 +- 22.7 (+1); PF 61.7 (-1); generated 427.0 (+1, dR 0.037), 58.4 (-1, dR 0.045) | 0.10 | +0.008 | [[1,1,0,0],[0,2,0,0]] | — |
| frozen | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:329 | ours loses it | 4: ours removes, reference keeps, (1, 1), undetermined (class), [2:1:5:0.01:5], distinct, 349.0, 60.98 | DSA 108.8 +- 57.4 (+1); PF 47.7 (-1); generated 20.5 (-1, dR 0.037), 349.0 (+1, dR 0.024) | 0.31 | +0.013 | [[2,0,0,0],[1,1,0,0]] | — |
| frozen | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s004:159 | ours gains it | 3: ours keeps, reference removes, (1, 1), undetermined (class), [0:3:5:0.03:5], duplicate, 196.5, 39.14 | DSA 25.0 +- 22.4 (+1); PF 416.3 (+1); generated 280.0 (+1, dR 0.283), 196.5 (-1, dR 0.279) | 0.09 | -0.003 | — | [[2,0,0,0],[1,1,0,0]] |
| frozen | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s004:244 | ours loses it | 2: ours removes, reference keeps, (1, 1), undetermined (class), [0:3:4:0.02:4], distinct, 282.0, 107.08 | DSA 10.5 +- 1.1 (+1); PF 46.2 (-1); generated 282.0 (+1, dR 0.222), 184.0 (-1, dR 0.224) | 0.04 | +0.002 | [[1,1,0,1],[1,1,0,0]] | — |
| frozen | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s004:399 | ours gains it | 4: ours keeps, reference removes, (1, 1), undetermined (class), [1:1:4:0.11:4], duplicate, 63.6, 35.87 | DSA 59.9 +- 23.6 (+1); PF 68.4 (+1); generated 63.6 (+1, dR 0.011), 134.0 (-1, dR 0.014) | 0.94 | +0.003 | — | [[1,1,0,0],[1,1,0,0]] |
| frozen | 4mu_sr | 4Mu_1000GeV_5p0GeV_40p0mm | Oe_s003:309 | ours loses it | 1: ours removes, reference keeps, (1, 1), undetermined (class), [1:4:5:0.00:5], distinct, 234.0, 28.82 | DSA 12.1 +- 1.3 (+1); PF 217.0 (-1); generated 235.5 (-1, dR 0.168), 234.0 (+1, dR 0.164) | 0.05 | +0.003 | [[1,1,0,0],[1,1,0,0]] | — |
| frozen | 4mu_sr | 4Mu_500GeV_0p25GeV_4p0mm | Og_s004:113 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [1:4:4:0.04:4], distinct, 111.2, 63.88 | DSA 24.5 +- 14.7 (-1); PF 48.5 (+1); generated 111.2 (+1, dR 0.046), 54.8 (-1, dR 0.046) | 0.45 | +0.000 | [[2,0,0,0],[1,1,0,0]] | — |
| main | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s000:496 | ours loses it | 1: ours removes, reference keeps, (1, 1), undetermined (class), [1:2:5:0.00:5], distinct, 207.0, 0.63 | DSA 53.2 +- 34.9 (+1); PF 217.7 (-1); generated 207.0 (+1, dR 0.031), 212.0 (-1, dR 0.032) | 0.26 | +0.001 | [[1,1,0,0],[1,1,0,0]] | — |
| main | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s001:37 | ours loses it | 3: ours removes, reference keeps, (1, 1), undetermined (class), [1:3:5:0.08:5], duplicate, 130.0, 41.86 | DSA 12.6 +- 4.5 (+1); PF 128.4 (+1); generated 130.0 (+1, dR 0.279), 288.0 (-1, dR 0.283) | 0.10 | +0.004 | [[1,1,0,0],[1,1,0,0]] | — |
| main | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s001:256 | ours loses it | 2: ours keeps, reference removes, (2, k>=1), away, [1:3:4:0.00:4], duplicate, 56.1, 12.19 | DSA 16.7 +- 15.0 (-1); PF 348.5 (+1), 37.3 (-1); generated 378.0 (+1, dR 0.286), 56.1 (-1, dR 0.278) | 0.30 | +0.007 | [[2,0,0,0],[2,0,0,0]] | — |
| main | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s001:457 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [0:2:5:0.00:5], distinct, 87.0, 22.09 | DSA 82.7 +- 45.9 (-1); PF 330.8 (+1); generated 87.0 (-1, dR 0.006), 302.0 (+1, dR 0.012) | 0.95 | +0.006 | [[1,1,0,0],[2,0,0,0]] | — |
| main | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:21 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [2:3:5:0.00:5], distinct, 147.0, 0.78 | DSA 13.2 +- 9.7 (+1); PF 143.6 (-1); generated 147.0 (-1, dR 0.220), 379.0 (+1, dR 0.220) | 0.04 | -0.000 | [[2,0,0,0],[1,1,0,0]] | — |
| main | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:313 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [2:2:5:0.01:5], distinct, 427.0, 30.90 | DSA 42.5 +- 22.7 (+1); PF 61.7 (-1); generated 427.0 (+1, dR 0.037), 58.4 (-1, dR 0.045) | 0.10 | +0.008 | [[1,1,0,0],[0,2,0,0]] | — |
| main | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:329 | ours loses it | 4: ours removes, reference keeps, (1, 1), undetermined (class), [2:1:5:0.01:5], distinct, 349.0, 60.98 | DSA 108.8 +- 57.4 (+1); PF 47.7 (-1); generated 20.5 (-1, dR 0.037), 349.0 (+1, dR 0.024) | 0.31 | +0.013 | [[2,0,0,0],[1,1,0,0]] | — |
| main | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s004:244 | ours loses it | 2: ours removes, reference keeps, (1, 1), undetermined (class), [0:3:4:0.02:4], distinct, 282.0, 107.08 | DSA 10.5 +- 1.1 (+1); PF 46.2 (-1); generated 282.0 (+1, dR 0.222), 184.0 (-1, dR 0.224) | 0.04 | +0.002 | [[1,1,0,1],[1,1,0,0]] | — |
| main | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s004:399 | ours gains it | 4: ours keeps, reference removes, (1, 1), undetermined (class), [1:1:4:0.11:4], duplicate, 63.6, 35.87 | DSA 59.9 +- 23.6 (+1); PF 68.4 (+1); generated 63.6 (+1, dR 0.011), 134.0 (-1, dR 0.014) | 0.94 | +0.003 | — | [[1,1,0,0],[1,1,0,0]] |
| main | 4mu | 4Mu_1000GeV_5p0GeV_40p0mm | Oe_s003:309 | ours loses it | 1: ours removes, reference keeps, (1, 1), undetermined (class), [1:4:5:0.00:5], distinct, 234.0, 28.82 | DSA 12.1 +- 1.3 (+1); PF 217.0 (-1); generated 235.5 (-1, dR 0.168), 234.0 (+1, dR 0.164) | 0.05 | +0.003 | [[1,1,0,0],[1,1,0,0]] | — |
| main | 4mu | 4Mu_500GeV_0p25GeV_4p0mm | Og_s004:113 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [1:4:4:0.04:4], distinct, 111.2, 63.88 | DSA 24.5 +- 14.7 (-1); PF 48.5 (+1); generated 111.2 (+1, dR 0.046), 54.8 (-1, dR 0.046) | 0.45 | +0.000 | [[2,0,0,0],[1,1,0,0]] | — |
| main | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s000:496 | ours loses it | 1: ours removes, reference keeps, (1, 1), undetermined (class), [1:2:5:0.00:5], distinct, 207.0, 0.63 | DSA 53.2 +- 34.9 (+1); PF 217.7 (-1); generated 207.0 (+1, dR 0.031), 212.0 (-1, dR 0.032) | 0.26 | +0.001 | [[1,1,0,0],[1,1,0,0]] | — |
| main | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s001:37 | ours loses it | 3: ours removes, reference keeps, (1, 1), undetermined (class), [1:3:5:0.08:5], duplicate, 130.0, 41.86 | DSA 12.6 +- 4.5 (+1); PF 128.4 (+1); generated 130.0 (+1, dR 0.279), 288.0 (-1, dR 0.283) | 0.10 | +0.004 | [[1,1,0,0],[1,1,0,0]] | — |
| main | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s001:256 | ours loses it | 2: ours keeps, reference removes, (2, k>=1), away, [1:3:4:0.00:4], duplicate, 56.1, 12.19 | DSA 16.7 +- 15.0 (-1); PF 348.5 (+1), 37.3 (-1); generated 378.0 (+1, dR 0.286), 56.1 (-1, dR 0.278) | 0.30 | +0.007 | [[2,0,0,0],[2,0,0,0]] | — |
| main | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s001:457 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [0:2:5:0.00:5], distinct, 87.0, 22.09 | DSA 82.7 +- 45.9 (-1); PF 330.8 (+1); generated 87.0 (-1, dR 0.006), 302.0 (+1, dR 0.012) | 0.95 | +0.006 | [[1,1,0,0],[2,0,0,0]] | — |
| main | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:21 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [2:3:5:0.00:5], distinct, 147.0, 0.78 | DSA 13.2 +- 9.7 (+1); PF 143.6 (-1); generated 147.0 (-1, dR 0.220), 379.0 (+1, dR 0.220) | 0.04 | -0.000 | [[2,0,0,0],[1,1,0,0]] | — |
| main | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s003:329 | ours loses it | 4: ours removes, reference keeps, (1, 1), undetermined (class), [2:1:5:0.01:5], distinct, 349.0, 60.98 | DSA 108.8 +- 57.4 (+1); PF 47.7 (-1); generated 20.5 (-1, dR 0.037), 349.0 (+1, dR 0.024) | 0.31 | +0.013 | [[2,0,0,0],[1,1,0,0]] | — |
| main | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s004:244 | ours loses it | 2: ours removes, reference keeps, (1, 1), undetermined (class), [0:3:4:0.02:4], distinct, 282.0, 107.08 | DSA 10.5 +- 1.1 (+1); PF 46.2 (-1); generated 282.0 (+1, dR 0.222), 184.0 (-1, dR 0.224) | 0.04 | +0.002 | [[1,1,0,1],[1,1,0,0]] | — |
| main | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | Od_s004:399 | ours gains it | 4: ours keeps, reference removes, (1, 1), undetermined (class), [1:1:4:0.11:4], duplicate, 63.6, 35.87 | DSA 59.9 +- 23.6 (+1); PF 68.4 (+1); generated 63.6 (+1, dR 0.011), 134.0 (-1, dR 0.014) | 0.94 | +0.003 | — | [[1,1,0,0],[1,1,0,0]] |
| main | 4mu_sr | 4Mu_1000GeV_5p0GeV_40p0mm | Oe_s003:309 | ours loses it | 1: ours removes, reference keeps, (1, 1), undetermined (class), [1:4:5:0.00:5], distinct, 234.0, 28.82 | DSA 12.1 +- 1.3 (+1); PF 217.0 (-1); generated 235.5 (-1, dR 0.168), 234.0 (+1, dR 0.164) | 0.05 | +0.003 | [[1,1,0,0],[1,1,0,0]] | — |
| main | 4mu_sr | 4Mu_500GeV_0p25GeV_4p0mm | Og_s004:113 | ours loses it | 0: ours removes, reference keeps, (1, 1), undetermined (class), [1:4:4:0.04:4], distinct, 111.2, 63.88 | DSA 24.5 +- 14.7 (-1); PF 48.5 (+1); generated 111.2 (+1, dR 0.046), 54.8 (-1, dR 0.046) | 0.45 | +0.000 | [[2,0,0,0],[1,1,0,0]] | — |

pT(DSA) / pT of the charge label's generated muon inside 0.67-1.5 (the J/psi ownership window on pT(DSA)/pT(i)), per DSA muon whose decision differs:

| package | channel | ours loses: inside / outside | ours gains: inside / outside |
|---|---|---|---|
| frozen | 4mu | 1 / 8 | 1 / 1 |
| frozen | 4mu_sr | 1 / 8 | 1 / 1 |
| main | 4mu | 1 / 9 | 1 / 0 |
| main | 4mu_sr | 1 / 8 | 1 / 0 |

- package of the frozen test, 4mu: of 11 DSA muons whose decision differs, 11 lie within 0.02 in dR of both generated muons of their dark photon (largest |dR diff| 0.013); 9 carry less than 0.67 of the pT of the generated muon the charge label assigns them (median ratio 0.10); the median pT error / pT of the DSA muon is 0.53.
- package of selection_on_main, 4mu: of 11 DSA muons whose decision differs, 11 lie within 0.02 in dR of both generated muons of their dark photon (largest |dR diff| 0.013); 9 carry less than 0.67 of the pT of the generated muon the charge label assigns them (median ratio 0.26); the median pT error / pT of the DSA muon is 0.53.

Events lost and gained by ours, per signal sample:

| package | channel | sample | ours loses | ours gains | net |
|---|---|---|---|---|---|
| frozen | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | 7 | 2 | 5 |
| frozen | 4mu | 4Mu_1000GeV_5p0GeV_40p0mm | 1 | 0 | 1 |
| frozen | 4mu | 4Mu_500GeV_0p25GeV_4p0mm | 1 | 0 | 1 |
| frozen | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | 7 | 2 | 5 |
| frozen | 4mu_sr | 4Mu_1000GeV_5p0GeV_40p0mm | 1 | 0 | 1 |
| frozen | 4mu_sr | 4Mu_500GeV_0p25GeV_4p0mm | 1 | 0 | 1 |
| main | 4mu | 4Mu_1000GeV_1p2GeV_0p96mm | 8 | 1 | 7 |
| main | 4mu | 4Mu_1000GeV_5p0GeV_40p0mm | 1 | 0 | 1 |
| main | 4mu | 4Mu_500GeV_0p25GeV_4p0mm | 1 | 0 | 1 |
| main | 4mu_sr | 4Mu_1000GeV_1p2GeV_0p96mm | 7 | 1 | 6 |
| main | 4mu_sr | 4Mu_1000GeV_5p0GeV_40p0mm | 1 | 0 | 1 |
| main | 4mu_sr | 4Mu_500GeV_0p25GeV_4p0mm | 1 | 0 | 1 |

Sum-up: the net change (reference - ours) by cause. The cause of an event is that of its DSA muons whose decision differs (by the census class, the direction of the census section above, and for the class (1, 1) the charge label); 'count only' gives the direction the kept count alone would assign.

| package | channel | cause | ours loses | ours gains | net | samples (loses / gains) |
|---|---|---|---|---|---|---|
| frozen | 4mu | class (1, 1), charge label distinct | 8 | 0 | 8 | 4Mu_1000GeV_1p2GeV_0p96mm 6/0, 4Mu_1000GeV_5p0GeV_40p0mm 1/0, 4Mu_500GeV_0p25GeV_4p0mm 1/0 |
| frozen | 4mu | class (1, 1), charge label duplicate | 1 | 2 | -1 | 4Mu_1000GeV_1p2GeV_0p96mm 1/2 |
| frozen | 4mu_sr | class (1, 1), charge label distinct | 8 | 0 | 8 | 4Mu_1000GeV_1p2GeV_0p96mm 6/0, 4Mu_1000GeV_5p0GeV_40p0mm 1/0, 4Mu_500GeV_0p25GeV_4p0mm 1/0 |
| frozen | 4mu_sr | class (1, 1), charge label duplicate | 1 | 2 | -1 | 4Mu_1000GeV_1p2GeV_0p96mm 1/2 |
| main | 4mu | class (1, 1), charge label distinct | 8 | 0 | 8 | 4Mu_1000GeV_1p2GeV_0p96mm 6/0, 4Mu_1000GeV_5p0GeV_40p0mm 1/0, 4Mu_500GeV_0p25GeV_4p0mm 1/0 |
| main | 4mu | class (1, 1), charge label duplicate | 1 | 1 | 0 | 4Mu_1000GeV_1p2GeV_0p96mm 1/1 |
| main | 4mu | ours keeps a duplicate the reference removes | 1 | 0 | 1 | 4Mu_1000GeV_1p2GeV_0p96mm 1/0 |
| main | 4mu_sr | class (1, 1), charge label distinct | 7 | 0 | 7 | 4Mu_1000GeV_1p2GeV_0p96mm 5/0, 4Mu_1000GeV_5p0GeV_40p0mm 1/0, 4Mu_500GeV_0p25GeV_4p0mm 1/0 |
| main | 4mu_sr | class (1, 1), charge label duplicate | 1 | 1 | 0 | 4Mu_1000GeV_1p2GeV_0p96mm 1/1 |
| main | 4mu_sr | ours keeps a duplicate the reference removes | 1 | 0 | 1 | 4Mu_1000GeV_1p2GeV_0p96mm 1/0 |

- package of the frozen test, 4mu: net 7 = 0 duplicates the reference keeps, 0 siblings ours removes, 0 duplicates ours keeps (the reference removes them), 0 muons the reference wrongly removes (ours keeps them), 8 class (1, 1), labelled distinct, -1 class (1, 1), labelled duplicate, 0 class (1, 1), labelled unmatched, 0 undetermined, 0 anything else.
- package of the frozen test, 4mu_sr: net 7 = 0 duplicates the reference keeps, 0 siblings ours removes, 0 duplicates ours keeps (the reference removes them), 0 muons the reference wrongly removes (ours keeps them), 8 class (1, 1), labelled distinct, -1 class (1, 1), labelled duplicate, 0 class (1, 1), labelled unmatched, 0 undetermined, 0 anything else.
- package of selection_on_main, 4mu: net 9 = 0 duplicates the reference keeps, 0 siblings ours removes, 1 duplicates ours keeps (the reference removes them), 0 muons the reference wrongly removes (ours keeps them), 8 class (1, 1), labelled distinct, 0 class (1, 1), labelled duplicate, 0 class (1, 1), labelled unmatched, 0 undetermined, 0 anything else.
- package of selection_on_main, 4mu_sr: net 8 = 0 duplicates the reference keeps, 0 siblings ours removes, 1 duplicates ours keeps (the reference removes them), 0 muons the reference wrongly removes (ours keeps them), 7 class (1, 1), labelled distinct, 0 class (1, 1), labelled duplicate, 0 class (1, 1), labelled unmatched, 0 undetermined, 0 anything else.

The classes and directions are those of the census: a class (1, 1) muon has no ideal outcome, so whether ours removes a duplicate the reference keeps or the sibling of the PF muon is not decided by the census; the charge label (truth_g3d.py: the generated muon nearest to the DSA muon among those of its reconstructed charge, within dR < 0.3; duplicate when a good PF muon is matched to the same one) is the only truth information on it here, and it relies on the DSA muon's charge, which the census leaves out.

