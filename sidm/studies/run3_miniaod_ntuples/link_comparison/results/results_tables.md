# Link comparison: results

Cross-cleaning of DSA muons against PF muons, three ways: our rebuilt cut with geometric windows (ours, and the window variants W-noy, W-cms, calibrated W-cms), the hit-based reference (the AOD-level columns), and the arbitrated-identity links (D1, D2pp, D3; D0 = the displaced PAT muon's stored segment matches). Section codes and conventions are defined in the header of link_comparison/results_tables.py; intervals are 68% (Clopper-Pearson for independent entries, one-sided upper bound for 0 of n; 2000 bootstrap replicas over events for J/psi rates and the data/simulation ratios, every replica kept, the upper bound printed as unbounded when more than 16% of the replicas have a simulation value of 0; a ratio with no data entry is not a bootstrap: its upper bound is the data's one-sided 68% bound divided by the simulation's central value, marked 'data bound / simulation central value'). A quantity printed in two sections has one interval. CSV column note: those two cases. Per-DSA window variants: Ours, Wnoy, Wcms, Wnoy_noz, Wcms_noz, Wcms_cal.

## M. Methods per sample

Selected DSA muons (pt > 10 GeV, |eta| < 2.4, displaced ID, on both sides); agreement = same decision as the hit-based reference; truth (simulation): duplicate = matched to the generated muon of a good PF muon, distinct = matched to a generated muon no good PF muon is matched to; surviving = duplicates kept; kept near = kept with a good PF muon within dR < 0.4.

| sample | method | selected | agreement | duplicates removed | distinct kept | surviving duplicates | kept near (reference) |
|---|---|---|---|---|---|---|---|
| TP1 | hit-based reference | 354 | 100.00% (354) | 217/236 | 107/111 | 19 | 77 (77) |
| TP1 | ours, scaled windows | 354 | 99.72% (353) | 217/236 | 108/111 | 19 | 78 (77) |
| TP1 | W-noy | 354 | 99.72% (353) | 217/236 | 108/111 | 19 | 78 (77) |
| TP1 | W-cms | 354 | 97.74% (346) | 218/236 | 103/111 | 18 | 71 (77) |
| TP1 | W-cms, calibrated | 354 | 99.72% (353) | 217/236 | 108/111 | 19 | 78 (77) |
| TP1 | stored matches D0 | 354 | 90.96% (322) | 218/236 | 94/111 | 18 | 62 (77) |
| TP1 | segment identity D1 | 354 | 85.31% (302) | 220/236 | 76/111 | 16 | 53 (77) |
| TP1 | segment identity D1, DX mask | 354 | 86.72% (307) | 222/236 | 79/111 | 14 | 52 (77) |
| TP1 | D1 or position dR < 0.1 (D2pp) | 354 | 75.99% (269) | 227/236 | 42/111 | 9 | 16 (77) |
| TP1 | segment identity D1 on our candidates (D3) | 354 | 90.68% (321) | 216/236 | 95/111 | 20 | 66 (77) |
| TA1 | hit-based reference | 320 | 100.00% (320) | 193/213 | 94/101 | 20 | 78 (78) |
| TA1 | ours, scaled windows | 320 | 99.06% (317) | 192/213 | 92/101 | 21 | 77 (78) |
| TA1 | W-noy | 320 | 99.38% (318) | 193/213 | 92/101 | 20 | 76 (78) |
| TA1 | W-cms | 320 | 98.12% (314) | 195/213 | 90/101 | 18 | 72 (78) |
| TA1 | W-cms, calibrated | 320 | 99.38% (318) | 193/213 | 92/101 | 20 | 76 (78) |
| TA1 | stored matches D0 | 320 | 89.06% (285) | 193/213 | 79/101 | 20 | 63 (78) |
| TA1 | segment identity D1 | 320 | 86.25% (276) | 199/213 | 73/101 | 14 | 55 (78) |
| TA1 | segment identity D1, DX mask | 320 | 86.25% (276) | 194/213 | 72/101 | 19 | 59 (78) |
| TA1 | D1 or position dR < 0.1 (D2pp) | 320 | 73.75% (236) | 207/213 | 34/101 | 6 | 9 (78) |
| TA1 | segment identity D1 on our candidates (D3) | 320 | 88.44% (283) | 193/213 | 81/101 | 20 | 65 (78) |
| TB1 | hit-based reference | 164 | 100.00% (164) | 89/105 | 49/56 | 16 | 41 (41) |
| TB1 | ours, scaled windows | 164 | 99.39% (163) | 90/105 | 49/56 | 15 | 40 (41) |
| TB1 | W-noy | 164 | 99.39% (163) | 90/105 | 49/56 | 15 | 40 (41) |
| TB1 | W-cms | 164 | 97.56% (160) | 91/105 | 47/56 | 14 | 37 (41) |
| TB1 | W-cms, calibrated | 164 | 98.78% (162) | 90/105 | 49/56 | 15 | 41 (41) |
| TB1 | stored matches D0 | 164 | 88.41% (145) | 92/105 | 45/56 | 13 | 34 (41) |
| TB1 | segment identity D1 | 164 | 82.93% (136) | 93/105 | 40/56 | 12 | 31 (41) |
| TB1 | segment identity D1, DX mask | 164 | 84.15% (138) | 93/105 | 40/56 | 12 | 30 (41) |
| TB1 | D1 or position dR < 0.1 (D2pp) | 164 | 72.56% (119) | 102/105 | 24/56 | 3 | 6 (41) |
| TB1 | segment identity D1 on our candidates (D3) | 164 | 87.20% (143) | 92/105 | 47/56 | 13 | 36 (41) |
| TP2 | hit-based reference | 383 | 100.00% (383) | 233/248 | 121/131 | 15 | 68 (68) |
| TP2 | ours, scaled windows | 383 | 99.48% (381) | 234/248 | 122/131 | 14 | 68 (68) |
| TP2 | W-noy | 383 | 99.48% (381) | 234/248 | 122/131 | 14 | 68 (68) |
| TP2 | W-cms | 383 | 98.69% (378) | 235/248 | 121/131 | 13 | 65 (68) |
| TP2 | W-cms, calibrated | 383 | 99.48% (381) | 234/248 | 122/131 | 14 | 68 (68) |
| TP2 | stored matches D0 | 383 | 94.78% (363) | 227/248 | 113/131 | 21 | 66 (68) |
| TP2 | segment identity D1 | 383 | 90.86% (348) | 227/248 | 100/131 | 21 | 61 (68) |
| TP2 | segment identity D1, DX mask | 383 | 91.38% (350) | 228/248 | 101/131 | 20 | 60 (68) |
| TP2 | D1 or position dR < 0.1 (D2pp) | 383 | 81.46% (312) | 241/248 | 67/131 | 7 | 13 (68) |
| TP2 | segment identity D1 on our candidates (D3) | 383 | 94.52% (362) | 224/248 | 115/131 | 24 | 71 (68) |
| TA2 | hit-based reference | 326 | 100.00% (326) | 179/196 | 118/125 | 17 | 98 (98) |
| TA2 | ours, scaled windows | 326 | 99.08% (323) | 181/196 | 117/125 | 15 | 95 (98) |
| TA2 | W-noy | 326 | 98.77% (322) | 181/196 | 116/125 | 15 | 94 (98) |
| TA2 | W-cms | 326 | 97.85% (319) | 182/196 | 115/125 | 14 | 91 (98) |
| TA2 | W-cms, calibrated | 326 | 98.77% (322) | 181/196 | 116/125 | 15 | 94 (98) |
| TA2 | stored matches D0 | 326 | 85.89% (280) | 173/196 | 95/125 | 23 | 80 (98) |
| TA2 | segment identity D1 | 326 | 82.21% (268) | 177/196 | 79/125 | 19 | 69 (98) |
| TA2 | segment identity D1, DX mask | 326 | 81.60% (266) | 176/196 | 78/125 | 20 | 70 (98) |
| TA2 | D1 or position dR < 0.1 (D2pp) | 326 | 69.02% (225) | 190/196 | 37/125 | 6 | 15 (98) |
| TA2 | segment identity D1 on our candidates (D3) | 326 | 85.89% (280) | 173/196 | 95/125 | 23 | 80 (98) |
| signal5 | hit-based reference | 1,547 | 100.00% (1,547) | 911/998 | 489/524 | 87 | 362 (362) |
| signal5 | ours, scaled windows | 1,547 | 99.35% (1,537) | 914/998 | 488/524 | 84 | 358 (362) |
| signal5 | W-noy | 1,547 | 99.35% (1,537) | 915/998 | 487/524 | 83 | 356 (362) |
| signal5 | W-cms | 1,547 | 98.06% (1,517) | 921/998 | 476/524 | 77 | 336 (362) |
| signal5 | W-cms, calibrated | 1,547 | 99.29% (1,536) | 915/998 | 487/524 | 83 | 357 (362) |
| signal5 | stored matches D0 | 1,547 | 90.17% (1,395) | 903/998 | 426/524 | 95 | 305 (362) |
| signal5 | segment identity D1 | 1,547 | 85.97% (1,330) | 916/998 | 368/524 | 82 | 269 (362) |
| signal5 | segment identity D1, DX mask | 1,547 | 86.43% (1,337) | 913/998 | 370/524 | 85 | 271 (362) |
| signal5 | D1 or position dR < 0.1 (D2pp) | 1,547 | 75.05% (1,161) | 967/998 | 204/524 | 31 | 59 (362) |
| signal5 | segment identity D1 on our candidates (D3) | 1,547 | 89.79% (1,389) | 898/998 | 433/524 | 100 | 318 (362) |
| signal, m(Zd) 0.25 GeV | hit-based reference | 810 | 100.00% (810) | 461/514 | 261/282 | 53 | 217 (217) |
| signal, m(Zd) 0.25 GeV | ours, scaled windows | 810 | 99.14% (803) | 463/514 | 258/282 | 51 | 212 (217) |
| signal, m(Zd) 0.25 GeV | W-noy | 810 | 99.14% (803) | 464/514 | 257/282 | 50 | 210 (217) |
| signal, m(Zd) 0.25 GeV | W-cms | 810 | 97.90% (793) | 468/514 | 252/282 | 46 | 200 (217) |
| signal, m(Zd) 0.25 GeV | W-cms, calibrated | 810 | 99.01% (802) | 464/514 | 257/282 | 50 | 211 (217) |
| signal, m(Zd) 0.25 GeV | stored matches D0 | 810 | 87.65% (710) | 458/514 | 219/282 | 56 | 177 (217) |
| signal, m(Zd) 0.25 GeV | segment identity D1 | 810 | 83.95% (680) | 469/514 | 192/282 | 45 | 155 (217) |
| signal, m(Zd) 0.25 GeV | segment identity D1, DX mask | 810 | 83.95% (680) | 463/514 | 190/282 | 51 | 159 (217) |
| signal, m(Zd) 0.25 GeV | D1 or position dR < 0.1 (D2pp) | 810 | 71.60% (580) | 499/514 | 95/282 | 15 | 30 (217) |
| signal, m(Zd) 0.25 GeV | segment identity D1 on our candidates (D3) | 810 | 87.16% (706) | 458/514 | 223/282 | 56 | 181 (217) |
| signal, m(Zd) 1.2 GeV | hit-based reference | 737 | 100.00% (737) | 450/484 | 228/242 | 34 | 145 (145) |
| signal, m(Zd) 1.2 GeV | ours, scaled windows | 737 | 99.59% (734) | 451/484 | 230/242 | 33 | 146 (145) |
| signal, m(Zd) 1.2 GeV | W-noy | 737 | 99.59% (734) | 451/484 | 230/242 | 33 | 146 (145) |
| signal, m(Zd) 1.2 GeV | W-cms | 737 | 98.24% (724) | 453/484 | 224/242 | 31 | 136 (145) |
| signal, m(Zd) 1.2 GeV | W-cms, calibrated | 737 | 99.59% (734) | 451/484 | 230/242 | 33 | 146 (145) |
| signal, m(Zd) 1.2 GeV | stored matches D0 | 737 | 92.94% (685) | 445/484 | 207/242 | 39 | 128 (145) |
| signal, m(Zd) 1.2 GeV | segment identity D1 | 737 | 88.20% (650) | 447/484 | 176/242 | 37 | 114 (145) |
| signal, m(Zd) 1.2 GeV | segment identity D1, DX mask | 737 | 89.15% (657) | 450/484 | 180/242 | 34 | 112 (145) |
| signal, m(Zd) 1.2 GeV | D1 or position dR < 0.1 (D2pp) | 737 | 78.83% (581) | 468/484 | 109/242 | 16 | 29 (145) |
| signal, m(Zd) 1.2 GeV | segment identity D1 on our candidates (D3) | 737 | 92.67% (683) | 440/484 | 210/242 | 44 | 137 (145) |
| T1000 | hit-based reference | 3,900 | 100.00% (3,900) | 2,065/2,189 | 1,566/1,596 | 124 | 273 (273) |
| T1000 | ours, scaled windows | 3,900 | 99.79% (3,892) | 2,062/2,189 | 1,569/1,596 | 127 | 279 (273) |
| T1000 | W-noy | 3,900 | 99.79% (3,892) | 2,064/2,189 | 1,569/1,596 | 125 | 277 (273) |
| T1000 | W-cms | 3,900 | 99.59% (3,884) | 2,066/2,189 | 1,563/1,596 | 123 | 272 (273) |
| T1000 | W-cms, calibrated | 3,900 | 99.79% (3,892) | 2,064/2,189 | 1,569/1,596 | 125 | 277 (273) |
| T1000 | stored matches D0 | 3,900 | 98.49% (3,841) | 2,036/2,189 | 1,560/1,596 | 153 | 298 (273) |
| T1000 | segment identity D1 | 3,900 | 93.59% (3,650) | 2,044/2,189 | 1,398/1,596 | 145 | 277 (273) |
| T1000 | segment identity D1, DX mask | 3,900 | 92.97% (3,626) | 2,009/2,189 | 1,403/1,596 | 180 | 311 (273) |
| T1000 | D1 or position dR < 0.1 (D2pp) | 3,900 | 91.21% (3,557) | 2,109/2,189 | 1,352/1,596 | 80 | 177 (273) |
| T1000 | segment identity D1 on our candidates (D3) | 3,900 | 98.03% (3,823) | 2,020/2,189 | 1,563/1,596 | 169 | 318 (273) |
| DY22 | hit-based reference | 3,860 | 100.00% (3,860) | 3,769/3,788 | 2/2 | 19 | 23 (23) |
| DY22 | ours, scaled windows | 3,860 | 99.90% (3,856) | 3,771/3,788 | 2/2 | 17 | 21 (23) |
| DY22 | W-noy | 3,860 | 99.90% (3,856) | 3,771/3,788 | 2/2 | 17 | 21 (23) |
| DY22 | W-cms | 3,860 | 99.90% (3,856) | 3,772/3,788 | 2/2 | 16 | 19 (23) |
| DY22 | W-cms, calibrated | 3,860 | 99.87% (3,855) | 3,770/3,788 | 2/2 | 18 | 22 (23) |
| DY22 | stored matches D0 | 3,860 | 99.35% (3,835) | 3,760/3,788 | 2/2 | 28 | 32 (23) |
| DY22 | segment identity D1 | 3,860 | 99.12% (3,826) | 3,758/3,788 | 0/2 | 30 | 34 (23) |
| DY22 | segment identity D1, DX mask | 3,860 | 98.24% (3,792) | 3,724/3,788 | 0/2 | 64 | 68 (23) |
| DY22 | D1 or position dR < 0.1 (D2pp) | 3,860 | 99.09% (3,825) | 3,762/3,788 | 0/2 | 26 | 29 (23) |
| DY22 | segment identity D1 on our candidates (D3) | 3,860 | 99.22% (3,830) | 3,756/3,788 | 2/2 | 32 | 37 (23) |
| DY23 | hit-based reference | 7,933 | 100.00% (7,933) | 7,706/7,740 | 22/23 | 34 | 46 (46) |
| DY23 | ours, scaled windows | 7,933 | 99.94% (7,928) | 7,707/7,740 | 22/23 | 33 | 46 (46) |
| DY23 | W-noy | 7,933 | 99.94% (7,928) | 7,707/7,740 | 22/23 | 33 | 46 (46) |
| DY23 | W-cms | 7,933 | 99.94% (7,928) | 7,707/7,740 | 22/23 | 33 | 46 (46) |
| DY23 | W-cms, calibrated | 7,933 | 99.92% (7,927) | 7,707/7,740 | 22/23 | 33 | 47 (46) |
| DY23 | stored matches D0 | 7,933 | 99.28% (7,876) | 7,661/7,740 | 22/23 | 79 | 93 (46) |
| DY23 | segment identity D1 | 7,933 | 98.73% (7,832) | 7,662/7,740 | 2/23 | 78 | 91 (46) |
| DY23 | segment identity D1, DX mask | 7,933 | 97.13% (7,705) | 7,537/7,740 | 2/23 | 203 | 219 (46) |
| DY23 | D1 or position dR < 0.1 (D2pp) | 7,933 | 98.63% (7,824) | 7,669/7,740 | 1/23 | 71 | 75 (46) |
| DY23 | segment identity D1 on our candidates (D3) | 7,933 | 98.99% (7,853) | 7,641/7,740 | 22/23 | 99 | 114 (46) |
| TT22 | hit-based reference | 37,837 | 100.00% (37,837) | 36,767/36,899 | 193/203 | 132 | 197 (197) |
| TT22 | ours, scaled windows | 37,837 | 99.93% (37,809) | 36,756/36,899 | 194/203 | 143 | 215 (197) |
| TT22 | W-noy | 37,837 | 99.93% (37,809) | 36,759/36,899 | 194/203 | 140 | 211 (197) |
| TT22 | W-cms | 37,837 | 99.96% (37,820) | 36,768/36,899 | 193/203 | 131 | 196 (197) |
| TT22 | W-cms, calibrated | 37,837 | 99.90% (37,799) | 36,751/36,899 | 194/203 | 148 | 223 (197) |
| TT22 | stored matches D0 | 37,837 | 99.39% (37,606) | 36,611/36,899 | 193/203 | 288 | 365 (197) |
| TT22 | segment identity D1 | 37,837 | 98.77% (37,370) | 36,636/36,899 | 24/203 | 263 | 317 (197) |
| TT22 | segment identity D1, DX mask | 37,837 | 97.67% (36,956) | 36,214/36,899 | 39/203 | 685 | 752 (197) |
| TT22 | D1 or position dR < 0.1 (D2pp) | 37,837 | 98.70% (37,344) | 36,664/36,899 | 20/203 | 235 | 272 (197) |
| TT22 | segment identity D1 on our candidates (D3) | 37,837 | 99.13% (37,508) | 36,525/36,899 | 196/203 | 374 | 461 (197) |
| QCD22 | hit-based reference | 15,151 | 100.00% (15,151) | 14,024/14,359 | 337/396 | 335 | 377 (377) |
| QCD22 | ours, scaled windows | 15,151 | 99.79% (15,119) | 14,013/14,359 | 337/396 | 346 | 389 (377) |
| QCD22 | W-noy | 15,151 | 99.80% (15,120) | 14,016/14,359 | 337/396 | 343 | 386 (377) |
| QCD22 | W-cms | 15,151 | 99.81% (15,122) | 14,019/14,359 | 335/396 | 340 | 380 (377) |
| QCD22 | W-cms, calibrated | 15,151 | 99.78% (15,118) | 14,009/14,359 | 337/396 | 350 | 394 (377) |
| QCD22 | stored matches D0 | 15,151 | 98.34% (14,899) | 13,841/14,359 | 341/396 | 518 | 569 (377) |
| QCD22 | segment identity D1 | 15,151 | 96.79% (14,665) | 13,885/14,359 | 164/396 | 474 | 503 (377) |
| QCD22 | segment identity D1, DX mask | 15,151 | 94.35% (14,295) | 13,485/14,359 | 181/396 | 874 | 909 (377) |
| QCD22 | D1 or position dR < 0.1 (D2pp) | 15,151 | 95.87% (14,525) | 13,985/14,359 | 112/396 | 374 | 397 (377) |
| QCD22 | segment identity D1 on our candidates (D3) | 15,151 | 97.86% (14,827) | 13,769/14,359 | 342/396 | 590 | 643 (377) |
| background | hit-based reference | 64,781 | 100.00% (64,781) | 62,266/62,786 | 554/624 | 520 | 643 (643) |
| background | ours, scaled windows | 64,781 | 99.89% (64,712) | 62,247/62,786 | 555/624 | 539 | 671 (643) |
| background | W-noy | 64,781 | 99.90% (64,713) | 62,253/62,786 | 555/624 | 533 | 664 (643) |
| background | W-cms | 64,781 | 99.92% (64,726) | 62,266/62,786 | 552/624 | 520 | 641 (643) |
| background | W-cms, calibrated | 64,781 | 99.87% (64,699) | 62,237/62,786 | 555/624 | 549 | 686 (643) |
| background | stored matches D0 | 64,781 | 99.13% (64,216) | 61,873/62,786 | 558/624 | 913 | 1,059 (643) |
| background | segment identity D1 | 64,781 | 98.32% (63,693) | 61,941/62,786 | 190/624 | 845 | 945 (643) |
| background | segment identity D1, DX mask | 64,781 | 96.86% (62,748) | 60,960/62,786 | 222/624 | 1,826 | 1,948 (643) |
| background | D1 or position dR < 0.1 (D2pp) | 64,781 | 98.05% (63,518) | 62,080/62,786 | 133/624 | 706 | 773 (643) |
| background | segment identity D1 on our candidates (D3) | 64,781 | 98.82% (64,018) | 61,691/62,786 | 562/624 | 1,095 | 1,255 (643) |
| T22F | hit-based reference | 28,787 | 100.00% (28,787) |  |  |  | 345 (345) |
| T22F | ours, scaled windows | 28,787 | 99.69% (28,697) |  |  |  | 386 (345) |
| T22F | W-noy | 28,787 | 99.72% (28,705) |  |  |  | 375 (345) |
| T22F | W-cms | 28,787 | 99.82% (28,735) |  |  |  | 349 (345) |
| T22F | W-cms, calibrated | 28,787 | 99.65% (28,685) |  |  |  | 397 (345) |
| T22F | stored matches D0 | 28,787 | 98.25% (28,284) |  |  |  | 759 (345) |
| T22F | segment identity D1 | 28,787 | 96.52% (27,786) |  |  |  | 613 (345) |
| T22F | segment identity D1, DX mask | 28,787 | 94.13% (27,098) |  |  |  | 1,333 (345) |
| T22F | D1 or position dR < 0.1 (D2pp) | 28,787 | 96.39% (27,749) |  |  |  | 511 (345) |
| T22F | segment identity D1 on our candidates (D3) | 28,787 | 97.66% (28,113) |  |  |  | 935 (345) |
| T23D | hit-based reference | 20,405 | 100.00% (20,405) |  |  |  | 292 (292) |
| T23D | ours, scaled windows | 20,405 | 99.78% (20,361) |  |  |  | 308 (292) |
| T23D | W-noy | 20,405 | 99.79% (20,362) |  |  |  | 307 (292) |
| T23D | W-cms | 20,405 | 99.85% (20,374) |  |  |  | 295 (292) |
| T23D | W-cms, calibrated | 20,405 | 99.75% (20,354) |  |  |  | 315 (292) |
| T23D | stored matches D0 | 20,405 | 97.79% (19,955) |  |  |  | 668 (292) |
| T23D | segment identity D1 | 20,405 | 96.03% (19,595) |  |  |  | 569 (292) |
| T23D | segment identity D1, DX mask | 20,405 | 93.10% (18,997) |  |  |  | 1,205 (292) |
| T23D | D1 or position dR < 0.1 (D2pp) | 20,405 | 95.84% (19,556) |  |  |  | 472 (292) |
| T23D | segment identity D1 on our candidates (D3) | 20,405 | 97.08% (19,810) |  |  |  | 806 (292) |
| T24I | hit-based reference | 5,101 | 100.00% (5,101) |  |  |  | 62 (62) |
| T24I | ours, scaled windows | 5,101 | 99.82% (5,092) |  |  |  | 65 (62) |
| T24I | W-noy | 5,101 | 99.82% (5,092) |  |  |  | 65 (62) |
| T24I | W-cms | 5,101 | 99.82% (5,092) |  |  |  | 63 (62) |
| T24I | W-cms, calibrated | 5,101 | 99.78% (5,090) |  |  |  | 67 (62) |
| T24I | stored matches D0 | 5,101 | 97.92% (4,995) |  |  |  | 162 (62) |
| T24I | segment identity D1 | 5,101 | 96.04% (4,899) |  |  |  | 142 (62) |
| T24I | segment identity D1, DX mask | 5,101 | 92.84% (4,736) |  |  |  | 312 (62) |
| T24I | D1 or position dR < 0.1 (D2pp) | 5,101 | 95.86% (4,890) |  |  |  | 119 (62) |
| T24I | segment identity D1 on our candidates (D3) | 5,101 | 97.06% (4,951) |  |  |  | 206 (62) |
| data3 | hit-based reference | 54,293 | 100.00% (54,293) |  |  |  | 699 (699) |
| data3 | ours, scaled windows | 54,293 | 99.74% (54,150) |  |  |  | 759 (699) |
| data3 | W-noy | 54,293 | 99.75% (54,159) |  |  |  | 747 (699) |
| data3 | W-cms | 54,293 | 99.83% (54,201) |  |  |  | 707 (699) |
| data3 | W-cms, calibrated | 54,293 | 99.70% (54,129) |  |  |  | 779 (699) |
| data3 | stored matches D0 | 54,293 | 98.05% (53,234) |  |  |  | 1,589 (699) |
| data3 | segment identity D1 | 54,293 | 96.29% (52,280) |  |  |  | 1,324 (699) |
| data3 | segment identity D1, DX mask | 54,293 | 93.62% (50,831) |  |  |  | 2,850 (699) |
| data3 | D1 or position dR < 0.1 (D2pp) | 54,293 | 96.14% (52,195) |  |  |  | 1,102 (699) |
| data3 | segment identity D1 on our candidates (D3) | 54,293 | 97.39% (52,874) |  |  |  | 1,947 (699) |

## W. Window-size scan on the frozen-test files and the background pairs

Our cut with the windows scaled by k (scaled: 3k s x 5k s cm, s = max(1, 20 GeV / pT); x only: 3k s, no y cut; fixed: 3k x 5k cm); k = 1 of the scaled family is ours.

| family | k | signal 5: agreement, dup. removed / 998, distinct kept / 524 | T1000: agreement, dup. removed, distinct kept | background: agreement, dup. removed, distinct kept, surviving | data 3: agreement, kept near (reference) |
|---|---|---|---|---|---|
| scaled | 0.33 | 99.35%, 908, 492 | 99.44%, 2,051, 1,570 | 99.49%, 62,011, 559, 775 | 98.88%, 1,216 (699) |
| scaled | 0.5 | 99.55%, 910, 490 | 99.67%, 2,058, 1,569 | 99.80%, 62,192, 555, 594 | 99.51%, 890 (699) |
| scaled | 0.67 | 99.42%, 911, 489 | 99.77%, 2,062, 1,569 | 99.87%, 62,234, 555, 552 | 99.66%, 803 (699) |
| scaled | 0.83 | 99.42%, 913, 489 | 99.77%, 2,062, 1,569 | 99.89%, 62,244, 555, 542 | 99.71%, 774 (699) |
| scaled | 1 | 99.35%, 914, 488 | 99.79%, 2,062, 1,569 | 99.89%, 62,247, 555, 539 | 99.74%, 759 (699) |
| scaled | 1.33 | 99.10%, 916, 486 | 99.79%, 2,062, 1,569 | 99.91%, 62,252, 555, 534 | 99.76%, 746 (699) |
| scaled | 1.67 | 98.58%, 917, 478 | 99.79%, 2,062, 1,569 | 99.91%, 62,255, 555, 531 | 99.78%, 732 (699) |
| scaled | 2 | 98.13%, 917, 472 | 99.77%, 2,064, 1,568 | 99.91%, 62,257, 553, 529 | 99.79%, 730 (699) |
| scaled | 3 | 95.99%, 925, 447 | 99.77%, 2,064, 1,568 | 99.91%, 62,259, 552, 527 | 99.81%, 718 (699) |
| scaled | 5 | 89.33%, 948, 368 | 99.67%, 2,066, 1,566 | 99.92%, 62,263, 551, 523 | 99.80%, 708 (699) |
| xonly | 0.33 | 99.42%, 909, 491 | 99.59%, 2,055, 1,569 | 99.57%, 62,063, 558, 723 | 99.15%, 1,068 (699) |
| xonly | 0.5 | 99.48%, 911, 488 | 99.74%, 2,060, 1,569 | 99.82%, 62,207, 555, 579 | 99.56%, 860 (699) |
| xonly | 0.67 | 99.42%, 912, 488 | 99.82%, 2,063, 1,569 | 99.88%, 62,239, 555, 547 | 99.68%, 786 (699) |
| xonly | 0.83 | 99.42%, 914, 488 | 99.79%, 2,064, 1,569 | 99.89%, 62,250, 555, 536 | 99.73%, 762 (699) |
| xonly | 1 | 99.35%, 915, 487 | 99.79%, 2,064, 1,569 | 99.90%, 62,253, 555, 533 | 99.75%, 747 (699) |
| xonly | 1.33 | 99.10%, 917, 485 | 99.79%, 2,064, 1,569 | 99.91%, 62,259, 555, 527 | 99.78%, 733 (699) |
| xonly | 1.67 | 98.51%, 917, 477 | 99.72%, 2,065, 1,567 | 99.91%, 62,263, 554, 523 | 99.80%, 719 (699) |
| xonly | 2 | 98.13%, 917, 472 | 99.64%, 2,067, 1,566 | 99.91%, 62,266, 552, 520 | 99.80%, 717 (699) |
| xonly | 3 | 95.99%, 925, 447 | 99.59%, 2,067, 1,564 | 99.89%, 62,271, 550, 515 | 99.83%, 706 (699) |
| xonly | 5 | 89.27%, 948, 368 | 99.46%, 2,070, 1,562 | 99.89%, 62,271, 547, 515 | 99.82%, 695 (699) |
| fixed | 0.33 | 98.90%, 903, 492 | 99.03%, 2,038, 1,571 | 98.82%, 61,594, 561, 1,192 | 97.91%, 1,739 (699) |
| fixed | 0.5 | 99.29%, 909, 491 | 99.56%, 2,056, 1,570 | 99.55%, 62,049, 558, 737 | 99.13%, 1,096 (699) |
| fixed | 0.67 | 99.42%, 911, 490 | 99.72%, 2,061, 1,570 | 99.75%, 62,161, 556, 625 | 99.45%, 915 (699) |
| fixed | 0.83 | 99.42%, 912, 490 | 99.77%, 2,062, 1,569 | 99.84%, 62,213, 555, 573 | 99.59%, 841 (699) |
| fixed | 1 | 99.29%, 914, 488 | 99.79%, 2,062, 1,569 | 99.87%, 62,230, 555, 556 | 99.68%, 796 (699) |
| fixed | 1.33 | 99.03%, 916, 486 | 99.79%, 2,062, 1,569 | 99.89%, 62,248, 555, 538 | 99.72%, 767 (699) |
| fixed | 1.67 | 98.71%, 917, 479 | 99.79%, 2,062, 1,569 | 99.90%, 62,249, 555, 537 | 99.75%, 751 (699) |
| fixed | 2 | 98.32%, 917, 473 | 99.74%, 2,063, 1,568 | 99.91%, 62,252, 554, 534 | 99.76%, 744 (699) |
| fixed | 3 | 96.44%, 923, 451 | 99.77%, 2,064, 1,568 | 99.91%, 62,257, 552, 529 | 99.79%, 726 (699) |
| fixed | 5 | 89.66%, 946, 370 | 99.69%, 2,066, 1,567 | 99.92%, 62,261, 551, 525 | 99.80%, 714 (699) |

## Samples of the control channels

- Z data: files 40, opposite-charge window pairs 110,256, with a probe DSA muon 72,014; J/psi data: files 40, entries before the ownership requirements 19,982 from 11,090 events
- Z simulation: files 6, opposite-charge window pairs 138,007, with a probe DSA muon 116,260; J/psi simulation: files 20, entries before the ownership requirements 6,991 from 3,986 events

## A1. J/psi: ownership of the DSA muon and the sibling false-removal rate

Data: all opposite-sign pairs in 2.9-3.3 GeV, no sideband subtraction; simulation: prompt J/psi only.

DSA muon taken as the one nearest to i at the vertex (nearer to i than to j): removals by j of ours, and where they sit.

| quantity | data | simulation |
|---|---|---|
| removed by j, all | 273/17,179 | 43/6,566 |
| removed by j, station_dist > 100 cm | 110/11,451 | 10/4,392 |
| removed by j, |eta_DSA| <= 1.2 | 198/13,348 | 9/4,460 |
| removed by j, |eta_DSA| > 1.2 | 75/3,831 | 34/2,106 |
| removed by j, 0.67 < pT(DSA)/pT(i) < 1.5 | 106/14,627 | 29/6,138 |
| removed by j through the segment identity D1, all | 201/17,179 | 12/6,566 |
| removed by j: median pT(DSA)/pT(i), above 1.5 | 0.97, 83 of 273 | 0.96, 9 of 43 |

Removed by j (nearer to i than to j): arbitrated shared counts of the DSA's displaced PAT muon

| sample | removed | j fraction > 0.49 and 0 shared with i | 0 shared with i | i has another selected DSA within 0.2 | median nArb |
|---|---|---|---|---|---|
| data | 273 | 187 | 253 | 132 | 3 |
| simulation | 43 | 9 | 24 | 27 | 4 |

Ownership: (a) at least one segment shared with i under our counting, or outer-direction dR(DSA, i) < 0.1; (b) 0.67 < pT(DSA)/pT(i) < 1.5; (c) dR(DSA, i) < 0.5 dR(DSA, j) at the vertex. Sibling false-removal rate (%), data / simulation (weighted; unweighted alongside), and the ratio. Intervals 68%.

| ownership | method | data | simulation | simulation, unweighted | data / simulation |
|---|---|---|---|---|---|
| nominal (a, b, c) | Ours | 0.10 [0.07, 0.13] (14/13,809) | 0.27 [0.19, 0.35] (16/5,892) | 0.27 [0.19, 0.36] (16/5,892) | 0.38 [0.25, 0.58] |
| nominal (a, b, c) | Wnoy | 0.14 [0.11, 0.17] (19/13,809) | 0.31 [0.21, 0.39] (19/5,892) | 0.32 [0.24, 0.41] (19/5,892) | 0.45 [0.32, 0.68] |
| nominal (a, b, c) | Wcms | 0.22 [0.17, 0.26] (30/13,809) | 0.55 [0.43, 0.68] (33/5,892) | 0.56 [0.44, 0.68] (33/5,892) | 0.39 [0.29, 0.53] |
| nominal (a, b, c) | Wcms_cal | 0.12 [0.09, 0.15] (17/13,809) | 0.28 [0.19, 0.36] (17/5,892) | 0.29 [0.20, 0.37] (17/5,892) | 0.45 [0.30, 0.68] |
| nominal (a, b, c) | Wnoy_noz | 0.14 [0.10, 0.17] (19/13,809) | 0.31 [0.22, 0.40] (19/5,892) | 0.32 [0.24, 0.41] (19/5,892) | 0.45 [0.31, 0.68] |
| nominal (a, b, c) | Wcms_noz | 0.22 [0.17, 0.26] (30/13,809) | 0.55 [0.43, 0.67] (33/5,892) | 0.56 [0.44, 0.67] (33/5,892) | 0.39 [0.29, 0.53] |
| nominal (a, b, c) | D1 | 0.07 [0.04, 0.09] (9/13,809) | 0.03 [0.00, 0.07] (1/5,892) | 0.02 [0.00, 0.03] (1/5,892) | 1.96 [0.87, unbounded] |
| without (a) | Ours | 0.48 [0.42, 0.54] (66/13,865) | 0.43 [0.33, 0.53] (25/5,908) | 0.42 [0.32, 0.52] (25/5,908) | 1.12 [0.86, 1.47] |
| without (a) | Wnoy | 0.51 [0.45, 0.58] (71/13,865) | 0.46 [0.36, 0.57] (28/5,908) | 0.47 [0.37, 0.57] (28/5,908) | 1.11 [0.86, 1.46] |
| without (a) | Wcms | 0.60 [0.53, 0.66] (83/13,865) | 0.74 [0.60, 0.88] (43/5,908) | 0.73 [0.59, 0.85] (43/5,908) | 0.81 [0.66, 1.02] |
| without (a) | Wcms_cal | 0.50 [0.44, 0.56] (69/13,865) | 0.43 [0.33, 0.54] (26/5,908) | 0.44 [0.35, 0.54] (26/5,908) | 1.15 [0.89, 1.55] |
| without (a) | Wnoy_noz | 0.51 [0.45, 0.57] (71/13,865) | 0.46 [0.36, 0.57] (28/5,908) | 0.47 [0.37, 0.58] (28/5,908) | 1.11 [0.87, 1.45] |
| without (a) | Wcms_noz | 0.60 [0.53, 0.66] (83/13,865) | 0.74 [0.60, 0.87] (43/5,908) | 0.73 [0.60, 0.86] (43/5,908) | 0.81 [0.66, 1.02] |
| without (a) | D1 | 0.32 [0.28, 0.37] (45/13,865) | 0.08 [0.04, 0.12] (4/5,908) | 0.07 [0.03, 0.10] (4/5,908) | 3.99 [2.55, 8.49] |
| without (b) | Ours | 0.18 [0.14, 0.22] (28/15,464) | 0.30 [0.22, 0.39] (20/6,210) | 0.32 [0.24, 0.41] (20/6,210) | 0.60 [0.43, 0.87] |
| without (b) | Wnoy | 0.23 [0.19, 0.28] (36/15,464) | 0.35 [0.26, 0.44] (24/6,210) | 0.39 [0.29, 0.48] (24/6,210) | 0.66 [0.48, 0.93] |
| without (b) | Wcms | 0.32 [0.27, 0.38] (50/15,464) | 0.58 [0.47, 0.70] (38/6,210) | 0.61 [0.50, 0.73] (38/6,210) | 0.55 [0.43, 0.72] |
| without (b) | Wcms_cal | 0.21 [0.17, 0.25] (32/15,464) | 0.32 [0.23, 0.41] (22/6,210) | 0.35 [0.27, 0.44] (22/6,210) | 0.64 [0.46, 0.91] |
| without (b) | Wnoy_noz | 0.23 [0.19, 0.28] (36/15,464) | 0.35 [0.26, 0.44] (24/6,210) | 0.39 [0.29, 0.48] (24/6,210) | 0.66 [0.48, 0.92] |
| without (b) | Wcms_noz | 0.32 [0.27, 0.38] (50/15,464) | 0.58 [0.46, 0.71] (38/6,210) | 0.61 [0.49, 0.74] (38/6,210) | 0.55 [0.42, 0.73] |
| without (b) | D1 | 0.07 [0.05, 0.09] (11/15,464) | 0.04 [0.01, 0.07] (2/6,210) | 0.03 [0.02, 0.05] (2/6,210) | 1.71 [0.84, 9.16] |
| without (c) | Ours | 0.39 [0.34, 0.44] (58/14,749) | 0.38 [0.29, 0.48] (25/6,160) | 0.41 [0.31, 0.50] (25/6,160) | 1.02 [0.79, 1.39] |
| without (c) | Wnoy | 0.43 [0.38, 0.49] (64/14,749) | 0.42 [0.33, 0.51] (28/6,160) | 0.45 [0.36, 0.55] (28/6,160) | 1.03 [0.81, 1.37] |
| without (c) | Wcms | 0.51 [0.45, 0.57] (75/14,749) | 0.67 [0.54, 0.78] (43/6,160) | 0.70 [0.57, 0.83] (43/6,160) | 0.76 [0.62, 0.98] |
| without (c) | Wcms_cal | 0.42 [0.37, 0.47] (62/14,749) | 0.39 [0.30, 0.48] (26/6,160) | 0.42 [0.32, 0.52] (26/6,160) | 1.08 [0.84, 1.45] |
| without (c) | Wnoy_noz | 0.43 [0.38, 0.49] (64/14,749) | 0.42 [0.32, 0.52] (28/6,160) | 0.45 [0.36, 0.55] (28/6,160) | 1.03 [0.80, 1.36] |
| without (c) | Wcms_noz | 0.51 [0.44, 0.57] (75/14,749) | 0.67 [0.53, 0.78] (43/6,160) | 0.70 [0.57, 0.83] (43/6,160) | 0.76 [0.62, 0.97] |
| without (c) | D1 | 0.33 [0.29, 0.38] (49/14,749) | 0.17 [0.11, 0.22] (11/6,160) | 0.18 [0.13, 0.24] (11/6,160) | 1.99 [1.43, 3.12] |
| nearer to i than to j | Ours | 1.59 [1.49, 1.69] (273/17,179) | 0.64 [0.52, 0.76] (43/6,566) | 0.65 [0.55, 0.78] (43/6,566) | 2.46 [2.06, 3.08] |
| nearer to i than to j | Wnoy | 1.65 [1.56, 1.75] (284/17,179) | 0.69 [0.57, 0.81] (47/6,566) | 0.72 [0.60, 0.84] (47/6,566) | 2.39 [2.02, 2.92] |
| nearer to i than to j | Wcms | 1.76 [1.65, 1.86] (302/17,179) | 0.95 [0.80, 1.10] (63/6,566) | 0.96 [0.83, 1.09] (63/6,566) | 1.85 [1.59, 2.21] |
| nearer to i than to j | Wcms_cal | 1.62 [1.52, 1.72] (278/17,179) | 0.65 [0.55, 0.76] (44/6,566) | 0.67 [0.56, 0.78] (44/6,566) | 2.49 [2.10, 3.01] |
| nearer to i than to j | Wnoy_noz | 1.65 [1.55, 1.75] (284/17,179) | 0.69 [0.57, 0.82] (47/6,566) | 0.72 [0.61, 0.82] (47/6,566) | 2.39 [2.01, 2.93] |
| nearer to i than to j | Wcms_noz | 1.76 [1.66, 1.86] (302/17,179) | 0.95 [0.80, 1.09] (63/6,566) | 0.96 [0.82, 1.10] (63/6,566) | 1.85 [1.59, 2.21] |
| nearer to i than to j | D1 | 1.17 [1.09, 1.26] (201/17,179) | 0.19 [0.13, 0.25] (12/6,566) | 0.18 [0.12, 0.24] (12/6,566) | 6.18 [4.58, 9.12] |

Requirement (a) without our windows: arbitrated shared count with i >= 1 or outer dR(DSA, i) < 0.1 (method-independent). Ratio data / simulation (weighted) of ours' sibling false-removal rate for each ownership (intervals 68%):

| ownership | data | simulation | data / simulation |
|---|---|---|---|
| (a), (b), (c) | 0.10 [0.07, 0.13] (14/13,809) | 0.27 [0.19, 0.35] (16/5,892) | 0.38 [0.25, 0.58] |
| (a) method-independent, (b), (c) | 0.10 [0.07, 0.13] (14/13,804) | 0.27 [0.18, 0.35] (16/5,891) | 0.38 [0.25, 0.58] |
| without (a) | 0.48 [0.42, 0.54] (66/13,865) | 0.43 [0.33, 0.53] (25/5,908) | 1.12 [0.86, 1.47] |
| without (b) | 0.18 [0.14, 0.22] (28/15,464) | 0.30 [0.22, 0.39] (20/6,210) | 0.60 [0.43, 0.87] |
| without (c) | 0.39 [0.34, 0.44] (58/14,749) | 0.38 [0.29, 0.48] (25/6,160) | 1.02 [0.79, 1.39] |
| (a), (b), (c), 0-5 cm | 27.78 [20.51, 35.14] (10/36) | 34.17 [22.80, 45.25] (10/28) | 0.81 [0.54, 1.29] |
| (a) method-independent, (b), (c), 0-5 cm | 27.78 [20.00, 35.14] (10/36) | 34.17 [22.58, 45.74] (10/28) | 0.81 [0.53, 1.29] |

Nominal ownership, by |eta_DSA| and the distance of i and j at their first common station (station_dist) (intervals 68%):

| |eta_DSA| | station_dist [cm] | method | data | simulation | data / simulation |
|---|---|---|---|---|---|
| <= 1.2 | < 30 | Ours | 0.94 [0.00, 1.90] (1/106) | 0.00 [0.00, 9.91] (0/11) | — |
| <= 1.2 | < 30 | Wcms | 0.94 [0.00, 1.90] (1/106) | 0.00 [0.00, 9.91] (0/11) | — |
| <= 1.2 | < 30 | D1 | 0.94 [0.00, 1.90] (1/106) | 0.00 [0.00, 9.91] (0/11) | — |
| <= 1.2 | 30-100 | Ours | 0.03 [0.00, 0.07] (1/2,906) | 0.00 [0.00, 0.13] (0/912) | — |
| <= 1.2 | 30-100 | Wcms | 0.03 [0.00, 0.07] (1/2,906) | 0.00 [0.00, 0.13] (0/912) | — |
| <= 1.2 | 30-100 | D1 | 0.24 [0.14, 0.34] (7/2,906) | 0.22 [0.00, 0.44] (1/912) | 1.11 [0.48, unbounded] |
| <= 1.2 | > 100 | Ours | 0.00 [0.00, 0.01] (0/7,834) | 0.00 [0.00, 0.04] (0/3,088) | — |
| <= 1.2 | > 100 | Wcms | 0.00 [0.00, 0.01] (0/7,834) | 0.00 [0.00, 0.04] (0/3,088) | — |
| <= 1.2 | > 100 | D1 | 0.01 [0.00, 0.03] (1/7,834) | 0.00 [0.00, 0.04] (0/3,088) | — |
| > 1.2 | < 30 | Ours | 5.63 [3.57, 7.59] (8/142) | 8.90 [5.27, 12.51] (8/92) | 0.63 [0.37, 1.15] |
| > 1.2 | < 30 | Wcms | 11.97 [8.97, 15.00] (17/142) | 21.39 [16.21, 26.84] (19/92) | 0.56 [0.39, 0.80] |
| > 1.2 | < 30 | D1 | 0.00 [0.00, 0.81] (0/142) | 0.00 [0.00, 1.24] (0/92) | — |
| > 1.2 | 30-100 | Ours | 0.32 [0.16, 0.48] (4/1,249) | 0.49 [0.21, 0.75] (5/903) | 0.66 [0.29, 1.72] |
| > 1.2 | 30-100 | Wcms | 0.88 [0.56, 1.13] (11/1,249) | 0.74 [0.43, 1.05] (8/903) | 1.19 [0.69, 2.12] |
| > 1.2 | 30-100 | D1 | 0.00 [0.00, 0.09] (0/1,249) | 0.00 [0.00, 0.13] (0/903) | — |
| > 1.2 | > 100 | Ours | 0.00 [0.00, 0.07] (0/1,538) | 0.36 [0.07, 0.64] (3/879) | 0.00 [0.00, 0.21] (upper: data bound / simulation central value) |
| > 1.2 | > 100 | Wcms | 0.00 [0.00, 0.07] (0/1,538) | 0.66 [0.29, 1.00] (6/879) | 0.00 [0.00, 0.11] (upper: data bound / simulation central value) |
| > 1.2 | > 100 | D1 | 0.00 [0.00, 0.07] (0/1,538) | 0.00 [0.00, 0.13] (0/879) | — |

## A2. J/psi against signal: distance to the other muon

J/psi data (nearer to i than to j): distance of i and j at their first common station below 30 cm for 2.0% of the entries, below 11 cm for 22, median 136 cm.

Distance at the first station both cross between the propagated DSA track and PF muon j's segment (same definition for all samples). J/psi: nominal ownership (a, b, c), simulation weighted, bootstrap intervals; signal: truth-distinct selected DSA muons and the good PF muon of their generated sibling, Clopper-Pearson. Entries and removed-by-j rate of ours (%) (intervals 68%):

| distance [cm] | J/psi data | J/psi simulation | signal, five collimated files | T1000 |
|---|---|---|---|---|
| 0-5 | 36: 27.8% [20.5, 35.1] | 28: 34.2% [22.8, 45.2] | 55: 58.2% [50.5, 65.5] | 25: 56.0% [44.1, 67.4] |
| 5-10 | 39: 2.6% [0.0, 5.3] | 26: 2.5% [0.0, 5.2] | 75: 0.0% [0.0, 1.5] | 3: 0.0% [0.0, 31.8] |
| 10-20 | 163: 1.8% [0.6, 3.0] | 107: 5.4% [2.6, 8.0] | 116: 0.0% [0.0, 1.0] | 7: 0.0% [0.0, 15.1] |
| 20-30 | 294: 0.0% [0.0, 0.4] | 115: 0.0% [0.0, 1.0] | 27: 0.0% [0.0, 4.2] | 10: 0.0% [0.0, 10.8] |
| 30-50 | 1,136: 0.0% [0.0, 0.1] | 511: 0.0% [0.0, 0.2] | 13: 0.0% [0.0, 8.5] | 13: 0.0% [0.0, 8.5] |
| 50-100 | 3,210: 0.0% [0.0, 0.0] | 1,450: 0.0% [0.0, 0.1] | 4: 0.0% [0.0, 24.9] | 17: 0.0% [0.0, 6.5] |
| 100-200 | 4,646: 0.0% [0.0, 0.0] | 1,873: 0.0% [0.0, 0.1] | 2: 0.0% [0.0, 43.7] | 11: 0.0% [0.0, 9.9] |
| 200-inf | 4,153: 0.0% [0.0, 0.0] | 1,709: 0.0% [0.0, 0.1] | 0 | 6: 0.0% [0.0, 17.4] |

Bins with at least 10 J/psi data entries and 10 signal entries: 0-5, 5-10, 10-20, 20-30, 30-50, 50-100, 100-200.

Truth-distinct signal DSA muons at 0-5 cm from their sibling's PF muon: removed by the reference, by ours, by both:

| sample | entries | reference only | ours only | both | neither |
|---|---|---|---|---|---|
| signal5 | 55 | 1 | 3 | 29 | 22 |
| T1000 | 25 | 2 | 0 | 14 | 9 |

## A3. Z: probes without a segment match, and the surviving-duplicate rate

Intervals 68%.

| quantity | data | simulation |
|---|---|---|
| probe DSA muons kept by ours; of them, probe PF muon without any DT/CSC segment match | 223 of 323 | 294 of 399 |
| probes without a segment match / probes | 0.31% | 0.25% |
| removal by ours, probes with at least one match (simulation weighted) | 99.86 [99.85, 99.88] (71,691/71,788) | 99.90 [99.89, 99.91] (115,861/115,966) |

Surviving-duplicate rate (probe DSA muon kept by ours): data 0.45 [0.42, 0.47] (323/72,014), simulation weighted 0.36 [0.34, 0.38] (399/116,260), unweighted 0.34 [0.33, 0.36] (399/116,260); data / simulation 1.24 [1.15, 1.34].

Removal efficiency by class and DSA pT (%), simulation weighted (intervals 68%):

| class | DSA pT [GeV] | data | simulation | data / simulation |
|---|---|---|---|---|
| no segment match | 10-20 | 0.00 [0.00, 1.52] (0/75) | 0.00 [0.00, 1.03] (0/111) | — |
| no segment match | 20-30 | 0.00 [0.00, 1.48] (0/77) | 0.00 [0.00, 1.02] (0/112) | — |
| no segment match | 30-45 | 0.00 [0.00, 2.23] (0/51) | 0.00 [0.00, 1.89] (0/60) | — |
| no segment match | 45-60 | 0.00 [0.00, 10.84] (0/10) | 0.00 [0.00, 13.37] (0/8) | — |
| no segment match | > 60 | 0.00 [0.00, 10.84] (0/10) | 0.00 [0.00, 31.79] (0/3) | — |
| no segment match | all | 0.00 [0.00, 0.51] (0/223) | 0.00 [0.00, 0.39] (0/294) | — |
| at least one match | 10-20 | 99.39 [99.28, 99.49] (6,376/6,415) | 99.65 [99.54, 99.74] (6,024/6,043) | 0.9974 [0.9961, 0.9986] |
| at least one match | 20-30 | 99.85 [99.81, 99.88] (15,906/15,930) | 99.86 [99.83, 99.89] (24,605/24,637) | 0.9999 [0.9995, 1.0003] |
| at least one match | 30-45 | 99.91 [99.88, 99.93] (25,639/25,663) | 99.92 [99.91, 99.94] (49,904/49,940) | 0.9998 [0.9996, 1.0000] |
| at least one match | 45-60 | 99.94 [99.91, 99.96] (12,808/12,816) | 99.94 [99.91, 99.96] (22,188/22,200) | 1.0000 [0.9997, 1.0003] |
| at least one match | > 60 | 99.98 [99.96, 99.99] (10,962/10,964) | 99.95 [99.92, 99.97] (13,140/13,146) | 1.0003 [1.0001, 1.0005] |
| at least one match | all | 99.86 [99.85, 99.88] (71,691/71,788) | 99.90 [99.89, 99.91] (115,861/115,966) | 0.9996 [0.9994, 0.9998] |

Signal: fraction of truth duplicates whose good PF muon has no DT/CSC segment match, by generated Lxy [cm]:

| Lxy | five collimated files | T1000 |
|---|---|---|
| 0-0.1 | 0/7 = 0.0% | 5/1023 = 0.5% |
| 0.1-1 | 0/47 = 0.0% | 2/532 = 0.4% |
| 1-10 | 2/388 = 0.5% | 2/280 = 0.7% |
| 10-30 | 4/373 = 1.1% | 0/88 = 0.0% |
| 30-60 | 12/176 = 6.8% | 13/115 = 11.3% |
| 60-110 | 2/10 = 20.0% | 13/44 = 29.5% |
| 110-300 | — | 29/87 = 33.3% |
| 300-700 | — | 16/27 = 59.3% |
| 700-1e+09 | — | — |

## A4. Z: the DSA muon's distance and pT relative to the probe

dR(DSA, probe) median 0.0219 (data) vs 0.0160 (simulation), above 0.1: 4.5% vs 1.5%; pT(DSA)/pT(probe) 16-84%: [0.65, 1.39] vs [0.74, 1.24] (simulation unweighted). Intervals 68%.

| variable | bin | data | simulation | data / simulation |
|---|---|---|---|---|
| dsa_dr | 0-0.01 | 99.77 [99.72, 99.81] (14,334/14,367) | 99.87 [99.85, 99.89] (34,193/34,231) | 0.9990 [0.9985, 0.9995] |
| dsa_dr | 0.01-0.02 | 99.73 [99.69, 99.77] (18,587/18,637) | 99.78 [99.75, 99.81] (36,042/36,116) | 0.9995 [0.9990, 1.0000] |
| dsa_dr | 0.02-0.05 | 99.62 [99.58, 99.66] (26,769/26,871) | 99.61 [99.57, 99.65] (36,555/36,691) | 1.0001 [0.9995, 1.0006] |
| dsa_dr | 0.05-0.1 | 99.09 [98.98, 99.19] (8,796/8,877) | 98.60 [98.43, 98.75] (7,405/7,505) | 1.0050 [1.0031, 1.0069] |
| dsa_dr | 0.1-0.2 | 98.25 [97.99, 98.48] (3,205/3,262) | 96.98 [96.44, 97.45] (1,666/1,717) | 1.0131 [1.0078, 1.0186] |
| dsa_ptratio | 0-0.66 | 98.54 [98.42, 98.65] (11,680/11,853) | 97.75 [97.57, 97.92] (9,807/10,023) | 1.0081 [1.0062, 1.0101] |
| dsa_ptratio | 0.66-0.8 | 99.48 [99.40, 99.55] (10,423/10,477) | 99.57 [99.51, 99.63] (19,389/19,463) | 0.9991 [0.9982, 1.0000] |
| dsa_ptratio | 0.8-0.9 | 99.61 [99.53, 99.67] (9,362/9,399) | 99.84 [99.81, 99.87] (20,701/20,732) | 0.9976 [0.9969, 0.9984] |
| dsa_ptratio | 0.9-1.1 | 99.83 [99.79, 99.86] (16,088/16,115) | 99.85 [99.82, 99.87] (34,422/34,476) | 0.9999 [0.9995, 1.0002] |
| dsa_ptratio | 1.1-1.2 | 99.86 [99.79, 99.91] (5,607/5,615) | 99.94 [99.90, 99.97] (10,179/10,185) | 0.9992 [0.9986, 0.9997] |
| dsa_ptratio | 1.2-1.4 | 99.86 [99.80, 99.90] (7,242/7,252) | 99.93 [99.89, 99.96] (10,604/10,611) | 0.9993 [0.9988, 0.9998] |
| dsa_ptratio | 1.4-inf | 99.88 [99.83, 99.91] (11,289/11,303) | 99.89 [99.84, 99.92] (10,759/10,770) | 0.9999 [0.9994, 1.0004] |

Data reweighted to the simulation's dR(DSA, probe) shape: efficiency 99.64% (unreweighted 99.55%), ratio 1.0001 (unreweighted 0.9991).

## A5. Window variants: W-cms pull widths and calibration, DT segments with a z projection only

Pull width (1.4826 MAD) of segments passing our windows on Z duplicates, and the calibration (pull_calib.py):

| subdet | station | segments data / sim | pull width data | pull width sim | sim width, segment error alone | c (sim width 1) | width data after c |
|---|---|---|---|---|---|---|---|
| DT | 1 | 46,085 / 67,492 | 0.033 | 0.009 | 1.539 | 0.0064 | 3.221 |
| DT | 2 | 41,083 / 58,194 | 0.032 | 0.022 | 4.230 | 0.0197 | 1.427 |
| DT | 3 | 35,702 / 49,169 | 0.046 | 0.046 | 13.143 | 0.0449 | 0.998 |
| DT | 4 | 35,485 / 48,072 | 0.053 | 0.058 | 17.435 | 0.0568 | 0.926 |
| CSC | 1 | 31,435 / 58,579 | 0.102 | 0.011 | 0.423 | 0.0000 (no c reaches 1) | 5.285 |
| CSC | 2 | 25,309 / 52,786 | 0.091 | 0.040 | 1.708 | 0.0277 | 2.543 |
| CSC | 3 | 24,128 / 47,241 | 0.093 | 0.061 | 2.909 | 0.0531 | 1.592 |
| CSC | 4 | 21,622 / 44,162 | 0.110 | 0.066 | 3.502 | 0.0599 | 1.713 |

By DSA pT (all stations): | pT bin | width data | width sim |
|---|---|---|
| 10-20 | 0.088 | 0.055 |
| 20-30 | 0.046 | 0.030 |
| 30-45 | 0.045 | 0.025 |
| 45-60 | 0.054 | 0.024 |
| 60-inf | 0.084 | 0.027 |

DT segment rows with a z projection only, all 93 files: live 1,122 of 12,631,233 segment rows; counted by W-noy and failing our y cut: 637.

| variant | signal 5: dup. removed / distinct kept | T1000: dup. removed / distinct kept | background: dup. removed / distinct kept / surviving | data 3: agreement, kept near (reference 699) | Z removal data / sim (w) | J/psi sibling removal data / sim (w), nominal ownership |
|---|---|---|---|---|---|---|
| Ours | 914/998, 488/524 | 2,062/2,189, 1,569/1,596 | 62,247/62,786, 555/624, 539 | 99.74%, 759 | 99.55 / 99.64 | 0.10 (14/13809) / 0.27 (16/5892) |
| Wnoy | 915/998, 487/524 | 2,064/2,189, 1,569/1,596 | 62,253/62,786, 555/624, 533 | 99.75%, 747 | 99.57 / 99.64 | 0.14 (19/13809) / 0.31 (19/5892) |
| Wcms | 921/998, 476/524 | 2,066/2,189, 1,563/1,596 | 62,266/62,786, 552/624, 520 | 99.83%, 707 | 99.59 / 99.65 | 0.22 (30/13809) / 0.55 (33/5892) |
| Wcms_cal | 915/998, 487/524 | 2,064/2,189, 1,569/1,596 | 62,237/62,786, 555/624, 549 | 99.70%, 779 | 99.55 / 99.64 | 0.12 (17/13809) / 0.28 (17/5892) |
| Wnoy_noz | 915/998, 487/524 | 2,064/2,189, 1,569/1,596 | 62,253/62,786, 555/624, 533 | 99.75%, 747 | 99.57 / 99.64 | 0.14 (19/13809) / 0.31 (19/5892) |
| Wcms_noz | 921/998, 476/524 | 2,066/2,189, 1,563/1,596 | 62,266/62,786, 552/624, 520 | 99.83%, 707 | 99.59 / 99.65 | 0.22 (30/13809) / 0.55 (33/5892) |

## A6. Statistics and weights

- Z data: opposite-charge window pairs 110,256, same-charge 140 (0.13%)
- Z simulation: opposite-charge window pairs 138,007, same-charge 14 (0.01%)

Intervals 68%.

| quantity | data | simulation, weighted | simulation, unweighted | data / simulation (weighted) |
|---|---|---|---|---|
| Z removal, all | 99.55 [99.53, 99.58] (71,691/72,014) | 99.64 [99.62, 99.66] (115,861/116,260) | 99.66 [99.64, 99.67] (115,861/116,260) | 0.9991 [0.9988, 0.9994] |
| Z removal, DSA pT 10-20 GeV | 98.24 [98.06, 98.41] (6,376/6,490) | 97.90 [97.67, 98.11] (6,024/6,154) | 97.89 [97.69, 98.07] (6,024/6,154) | 1.0035 [1.0008, 1.0062] |
| J/psi sibling removal, all | 0.10 [0.07, 0.13] (14/13,809) | 0.27 [0.19, 0.35] (16/5,892) | 0.27 [0.19, 0.36] (16/5,892) | 0.38 [0.25, 0.58] |
| J/psi sibling removal, station_dist 10-30 cm | 2.93 [1.75, 4.08] (7/239) | 7.02 [3.87, 10.11] (7/100) | 7.00 [3.88, 10.38] (7/100) | 0.42 [0.24, 0.80] |

## A7. Generator truth against the candidates of the arbitrated-identity links

'Distinct' defined against good PF muons and against D1's candidates present in the Muon table (truth_d1set). Duplicates removed / duplicates, distinct kept / distinct:

| sample | method | good-PF definition | D1-candidate definition |
|---|---|---|---|
| signal5 | Ours | 914/998, 488/524 | 919/1,051, 440/471 |
| signal5 | D1 | 916/998, 368/524 | 957/1,051, 356/471 |
| signal5 | D2pp_0.1 | 967/998, 204/524 | 1,016/1,051, 200/471 |
| T1000 | Ours | 2,062/2,189, 1,569/1,596 | 2,062/2,239, 1,519/1,546 |
| T1000 | D1 | 2,044/2,189, 1,398/1,596 | 2,079/2,239, 1,383/1,546 |
| T1000 | D2pp_0.1 | 2,109/2,189, 1,352/1,596 | 2,148/2,239, 1,341/1,546 |
| background | Ours | 62,247/62,786, 555/624 | 62,256/63,194, 156/216 |
| background | D1 | 61,941/62,786, 190/624 | 62,261/63,194, 102/216 |
| background | D2pp_0.1 | 62,080/62,786, 133/624 | 62,432/63,194, 77/216 |

## B. DSA muon availability on Z probes

Availability (selected DSA muon within 0.2 of the probe) in probe |eta| and pT bins (simulation weighted) (intervals 68%):

| bin | data | simulation |
|---|---|---|
| probe |eta| 0-0.9 | 79.30 [79.12, 79.48] (40,718/51,346) | 88.88 [88.74, 89.02] (56,846/63,886) |
| probe |eta| 1.2-2.1 | 55.06 [54.80, 55.33] (19,884/36,112) | 85.14 [84.95, 85.33] (38,230/44,883) |
| probe |eta| 2.1-2.4 | 20.23 [19.78, 20.69] (1,621/8,012) | 56.32 [55.77, 56.87] (5,919/10,516) |
| probe pT 20-30 GeV | 68.61 [68.21, 69.00] (9,802/14,287) | 85.07 [84.76, 85.37] (15,255/17,974) |
| probe pT > 70 GeV | 54.79 [53.81, 55.76] (1,471/2,685) | 79.01 [78.13, 79.86] (2,345/2,949) |

Per run (data) (intervals 68%):

| run | availability |
|---|---|
| 360390 | 66.67 [65.26, 68.04] (812/1,218) |
| 360393 | 60.56 [59.30, 61.80] (975/1,610) |
| 360400 | 65.73 [64.60, 66.84] (1,237/1,882) |
| 360413 | 62.54 [60.83, 64.22] (546/873) |
| 360428 | 66.03 [64.94, 67.11] (1,320/1,999) |
| 360432 | 65.19 [63.52, 66.83] (575/882) |
| 360435 | 64.77 [63.23, 66.27] (682/1,053) |
| 360458 | 64.53 [63.27, 65.77] (997/1,545) |
| 360459 | 65.29 [64.52, 66.06] (2,583/3,956) |
| 360460 | 66.55 [65.07, 67.99] (740/1,112) |
| 360486 | 61.15 [59.35, 62.91] (491/803) |
| 360490 | 64.93 [63.60, 66.24] (896/1,380) |
| 360737 | 65.15 [63.53, 66.73] (615/944) |
| 360795 | 62.04 [61.17, 62.89] (2,036/3,282) |
| 360820 | 61.74 [59.20, 64.22] (255/413) |
| 360825 | 64.61 [62.71, 66.47] (451/698) |
| 360876 | 66.88 [65.28, 68.43] (638/954) |
| 360888 | 63.08 [61.39, 64.74] (557/883) |
| 360889 | 64.88 [63.71, 66.04] (1,140/1,757) |
| 360892 | 63.51 [62.43, 64.59] (1,316/2,072) |
| 360895 | 66.62 [65.85, 67.39] (2,587/3,883) |
| 360927 | 61.82 [60.08, 63.53] (523/846) |
| 360942 | 66.07 [65.10, 67.03] (1,663/2,517) |
| 360945 | 66.00 [64.25, 67.71] (532/806) |
| 360946 | 64.02 [61.38, 66.58] (242/378) |
| 360948 | 64.65 [62.08, 67.13] (256/396) |
| 360950 | 65.18 [64.39, 65.97] (2,443/3,748) |
| 360951 | 72.02 [70.15, 73.81] (471/654) |
| 360992 | 65.23 [63.58, 66.85] (591/906) |
| 361020 | 66.88 [65.94, 67.82] (1,739/2,600) |
| 361050 | 63.19 [60.33, 65.97] (206/326) |
| 361083 | 66.39 [64.70, 68.05] (565/851) |
| 361091 | 66.42 [65.48, 67.34] (1,768/2,662) |
| 361105 | 66.73 [65.26, 68.16] (752/1,127) |
| 361106 | 65.28 [63.45, 67.07] (487/746) |
| 361107 | 64.87 [63.42, 66.30] (759/1,170) |
| 361188 | 65.08 [64.26, 65.90] (2,276/3,497) |
| 361195 | 65.53 [63.52, 67.50] (405/618) |
| 361197 | 65.10 [63.37, 66.80] (541/831) |
| 361223 | 62.16 [61.17, 63.14] (1,569/2,524) |
| 361272 | 64.83 [63.83, 65.81] (1,576/2,431) |
| 361284 | 63.38 [61.70, 65.03] (566/893) |
| 361297 | 66.03 [65.02, 67.03] (1,524/2,308) |
| 361303 | 65.76 [64.73, 66.77] (1,492/2,269) |
| 361318 | 63.01 [60.32, 65.64] (230/365) |
| 361319 | 62.38 [61.13, 63.61] (1,003/1,608) |
| 361320 | 62.78 [61.33, 64.21] (754/1,201) |
| 361365 | 68.25 [65.75, 70.65] (273/400) |
| 361443 | 63.86 [62.89, 64.81] (1,659/2,598) |
| 361475 | 64.04 [62.54, 65.50] (714/1,115) |
| 361512 | 68.34 [66.81, 69.83] (695/1,017) |
| 361569 | 64.17 [63.16, 65.17] (1,524/2,375) |
| 361573 | 63.44 [62.18, 64.69] (984/1,551) |
| 361579 | 65.73 [64.72, 66.72] (1,540/2,343) |
| 361971 | 67.06 [66.54, 67.58] (5,546/8,270) |
| 361989 | 67.35 [65.86, 68.81] (724/1,075) |
| 361994 | 58.77 [56.34, 61.16] (268/456) |
| 362058 | 67.58 [66.73, 68.42] (2,168/3,208) |
| 362061 | 61.09 [59.41, 62.74] (562/920) |
| 362087 | 66.96 [66.07, 67.84] (1,980/2,957) |
| 362105 | 66.51 [64.03, 68.90] (276/415) |
| 362107 | 67.15 [66.05, 68.24] (1,296/1,930) |
| 362148 | 67.04 [66.15, 67.92] (1,973/2,943) |
| 362154 | 67.99 [66.53, 69.41] (756/1,112) |
| 362161 | 64.84 [63.05, 66.59] (509/785) |
| 362167 | 66.03 [65.19, 66.87] (2,185/3,309) |

### B1. Reconstruction against selection

Intervals 68%.

| class | data | simulation (w) | simulation (unw) |
|---|---|---|---|
| selected DSA muon within 0.2 | 65.32 [65.17, 65.46] (72,014/110,256) | 84.19 [84.08, 84.30] (116,260/138,007) | 84.24 [84.14, 84.34] (116,260/138,007) |
| no DSA muon within 0.2 | 12.46 [12.36, 12.56] (13,740/110,256) | 4.84 [4.78, 4.91] (6,628/138,007) | 4.80 [4.75, 4.86] (6,628/138,007) |
| nearest DSA muon pT <= 10 GeV | 1.51 [1.47, 1.54] (1,661/110,256) | 0.74 [0.72, 0.77] (1,027/138,007) | 0.74 [0.72, 0.77] (1,027/138,007) |
| nearest |eta| >= 2.4 | 0.07 [0.06, 0.08] (80/110,256) | 0.07 [0.06, 0.08] (92/138,007) | 0.07 [0.06, 0.07] (92/138,007) |
| nearest fails the displaced ID | 20.64 [20.52, 20.77] (22,761/110,256) | 10.15 [10.06, 10.25] (14,000/138,007) | 10.14 [10.06, 10.23] (14,000/138,007) |
| other | 0.00 [0.00, 0.00] (0/110,256) | 0.00 [0.00, 0.00] (0/138,007) | 0.00 [0.00, 0.00] (0/138,007) |

Displaced ID requirement by requirement, probes whose nearest DSA muon within 0.2 has pT > 10 GeV and |eta| < 2.4 (pass rate alone; N-1: among those passing the other three) (intervals 68%):

| requirement | alone, data | alone, simulation (w) | N-1, data | N-1, simulation (w) |
|---|---|---|---|---|
| DT+CSC valid hits > 12 | 94.46 [94.38, 94.53] (89,505/94,757) | 96.43 [96.37, 96.48] (125,573/130,253) | 96.42 [96.35, 96.49] (71,983/74,657) | 97.90 [97.85, 97.94] (116,250/118,779) |
| DT-only: DT hits > 18 | 94.72 [94.65, 94.79] (89,755/94,757) | 96.91 [96.86, 96.97] (126,265/130,253) | 95.96 [95.89, 96.03] (71,983/75,013) | 97.75 [97.70, 97.80] (116,250/118,878) |
| normalized chi2 < 2.5 | 95.63 [95.56, 95.70] (90,616/94,757) | 97.55 [97.50, 97.59] (127,010/130,253) | 95.99 [95.92, 96.07] (71,983/74,987) | 97.77 [97.72, 97.82] (116,250/118,951) |
| ptError/pt < 1 | 85.92 [85.80, 86.03] (81,413/94,757) | 95.82 [95.76, 95.88] (124,865/130,253) | 87.90 [87.78, 88.01] (71,983/81,895) | 97.04 [96.99, 97.10] (116,250/119,733) |

Recomputed displaced ID (NanoAOD columns) against the stored one: differs on 0 data and 0 simulation probes. Share of the displaced-ID failures that fail ptError/pt < 1 (CSV item B1_pterr_share_of_id_failures).

### B2. Matching

Intervals 68%.

| matching | data | simulation (w) | data - simulation |
|---|---|---|---|
| vertex dR < 0.2 | 65.32 [65.17, 65.46] (72,014/110,256) | 84.19 [84.08, 84.30] (116,260/138,007) | -18.88 |
| vertex dR < 0.3 | 65.91 [65.76, 66.05] (72,665/110,256) | 84.39 [84.28, 84.50] (116,557/138,007) | -18.49 |
| vertex dR < 0.5 | 66.08 [65.94, 66.23] (72,861/110,256) | 84.47 [84.36, 84.58] (116,667/138,007) | -18.39 |
| outer dR < 0.1 | 65.75 [65.60, 65.89] (72,489/110,256) | 84.25 [84.14, 84.36] (116,349/138,007) | -18.50 |
| outer dR < 0.2 | 65.94 [65.80, 66.09] (72,707/110,256) | 84.39 [84.28, 84.50] (116,559/138,007) | -18.45 |

### B3. Where (availability, %; simulation pileup-reweighted, unweighted in the CSV)

Probe eta, 0.1 bins (intervals 68%):

| bin | data | simulation (w) | simulation (unw) |
|---|---|---|---|
| -2.4--2.3 | 10.09 [9.25, 10.99] (132/1,308) | 40.24 [38.86, 41.63] (662/1,654) | 40.02 [38.80, 41.26] (662/1,654) |
| -2.3--2.2 | 22.53 [21.38, 23.72] (306/1,358) | 57.40 [56.06, 58.72] (1,034/1,803) | 57.35 [56.15, 58.54] (1,034/1,803) |
| -2.2--2.1 | 28.36 [27.15, 29.59] (412/1,453) | 67.50 [66.23, 68.74] (1,268/1,880) | 67.45 [66.33, 68.54] (1,268/1,880) |
| -2.1--2 | 41.01 [39.76, 42.28] (657/1,602) | 79.37 [78.35, 80.36] (1,696/2,129) | 79.66 [78.75, 80.54] (1,696/2,129) |
| -2--1.9 | 43.90 [42.68, 45.14] (749/1,706) | 82.83 [81.87, 83.76] (1,738/2,097) | 82.88 [82.02, 83.71] (1,738/2,097) |
| -1.9--1.8 | 45.39 [44.22, 46.56] (856/1,886) | 81.46 [80.49, 82.40] (1,824/2,234) | 81.65 [80.79, 82.47] (1,824/2,234) |
| -1.8--1.7 | 34.49 [33.38, 35.62] (655/1,899) | 76.37 [75.35, 77.36] (1,799/2,368) | 75.97 [75.06, 76.86] (1,799/2,368) |
| -1.7--1.6 | 51.65 [50.53, 52.78] (1,062/2,056) | 85.78 [84.96, 86.57] (2,180/2,540) | 85.83 [85.10, 86.52] (2,180/2,540) |
| -1.6--1.5 | 64.14 [63.06, 65.20] (1,343/2,094) | 88.15 [87.41, 88.85] (2,336/2,653) | 88.05 [87.39, 88.69] (2,336/2,653) |
| -1.5--1.4 | 69.99 [68.98, 70.97] (1,553/2,219) | 88.87 [88.14, 89.56] (2,346/2,638) | 88.93 [88.29, 89.55] (2,346/2,638) |
| -1.4--1.3 | 70.06 [69.07, 71.02] (1,619/2,311) | 90.74 [90.09, 91.35] (2,583/2,845) | 90.79 [90.22, 91.34] (2,583/2,845) |
| -1.3--1.2 | 67.51 [66.53, 68.48] (1,625/2,407) | 87.11 [86.37, 87.81] (2,597/2,985) | 87.00 [86.36, 87.62] (2,597/2,985) |
| -1.2--1.1 | 62.42 [61.41, 63.42] (1,515/2,427) | 73.20 [72.27, 74.11] (2,214/3,036) | 72.92 [72.09, 73.74] (2,214/3,036) |
| -1.1--1 | 70.64 [69.70, 71.56] (1,773/2,510) | 85.30 [84.55, 86.01] (2,682/3,155) | 85.01 [84.35, 85.65] (2,682/3,155) |
| -1--0.9 | 68.75 [67.81, 69.68] (1,769/2,573) | 85.33 [84.59, 86.05] (2,692/3,157) | 85.27 [84.61, 85.91] (2,692/3,157) |
| -0.9--0.8 | 58.51 [57.52, 59.49] (1,530/2,615) | 76.23 [75.35, 77.08] (2,467/3,232) | 76.33 [75.56, 77.09] (2,467/3,232) |
| -0.8--0.7 | 77.78 [76.95, 78.58] (2,107/2,709) | 88.58 [87.91, 89.21] (2,912/3,283) | 88.70 [88.12, 89.26] (2,912/3,283) |
| -0.7--0.6 | 84.06 [83.34, 84.75] (2,367/2,816) | 91.78 [91.22, 92.30] (3,242/3,525) | 91.97 [91.49, 92.43] (3,242/3,525) |
| -0.6--0.5 | 84.07 [83.37, 84.76] (2,439/2,901) | 91.96 [91.42, 92.47] (3,328/3,620) | 91.93 [91.46, 92.39] (3,328/3,620) |
| -0.5--0.4 | 90.04 [89.46, 90.60] (2,668/2,963) | 95.13 [94.69, 95.54] (3,450/3,628) | 95.09 [94.71, 95.45] (3,450/3,628) |
| -0.4--0.3 | 82.82 [82.09, 83.53] (2,396/2,893) | 92.01 [91.47, 92.52] (3,338/3,628) | 92.01 [91.53, 92.46] (3,338/3,628) |
| -0.3--0.2 | 60.65 [59.68, 61.60] (1,629/2,686) | 78.48 [77.65, 79.30] (2,635/3,350) | 78.66 [77.93, 79.37] (2,635/3,350) |
| -0.2--0.1 | 78.51 [77.74, 79.26] (2,371/3,020) | 89.33 [88.72, 89.90] (3,356/3,742) | 89.68 [89.16, 90.18] (3,356/3,742) |
| -0.1-0 | 89.32 [88.73, 89.88] (2,709/3,033) | 94.69 [94.25, 95.11] (3,614/3,805) | 94.98 [94.60, 95.34] (3,614/3,805) |
| 0-0.1 | 89.60 [89.02, 90.16] (2,741/3,059) | 95.70 [95.30, 96.07] (3,683/3,851) | 95.64 [95.28, 95.97] (3,683/3,851) |
| 0.1-0.2 | 79.75 [79.01, 80.47] (2,509/3,146) | 88.36 [87.73, 88.96] (3,312/3,730) | 88.79 [88.25, 89.31] (3,312/3,730) |
| 0.2-0.3 | 58.96 [57.99, 59.92] (1,586/2,690) | 75.22 [74.36, 76.06] (2,597/3,455) | 75.17 [74.41, 75.91] (2,597/3,455) |
| 0.3-0.4 | 84.31 [83.61, 84.98] (2,514/2,982) | 92.79 [92.27, 93.28] (3,348/3,603) | 92.92 [92.47, 93.35] (3,348/3,603) |
| 0.4-0.5 | 92.27 [91.73, 92.77] (2,637/2,858) | 95.74 [95.32, 96.12] (3,473/3,625) | 95.81 [95.45, 96.14] (3,473/3,625) |
| 0.5-0.6 | 86.23 [85.54, 86.88] (2,404/2,788) | 92.65 [92.12, 93.15] (3,343/3,602) | 92.81 [92.35, 93.24] (3,343/3,602) |
| 0.6-0.7 | 86.21 [85.53, 86.86] (2,456/2,849) | 92.73 [92.20, 93.23] (3,217/3,478) | 92.50 [92.02, 92.94] (3,217/3,478) |
| 0.7-0.8 | 80.30 [79.52, 81.06] (2,230/2,777) | 89.08 [88.45, 89.67] (3,126/3,517) | 88.88 [88.33, 89.42] (3,126/3,517) |
| 0.8-0.9 | 55.64 [54.64, 56.64] (1,425/2,561) | 74.63 [73.74, 75.50] (2,405/3,212) | 74.88 [74.09, 75.65] (2,405/3,212) |
| 0.9-1 | 67.05 [66.09, 68.00] (1,693/2,525) | 86.47 [85.76, 87.15] (2,746/3,184) | 86.24 [85.61, 86.86] (2,746/3,184) |
| 1-1.1 | 68.65 [67.68, 69.61] (1,649/2,402) | 85.08 [84.32, 85.81] (2,663/3,145) | 84.67 [84.00, 85.32] (2,663/3,145) |
| 1.1-1.2 | 59.26 [58.22, 60.29] (1,392/2,349) | 75.01 [74.08, 75.91] (2,268/3,045) | 74.48 [73.67, 75.28] (2,268/3,045) |
| 1.2-1.3 | 63.54 [62.51, 64.56] (1,462/2,301) | 87.30 [86.58, 87.98] (2,648/3,021) | 87.65 [87.03, 88.26] (2,648/3,021) |
| 1.3-1.4 | 67.47 [66.47, 68.45] (1,574/2,333) | 91.04 [90.38, 91.65] (2,579/2,839) | 90.84 [90.27, 91.39] (2,579/2,839) |
| 1.4-1.5 | 67.69 [66.65, 68.71] (1,456/2,151) | 88.64 [87.92, 89.33] (2,392/2,699) | 88.63 [87.98, 89.24] (2,392/2,699) |
| 1.5-1.6 | 64.20 [63.11, 65.27] (1,325/2,064) | 87.79 [87.02, 88.52] (2,272/2,569) | 88.44 [87.77, 89.07] (2,272/2,569) |
| 1.6-1.7 | 53.62 [52.48, 54.75] (1,081/2,016) | 86.56 [85.72, 87.36] (2,141/2,466) | 86.82 [86.10, 87.51] (2,141/2,466) |
| 1.7-1.8 | 35.52 [34.40, 36.66] (665/1,872) | 76.50 [75.47, 77.50] (1,764/2,322) | 75.97 [75.05, 76.87] (1,764/2,322) |
| 1.8-1.9 | 42.36 [41.18, 43.54] (773/1,825) | 83.27 [82.35, 84.15] (1,878/2,253) | 83.36 [82.53, 84.15] (1,878/2,253) |
| 1.9-2 | 46.11 [44.90, 47.34] (807/1,750) | 83.96 [83.01, 84.86] (1,820/2,189) | 83.14 [82.30, 83.95] (1,820/2,189) |
| 2-2.1 | 38.40 [37.16, 39.64] (622/1,620) | 80.17 [79.14, 81.18] (1,637/2,036) | 80.40 [79.48, 81.29] (1,637/2,036) |
| 2.1-2.2 | 28.07 [26.83, 29.34] (382/1,361) | 68.21 [66.97, 69.44] (1,294/1,877) | 68.94 [67.83, 70.02] (1,294/1,877) |
| 2.2-2.3 | 20.52 [19.40, 21.69] (275/1,340) | 60.14 [58.78, 61.49] (1,025/1,734) | 59.11 [57.90, 60.32] (1,025/1,734) |
| 2.3-2.4 | 9.56 [8.71, 10.49] (114/1,192) | 40.62 [39.20, 42.05] (636/1,568) | 40.56 [39.30, 41.84] (636/1,568) |

Probe phi, barrel |eta| < 1.2 (intervals 68%):

| bin | data | simulation (w) | simulation (unw) |
|---|---|---|---|
| -3.142--2.618 | 78.17 [77.60, 78.72] (4,382/5,606) | 87.89 [87.43, 88.34] (6,069/6,891) | 88.07 [87.67, 88.46] (6,069/6,891) |
| -2.618--2.094 | 77.26 [76.68, 77.84] (4,180/5,410) | 87.50 [87.04, 87.95] (6,090/6,956) | 87.55 [87.14, 87.95] (6,090/6,956) |
| -2.094--1.571 | 77.59 [77.01, 78.16] (4,211/5,427) | 87.32 [86.85, 87.77] (6,041/6,895) | 87.61 [87.20, 88.01] (6,041/6,895) |
| -1.571--1.047 | 75.73 [75.14, 76.31] (4,185/5,526) | 87.60 [87.13, 88.06] (5,971/6,785) | 88.00 [87.60, 88.40] (5,971/6,785) |
| -1.047--0.524 | 76.54 [75.95, 77.11] (4,175/5,455) | 87.10 [86.63, 87.56] (6,038/6,930) | 87.13 [86.71, 87.53] (6,038/6,930) |
| -0.524-0 | 77.76 [77.19, 78.32] (4,328/5,566) | 87.41 [86.95, 87.86] (6,052/6,934) | 87.28 [86.87, 87.68] (6,052/6,934) |
| 0-0.524 | 77.05 [76.48, 77.62] (4,321/5,608) | 87.60 [87.13, 88.05] (6,056/6,915) | 87.58 [87.17, 87.98] (6,056/6,915) |
| 0.524-1.047 | 75.90 [75.31, 76.49] (4,095/5,395) | 86.87 [86.39, 87.33] (5,945/6,862) | 86.64 [86.21, 87.05] (5,945/6,862) |
| 1.047-1.571 | 73.94 [73.33, 74.54] (4,040/5,464) | 85.50 [85.01, 85.98] (5,825/6,821) | 85.40 [84.96, 85.83] (5,825/6,821) |
| 1.571-2.094 | 73.69 [73.08, 74.28] (4,091/5,552) | 85.76 [85.26, 86.24] (5,849/6,825) | 85.70 [85.26, 86.13] (5,849/6,825) |
| 2.094-2.618 | 74.65 [74.04, 75.24] (4,072/5,455) | 88.73 [88.29, 89.16] (6,185/6,989) | 88.50 [88.10, 88.88] (6,185/6,989) |
| 2.618-3.142 | 78.14 [77.58, 78.69] (4,429/5,668) | 88.00 [87.54, 88.45] (5,990/6,805) | 88.02 [87.62, 88.42] (5,990/6,805) |

Probe phi, endcap eta > 1.2 (intervals 68%):

| bin | data | simulation (w) | simulation (unw) |
|---|---|---|---|
| -3.142--2.618 | 49.13 [47.94, 50.32] (907/1,846) | 80.36 [79.38, 81.30] (1,862/2,304) | 80.82 [79.96, 81.64] (1,862/2,304) |
| -2.618--2.094 | 50.28 [49.08, 51.47] (914/1,818) | 80.14 [79.16, 81.08] (1,874/2,329) | 80.46 [79.61, 81.29] (1,874/2,329) |
| -2.094--1.571 | 53.25 [52.03, 54.46] (935/1,756) | 81.22 [80.26, 82.15] (1,824/2,252) | 80.99 [80.13, 81.83] (1,824/2,252) |
| -1.571--1.047 | 51.13 [49.93, 52.33] (929/1,817) | 80.86 [79.88, 81.79] (1,874/2,300) | 81.48 [80.63, 82.30] (1,874/2,300) |
| -1.047--0.524 | 46.36 [45.16, 47.57] (829/1,788) | 80.78 [79.81, 81.71] (1,863/2,311) | 80.61 [79.76, 81.44] (1,863/2,311) |
| -0.524-0 | 49.36 [48.15, 50.57] (882/1,787) | 79.02 [78.02, 79.99] (1,791/2,272) | 78.83 [77.94, 79.70] (1,791/2,272) |
| 0-0.524 | 49.75 [48.56, 50.95] (908/1,825) | 80.00 [79.01, 80.95] (1,847/2,310) | 79.96 [79.09, 80.80] (1,847/2,310) |
| 0.524-1.047 | 48.00 [46.80, 49.20] (875/1,823) | 79.82 [78.81, 80.79] (1,794/2,245) | 79.91 [79.03, 80.77] (1,794/2,245) |
| 1.047-1.571 | 45.37 [44.17, 46.58] (814/1,794) | 78.78 [77.78, 79.74] (1,828/2,325) | 78.62 [77.74, 79.48] (1,828/2,325) |
| 1.571-2.094 | 45.28 [44.11, 46.46] (849/1,875) | 80.51 [79.54, 81.44] (1,894/2,361) | 80.22 [79.37, 81.05] (1,894/2,361) |
| 2.094-2.618 | 47.01 [45.84, 48.17] (903/1,921) | 80.57 [79.59, 81.51] (1,809/2,251) | 80.36 [79.49, 81.21] (1,809/2,251) |
| 2.618-3.142 | 44.56 [43.36, 45.77] (791/1,775) | 78.44 [77.43, 79.42] (1,826/2,313) | 78.95 [78.06, 79.80] (1,826/2,313) |

Probe phi, endcap eta < -1.2 (intervals 68%):

| bin | data | simulation (w) | simulation (unw) |
|---|---|---|---|
| -3.142--2.618 | 51.16 [49.97, 52.35] (947/1,851) | 80.25 [79.28, 81.18] (1,907/2,374) | 80.33 [79.48, 81.15] (1,907/2,374) |
| -2.618--2.094 | 49.68 [48.49, 50.86] (923/1,858) | 78.94 [77.93, 79.92] (1,752/2,213) | 79.17 [78.27, 80.04] (1,752/2,213) |
| -2.094--1.571 | 49.82 [48.65, 50.99] (953/1,913) | 81.95 [81.02, 82.85] (1,906/2,333) | 81.70 [80.86, 82.51] (1,906/2,333) |
| -1.571--1.047 | 49.04 [47.84, 50.24] (892/1,819) | 80.19 [79.22, 81.13] (1,838/2,285) | 80.44 [79.57, 81.28] (1,838/2,285) |
| -1.047--0.524 | 48.44 [47.26, 49.63] (903/1,864) | 80.74 [79.78, 81.66] (1,872/2,319) | 80.72 [79.87, 81.55] (1,872/2,319) |
| -0.524-0 | 48.94 [47.77, 50.10] (944/1,929) | 80.92 [79.97, 81.83] (1,921/2,397) | 80.14 [79.29, 80.96] (1,921/2,397) |
| 0-0.524 | 49.02 [47.84, 50.20] (924/1,885) | 79.87 [78.89, 80.82] (1,859/2,347) | 79.21 [78.34, 80.05] (1,859/2,347) |
| 0.524-1.047 | 45.77 [44.57, 46.97] (827/1,807) | 77.43 [76.40, 78.43] (1,794/2,291) | 78.31 [77.41, 79.18] (1,794/2,291) |
| 1.047-1.571 | 48.85 [47.66, 50.03] (910/1,863) | 77.79 [76.80, 78.75] (1,836/2,346) | 78.26 [77.38, 79.12] (1,836/2,346) |
| 1.571-2.094 | 51.07 [49.87, 52.26] (934/1,829) | 77.50 [76.48, 78.50] (1,781/2,293) | 77.67 [76.77, 78.55] (1,781/2,293) |
| 2.094-2.618 | 49.12 [47.93, 50.32] (898/1,828) | 76.52 [75.49, 77.52] (1,794/2,332) | 76.93 [76.02, 77.81] (1,794/2,332) |
| 2.618-3.142 | 49.33 [48.14, 50.51] (914/1,853) | 78.07 [77.06, 79.04] (1,803/2,296) | 78.53 [77.64, 79.39] (1,803/2,296) |

Probe pT [GeV] (intervals 68%):

| bin | data | simulation (w) | simulation (unw) |
|---|---|---|---|
| 20-30 | 68.61 [68.21, 69.00] (9,802/14,287) | 85.07 [84.76, 85.37] (15,255/17,974) | 84.87 [84.60, 85.14] (15,255/17,974) |
| 30-40 | 67.55 [67.30, 67.80] (24,642/36,479) | 84.97 [84.78, 85.16] (38,798/45,623) | 85.04 [84.87, 85.21] (38,798/45,623) |
| 40-50 | 64.18 [63.95, 64.41] (28,196/43,930) | 83.79 [83.61, 83.97] (46,744/55,746) | 83.85 [83.69, 84.01] (46,744/55,746) |
| 50-60 | 62.00 [61.51, 62.49] (6,171/9,953) | 83.38 [82.99, 83.76] (10,187/12,185) | 83.60 [83.26, 83.94] (10,187/12,185) |
| 60-70 | 59.27 [58.35, 60.20] (1,732/2,922) | 83.06 [82.31, 83.78] (2,931/3,530) | 83.03 [82.38, 83.67] (2,931/3,530) |
| 70-100 | 55.67 [54.52, 56.80] (1,105/1,985) | 79.98 [78.98, 80.94] (1,836/2,277) | 80.63 [79.77, 81.47] (1,836/2,277) |
| 100-1000 | 52.29 [50.32, 54.24] (366/700) | 75.75 [73.77, 77.63] (509/672) | 75.74 [73.98, 77.43] (509/672) |

Number of primary vertices (intervals 68%):

| bin | data | simulation (w) | simulation (unw) |
|---|---|---|---|
| 0-20 | 66.65 [65.87, 67.42] (2,548/3,823) | 84.71 [84.37, 85.03] (12,366/14,626) | 84.55 [84.24, 84.85] (12,366/14,626) |
| 20-30 | 65.93 [65.64, 66.21] (18,971/28,776) | 84.06 [83.89, 84.23] (42,343/50,368) | 84.07 [83.90, 84.23] (42,343/50,368) |
| 30-40 | 65.27 [65.05, 65.49] (31,021/47,526) | 84.34 [84.18, 84.51] (43,684/51,776) | 84.37 [84.21, 84.53] (43,684/51,776) |
| 40-50 | 64.59 [64.29, 64.89] (16,710/25,870) | 84.13 [83.86, 84.41] (16,064/19,078) | 84.20 [83.93, 84.47] (16,064/19,078) |
| 50-60 | 64.93 [64.16, 65.69] (2,590/3,989) | 83.38 [82.49, 84.23] (1,734/2,074) | 83.61 [82.75, 84.43] (1,734/2,074) |
| 60-100 | 63.97 [60.83, 67.01] (174/272) | 80.75 [74.14, 86.15] (69/85) | 81.18 [75.96, 85.57] (69/85) |

Region of the probe |eta| (intervals 68%):

| bin | data | simulation (w) | simulation (unw) |
|---|---|---|---|
| probe |eta| < 0.9 | 79.30 [79.12, 79.48] (40,718/51,346) | 88.88 [88.74, 89.02] (56,846/63,886) | 88.98 [88.86, 89.10] (56,846/63,886) |
| probe |eta| 0.9-1.2 | 66.22 [65.82, 66.61] (9,791/14,786) | 81.83 [81.51, 82.15] (15,265/18,722) | 81.54 [81.25, 81.82] (15,265/18,722) |
| probe |eta| > 1.2 | 48.74 [48.50, 48.98] (21,505/44,124) | 79.62 [79.43, 79.81] (44,149/55,399) | 79.69 [79.52, 79.86] (44,149/55,399) |

### B4. Era (frozen-test data files)

Intervals 68%.

| file | opposite-charge window pairs | availability |
|---|---|---|
| T22F | 1,767 | 68.36 [67.22, 69.49] (1,208/1,767) |
| T23D | 1,183 | 68.05 [66.63, 69.43] (805/1,183) |
| T24I | 258 | 70.54 [67.43, 73.48] (182/258) |

### B5. The reference LLPNanoAOD of T22F, same probes

T22F probes 1,767: the reference's selected DSA muon within 0.2 (its stored columns) is the same row as ours for 1,767, differs for 0, event missing in the reference for 0.

## N1. Calibrated W-cms per data era

Intervals 68%.

| era | variant | agreement with the hit-based method | kept near a good PF muon (reference) |
|---|---|---|---|
| T22F | Ours | 99.69 [99.65, 99.72] (28,697/28,787) | 386 (345) |
| T22F | Wcms | 99.82 [99.79, 99.84] (28,735/28,787) | 349 (345) |
| T22F | Wcms_cal | 99.65 [99.61, 99.68] (28,685/28,787) | 397 (345) |
| T23D | Ours | 99.78 [99.75, 99.82] (20,361/20,405) | 308 (292) |
| T23D | Wcms | 99.85 [99.82, 99.88] (20,374/20,405) | 295 (292) |
| T23D | Wcms_cal | 99.75 [99.71, 99.78] (20,354/20,405) | 315 (292) |
| T24I | Ours | 99.82 [99.74, 99.88] (5,092/5,101) | 65 (62) |
| T24I | Wcms | 99.82 [99.74, 99.88] (5,092/5,101) | 63 (62) |
| T24I | Wcms_cal | 99.78 [99.70, 99.85] (5,090/5,101) | 67 (62) |

## N2. Window-size scan on the Z and J/psi control samples (J/psi with the nominal ownership)

Intervals 68%.

| family | k | Z data | Z simulation (w) | Z data / sim | Z 10-20 GeV data / sim | J/psi data | J/psi simulation (w) | J/psi data / sim |
|---|---|---|---|---|---|---|---|---|
| scaled | 0.33 | 98.92 | 99.45 | 0.9947 [0.9942, 0.9952] | 0.9832 [0.9791, 0.9871] | 0.09 (13/13809) | 0.23 (13/5892) | 0.41 [0.26, 0.65] |
| scaled | 0.5 | 99.38 | 99.60 | 0.9979 [0.9975, 0.9982] | 0.9939 [0.9908, 0.9970] | 0.09 (13/13809) | 0.23 (13/5892) | 0.41 [0.26, 0.66] |
| scaled | 0.67 | 99.50 | 99.62 | 0.9988 [0.9985, 0.9991] | 1.0010 [0.9980, 1.0037] | 0.10 (14/13809) | 0.24 (14/5892) | 0.42 [0.28, 0.65] |
| scaled | 0.83 | 99.54 | 99.64 | 0.9991 [0.9987, 0.9994] | 1.0028 [1.0001, 1.0055] | 0.10 (14/13809) | 0.26 (15/5892) | 0.39 [0.26, 0.62] |
| scaled | 1 | 99.55 | 99.64 | 0.9991 [0.9988, 0.9994] | 1.0035 [1.0008, 1.0062] | 0.10 (14/13809) | 0.27 (16/5892) | 0.38 [0.25, 0.58] |
| scaled | 1.33 | 99.57 | 99.64 | 0.9993 [0.9989, 0.9996] | 1.0045 [1.0018, 1.0071] | 0.12 (16/13809) | 0.30 (18/5892) | 0.38 [0.26, 0.59] |
| scaled | 1.67 | 99.57 | 99.64 | 0.9993 [0.9989, 0.9996] | 1.0047 [1.0020, 1.0073] | 0.13 (18/13809) | 0.34 (20/5892) | 0.39 [0.26, 0.58] |
| scaled | 2 | 99.58 | 99.65 | 0.9993 [0.9990, 0.9996] | 1.0050 [1.0023, 1.0076] | 0.16 (22/13809) | 0.46 (26/5892) | 0.34 [0.25, 0.49] |
| scaled | 3 | 99.59 | 99.65 | 0.9994 [0.9991, 0.9997] | 1.0059 [1.0033, 1.0084] | 0.34 (47/13809) | 0.89 (52/5892) | 0.38 [0.30, 0.49] |
| scaled | 5 | 99.59 | 99.65 | 0.9995 [0.9991, 0.9998] | 1.0061 [1.0036, 1.0086] | 0.63 (87/13809) | 1.60 (95/5892) | 0.39 [0.33, 0.47] |
| xonly | 0.33 | 99.16 | 99.48 | 0.9968 [0.9964, 0.9972] | 0.9897 [0.9861, 0.9934] | 0.10 (14/13809) | 0.23 (13/5892) | 0.44 [0.29, 0.72] |
| xonly | 0.5 | 99.44 | 99.60 | 0.9984 [0.9980, 0.9987] | 0.9982 [0.9953, 1.0013] | 0.10 (14/13809) | 0.24 (14/5892) | 0.42 [0.27, 0.66] |
| xonly | 0.67 | 99.53 | 99.63 | 0.9990 [0.9987, 0.9993] | 1.0026 [0.9997, 1.0053] | 0.12 (16/13809) | 0.28 (17/5892) | 0.41 [0.28, 0.63] |
| xonly | 0.83 | 99.56 | 99.64 | 0.9992 [0.9989, 0.9995] | 1.0041 [1.0013, 1.0067] | 0.12 (17/13809) | 0.30 (18/5892) | 0.41 [0.29, 0.63] |
| xonly | 1 | 99.57 | 99.64 | 0.9993 [0.9990, 0.9996] | 1.0047 [1.0021, 1.0075] | 0.14 (19/13809) | 0.31 (19/5892) | 0.45 [0.30, 0.68] |
| xonly | 1.33 | 99.58 | 99.64 | 0.9994 [0.9991, 0.9997] | 1.0057 [1.0032, 1.0084] | 0.17 (23/13809) | 0.34 (21/5892) | 0.49 [0.35, 0.72] |
| xonly | 1.67 | 99.59 | 99.65 | 0.9994 [0.9991, 0.9997] | 1.0062 [1.0037, 1.0087] | 0.20 (28/13809) | 0.42 (27/5892) | 0.48 [0.35, 0.67] |
| xonly | 2 | 99.59 | 99.65 | 0.9994 [0.9991, 0.9998] | 1.0061 [1.0037, 1.0088] | 0.26 (36/13809) | 0.58 (35/5892) | 0.45 [0.34, 0.59] |
| xonly | 3 | 99.60 | 99.65 | 0.9995 [0.9992, 0.9998] | 1.0063 [1.0036, 1.0088] | 0.44 (61/13809) | 1.07 (63/5892) | 0.41 [0.34, 0.51] |
| xonly | 5 | 99.60 | 99.65 | 0.9995 [0.9992, 0.9998] | 1.0063 [1.0037, 1.0087] | 0.76 (105/13809) | 1.81 (106/5892) | 0.42 [0.36, 0.50] |
| fixed | 0.33 | 98.62 | 99.38 | 0.9924 [0.9919, 0.9929] | 0.9618 [0.9571, 0.9665] | 0.09 (12/13809) | 0.23 (13/5892) | 0.38 [0.24, 0.62] |
| fixed | 0.5 | 99.25 | 99.57 | 0.9968 [0.9965, 0.9972] | 0.9847 [0.9810, 0.9882] | 0.09 (13/13809) | 0.23 (13/5892) | 0.41 [0.27, 0.67] |
| fixed | 0.67 | 99.42 | 99.61 | 0.9981 [0.9977, 0.9984] | 0.9939 [0.9906, 0.9972] | 0.09 (13/13809) | 0.23 (13/5892) | 0.41 [0.27, 0.68] |
| fixed | 0.83 | 99.49 | 99.63 | 0.9986 [0.9983, 0.9990] | 0.9990 [0.9960, 1.0019] | 0.10 (14/13809) | 0.23 (13/5892) | 0.44 [0.29, 0.70] |
| fixed | 1 | 99.53 | 99.64 | 0.9989 [0.9986, 0.9992] | 1.0012 [0.9983, 1.0039] | 0.10 (14/13809) | 0.23 (13/5892) | 0.44 [0.29, 0.69] |
| fixed | 1.33 | 99.56 | 99.64 | 0.9992 [0.9989, 0.9995] | 1.0041 [1.0014, 1.0068] | 0.11 (15/13809) | 0.26 (15/5892) | 0.42 [0.28, 0.67] |
| fixed | 1.67 | 99.57 | 99.64 | 0.9992 [0.9989, 0.9995] | 1.0044 [1.0018, 1.0070] | 0.12 (16/13809) | 0.26 (15/5892) | 0.45 [0.30, 0.69] |
| fixed | 2 | 99.57 | 99.65 | 0.9993 [0.9989, 0.9996] | 1.0047 [1.0022, 1.0075] | 0.12 (17/13809) | 0.30 (19/5892) | 0.41 [0.28, 0.62] |
| fixed | 3 | 99.58 | 99.65 | 0.9994 [0.9991, 0.9997] | 1.0055 [1.0030, 1.0082] | 0.22 (31/13809) | 0.52 (32/5892) | 0.43 [0.32, 0.59] |
| fixed | 5 | 99.59 | 99.65 | 0.9994 [0.9991, 0.9998] | 1.0059 [1.0034, 1.0085] | 0.44 (61/13809) | 1.09 (65/5892) | 0.41 [0.33, 0.51] |

Check: the scaled family at k = 1 equals our stored decisions on every Z probe and J/psi entry.

## N3. The no-match class of truth duplicates

A truth duplicate is in the no-match class when every good PF muon matched to its generated muon (its partners) is among the first five Muon rows and has no DT/CSC segment match. Left out: partners with and without a match (mixed), and a partner beyond the first five.

| sample | duplicates | no-match | all matched | mixed | beyond the first five | no-match removed by: hit-based reference, ours, scaled windows, stored matches D0, segment identity D1, D1 or position dR < 0.1 (D2pp), segment identity D1 on our candidates (D3) | surviving ours: all / no-match (share) |
|---|---|---|---|---|---|---|---|
| signal5 | 998 | 16 | 973 | 4 | 5 | 0, 0, 1, 1, 10, 1 of 16 | 84 / 16 (19.0%) |
| T1000 | 2,189 | 74 | 2,101 | 6 | 8 | 0, 0, 0, 1, 31, 0 of 74 | 127 / 74 (58.3%) |
| background | 62,786 | 406 | 62,354 | 14 | 12 | 0, 0, 0, 29, 128, 0 of 406 | 539 / 406 (75.3%) |

