| sample | config | jobs (cost source) | events | input TB | CPU s/ev | CPU-hours | output TB | days @500 | @1000 | @2000 | gate @500 | read MB/s @500 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2024 muon data | (a) standard NANO | d24_std | 3.550B | 203 | 0.0263 | 25,949 | 5.48 | 2.6 | 1.3 | 0.6 | PASS | 921 |
| 2024 muon data | (b) lean, unfiltered | d24_lean | 3.550B | 203 | 0.0306 | 30,205 | 8.06 | 2.9 | 1.5 | 0.7 | PASS | 798 |
| 2024 muon data | (c) lean + filter 4 paths | d24_trigC | 3.550B | 203 | 0.0066 | 6,460 | 0.67 | 0.8 | 0.4 | 0.2 | PASS | 3,105 |
| 2024 muon data | (d) lean + filter HLT_DoubleL2Mu* | d24_trigD | 3.550B | 203 | 0.0087 | 8,576 | 1.35 | 1.0 | 0.5 | 0.2 | PASS | 2,469 |
| 2024 muon data | floor (filter rejects all) | d24_trigN | 3.550B | 203 | 0.0047 | 4,658 | 0.18 | 0.6 | 0.3 | 0.1 | PASS | 3,977 |
| Run 3 muon data (2022-2024) | (b) lean, unfiltered | d24_lean, data22_lean_3k, data23_lean_3k | 5.176B | 286 | 0.0626 | 89,958 | 11.42 | 8.5 | 4.3 | 2.1 | PASS | 390 |
| Run 3 muon data (2022-2024) | (c) lean + filter 4 paths | d24_trigC, data22_trigC_3k, data23_trigC_3k | 5.176B | 286 | 0.0087 | 12,472 | 1.17 | 1.4 | 0.7 | 0.3 | PASS | 2,407 |
| Run 3 muon data (2022-2024) | (d) lean + filter HLT_DoubleL2Mu* | d24_trigD, data22_trigD_3k, data23_trigD_3k | 5.176B | 286 | 0.0135 | 19,415 | 2.08 | 2.0 | 1.0 | 0.5 | PASS | 1,644 |
| Run 3 muon data (2022-2024) | floor (filter rejects all) | d24_trigN | 5.176B | 286 | 0.0047 | 6,783 | 0.25 | 0.9 | 0.4 | 0.2 | PASS | 3,884 |
| 2024 background simulation | (a) standard NANO | tt24_std | 9.061B | 794 | 0.0518 | 130,406 | 30.23 | 12.7 | 6.4 | 3.2 | PASS | 722 |
| 2024 background simulation | (b) lean, unfiltered | tt24_lean | 9.061B | 794 | 0.0538 | 135,421 | 35.12 | 13.2 | 6.6 | 3.3 | PASS | 697 |
| 2024 background simulation | (b') lean, unfiltered, QCD-MuEnriched cost | qcd24_lean | 9.061B | 794 | 0.0457 | 114,995 | 23.08 | 11.3 | 5.7 | 2.8 | PASS | 812 |
| 2024 background simulation | (c) lean + filter 4 paths + weights path | tt24_trigC_w | 9.061B | 794 | 0.0136 | 34,232 | 4.13 | 3.9 | 1.9 | 1.0 | PASS | 2,369 |
| 2024 background simulation | (d) lean + filter HLT_DoubleL2Mu* + weights path | tt24_trigD_w | 9.061B | 794 | 0.0137 | 34,432 | 4.19 | 3.9 | 1.9 | 1.0 | PASS | 2,358 |
| 2024 background simulation | floor (filter rejects all) | tt24_trigN_w | 9.061B | 794 | 0.0081 | 20,404 | 0.59 | 2.6 | 1.3 | 0.7 | PASS | 3,526 |
| Run 3 background simulation (all eras) | (b) lean, unfiltered | tt23_lean_3k, tt24_lean | 15.485B | 1246 | 0.1234 | 530,693 | 61.74 | 50.0 | 25.0 | 12.5 | neither (14-61 d) | 289 |
| Run 3 background simulation (all eras) | (c) lean + filter 4 paths + weights path | tt23_trigC_w_3k, tt24_trigC_w | 15.485B | 1246 | 0.0196 | 84,143 | 7.70 | 8.9 | 4.4 | 2.2 | PASS | 1,622 |
| Run 3 background simulation (all eras) | (d) lean + filter HLT_DoubleL2Mu* + weights path | tt23_trigD_w_3k, tt24_trigD_w | 15.485B | 1246 | 0.0204 | 87,609 | 7.91 | 9.2 | 4.6 | 2.3 | PASS | 1,566 |
| Run 3 background simulation (all eras) | floor (filter rejects all) | tt24_trigN_w | 15.485B | 1246 | 0.0081 | 34,708 | 0.93 | 4.3 | 2.2 | 1.1 | PASS | 3,323 |

| combined (gate quantity) | configs (data ; simulation) | CPU-hours | output TB | input TB | days @500 | @1000 | @2000 | gate @500 | read-bound days @0.5 / 1 / 2 GB/s |
|---|---|---|---|---|---|---|---|---|---|
| 2024 data + 2024 background simulation | data (b) lean, unfiltered ; simulation (b) lean, unfiltered | 165,626 | 43.18 | 997 | 16.1 | 8.1 | 4.0 | neither (14-61 d) | 23.1 / 11.5 / 5.8 |
| 2024 data + 2024 background simulation | data (c) lean + filter 4 paths ; simulation (c) lean + filter 4 paths + weights path | 40,692 | 4.80 | 997 | 4.6 | 2.3 | 1.2 | PASS | 23.1 / 11.5 / 5.8 |
| 2024 data + 2024 background simulation | data (d) lean + filter HLT_DoubleL2Mu* ; simulation (d) lean + filter HLT_DoubleL2Mu* + weights path | 43,008 | 5.54 | 997 | 4.8 | 2.4 | 1.2 | PASS | 23.1 / 11.5 / 5.8 |
| 2024 data + 2024 background simulation | data (c) lean + filter 4 paths ; simulation (b) lean, unfiltered | 141,881 | 35.80 | 997 | 13.9 | 7.0 | 3.5 | PASS | 23.1 / 11.5 / 5.8 |
| Run 3 data + Run 3 background simulation | data (b) lean, unfiltered ; simulation (b) lean, unfiltered | 620,652 | 73.17 | 1533 | 58.5 | 29.3 | 14.6 | neither (14-61 d) | 35.5 / 17.7 / 8.9 |
| Run 3 data + Run 3 background simulation | data (c) lean + filter 4 paths ; simulation (c) lean + filter 4 paths + weights path | 96,615 | 8.87 | 1533 | 10.3 | 5.1 | 2.6 | PASS | 35.5 / 17.7 / 8.9 |
| Run 3 data + Run 3 background simulation | data (d) lean + filter HLT_DoubleL2Mu* ; simulation (d) lean + filter HLT_DoubleL2Mu* + weights path | 107,024 | 9.99 | 1533 | 11.2 | 5.6 | 2.8 | PASS | 35.5 / 17.7 / 8.9 |
| Run 3 data + Run 3 background simulation | data (c) lean + filter 4 paths ; simulation (b) lean, unfiltered | 543,166 | 62.91 | 1533 | 51.4 | 25.7 | 12.8 | neither (14-61 d) | 35.5 / 17.7 / 8.9 |
