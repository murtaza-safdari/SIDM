# Chunks generated again from the gridpack

Written by `regen_check.py compare`. For each chunk: the gridpack's script run with the seed and the number of events that the header of the chunk's LHE file holds (kept in the MINIAODSIM), and the new events paired with the stored ones of the ntuple by the momentum fractions of the two incoming partons and the summed pT of the four leptons of the LHE record (equal if the fractions and the pT agree within 0.0001 in the logarithm, which allows for the reduced number of digits that the ntuple is assumed to keep). A stored event is the partner of one new event at most. *Largest distance*: of the fractions, and in the next column of the summed lepton pT, over the pairs of the chunk. *Pass the cuts*: the four leptons of the LHE record have pT > 4 GeV and |η| < 2.4, read from the ntuple for the stored events and from the new LHE file for the new ones.

| era | sample | chunk | seed | events stored | events of the new run | MadEvent runs of the request | new events with an equal stored event | of these with the same initial state | largest distance | of the summed lepton pT | at another position in the ntuple | cross section of the header equal | stored events that pass the cuts | new events that pass the cuts |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2024 | 2Mu2E_MBs-500_MDp-1p2_ctau-9p6 | 0 | 731254619 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.2e-05 | 434 | yes (7.886168025553735e-21 pb) | 380 | 380 |
| 2024 | 2Mu2E_MBs-500_MDp-1p2_ctau-9p6 | 1 | 851692516 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 455 | yes (7.84761e-21 pb) | 364 | 364 |
| 2024 | 2Mu2E_MBs-500_MDp-1p2_ctau-9p6 | 2 | 596611426 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.1e-05 | 439 | yes (7.8113e-21 pb) | 375 | 375 |
| 2024 | 2Mu2E_MBs-500_MDp-1p2_ctau-9p6 | 3 | 274810659 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.0e-05 | 446 | yes (7.70414e-21 pb) | 364 | 364 |
| 2024 | 2Mu2E_MBs-500_MDp-1p2_ctau-1p9 | 5 | 61270865 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 446 | yes (7.77945e-21 pb) | 365 | 365 |
| 2024 | 2Mu2E_MBs-500_MDp-1p2_ctau-1p9 | 77 | 488637043 | 1000 | 1000 | 1 | 1000 | 1000 | 3.0e-05 | 2.4e-05 | 885 | yes (7.79968933213526e-21 pb) | 726 | 726 |
| 2022 | 2Mu2E_MBs-500_MDp-1p2_ctau-1p9 | 12 | 548537244 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.0e-05 | 456 | yes (7.885170448223718e-21 pb) | 386 | 386 |
| 2023 | 4Mu_MBs-500_MDp-1p2_ctau-1p9 | 0 | 759893034 | 500 | 500 | 1 | 500 | 500 | 2.8e-05 | 2.0e-05 | 443 | yes (1.668448e-22 pb) | 392 | 392 |
| 2023BPix | 2Mu2E_MBs-1000_MDp-5p0_ctau-40p0 | 2 | 864746565 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.0e-05 | 462 | yes (3.752391e-23 pb) | 401 | 401 |
| 2022EE | 4Mu_MBs-200_MDp-0p25_ctau-0p01 | 1 | 110100714 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.2e-05 | 447 | yes (5.022574e-21 pb) | 399 | 399 |
| 2024 | 2Mu2E_MBs-1000_MDp-0p25_ctau-1p0 | 0 | 413009039 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 1.9e-05 | 435 | yes (1.7520700845600204e-21 pb) | 420 | 420 |
| 2024 | 2Mu2E_MBs-1000_MDp-1p2_ctau-4p8 | 0 | 771887460 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.1e-05 | 448 | yes (2.398079e-21 pb) | 431 | 431 |
| 2024 | 2Mu2E_MBs-1000_MDp-5p0_ctau-20p0 | 0 | 457965263 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 434 | yes (3.7280720000000003e-23 pb) | 425 | 425 |
| 2024 | 2Mu2E_MBs-200_MDp-0p25_ctau-5p0 | 0 | 659667035 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 1.8e-05 | 433 | yes (1.4046983250127436e-20 pb) | 313 | 313 |
| 2024 | 2Mu2E_MBs-200_MDp-1p2_ctau-24p0 | 0 | 522139975 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.2e-05 | 444 | yes (8.24129e-20 pb) | 278 | 278 |
| 2024 | 2Mu2E_MBs-200_MDp-5p0_ctau-100p0 | 0 | 678836885 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.1e-05 | 439 | yes (1.899434e-20 pb) | 250 | 250 |
| 2024 | 2Mu2E_MBs-500_MDp-0p25_ctau-2p0 | 0 | 679321517 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 1.8e-05 | 451 | yes (5.6483e-21 pb) | 384 | 384 |
| 2024 | 2Mu2E_MBs-500_MDp-5p0_ctau-40p0 | 0 | 248659471 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.3e-05 | 443 | yes (7.77191e-21 pb) | 346 | 346 |
| 2024 | 2Mu2E_MBs-800_MDp-0p25_ctau-1p2 | 0 | 714466155 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.1e-05 | 444 | yes (2.7114912333971e-21 pb) | 400 | 400 |
| 2024 | 2Mu2E_MBs-800_MDp-1p2_ctau-6p0 | 0 | 488406182 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 449 | yes (3.7134810000000006e-21 pb) | 413 | 413 |
| 2024 | 2Mu2E_MBs-800_MDp-5p0_ctau-25p0 | 0 | 615321425 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.1e-05 | 437 | yes (3.697868e-21 pb) | 406 | 406 |
| 2024 | 2Mu2E_MBs-1000_MDp-0p25_ctau-1p0 | 1 | 88062967 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 451 | yes (1.745328e-21 pb) | 426 | 426 |
| 2024 | 2Mu2E_MBs-1000_MDp-0p25_ctau-1p0 | 2 | 499422636 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 1.7e-05 | 442 | yes (1.740953e-21 pb) | 423 | 423 |
| 2024 | 2Mu2E_MBs-1000_MDp-0p25_ctau-1p0 | 3 | 108668358 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.0e-05 | 440 | yes (1.7510827543566695e-21 pb) | 444 | 444 |
| 2024 | 2Mu2E_MBs-1000_MDp-1p2_ctau-4p8 | 1 | 82413643 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.2e-05 | 438 | yes (2.393302e-21 pb) | 414 | 414 |
| 2024 | 2Mu2E_MBs-1000_MDp-1p2_ctau-4p8 | 2 | 91372867 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 458 | yes (2.36509e-21 pb) | 424 | 424 |
| 2024 | 2Mu2E_MBs-1000_MDp-1p2_ctau-4p8 | 3 | 675992355 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 434 | yes (2.372447e-21 pb) | 414 | 414 |
| 2024 | 2Mu2E_MBs-1000_MDp-5p0_ctau-20p0 | 1 | 245625355 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 1.9e-05 | 443 | yes (3.702289e-23 pb) | 401 | 401 |
| 2024 | 2Mu2E_MBs-1000_MDp-5p0_ctau-20p0 | 2 | 460340970 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 1.8e-05 | 450 | yes (3.688473e-23 pb) | 414 | 414 |
| 2024 | 2Mu2E_MBs-1000_MDp-5p0_ctau-20p0 | 3 | 535193304 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.2e-05 | 446 | yes (3.739253593765461e-23 pb) | 415 | 415 |
| 2024 | 2Mu2E_MBs-200_MDp-0p25_ctau-5p0 | 1 | 11731661 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 1.9e-05 | 440 | yes (1.3760210000000002e-20 pb) | 315 | 315 |
| 2024 | 2Mu2E_MBs-200_MDp-0p25_ctau-5p0 | 2 | 111138560 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 1.9e-05 | 451 | yes (1.3950720000000002e-20 pb) | 328 | 328 |
| 2024 | 2Mu2E_MBs-200_MDp-0p25_ctau-5p0 | 3 | 127001183 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 1.9e-05 | 432 | yes (1.380511e-20 pb) | 297 | 297 |
| 2024 | 2Mu2E_MBs-200_MDp-1p2_ctau-24p0 | 1 | 205016736 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.1e-05 | 441 | yes (8.246419999999999e-20 pb) | 271 | 271 |
| 2024 | 2Mu2E_MBs-200_MDp-1p2_ctau-24p0 | 2 | 690639128 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 1.9e-05 | 446 | yes (8.29245e-20 pb) | 263 | 263 |
| 2024 | 2Mu2E_MBs-200_MDp-1p2_ctau-24p0 | 3 | 846161036 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.2e-05 | 447 | yes (8.33248e-20 pb) | 273 | 273 |
| 2024 | 2Mu2E_MBs-200_MDp-5p0_ctau-100p0 | 1 | 738741707 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.1e-05 | 444 | yes (1.90804e-20 pb) | 270 | 271 |
| 2024 | 2Mu2E_MBs-200_MDp-5p0_ctau-100p0 | 2 | 497083644 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.3e-05 | 441 | yes (1.90227e-20 pb) | 266 | 266 |
| 2024 | 2Mu2E_MBs-200_MDp-5p0_ctau-100p0 | 3 | 98550577 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.4e-05 | 422 | yes (1.896932e-20 pb) | 253 | 253 |
| 2024 | 2Mu2E_MBs-500_MDp-0p25_ctau-2p0 | 1 | 423662797 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 1.8e-05 | 449 | yes (5.664673e-21 pb) | 386 | 386 |
| 2024 | 2Mu2E_MBs-500_MDp-0p25_ctau-2p0 | 2 | 632665159 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 1.9e-05 | 440 | yes (5.673607e-21 pb) | 381 | 381 |
| 2024 | 2Mu2E_MBs-500_MDp-0p25_ctau-2p0 | 3 | 690156397 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.2e-05 | 454 | yes (5.6904729999999996e-21 pb) | 390 | 390 |
| 2024 | 2Mu2E_MBs-500_MDp-5p0_ctau-40p0 | 1 | 601985695 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 439 | yes (7.69969e-21 pb) | 342 | 342 |
| 2024 | 2Mu2E_MBs-500_MDp-5p0_ctau-40p0 | 2 | 466141308 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.1e-05 | 448 | yes (7.736020000000001e-21 pb) | 366 | 366 |
| 2024 | 2Mu2E_MBs-500_MDp-5p0_ctau-40p0 | 3 | 229511248 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.3e-05 | 443 | yes (7.8435e-21 pb) | 366 | 366 |
| 2024 | 2Mu2E_MBs-800_MDp-0p25_ctau-1p2 | 1 | 840037327 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 436 | yes (2.675735e-21 pb) | 418 | 418 |
| 2024 | 2Mu2E_MBs-800_MDp-0p25_ctau-1p2 | 2 | 697213835 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 1.9e-05 | 450 | yes (2.662154e-21 pb) | 401 | 401 |
| 2024 | 2Mu2E_MBs-800_MDp-0p25_ctau-1p2 | 3 | 683693080 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 1.9e-05 | 427 | yes (2.670427e-21 pb) | 418 | 418 |
| 2024 | 2Mu2E_MBs-800_MDp-1p2_ctau-6p0 | 1 | 719903121 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.1e-05 | 455 | yes (3.728161e-21 pb) | 394 | 394 |
| 2024 | 2Mu2E_MBs-800_MDp-1p2_ctau-6p0 | 2 | 139159233 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.2e-05 | 449 | yes (3.704370011475968e-21 pb) | 408 | 408 |
| 2024 | 2Mu2E_MBs-800_MDp-1p2_ctau-6p0 | 3 | 192563780 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.3e-05 | 449 | yes (3.68907e-21 pb) | 417 | 417 |
| 2024 | 2Mu2E_MBs-800_MDp-5p0_ctau-25p0 | 1 | 110326531 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 441 | yes (3.715883646045103e-21 pb) | 393 | 393 |
| 2024 | 2Mu2E_MBs-800_MDp-5p0_ctau-25p0 | 2 | 312780709 | 500 | 500 | 1 | 500 | 500 | 2.9e-05 | 2.4e-05 | 435 | yes (3.719679000000001e-21 pb) | 392 | 392 |
| 2024 | 2Mu2E_MBs-800_MDp-5p0_ctau-25p0 | 3 | 351399145 | 500 | 500 | 1 | 500 | 500 | 3.0e-05 | 2.0e-05 | 442 | yes (3.681893e-21 pb) | 389 | 389 |

All 54 chunks are reproduced event by event.
The ntuple holds the events in another order than the LHE file; the job running on four threads is assumed to cause this.

## Totals per era, channel and nominal decay length

| era | channel | decay length [cm] | chunks | events | stored events that pass the cuts | new events that pass the cuts | new events with the cut result of their stored partner | seeds: distinct values, smallest and largest | seeds against a uniform draw: p |
|---|---|---|---|---|---|---|---|---|---|
| 2022 | 2Mu2E | 40 | 1 | 500 | 386 (77.20%) | 386 (77.20%) | 500 | 1, 548,537,244 to 548,537,244 | - |
| 2022EE | 4Mu | 0.4 | 1 | 500 | 399 (79.80%) | 399 (79.80%) | 500 | 1, 110,100,714 to 110,100,714 | - |
| 2023 | 4Mu | 40 | 1 | 500 | 392 (78.40%) | 392 (78.40%) | 500 | 1, 759,893,034 to 759,893,034 | - |
| 2023BPix | 2Mu2E | 400 | 1 | 500 | 401 (80.20%) | 401 (80.20%) | 500 | 1, 864,746,565 to 864,746,565 | - |
| 2024 | 2Mu2E | 40 | 2 | 1,500 | 1,091 (72.73%) | 1,091 (72.73%) | 1,500 | 2, 61,270,865 to 488,637,043 | - |
| 2024 | 2Mu2E | 200 | 48 | 24,000 | 17,721 (73.84%) | 17,722 (73.84%) | 23,999 | 48, 11,731,661 to 851,692,516 | 0.73 |

According to RandomNumberServiceHelper.populate of CMSSW, a job draws the seed of a chunk uniformly from 1 to 900,000,000. Last column: Kolmogorov-Smirnov test of the seeds of a group of 20 or more chunks against that.

The cut result of a new event and of its stored partner differs in 1 of the pairs. Such a pair counts as reproduced if every lepton cut whose result would have to change lies within 3.1e-05 of the cut in relative terms, taken as the precision of the values stored in the ntuple; the stored record holds the cut result of an event, not the values of its leptons.
In 2024 2Mu2E_MBs-200_MDp-5p0_ctau-100p0 chunk 1, event 41 of the new LHE file passes the cuts and its partner, event 45 of the ntuple (both counted from 0), does not: the positron of the new event has pT = 4.000003129 GeV, 7.8e-07 above the cut at 4 GeV in relative terms.

Same seed, another request: with the seed of 2024 2Mu2E_MBs-500_MDp-1p2_ctau-9p6 chunk 0 (731254619) and 1,000 instead of 500 events, the new run holds an equal event (momentum fractions and summed lepton pT within the tolerance) for 1 of the 500 stored events. 3 stored events have a new event within the tolerance in the momentum fractions alone; 6.0 such pairs are expected by chance from the density of the new run's own events in (x1, x2). For the fractions and the summed lepton pT together, the same estimate gives 0.0 against the 1 observed: no pair of the new run's own events lies within the tolerance in all three quantities, and a single one would give 1.0, so this estimate does not exclude chance. If the summed lepton pT is independent of the fractions, 0.004 such pairs are expected, the 6.0 times the share of the new run's own pairs within the tolerance in the summed pT (7.2e-04). Initial state of the equal event: s sbar (1.4% of the stored events). The events of a run depend on the size of the request, not only on the seed.
