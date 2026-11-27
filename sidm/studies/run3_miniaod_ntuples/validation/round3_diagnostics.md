# Diagnostic build for a successor of G (round 3, 2026-11-24)

Build: commits 5ee2fdda and fb462f95 (switch `writeDiagnosticsV2`, default False). Frozen columns unchanged: with the
switch on, the S1 MiniAOD side-by-side job has all 2480 branches it shares with the frozen job (`work/s1f`, an output of a development job, not kept in the repository) identical,
auxiliary rows included (`regression.py`), and `compare.py` still gives 669 / 674; on s3 the diagnostic lean job and
the frozen side-by-side job have identical G columns on all 10476 events (`lean_vs_sbs.py`).

Runs (MiniAOD route, lean configuration, `writeAux = True`; outputs of development jobs, not kept in the repository): S1 `work/s1diag/s1_diag.root` (interactive);
s2a, s2b, s3 `work/condor/out/s{2a,2b,3}_diag.root` (clusters 5085041 lpcschedd4, 31214246 lpcschedd5, 86618901
lpcschedd6; 1 core, 3.2 GB; 0.08-0.19 CPU s/event). Reference directions: the frozen pass's AOD-route files, joined on
run, lumi, event (`direction_study.py`; every event has the same PF muons in both routes).

## Checks of the inputs

- Arbitration masks: `PATMuonSlimmer` rounds only the error fields of chamber and segment matches (xErr, yErr,
  dXdZErr, dYdZErr, edges) and never touches `mask`. seg1/seg2 use the station arbitration of
  `numberOfMatchedStations()` (BestInStationByDR and BelongsToTrackByDR).
- A DT segment without z projection (all of MB4) carries no measured local y: on S1 its y is 83 cm (median) from the
  track. seg1/seg2 positions take an unmeasured coordinate from the track propagated to that chamber
  (`seg*_posFrom`); without that the chord in the barrel had a median error of 0.38.
- CSC segment dY/dZ (wire groups) is coarse: segB in CSC has |deta| median 0.10 against the reference (|dphi| 0.006),
  which is why segB is poor in the endcap; segA takes that slope from the propagation (|deta| median 0.004).
- DSA columns: the DT station mask and ceil(cscHitsSt/6) reproduce G_nDTSegments and G_nCSCSegments for 100% of
  selected DSA muons (S1, s2a, s2b). `outerStatus` = 1 for no selected DSA muon, so `G2try_outer*` equals
  `G_outer*` for every selected DSA muon in these samples (not for every DSA muon). `nPropFailHitSt` is > 0 for about half of the DSA muons (S1 343 of 674):
  it counts every failed chamber in a (subdetector, station) where the DSA has hits, including chambers of PF muons on
  the other side of the detector; the propagation to the DSA's own segments never failed (isRef rows, S1 + s2a: 0 of
  17491).

## PF muon outer direction: candidates against the central outerEta/outerPhi

Good PF muons (looseId, pt > 5, |eta| < 2.4, DT+CSC hits > 3) with a reference direction. Cells: median / q90 of
dR(candidate, reference) / fraction with dR > 0.1 (where the candidate exists) / fraction where it does not exist.
segA+chord: segA's phi with the polar angle of the chord seg2 -> seg1.

**S1** (705 good PF muons with a reference direction; dirStatus among them: no arbitrated segment 2.84%, one station only 0.99%, seg1 propagation failed 0.14%, no standalone track 0.00%, standalone direction failed 0.14%)

| slice | N | gOuter | prop1 | sa | segA | segB | segA+chord |
|---|---|---|---|---|---|---|---|
| pt 5-10 | 76 | 0.0596 / 0.1151 / 18.4% / 0.0% | 0.0568 / 0.1253 / 19.7% / 6.6% | 0.0569 / 0.1131 / 14.5% / 0.0% | 0.0291 / 0.1031 / 11.3% / 6.6% | 0.1141 / 0.2885 / 53.1% / 35.5% | 0.0352 / 0.1702 / 17.4% / 9.2% |
| pt 10-20 | 121 | 0.0246 / 0.0529 / 2.5% / 0.0% | 0.0224 / 0.0522 / 2.6% / 4.1% | 0.0213 / 0.0532 / 3.3% / 0.0% | 0.0163 / 0.0505 / 6.9% / 4.1% | 0.0711 / 0.2028 / 43.3% / 50.4% | 0.0269 / 0.1018 / 10.3% / 4.1% |
| pt 20-50 | 230 | 0.0098 / 0.0305 / 2.6% / 0.0% | 0.0098 / 0.0295 / 2.7% / 2.6% | 0.0076 / 0.0181 / 0.9% / 0.0% | 0.0103 / 0.0809 / 8.5% / 2.6% | 0.0954 / 0.3765 / 48.0% / 46.5% | 0.0175 / 0.1155 / 12.2% / 3.5% |
| pt 50-inf | 278 | 0.0038 / 0.0116 / 0.4% / 0.4% | 0.0038 / 0.0110 / 0.0% / 1.8% | 0.0032 / 0.0104 / 0.4% / 0.4% | 0.0060 / 0.0277 / 2.9% / 1.4% | 0.0841 / 0.2742 / 42.8% / 47.8% | 0.0118 / 0.0465 / 5.9% / 2.5% |
| barrel 0-0.9 | 374 | 0.0079 / 0.0506 / 4.3% / 0.3% | 0.0079 / 0.0499 / 4.7% / 2.9% | 0.0060 / 0.0446 / 2.4% / 0.3% | 0.0069 / 0.0434 / 6.3% / 2.7% | 0.0191 / 0.1858 / 19.6% / 85.0% | 0.0158 / 0.1158 / 12.0% / 4.0% |
| overlap 0.9-1.2 | 106 | 0.0094 / 0.0696 / 4.7% / 0.0% | 0.0083 / 0.0564 / 3.0% / 6.6% | 0.0063 / 0.0481 / 3.8% / 0.0% | 0.0110 / 0.0726 / 8.1% / 6.6% | 0.0738 / 0.2831 / 41.4% / 6.6% | 0.0120 / 0.1046 / 11.1% / 6.6% |
| endcap 1.2-2.4 | 225 | 0.0097 / 0.0491 / 1.3% / 0.0% | 0.0096 / 0.0455 / 1.4% / 1.3% | 0.0085 / 0.0475 / 2.2% / 0.0% | 0.0159 / 0.0638 / 5.4% / 1.3% | 0.1132 / 0.3523 / 54.5% / 1.3% | 0.0174 / 0.0702 / 5.9% / 2.2% |
| all | 705 | 0.0087 / 0.0525 / 3.4% / 0.1% | 0.0086 / 0.0502 / 3.4% / 3.0% | 0.0072 / 0.0473 / 2.6% / 0.1% | 0.0103 / 0.0561 / 6.3% / 2.8% | 0.0906 / 0.3289 / 45.9% / 46.5% | 0.0161 / 0.0987 / 9.9% / 3.8% |

**s2a** (4592 good PF muons with a reference direction; dirStatus among them: no arbitrated segment 7.21%, one station only 2.29%, seg1 propagation failed 0.04%, no standalone track 0.00%, standalone direction failed 0.07%)

| slice | N | gOuter | prop1 | sa | segA | segB | segA+chord |
|---|---|---|---|---|---|---|---|
| pt 5-10 | 883 | 0.0615 / 0.1709 / 24.5% / 0.0% | 0.0563 / 0.1525 / 21.1% / 10.3% | 0.0554 / 0.1308 / 18.4% / 0.2% | 0.0353 / 0.1270 / 15.3% / 10.3% | 0.1002 / 0.3186 / 50.1% / 42.4% | 0.0352 / 0.2001 / 24.3% / 13.0% |
| pt 10-20 | 1092 | 0.0237 / 0.0689 / 5.1% / 0.0% | 0.0215 / 0.0505 / 1.9% / 8.7% | 0.0217 / 0.0531 / 3.8% / 0.0% | 0.0166 / 0.0719 / 6.8% / 8.7% | 0.0812 / 0.3160 / 43.0% / 45.9% | 0.0199 / 0.1154 / 12.0% / 11.1% |
| pt 20-50 | 1439 | 0.0096 / 0.0271 / 1.5% / 0.0% | 0.0094 / 0.0223 / 0.7% / 5.3% | 0.0081 / 0.0229 / 1.6% / 0.0% | 0.0099 / 0.0635 / 7.3% / 5.2% | 0.0921 / 0.3421 / 47.4% / 45.4% | 0.0160 / 0.0757 / 8.4% / 7.4% |
| pt 50-inf | 1178 | 0.0034 / 0.0138 / 1.4% / 0.0% | 0.0032 / 0.0102 / 1.0% / 6.0% | 0.0035 / 0.0166 / 1.6% / 0.1% | 0.0053 / 0.0507 / 6.7% / 6.0% | 0.0900 / 0.3325 / 46.5% / 52.4% | 0.0097 / 0.0661 / 7.7% / 7.9% |
| barrel 0-0.9 | 2395 | 0.0117 / 0.0806 / 7.0% / 0.0% | 0.0105 / 0.0630 / 5.1% / 6.5% | 0.0100 / 0.0651 / 4.8% / 0.0% | 0.0079 / 0.0574 / 5.9% / 6.5% | 0.0172 / 0.1651 / 14.1% / 81.9% | 0.0172 / 0.1267 / 13.1% / 8.5% |
| overlap 0.9-1.2 | 671 | 0.0158 / 0.1023 / 10.4% / 0.0% | 0.0132 / 0.0834 / 6.5% / 13.4% | 0.0143 / 0.0908 / 8.4% / 0.3% | 0.0165 / 0.1219 / 12.4% / 13.3% | 0.0713 / 0.2796 / 36.6% / 14.2% | 0.0127 / 0.0987 / 9.9% / 17.1% |
| endcap 1.2-2.4 | 1526 | 0.0134 / 0.0685 / 4.7% / 0.0% | 0.0124 / 0.0634 / 3.8% / 5.8% | 0.0144 / 0.0671 / 4.9% / 0.0% | 0.0190 / 0.1119 / 10.9% / 5.8% | 0.1278 / 0.3770 / 60.5% / 5.8% | 0.0173 / 0.1130 / 11.2% / 7.7% |
| all | 4592 | 0.0129 / 0.0782 / 6.7% / 0.0% | 0.0116 / 0.0662 / 4.9% / 7.3% | 0.0120 / 0.0697 / 5.3% / 0.1% | 0.0126 / 0.0827 / 8.5% / 7.2% | 0.0920 / 0.3289 / 46.7% / 46.7% | 0.0166 / 0.1215 / 12.0% / 9.5% |

**s2b** (3594 good PF muons with a reference direction; dirStatus among them: no arbitrated segment 5.90%, one station only 1.92%, seg1 propagation failed 0.03%, no standalone track 0.00%, standalone direction failed 0.08%)

| slice | N | gOuter | prop1 | sa | segA | segB | segA+chord |
|---|---|---|---|---|---|---|---|
| pt 5-10 | 855 | 0.0582 / 0.1723 / 25.5% / 0.1% | 0.0525 / 0.1336 / 19.1% / 10.2% | 0.0537 / 0.1397 / 21.4% / 0.1% | 0.0340 / 0.1324 / 14.2% / 10.2% | 0.1033 / 0.3391 / 51.4% / 42.9% | 0.0293 / 0.1864 / 23.5% / 12.5% |
| pt 10-20 | 902 | 0.0218 / 0.0527 / 4.9% / 0.0% | 0.0211 / 0.0487 / 2.4% / 6.0% | 0.0197 / 0.0537 / 4.2% / 0.0% | 0.0164 / 0.0731 / 7.7% / 6.0% | 0.0836 / 0.3486 / 43.8% / 46.9% | 0.0228 / 0.1091 / 11.0% / 8.2% |
| pt 20-50 | 1137 | 0.0088 / 0.0229 / 2.4% / 0.1% | 0.0086 / 0.0193 / 0.7% / 4.3% | 0.0073 / 0.0218 / 2.3% / 0.2% | 0.0090 / 0.0464 / 5.6% / 4.3% | 0.0893 / 0.3193 / 46.4% / 43.9% | 0.0137 / 0.0545 / 4.6% / 6.1% |
| pt 50-inf | 700 | 0.0033 / 0.0080 / 0.9% / 0.0% | 0.0032 / 0.0077 / 0.0% / 3.3% | 0.0032 / 0.0124 / 1.0% / 0.0% | 0.0055 / 0.0402 / 6.1% / 3.3% | 0.0781 / 0.3126 / 42.7% / 43.4% | 0.0091 / 0.0491 / 5.7% / 4.6% |
| barrel 0-0.9 | 1845 | 0.0130 / 0.0889 / 8.4% / 0.1% | 0.0118 / 0.0697 / 5.3% / 5.3% | 0.0112 / 0.0723 / 6.1% / 0.1% | 0.0084 / 0.0555 / 5.8% / 5.3% | 0.0148 / 0.1902 / 16.3% / 79.7% | 0.0175 / 0.1180 / 12.1% / 7.0% |
| overlap 0.9-1.2 | 537 | 0.0157 / 0.1273 / 12.3% / 0.2% | 0.0126 / 0.0895 / 8.7% / 10.1% | 0.0147 / 0.1199 / 12.5% / 0.0% | 0.0151 / 0.1447 / 13.7% / 10.1% | 0.0705 / 0.2611 / 36.3% / 11.2% | 0.0122 / 0.1029 / 10.6% / 14.2% |
| endcap 1.2-2.4 | 1212 | 0.0144 / 0.0721 / 6.2% / 0.0% | 0.0137 / 0.0596 / 3.6% / 5.1% | 0.0148 / 0.0723 / 6.2% / 0.1% | 0.0196 / 0.0974 / 9.4% / 5.1% | 0.1297 / 0.3923 / 60.2% / 5.1% | 0.0167 / 0.0879 / 8.5% / 6.4% |
| all | 3594 | 0.0138 / 0.0869 / 8.2% / 0.1% | 0.0125 / 0.0688 / 5.2% / 5.9% | 0.0129 / 0.0771 / 7.1% / 0.1% | 0.0129 / 0.0819 / 8.2% / 5.9% | 0.0895 / 0.3273 / 46.3% / 44.3% | 0.0162 / 0.1071 / 10.7% / 7.8% |

**s3** (11193 good PF muons with a reference direction; dirStatus among them: no arbitrated segment 2.01%, one station only 0.99%, seg1 propagation failed 0.04%, no standalone track 0.00%, standalone direction failed 0.09%)

| slice | N | gOuter | prop1 | sa | segA | segB | segA+chord |
|---|---|---|---|---|---|---|---|
| pt 5-10 | 2313 | 0.0679 / 0.1795 / 30.3% / 0.2% | 0.0652 / 0.1719 / 28.3% / 4.4% | 0.0674 / 0.1714 / 30.0% / 0.3% | 0.0340 / 0.1300 / 13.8% / 4.4% | 0.1045 / 0.3506 / 51.9% / 42.6% | 0.0346 / 0.2038 / 26.6% / 5.9% |
| pt 10-20 | 1963 | 0.0233 / 0.0551 / 2.5% / 0.0% | 0.0230 / 0.0519 / 1.6% / 3.8% | 0.0229 / 0.0580 / 3.0% / 0.1% | 0.0172 / 0.0699 / 7.1% / 3.8% | 0.1013 / 0.3641 / 51.1% / 44.0% | 0.0218 / 0.1039 / 10.9% / 5.5% |
| pt 20-50 | 5886 | 0.0083 / 0.0175 / 0.2% / 0.0% | 0.0083 / 0.0173 / 0.1% / 0.7% | 0.0072 / 0.0186 / 1.0% / 0.0% | 0.0096 / 0.0498 / 6.0% / 0.8% | 0.0996 / 0.3309 / 49.9% / 39.2% | 0.0156 / 0.0591 / 5.7% / 1.4% |
| pt 50-inf | 1031 | 0.0042 / 0.0085 / 0.3% / 0.1% | 0.0042 / 0.0083 / 0.1% / 1.0% | 0.0043 / 0.0111 / 1.0% / 0.1% | 0.0072 / 0.0495 / 5.5% / 0.9% | 0.1000 / 0.3163 / 50.1% / 39.6% | 0.0126 / 0.0550 / 5.4% / 1.2% |
| barrel 0-0.9 | 5383 | 0.0119 / 0.0985 / 9.7% / 0.1% | 0.0116 / 0.0908 / 8.7% / 2.4% | 0.0107 / 0.0935 / 9.2% / 0.1% | 0.0079 / 0.0520 / 5.2% / 2.4% | 0.0125 / 0.1303 / 12.1% / 82.5% | 0.0183 / 0.1148 / 11.9% / 3.2% |
| overlap 0.9-1.2 | 1508 | 0.0130 / 0.0696 / 5.2% / 0.1% | 0.0126 / 0.0627 / 4.6% / 2.6% | 0.0137 / 0.0830 / 7.6% / 0.3% | 0.0163 / 0.0985 / 9.9% / 2.5% | 0.0831 / 0.2877 / 41.7% / 4.0% | 0.0140 / 0.0966 / 9.8% / 4.7% |
| endcap 1.2-2.4 | 4302 | 0.0107 / 0.0569 / 3.7% / 0.0% | 0.0108 / 0.0552 / 3.2% / 1.5% | 0.0107 / 0.0642 / 4.9% / 0.0% | 0.0200 / 0.1004 / 10.1% / 1.5% | 0.1305 / 0.3818 / 62.1% / 1.5% | 0.0197 / 0.0968 / 9.7% / 2.2% |
| all | 11193 | 0.0115 / 0.0767 / 6.8% / 0.1% | 0.0114 / 0.0716 / 6.0% / 2.0% | 0.0111 / 0.0815 / 7.3% / 0.1% | 0.0129 / 0.0775 / 7.7% / 2.0% | 0.1011 / 0.3407 / 50.5% / 40.8% | 0.0183 / 0.1066 / 10.8% / 3.0% |

## Reading

- Below 10 GeV the segment-based direction halves the tail: dR > 0.1 for 11-15% of the PF muons with segA against
  18-30% with gOuter (s3 data: 13.8% against 30.3%), median 0.029-0.035 against 0.058-0.068. Above 20 GeV gOuter,
  prop1 and sa are better (q90 0.008-0.03) than segA (q90 0.03-0.08): the segment's own angular resolution dominates
  there.
- segA does not exist for 2.0-7.2% of the good PF muons per sample (0.8-13.3% per slice; no station-arbitrated
  segment match: dirStatus bit 1); gOuter does not exist for 0.0-0.1% per sample (0.0-0.4% per slice, 0.4% in the
  S1 pt > 50 slice).
- prop1 (propagation to the seg1 chamber) differs little from gOuter: the station surface used is not what matters.
- sa is close to gOuter: the standalone track propagated from its own reference point scatters the same way.
- segB is unusable in the endcap (CSC dY/dZ) and missing for 80% of barrel muons (MB4 without z); the chord brings back
  a polar angle but its tail (dR > 0.1 for 5-12% above 10 GeV) is wider than segA's own.
