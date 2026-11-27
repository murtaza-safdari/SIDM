# MiniAOD-based DSA muon table: round 2 (2026-11-24), definition G

Printouts behind every number: `work/tables/`, printouts of the development jobs, not kept in the repository
(`frozen_<s>.txt` from `frozen_tables.py`, `gvr_<s>.txt` from `../frozen_test/tools/g_vs_ref.py`, the comparison
script of the test, run unchanged on the same files, `compare_<s>.txt` from `compare.py`, `cost_s3.txt`,
`window_S1_s2a.txt`, `direction_<s>.txt`). Job outputs (`work/condor/out/`; S1: `work/s1f/`) are outputs of
development jobs, not kept in the repository.

Here "test" means the test of the fixed windows (definition G) on s2b and s3; the repository's `frozen_test/` is the
later test of the scaled windows, in which s2b and s3 are development samples. s3 is Muon0_2024D (Run2024D).

## Definition G (frozen in 2da1fcd0)

For every DSA track, from what MiniAOD keeps (track parameters and covariance, hit pattern, segment matches of the PF
muons):
- nDTSegments = DT stations with valid hits; nCSCSegments = sum over CSC stations of ceil(valid hits / 6);
- a segment match of one of the first five PF muons is shared when the DSA track, propagated from its reference point
  (stepping helix, along momentum) to that chamber, passes within |dx| < 3 cm and |dy| < 5 cm of it (DT: measured
  projections only), in a station where the DSA has valid hits of that subdetector; muonMatchN = number of chambers
  with a shared segment, sorted as in the central producer;
- outer direction: momentum direction of the propagated track at the outermost station layer with valid hits; for the
  PF muon the same, for the track the central producer uses (tracker layer if it has no muon hits).

Chosen on S1 and the first two lumi sections of s2a (development build): the CSC count equals ref_nCSCSegments for
100% of selected DSA muons of both; the window covers >= 99% of the DSA's own segments per station and pt bin (d.
below) and sits on the plateau of the decision scan (S1 + s2a lumis 838, 843: 9 + 5 disagreements, best grid point 8 +
5).

## Samples and jobs (cluster 86618165, lpcschedd6, and 86617439 for standard NANO)

| job | exit | events read = written | CPU s/event | peak RSS MB | lumis |
|---|---|---|---|---|---|
| s2a_aod_1 / _2 | 0 / 0 | 1983 / 1990 | 2.34 / 2.44 | 3035 / 3029 | 838, 843 / 844, 846 |
| s2a_mini | 0 | 3973 | 1.38 | 1981 | 838, 843, 844, 846 |
| s2b_aod_1 / _2 | 0 / 0 | 2111 / 2067 | 3.64 / 2.18 | 3059 / 3058 | 539, 555 / 589, 625 |
| s2b_mini | 0 | 4178 | 1.42 | 2172 | 539, 555, 589, 625 |
| s3_aod_1 / _2 (2 threads) | 0 / 0 | 5237 / 5239 | 1.69 / 2.00 | 3128 / 3071 | 616 / 617 (run 380624) |
| s3_mini | 0 | 10476 | 1.57 | 2341 | 616, 617 |
| s3_lean_0..4 | 0 | 10000 each | 0.049-0.062 | 2124-2262 | events 0-50k of the MiniAOD file |
| s3_lean_short, s3_std_long, s3_std_short | 0 | 2000, 10000, 2000 | 0.090, 0.048, 0.049 | 2204-2243 | |

No fatal exception in any job. CPU from `/usr/bin/time` (the job reports carry no timing); the AOD-route jobs run PAT
and the full EXO NANO. S1 (300 events) was run interactively. s2 = TTALPto2Mu (MALP 7 GeV), 2024 MiniAODv6 and its
AODSIM parent; s3 = Muon0 Run2024D, AOD 2024CDEReprocessing and its MINIv6NANOv15 child.

`compare.py` compared the MiniAOD-route and AOD-route jobs on S1, s2a, s2b and s3, and every comparison passes: class
S ex_ = ref_, ref_ = central table, every MiniAOD-fillable column (76 columns, auxiliary rows included) equal between
the MiniAOD and AOD jobs, all events found.

## a. Decision of "all": G (MiniAOD route) against ref_ (AOD route), selected DSA muons, no eta-phi veto

Selected: pt > 10 GeV, |eta| < 2.4, displacedID. Intervals: 68% Clopper-Pearson.

| sample | selected | kept both | ref kept, G removed | ref removed, G kept | removed both | agreement | G removes of ref-removed | N(ref) | N(G) |
|---|---|---|---|---|---|---|---|---|---|
| S1 (dev. sample) | 674 | 184 | 3 | 2 | 485 | 99.26% [98.76, 99.58] | 485/487 | 94 | 93 |
| s2a (tuning, 2 of 4 lumis) | 5459 | 2669 | 10 | 13 | 2767 | 99.58% [99.47, 99.67] | 2767/2780 | 615 | 614 |
| s2b (test of the fixed windows) | 3901 | 1702 | 3 | 9 | 2187 | 99.69% [99.58, 99.78] | 2187/2196 | 247 | 250 |
| s3 data (test of the fixed windows) | 7051 | 372 | 2 | 19 | 6658 | 99.70% [99.62, 99.77] | 6658/6677 = 99.72% | 96 | 107 |

N = selected DSA muons kept with a good PF muon within dR < 0.4 (as in `g_vs_ref.py`). With the 2018 eta-phi veto on
the PF muons (`veto_all_selected` of `g_vs_ref.py`): S1 197 / 2 / 2 / 473; s2a 2749 / 10 / 13 / 2687; s2b
1763 / 3 / 9 / 2126; s3 544 / 2 / 19 / 6486 (agreement 99.70%, G removes 6486/6505 of the muons the reference removes,
N 99 / 110).

Agreement per generated Lxy (MC):

| Lxy (cm) | s2a | s2b |
|---|---|---|
| 0-1 | 1211/1211 | 1686/1686 |
| 1-10 | 514/514 | 219/219 |
| 10-30 | 679/682 = 99.56% [99.13, 99.80] | 151/153 = 98.69% [96.99, 99.54] |
| 30-60 | 710/713 = 99.58% [99.17, 99.81] | 162/163 = 99.39% [97.99, 99.89] |
| 60-110 | 830/835 = 99.40% [99.00, 99.66] | 260/262 = 99.24% [98.24, 99.73] |
| 110-300 | 1176/1185 = 99.24% [98.90, 99.49] | 828/834 = 99.28% [98.85, 99.57] |
| >= 300 | 220/222 = 99.10% [97.92, 99.68] | 464/464 |
| no gen match | 96/97 | 119/120 |

"Reference removed, G kept" per selected DSA muon (s2a | s2b | s3):

| DSA pt (GeV) | s2a | s2b | s3 |
|---|---|---|---|
| 10-15 | 4/783 = 0.51% | 3/710 = 0.42% | 12/1056 = 1.14% [0.81, 1.56] |
| 15-20 | 1/565 = 0.18% | 3/568 = 0.53% | 4/847 = 0.47% [0.25, 0.84] |
| 20-30 | 1/952 = 0.11% | 1/770 = 0.13% | 0/1871 = 0.00% |
| 30-50 | 4/1196 = 0.33% | 2/854 = 0.23% | 2/2168 = 0.09% |
| >= 50 | 3/1963 = 0.15% | 0/999 = 0.00% | 1/1109 = 0.09% |
| abs(eta) < 0.9 | 5/3175 = 0.16% | 2/2282 = 0.09% | 12/3571 = 0.34% |
| 0.9-1.2 | 2/728 = 0.27% | 5/538 = 0.93% | 2/836 = 0.24% |
| > 1.2 | 6/1556 = 0.39% | 2/1081 = 0.19% | 5/2644 = 0.19% |

Selected DSA muons whose nearest good PF muon (dR < 0.4 at the vertex) is at Muon index >= 5, which neither algorithm
considers: S1 3 (3 events), s2a 20 (16 events), s2b 8 (6 events), s3 0 (24 of 10476 events have more than five PF
muons). Events with more than five PF muons: S1 6/300, s2a 61/3973, s2b 25/4178.

"Reference kept, G removed" in s3: 2 (pt 15-20 GeV, one barrel, one endcap). G's selected DSA muons in s3 come from
the MiniAOD route in the side-by-side configuration; the lean configuration gives identical G columns on the same
10476 events (`lean_vs_sbs.py`, 27024 DSA rows, 20 DSA and 5 PF columns, no difference).

Cause of each disagreement (`causes.txt`: decision recomputed with G's counts and the reference's outer directions,
and with the reference's counts and G's directions): nSegments never differs in a disagreement.

| sample | disagreements | gone with the reference's directions | reproduced by G's counts alone | by G's directions alone | only by both |
|---|---|---|---|---|---|
| S1 | 5 | 4 | 1 | 4 (all from the PF direction) | 0 |
| s2a | 23 | 14 | 9 | 14 (all PF) | 0 |
| s2b | 12 | 9 | 3 | 9 (all PF) | 0 |
| s3 | 21 | 14 | 7 | 9 (7 PF) | 6 |

In s3 one muon is in two classes (its decision flips with G's counts alone and with G's directions alone), so
7 + 9 + 6 = 22 for 21 disagreements.

## b. Truth scoring (MC)

Duplicate: a PF muon passing the PF object cuts is matched (dR < 0.3 and charge) to the same generated muon as the DSA
muon; distinct: the DSA muon is matched to a generated muon and no such PF muon exists.

| sample | duplicates | P(removed / dup.) ref | G | distinct | P(kept / dist.) ref | G |
|---|---|---|---|---|---|---|
| S1 | 503 | 95.2% [94.1, 96.2] | 95.4% [94.3, 96.4] | 167 | 96.4% | 96.4% |
| s2a | 2929 | 91.98% [91.44, 92.48] | 91.91% [91.37, 92.41] | 2433 | 98.36% [98.06, 98.61] | 98.36% |
| s2b | 2239 | 95.36% [94.87, 95.80] | 95.27% [94.77, 95.72] | 1542 | 98.44% [98.06, 98.76] | 98.64% [98.27, 98.93] |

Per Lxy bin in `frozen_s2a.txt`, `frozen_s2b.txt`: G and the reference differ by at most 3 muons in any bin. Both
remove only 34-62% of duplicates beyond Lxy 60 cm.

## c. Class S closure, G against ex_

Class S muons (the displaced PAT muon is standalone-only with stored hits), selected; ex_ = the central algorithm on
those hits, PF directions from G on both sides (`closure.txt`):

| sample | class S / selected | nSegments G = ex_ | shared count per (DSA, PF) pair equal | decision agreement |
|---|---|---|---|---|
| S1 | 150 / 674 | 100% | 99.25% of 533 | 150/150 |
| s2a | 1895 / 5459 | 100% | 98.89% of 4433 | 1891/1895 (3 ex_ kept, G removed) |
| s2b | 1226 / 3901 | 100% | 98.67% of 2559 | 1225/1226 |
| s3 data, 50000 events (lean) | 1213 / 34642 (3.5%) | 100% | 99.15% of 1301 | 1212/1213 |

DSA outer direction G against the stored extra: |deta| median 0.0007-0.0011, q99 0.016-0.037.

## d. Residuals behind the window

S1 + s2a (AOD route), selected DSA muons, rows with a successful propagation in stations where the DSA has hits.
|dx| (cm) quantiles 50 / 90 / 95 / 99% of the DSA's own segments (isRef):

| | st1 | st2 | st3 | st4 |
|---|---|---|---|---|
| DT | 0.009 / 0.05 / 0.08 / 0.22 | 0.03 / 0.15 / 0.21 / 0.39 | 0.08 / 0.47 / 0.76 / 1.56 | 0.13 / 0.94 / 1.48 / 3.77 |
| CSC | 0.005 / 0.08 / 0.17 / 0.58 | 0.04 / 0.28 / 0.48 / 1.29 | 0.07 / 0.53 / 0.90 / 2.51 | 0.08 / 0.71 / 1.29 / 3.53 |

|dy|: DT st1-3 99% at 0.49 / 0.68 / 2.48 cm (MB4 has no z projection); CSC 99% at 2.2-2.5 cm. Class S against class T
(99% |dx|): DT 1.69 / 1.81, CSC 1.23 / 2.11 cm; |dy| DT 1.09 / 1.83, CSC 2.21 / 2.34 cm: class S is slightly narrower
(higher pt), not different in kind. Per pt bin (in `window_S1_s2a.txt` and the round-2 S2 printout): the 99% |dx|
grows from 0.2-0.4 cm above 100 GeV to 3.1 (DT) and 4.3 cm (CSC) at 10-20 GeV, so the 3 cm window loses some own
segments at low pt in station 4 (`window_study.py` on S1 and s2a, simulation; not checked in data here).

## e. Branches of the AOD and MiniAOD jobs

Of the 923 Muon_*, DSAMuon_*, PV_*, HLT_*, GenPart_* branches in both jobs, those that differ: s2a 35, s2b 34, s3 37
(891 in both):
- the hit-based DSAMuon columns of the central table (nSegments, nDT/nCSCSegments, muonMatch*, muonDTMatch*,
  muonCSCMatch*, outerEta/Phi): expected, MiniAOD has no hits;
- Muon_outerEta/Phi: expected (5787 of s2a's PF muons);
- Muon_jetPtRatio, jetPtRel (1554 and 1990 in s2a), jetPtRelv2 (2), pnScore_* (4-9), promptMVA (1): the jet
  inputs of the AOD job's in-process PAT step (CMSSW_16_0_10) are not those of the central MiniAOD (made in
  CMSSW_15_0_X); not part of this study, recorded for the record.
Only in the AOD job: nDSAMuonVertex, nDSAMuonVertexRefittedTracks (the table needs generalTracks).

## f. Cost (data, s3 MiniAOD, one thread)

| configuration | marginal CPU s/event | marginal bytes/event | total CPU of a 2000-event job |
|---|---|---|---|
| standard NANO | 0.0475 | 1303 | 98 CPU s |
| lean (standard + DSA and PF muon tables) | 0.048 +- 0.008 (spread of five 10k jobs) | 1951 +- 14 | 179 CPU s |

On the same 10000 events: 486 CPU s (lean) against 478 (standard). The tables' CPU per event is below the
worker-to-worker spread (< 0.01 s/event); their start-up is about 80 CPU s (geometry and propagator set-up); they add
about 650 bytes per event, of which part are the central DSA columns at their MiniAOD defaults and diagnostic columns
the lean output still carries. The EXO flavour on MiniAOD costs 1.38-1.42 s/event (s2a_mini, s2b_mini).

## g. Disagreements

Ten chosen at random (seed 7) from s2a (3), s2b (2), s3 (5), printed in full (event, DSA muon, the first five PF
muons with shared counts and outer dR, every auxiliary row) in `disagreements_s2.txt`, `disagreements_s3.txt`. All ten
are "reference removes, G keeps". In eight, both algorithms share the same number of segments with a good PF muon of
pt 5-10 GeV (one at 13 GeV, one at 17 GeV), and the outer dR is 0.002-0.032 for the reference against 0.11-0.19 for G:
the propagated PF direction crosses dR = 0.1. In s3 two of the five also have fewer shared chambers in G (3 against 1,
3 against 2), in the endcap and barrel, DSA pt 13-14 GeV.

## Limits

- s3_aod_2 started late but finished; both data lumis (616, 617 of run 380624) are in.
- One TTALP mass point and one signal point; the test of the fixed windows on data is one lumi pair of one run.
- The PF outer direction is propagated from the vertex: its error grows as 1/pt (round-3 diagnostics).
