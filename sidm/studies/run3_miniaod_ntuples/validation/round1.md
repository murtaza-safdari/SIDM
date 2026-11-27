# MiniAOD-based DSA muon table: round 1 (2026-11-24)

Question: can the inputs of the cross-cleaning cut "all" (`sidm/definitions/cuts.py`), which the central
`DSAMuonTableProducer` and `MuonExtendedTableProducer` take from TrackExtras that MiniAOD does not keep, be made from
standard Run 3 MiniAOD?

## What was run

- Package `cmssw/SIDMNano/MiniAODDSA` (CMSSW_16_0_10, el8_amd64_gcc13; `cmssw/setup.sh` makes the release area and
  builds): `MiniAODDSAMuonTableProducer` and `MiniAODMuonExtendedTableProducer`, copies of the central producers with
  the added columns; `python/miniaod_dsa_cff.py` adds them as tables `DSAMuonMA` and `MuonMA` (one row per `DSAMuon`
  and per `Muon`, same order), or in place of the central ones (`replace=True`, not run in this round).
- `cmssw/make_cfgs.sh` writes the two configurations:
  - AOD job: `PAT,NANO:@EXO` from `aodsim_4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000.root` (300 events), central EXO tables
    and ours side by side;
  - MiniAOD job: `NANO:@EXO` from `miniv6.root` (central MiniAODv6 recipe in CMSSW_15_0_20 run on the same AODSIM),
    with `cscMDSshowerTable`, `dtMDSshowerTable`, `DSAmuonVertexTable` removed.
- `python3 validation/compare.py aod_nano.root mini_nano.root` (exit 0).

Selection for all tables: DSA muon pt > 10 GeV, |eta| < 2.4, `displacedID`: 674 of 1279 DSA muons in 300 events.

## Columns of `DSAMuonMA`

- the central columns, central algorithm (including its `nCSCSegments`, which counts DT segments);
- `ref_*`: segments from the hits of the track's own extra, CSC counted correctly, -1 where the extra is not available;
- `ex_*`: the same on the hits reached through the displaced PAT muon, extra accepted only from
  `slimmedDisplacedMuonTrackExtras` (an unmatched extra keeps its AOD reference after slimming, so without this test the
  AOD job would read hits that MiniAOD does not have);
- `rb1_*`, `rb2_*`, `rb3_*`: segments taken from the segment matches of the displaced PAT muon (all; arbitrated =
  `BestInChamberByDR` and `BelongsToTrackByDR`; arbitrated in stations where the DSA hit pattern has valid DT or CSC hits),
  shared with a PF muon when that muon has a segment match in the same chamber at the same local x, y (1e-6);
- `rb_outerEta/Phi`: global position of the propagated track at the matched chamber of the outermost station with valid
  hits (highest station; DT before CSC on a tie; among several chambers, the one holding an arbitrated segment, else the
  one crossed deepest inside). `MuonMA_rbOuterEta/Phi` is the same for PF muons, from the hit pattern of the track the
  central producer uses;
- `cls` (1 S, 2 T, 0 N), `dispMuIdx`, `dispMuNCand`, `dispMuIdxRef`, `dispMuType`, `dispMuPt`, `dispMuTrkPt/Eta/Phi`,
  `nDTStations`, `nCSCStations`, `ref_outerPosEta/Phi`.

Link to the displaced PAT muon: identical pt, eta, phi, charge, chi2 and ndof of the standalone track embedded in the
PAT muon (relative tolerance 1e-9). In the AOD job the link through the original `reco::Muon`'s outer-track reference
is written too. All 1279 DSA muons: 261 without a displaced PAT muon, none with several candidates, 0 disagreements with
the reference link. Selected DSA muons: all 674 linked.

## Results

(a) Class fractions (generated Lxy of the dark-photon decay of the gen muon within dR < 0.3)

| slice | muons | S | T | N |
|---|---|---|---|---|
| all | 674 | 22.3% | 77.4% | 0.3% |
| Lxy 0-1 cm | 20 | 0.0% | 100% | 0 |
| Lxy 1-10 cm | 182 | 6.6% | 93.4% | 0 |
| Lxy 10-30 cm | 216 | 13.4% | 86.1% | 0.5% |
| Lxy 30-60 cm | 155 | 24.5% | 75.5% | 0 |
| Lxy 60-110 cm | 75 | 68.0% | 30.7% | 1.3% |
| Lxy 110-300 cm | 22 | 81.8% | 18.2% | 0 |
| Lxy > 300 cm | 0 | | | |
| no gen match | 4 | 2 | 2 | 0 |
| pt 10-20 GeV | 155 | 25.8% | 74.2% | 0 |
| pt 20-30 GeV | 90 | 17.8% | 81.1% | 1.1% |
| pt 30-50 GeV | 150 | 18.7% | 80.7% | 0.7% |
| pt 50-100 GeV | 224 | 22.8% | 77.2% | 0 |
| pt > 100 GeV | 55 | 27.3% | 72.7% | 0 |

(b) Class S, `ex_` against `ref_`: 0 differing values over 150 muons and 15 columns (counts, five matches and indices,
outer eta, phi). `ex_` is filled for no muon outside class S.

(c) `ref_` against the central table, all 1279 DSA muons: 0 differences in `nDTSegments`, `muonMatch1..5`, their
indices, `outerEta`, `outerPhi`. The central `nCSCSegments` equals its `nDTSegments` for all 1279 and differs from
`ref_nCSCSegments` for 1206.

(d) Cut "all", decision from `ref_` (rows) against the rebuilt columns with rebuilt DSA and PF outer positions:

| variant | slice | N | pass/pass | pass/fail | fail/pass | fail/fail | agree |
|---|---|---|---|---|---|---|---|
| rb1 | all | 674 | 175 | 12 | 22 | 465 | 94.96% |
| rb2 | all | 674 | 175 | 12 | 22 | 465 | 94.96% |
| rb3 | all | 674 | 175 | 12 | 22 | 465 | 94.96% |
| rb1 | class S | 150 | 100 | 0 | 1 | 49 | 99.33% |
| rb1 | class T | 522 | 74 | 11 | 21 | 416 | 93.87% |
| rb2, rb3 | class S | 150 | 100 | 0 | 1 | 49 | 99.33% |
| rb2, rb3 | class T | 522 | 73 | 12 | 21 | 416 | 93.68% |
| rb1 | Lxy 10-30 cm | 216 | 27 | 5 | 9 | 175 | 93.52% |
| rb2, rb3 | Lxy 10-30 cm | 216 | 28 | 4 | 9 | 175 | 93.98% |
| all | Lxy 30-60 cm | 155 | 43 | 6 | 9 | 97 | 90.32% |

The other Lxy bins agree to 97-100% (0-1 cm: 20/20; 1-10 cm: 180/182; 60-110 cm: 74/75 for rb1, 73/75 for rb2 and rb3;
110-300 cm: 22/22); the full per-bin tables are in the printout of `compare.py`. Class N has 2 muons.

- With the AOD outer positions instead of the rebuilt ones, the rebuilt-segment decisions do not change for any DSA muon,
  in any variant: the 34 differences come from the segments. The outer dR decides only where
  0.34 <= shared/nSegments < 1: 14 matched PF muons (from `ref_`), of which the rebuilt positions move 5 across
  dR = 0.1. With `ref_` segments and the rebuilt outer positions, 4 of 674 decisions change (186, 1, 3, 484; 99.41%);
  with the rebuilt segments those muons fall outside that window. The rebuilt position is not the quantity the central
  `outerEta` holds (the direction of the momentum at the outermost hit): |rb_outerEta - ref_outerEta| has median 0.007
  and 90% quantile 0.031 for DSA muons, 0.007 and 0.039 for PF muons.
- Segment counts reproduce `ref_` far less well than the decision does. Share of selected muons with the same `nSegments`
  as `ref_`: rb1 18% (S) and 23% (T), rb2 78% and 67%, rb3 98% and 83%. Same `muonMatch1`: rb1 33% and 28%, rb2 81% and 70%,
  rb3 98% and 86%. The decision depends mostly on whether a selected PF muon shares at least one segment, and on whether
  it shares all of them.
- For scale: the central columns as produced (nSegments = 2 x nDTSegments) give 97.48% agreement with `ref_`
  (186, 1, 16, 471).

(e) MiniAOD job against AOD job: 300 of 300 events matched by (run, lumi, event); same DSA tracks and PF muons in the same
order; 0 differing values in `cls`, `ex_*`, `rb1-3_*`, `rb_outerEta/Phi` (all 1279 DSA muons) and in
`MuonMA_rbOuterEta/Phi`. In the MiniAOD job `ref_` is empty for all DSA muons and the central `DSAMuon_nDTSegments` is 0 for
all, as expected; the central `Muon_outerEta` is filled for 219 of 962 PF muons. The MiniAOD input was made in
CMSSW_15_0_20, the AOD job's PAT step ran in 16_0_10; no difference came from that.

## Limits of this round

- 300 events of a single signal point (MBs 200, MDp 1.2, ctau 4.8 mm, 2024): no DSA muon at Lxy > 300 cm, 2 in class N,
  4 without a gen match. The differences in (d) are 34 muons in total.
- Simulation only; no data, no background.
- The class S hits are reachable in MiniAOD for 150 of 674 selected muons; the rest (T) depend on the rebuilt columns.
