# Two inputs of the selection in Run 3: the muon pixel-hit column and the photon bitmap (2026-12-11)

Question: two cuts of the search selection read columns whose content in Run 3 ntuples is not what it was in the
2018 LLPNanoAOD. What do the columns hold, and how much do the signal-region yields change when the cuts read what
they are meant to read? Both points are the same for EXONanoAOD and for the ntuples made from MiniAOD, so no
comparison between the two kinds of ntuple shows them.

1. The muon-type lepton jet cut `displaced` (`sidm/definitions/cuts.py`) asks for at most 2 pixel hits on every
   muon of the lepton jet and reads `Muon_trkNumPixelHits`. `inverse displaced`, `reverse_displaced`,
   `pf_pixelhits <= 2` and the PF-muon cut `trkNumPixelHits <= 2` read the same column, and so do 35 histograms
   of `sidm/definitions/hists.py` (25 named for pixel hits, the 8 2mu2e mass histograms split by pixel hits, and 2 of
   the PF muons of lepton jets); `Muon_trkNumTrkLayers`, the other unfilled column, is read by 7 of them and by 28
   other histograms. DSA constituents get 0 in the processor.
2. The photon cut `'Custom Cutbased'` reads `Photon_vidNestedWPBitmap` through `select_numbersPhoton`
   (`sidm/tools/utilities.py`), which has the bit positions of the 2018 bitmap written in.

## The pixel-hit column

`column_values.py` counts the values in the first 20,000 events of a file (`column_values.txt`):

| file | `Muon_trkNumPixelHits`, `Muon_trkNumTrkLayers` | `Muon_numberOfValidPixelHits` |
|---|---|---|
| central EXONanoAOD, 2022 simulation, CMSSW_16_0_11 | -1 for 10,724 of 10,724 muons | filled (0 to 7 for 10,526 muons, more for 198) |
| v2 signal (EXONanoAOD), one 2mu2e file of 500 events | -1 for 515 of 515 | filled |
| ntuple made here from 2022F MiniAOD | -1 for 36,794 of 36,794 | filled |
| private LLPNanoAOD, 2022F data | filled; -1 for 1,091 of 36,959 | absent |

- The central `PhysicsTools/NanoAOD/plugins/MuonExtendedTableProducer.cc` (CMSSW_16_0_10 and 16_0_11) declares the
  two vectors with -1 and writes them without assigning them. `MiniAODMuonExtendedTableProducer.cc` in `cmssw/`
  follows it.
- `Muon_numberOfValidPixelHits` comes from the EXO customisation of the `Muon` table (`custom_exo_cff.py`): the
  valid pixel hits of the inner track, 0 for a muon without one.
- Same events (`pixel_columns_same_event.py`, output in `pixel_columns_same_event_T22F.txt`): the 2022F data pair of
  the test of section 3 of the study README, the private LLPNanoAOD file against the ntuple made here from the
  MiniAOD of the same 45,201 events. Both hold the same 83,421 muons. `Muon_numberOfValidPixelHits` of our ntuple
  equals `Muon_trkNumPixelHits` of the LLPNanoAOD for 80,925 of them; the other 2,496 have 0 against -1, and none
  of them is a global or tracker muon. The cuts `<= 2` and `> 2` take the same decision for every muon.

So `Muon_numberOfValidPixelHits` is the column the cut means, and with the stored `Muon_trkNumPixelHits` the cut
`displaced` passes every muon-type lepton jet and `inverse displaced` none.

## The photon bitmap

Two bits per cut; a cut passes when its value is at least 1.

| bits | 2018 (Fall17V2) | Run 3 (RunIIIWinter22V1) |
|---|---|---|
| 0-1 | minimum pT | minimum pT |
| 2-3 | supercluster eta | supercluster eta |
| 4-5 | H/E | sigma_ietaieta |
| 6-7 | sigma_ietaieta | H/E |
| 8-9 | charged isolation | charged isolation |
| 10-11 | neutral isolation | ECAL-cluster isolation |
| 12-13 | photon isolation | HCAL-cluster isolation |

The 2018 selection leaves out sigma_ietaieta and the photon isolation, the pairs at bits 6 and 12. On a Run 3
bitmap the same code leaves out H/E and the HCAL-cluster isolation, and requires sigma_ietaieta and the
ECAL-cluster isolation. `photon_id_bits.py` compares that with the Run 3 positions, leaving out sigma_ietaieta and
the ECAL-cluster isolation (which Run 3 cuts stand in for the two of 2018 is for the group to choose). Photons
with pT > 20 GeV, |eta| < 2.5 and no pixel seed in the 13 EXONanoAOD files of the two 2mu2e points
(`photon_id_bits_2mu2e.txt`):

| files | photons | pass as coded | pass with the Run 3 positions | decision differs |
|---|---|---|---|---|
| all 13 | 1,911 | 1,402 (73.4%) | 1,380 (72.2%) | 130 (6.8%) |
| m(Zd) = 0.25 GeV | 1,108 | 808 (72.9%) | 776 (70.0%) | 58 (5.2%) |
| m(Zd) = 1.2 GeV | 803 | 594 (74.0%) | 604 (75.2%) | 72 (9.0%) |

## Effect on the selection

Method: `run_proc_variants.py` is `frozen_test/tools/run_proc_alias.py` with two additions (the preset `asprod_pix`,
which gives the processor `Muon_numberOfValidPixelHits` under the name `Muon_trkNumPixelHits`, and the option
`--phomap run3`, which replaces `select_numbersPhoton` by a version with the Run 3 positions). `run_variants.sh`
runs the four combinations on the 52 EXONanoAOD files of eight 2024 signal points (22,400 events,
`frozen_test/out_of_sample/oos_follow_1.txt` and `oos_follow_2.txt`), with the reference cross-cleaning columns and
the corrected segment count, the package of main at 727bca88 with the three changes of
[`selection_on_main/`](../../selection_on_main/README.md), and the channels `base`, `4mu`, `2mu2e` and their
signal-region versions `base_sr`, `4mu_sr`, `2mu2e_sr`. All 32 runs ended without error. Raw events of the last
cutflow row (`summarise.py`, `summary.txt`):

| pixel-hit column | photon positions | `4mu` | `4mu_sr` | `2mu2e` | `2mu2e_sr` |
|---|---|---|---|---|---|
| stored (-1) | 2018 | 686 | 611 | 182 | 71 |
| `Muon_numberOfValidPixelHits` | 2018 | 686 | 382 | 182 | 62 |
| stored (-1) | Run 3 | 686 | 611 | 187 | 70 |
| `Muon_numberOfValidPixelHits` | Run 3 | 686 | 382 | 187 | 61 |

The first row reproduces the yields of `selection_on_main/` (686 and 182). `4mu_sr`, stored column against filled
column, per point:

| m(bound state), m(Zd), ctau | mean transverse decay length in the lab | stored | filled |
|---|---|---|---|
| 1000 GeV, 1.2 GeV, 0.96 mm | 30 cm | 379 | 201 |
| 1000 GeV, 0.25 GeV, 2.0 mm | 300 cm | 13 | 9 |
| 1000 GeV, 5 GeV, 40 mm | 300 cm | 34 | 25 |
| 500 GeV, 0.25 GeV, 4.0 mm | 300 cm | 54 | 40 |
| 500 GeV, 5 GeV, 80 mm | 300 cm | 66 | 48 |
| 200 GeV, 1.2 GeV, 48 mm | 300 cm | 65 | 59 |

The decay length is the proper one times the `labframe_factor` of `sidm/configs/signal_grid.yaml`. The point at
30 cm carries 178 of the 229 events lost. `2mu2e_sr`: 36 and 30 at 1000 GeV, 0.25 GeV, 2.0 mm; 29 and 28 at 500 GeV,
1.2 GeV, 19 mm (both 300 cm); the other 6 and 4 events of the totals are `2mu2e_sr` events of the 4Mu samples. In the
cutflow the events
leave between the rows `>=2 LJs` and `LJ-LJ dPhi > 2`, where the lepton-jet cuts of the signal region act (1,271 to
383 with the stored column and to 203 with the filled one at the first point).

### Against the decay length

The eight points above sit at 30 cm and 300 cm; the grid also has 0.3, 3 and 150 cm. Three mass points of the v2
signal of 2024 (EXONanoAOD, same processor settings) were read at all five lifetimes of the grid: the first four
files of each point, eight for three of them, 500 events per file (`lifetime_scan_files.txt`, copied to local disk
first), with the stored and the filled column and the 2018 photon positions
(`VARIANTS="stored:2018 valid:2018"`). Raw events of the signal-region channel (`lifetime_summary.txt`):

| channel and point | ctau [mm] | mean transverse decay length in the lab | events read | stored | filled |
|---|---|---|---|---|---|
| `4mu_sr`, 200 GeV, m(Zd) 0.25 GeV | 0.01 | 0.3 cm | 2,000 | 840 | 1 |
| | 0.1 | 3 cm | 2,000 | 797 | 42 |
| | 1.0 | 30 cm | 4,000 | 1,160 | 743 |
| | 5.0 | 150 cm | 2,000 | 214 | 187 |
| | 10 | 300 cm | 2,000 | 71 | 60 |
| `4mu_sr`, 500 GeV, m(Zd) 1.2 GeV | 0.019 | 0.3 cm | 2,000 | 894 | 0 |
| | 0.19 | 3 cm | 2,000 | 802 | 34 |
| | 1.9 | 30 cm | 4,000 | 1,014 | 593 |
| | 9.6 | 150 cm | 2,000 | 124 | 101 |
| | 19 | 300 cm | 2,000 | 55 | 45 |
| `2mu2e_sr`, 500 GeV, m(Zd) 0.25 GeV | 0.004 | 0.3 cm | 2,000 | 72 | 3 |
| | 0.04 | 3 cm | 2,000 | 246 | 57 |
| | 0.4 | 30 cm | 4,000 | 902 | 676 |
| | 2.0 | 150 cm | 2,000 | 128 | 120 |
| | 4.0 | 300 cm | 2,000 | 35 | 32 |

Summed over the fifteen points: `4mu_sr` 5,971 with the stored column and 1,806 with the filled one, `2mu2e_sr`
1,389 and 894; `4mu` and `2mu2e` are the same with both (7,220 and 3,006). All 30 runs ended without error. In 4mu
both lepton jets have to pass the cut, in 2mu2e one (the electron-type lepton jet has its own displacement cut, on
the missing inner hits of its electrons, `Electron_lostHits`; that cut was not examined): at 3 cm the
kept fraction is 23% in 2mu2e and 4 to 5% in 4mu. In 4mu, with the stored column the yield is largest at the
shortest decay lengths, where the cut is meant to remove the signal. In 2mu2e the stored column raises the yield at
0.3 cm 24-fold (72 events against 3), and the 30 cm point keeps the largest fraction.

### What the filled column measures

`pixel_hits_vs_decay_radius.py` reads the same 72 files (36,000 events) without the processor. For every PF muon
of the selection (loose ID, pT > 5 GeV, |eta| < 2.4) that NANO matches to a generated muon from a dark photon, the
transverse radius of the decay is the production vertex of the generated muon. Share with at most 2 hits in
`Muon_numberOfValidPixelHits` (`pixel_hits_vs_decay_radius.txt`; the barrel pixel layers are at 2.9, 6.8, 10.9 and
16.0 cm):

| decay radius | PF muons, \|eta\| < 1.2 | PF muons, 1.2 < \|eta\| < 2.4 | dark photons with both muons matched (largest value of the two) |
|---|---|---|---|
| below 2.5 cm | 1,600 of 17,132 (9.3%) | 822 of 9,180 (9.0%) | 356 of 12,211 (2.9%) |
| 3.3 to 6.4 cm | 1,142 of 3,882 (29.4%) | 604 of 1,998 (30.2%) | 520 of 2,562 (20.3%) |
| 7.2 to 10.5 cm | 2,155 of 2,289 (94.1%) | 845 of 1,237 (68.3%) | 1,185 of 1,457 (81.3%) |
| 11.3 to 15.6 cm | 2,067 of 2,068 | 1,090 of 1,098 (99.3%) | 1,231 of 1,236 (99.6%) |
| above 16.4 cm | 8,670 of 8,671 | 4,269 of 4,277 (99.8%) | 3,510 of 3,511 |

`Muon_trkNumPixelHits` is -1 for all 56,339 matched PF muons (the barrel and endcap columns). So with the filled column the cut selects decays
beyond the second barrel layer, and turns on between the second and the third. Below 2.5 cm, 9% of the muons
(3% of the dark photons) still have at most 2 hits. Those from decays within 1 cm of the beam line are all global or
tracker muons, with a median of 10 to 11 tracker layers (decays between 1 and 2.5 cm were not checked), and their
share follows the collimation of the pair: within 1 cm it is 11.5% at
m(Zd) = 0.25 GeV against 4.3% at 1.2 GeV, and at 0.25 GeV it rises from 5% below 10 GeV to 20% above 100 GeV (last
table of the output). Two close tracks that share pixel clusters would give that; it was not tested further. The lifetime table
follows from this: at 0.3 cm nearly every decay is inside the first layer, and 0.03 squared of 840 events is
about one.

## Other columns that hold one value

The pixel-hit column was found by reading the input of one cut. To look for the same shape elsewhere,
`constant_columns.py` reads every numeric branch of a file and lists those that hold one value for every entry,
one value besides a default, or one value for at least 99.5% of the entries; `constant_columns_in_code.py` keeps
those whose collection the processor builds objects from and whose field the code names. Eight files (outputs in
`constant_columns/`): two v2 signal files (the 500 events of each), the first 20,000 events of the central
EXONanoAOD test file, and five files of our job in its present layout (2022F and 2024F data and 2024 DYto2Mu, 300
events each; the 4mu and 2mu2e signal, 200 events each; the files of `../trigger_objects/`).

161 branches are listed in at least one file, 62 of them in collections the processor reads, and the code of main
(727bca88) names the field of 22 (`constant_columns/named_in_code.txt`):

- `Muon_trkNumPixelHits` and `Muon_trkNumTrkLayers`: -1 for every muon in all eight files. These are the two
  unfilled columns of this note; the scan finds no other of that kind among the columns the selection reads.
- The three vertex tables of the EXONanoAOD format (15 branches): `isValid` is 1 and `ndof` is 1 in every row,
  `t` is 0, and `isDSAMuon1` and `isDSAMuon2` are fixed per table. All by construction: the producer stores only
  pairs with a converged fit (`sidm/tools/lj_vertex_chi2.py` says the same), a two-track vertex has one degree of
  freedom, and the tables are split by the type of the two legs. The code names `ndof` and `t` for other objects
  only.
- `DSAMuon_muonMatch3`, `4` and `5`: -1 or 0 in several files, an empty slot or a PF muon that shares no segment.
  The cuts read both as no match (`numMatch < 1`).
- `Generator_weight`: 1 in the signal files, as generated. `Electron_convVeto`: 1 for the 55 electrons of the
  200-event 2mu2e file of our job; it varies in the other files.

Independently of what the processor reads, `constant_columns_compare.py` lists the columns that hold one value in
a file of the new format and vary in a file of the old one, and those that are constant in both with different
values. Three comparisons with EXONanoAOD on the new side: the two v2 signal files against 2018 LLPNanoAOD signal
files of the same masses (`.../2018_v10/BsTo2DpTo4Mu/..._MBs-500_MDp-1p2_ctau-19p0_v3/LLPnanoAODv2/..._part-49.root`,
2,656 events, and `.../BsTo2DpTo2Mu2e/..._MBs-500_MDp-0p25_ctau-0p004_v3/LLPnanoAODv2/..._part-0.root`, 4,677
events), and the central EXONanoAOD file against the first of these. Of the 120, 121 and 104 columns listed on the
new side, 85, 84 and 70 exist in the 2018 file and 6, 8 and 7 of them vary there. Apart from columns that follow
the sample or its size (`luminosityBlock`, `LHEWeight_originalXWGTUP`, `LHE_Vpt`, the generator flavour of taus,
`TrigObj_l1charge`, empty match slots), these are `Muon_trkNumPixelHits`, `Muon_trkNumTrkLayers` and
`PatDSAMuonVertexRefittedTracks_isDSAMuon`, in all three comparisons; and `DSAMuonVertexRefittedTracks_isDSAMuon`
is constant on both sides, 0 in EXONanoAOD and 1 in 2018. The central producer writes 0 for the refitted tracks of
all three vertex tables, DSA legs included (`MuonVertexTableProducer.cc` of CMSSW_16_0_11); the processor does not
read those tables, and our job does not make them (they need the tracker tracks, which MiniAOD drops). The fourth comparison has our job on the new side (the 2022F file above) and 20,000 events of
the private 2022F LLPNanoAOD (the reference file of the 2022F test sample) on the old one: of 25 columns listed,
12 exist there and 5 vary, the two muon columns, `luminosityBlock`, and two nearly constant jet and tau columns.

Seen on the way, in columns the processor does not read: the RPC out-in times our job writes
(`Muon_rpcTimeAtIpOutIn`, `Muon_rpcTimeAtIpOutInErr`, and the same two of `DSAMuon`) are 0 for every muon that has
them, because the reconstruction does not fill them (`MuonTimingFiller.cc` of CMSSW_15_0_19: "currently unused");
the refitted-track tables of the vertices have `chi2` = 0 and `ndof` = 0 in every row of the EXONanoAOD files.

What the scan cannot see: a column that is filled but whose meaning changed (the photon bitmap above), and a
branch with fewer than 50 entries in a file (counted at the end of each output; in the files of our job these are
the electron and photon tables of the DYto2Mu and 4mu files, which the other three cover). A collection that is
absent is a different case: the processor skips, with a warning, an object it cannot build and every cut that
needs it (section 8 of the study README lists what was skipped).

## Not done

- Background simulation; data (object level only in this study).
- The regions that invert the cut.
- The displacement cut of the electron-type lepton jets beyond the check that `Electron_lostHits` is filled.
- The change in the processor: which column it reads on which kind of ntuple, and the photon bit map per era.

## Reproduce

In the notebook environment on the LPC, with `PKG` the directory that holds the `sidm` package of
`selection_on_main/` and `OUT` an output directory:

    PKG=... OUT=... bash run_variants.sh ../../frozen_test/out_of_sample/oos_follow_1.txt ../../frozen_test/out_of_sample/oos_follow_2.txt
    OUT=... python -I summarise.py
    VARIANTS="stored:2018 valid:2018" PKG=... OUT=... bash run_variants.sh <lifetime_scan_files.txt with local paths>
    python -I pixel_hits_vs_decay_radius.py <lifetime_scan_files.txt with local paths>
    python -I photon_id_bits.py <the 13 2mu2e files of the lists>
    python -I pixel_columns_same_event.py <LLPNanoAOD 2022F file> <our ntuple of the same events>
    python -I constant_columns.py <ntuple> [number of events] > constant_columns/<name>.txt
    python -I constant_columns_in_code.py <sidm directory of a checkout of main> <the eight outputs above>
    python -I constant_columns_compare.py <new file> constant_columns/<new>.txt <old file> constant_columns/<old>.txt

The scripts in this folder were checked after the run: `summarise.py` reproduces `summary.txt` from the stored
outputs, and `run_variants.sh` reproduces the four cutflows of one file of the first point and the two rows of
the first point of the lifetime table.
