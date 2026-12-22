# Run 3 ntuples from standard MiniAOD

The Run 3 analysis reads EXONanoAOD, the EXO flavour of NanoAOD (`NANO:@EXO`). It is made from AOD, and its
central production does not follow the analysis timeline. This study asks whether ntuples that the processor can
read can be made from standard MiniAOD instead. MiniAOD exists for all of 2022 to 2024, data and simulation.

**Where this applies.** The analysis produces its own signal samples (section 6), so the question concerns data and
background simulation, which come from central production. Three points hold whether or not the ntuples are made from MiniAOD. The central
`DSAMuonTableProducer`, which writes the `DSAMuon` table of EXONanoAOD, counts the DT segments twice and the CSC
segments not at all, in every release that has it, so central data and background EXONanoAOD need the one-line
correction of section 6 (a fix was proposed upstream on 2026-12-08: cms-sw/cmssw#52768 and its backport #52767,
both open on 2026-12-11). The central `MuonExtendedTableProducer` never fills `Muon_trkNumPixelHits` and
`Muon_trkNumTrkLayers`: both are -1 for every muon of EXONanoAOD and of the ntuples made here, and the
displacement cut of the muon-type lepton jets reads the first of them, so on those ntuples it passes every lepton
jet until it reads `Muon_numberOfValidPixelHits` instead (section 8; the private LLPNanoAOD fills the first column
and does not have the second, so the column is chosen per ntuple format). Only 2022 and 2023 data have an alternative today, the
private LLPNanoAOD of section 5; 2024 data has none. The analysis note says the Run 3 background samples are being requested in the central
EXONanoAOD production; this study does not follow that request.

## At a glance

**Short answer.** Yes: the ntuples the analysis needs can be made from standard MiniAOD, for every selection the
analysis runs today, with the open points listed below. The job reads MiniAOD and nothing else, one MiniAOD file in
and one ntuple out. AOD enters this study only for comparison: the EXONanoAOD and LLPNanoAOD made from AOD for the
same events are what the new ntuples were compared with. AOD is the fuller format (it keeps the hits of the DSA
tracks, the tracker tracks and the muon rec hits that MiniAOD drops), but it takes six to eight times more bytes per
event than MiniAOD, and less of it is on disk: every Run 3 MiniAOD dataset of the inventory has a complete disk
copy, while 2 of the 20 AOD datasets behind the Run 3 `Muon` and `Muon0` MiniAOD are on tape only and 9 have a
single complete disk copy ([`probes/aod_location/`](probes/aod_location/README.md), a snapshot of 2026-11-30). Our
own signal chain makes AODSIM on its way to MINIAODSIM, as every CMS chain does; only the MINIAODSIM has to be kept.

```mermaid
flowchart LR
    AOD["AOD<br/>fuller format, keeps the DSA hits"]
    MINI["MiniAOD<br/>DSA tracks kept, their hits dropped<br/>all of 2022 to 2024"]
    EXO["EXONanoAOD<br/>central production,<br/>behind the analysis timeline"]
    OURS["ntuples made from MiniAOD<br/>standard NANO step<br/>plus our producer in cmssw/"]
    PROC["SIDM processor<br/>same column names"]
    AOD -->|central production| MINI
    AOD -->|central EXO production| EXO
    MINI -->|this study| OURS
    EXO --> PROC
    OURS --> PROC
```

| what the processor reads | in ntuples made from MiniAOD | how it was checked |
|---|---|---|
| PF muons, electrons, photons, jets, MET, trigger bits, MET-filter flags | the standard NanoAOD content, made from MiniAOD as for any NanoAOD | equal to the central NanoAODv15 of the same events except in 24 to 40 of 1,885 to 2,022 shared branches per file: mostly jet tagger scores, areas and masses of up to 5% of the jets, and a few generator-level branches; the release is newer (section 5) |
| generator particles with their production vertices | written by our producer, as in EXONanoAOD | filled in every row of a signal sample; the 10, 50 and 90% quantiles of the displacement of the dark-photon muons are the same as from AOD (section 1) |
| DSA muons: kinematic and quality columns | made from the DSA tracks, which MiniAOD keeps | identical to EXONanoAOD for all 24,659 DSA muons of two central 2024 samples, and the same against LLPNanoAOD in 2018 and 2022-23 (section 1) |
| inputs of the cross-cleaning cut between DSA and PF muons (`nSegments`, `muonMatch1..5`, outer directions) | **rebuilt**: MiniAOD drops the hits that EXONanoAOD counts them from | the cut keeps or removes the same muons as with the AOD-level columns of the same events (the reference, with the `nSegments` of EXONanoAOD corrected as in section 6) for 99.35 to 99.82% of the selected DSA muons; the event yields summed over the test files are the same, 118 and 37 (section 3); on 22,400 further signal events with the selection of the main branch, 677 against 686 events in 4mu and 182 against 182 in 2mu2e |
| dimuon vertex tables, muon-shower (MDS) cluster tables | **not made**: they need the tracker tracks (`generalTracks`) and the muon rec hits, which MiniAOD does not keep | no selection reads them; the vertex-fit study (`sidm/tools/lj_vertex_chi2.py`) does, and cannot run on these ntuples |
| electron vertex table, displaced-jet tables (`DispJet*`), the extra CHS jet collection `JetCHS` | **not made**, by choice: no selection reads them | the EXO flavour of the NANO step writes all three from 2024 MiniAOD, content not checked ([`probes/nano_flavours/`](probes/nano_flavours/README.md)); the lepton-jet isolation and the b-jets read `Jet` instead, which holds PUPPI jets in Run 3 NanoAOD whether it is made from AOD or from MiniAOD |

What had to be done:

1. A small CMSSW package of our own, [`cmssw/`](cmssw/README.md), run in the same job after the standard NANO
   step. The EXO flavour of the NANO step fails on the first MiniAOD event; with its three failing modules
   removed it runs, but writes empty cross-cleaning columns and takes about 1 s per data event. The job with our
   package takes 0.025 to 0.030 s per event on 2024 data (section 4).
2. The inputs of the cross-cleaning cut, rebuilt from geometry (section 2, picture below). EXONanoAOD and LLPNanoAOD
   are made from AOD, where both tracks still have their hits: the segments a DSA muon shares with a PF muon are
   counted by comparing those hits. MiniAOD keeps the segments of the PF muon but not the hits of the DSA track, so
   the DSA track is propagated to each chamber where the PF muon has a segment, and the segment counts as shared when
   the track passes within a window around it: 3 cm by 5 cm, widened for DSA muons below 20 GeV (the definition
   proposed here; one without the widening was tested as well). The segment count of the DSA muon comes from its hit
   pattern, which MiniAOD keeps. The definitions were committed before the test files were read.
3. Three small changes to the processor, which any Run 3 ntuple needs, EXONanoAOD included: placeholder
   luminosities, a guard for the PF-to-DSA match columns (`Muon_dsaMatch*`, absent from EXONanoAOD and from these
   ntuples, read by no cut), and mass 0 for photons (Run 3 NanoAOD has no `Photon_mass`). They are not on the main
   branch yet. They let the processor run on simulation; they do not make its selection right for Run 3. Two cuts
   read columns whose content changed, in EXONanoAOD and in these ntuples alike: the displacement cut of the
   muon-type lepton jets and the custom photon identification (first two items of section 8, with their size on
   signal). Both sets of columns of every comparison in this study were read the same way, so the comparisons stand.

![Schematic of the cross-cleaning: in the ntuples made from AOD the shared segments are counted hit by hit; in those made from MiniAOD the DSA track is carried to each segment of the PF muon and compared with a window around it](cross_cleaning_cartoon.svg)

What is missing or not yet shown:

- The dimuon vertex tables and the muon-shower cluster tables (table above). Whether a reduced vertex table can
  be made from the DSA tracks, which MiniAOD keeps with their covariance, was not tried.
- Three further EXONanoAOD tables, left out because no selection reads them (table above): the electron vertex
  table, the displaced-jet tables (`DispJet*`) and the extra CHS jet collection `JetCHS`. The EXO flavour of the
  NANO step writes them from 2024 MiniAOD; their content there was not checked. `JetCHS` would matter if the group
  wanted CHS jets in Run 3: `Jet`, which the lepton-jet isolation reads, holds PUPPI jets in Run 3 NanoAOD whether
  it is made from AOD or from MiniAOD.
- On data, a few more DSA muons next to a PF muon survive the rebuilt cut than the AOD-level cut: 386 against
  345 in 45,201 events of 2022F (12% more) and 308 against 292 in 29,836 events of 2023D (5.5% more). Such a
  muon can pair with the PF muon into a fake lepton jet. What these muons do to the background yields has not
  been measured.
- The selection is not right for Run 3 yet, on EXONanoAOD and on the ntuples made here alike (found 2026-12-11,
  section 8). The displacement cut of the muon-type lepton jets reads `Muon_trkNumPixelHits`, which is -1 for every
  muon of both, so it passes every lepton jet: with the column that is filled, the signal-region selection keeps 382 instead of 611 events in 4mu and 62
  instead of 71 in 2mu2e on eight 2024 signal points, and 1 of 840 events (4mu) of a signal with a mean transverse
  decay length of 0.3 cm. The custom photon identification reads the Run 3 bitmap at
  the 2018 bit positions. `Jet_jetId`, the jet identification of the two top-pair control regions, is
  absent, and the beam spot has no x and y (no cut of the current selections reads it).
- Not shown yet for any Run 3 ntuple, EXONanoAOD included: the search selection on Run 3 data (`sidm/configs/run_periods.yaml`
  has the lumi mask and luminosity of the 2024 ntuples, `s5/crab/README.md`, and none for 2022 and 2023), a
  replacement for the electron identification `MVANonIsoWPL` (Run 3 NanoAOD
  has WP80 and WP90 only), whether the trigger paths of the 2018 analysis suit 2022 to 2024 (their L1 seeds are not
  those of 2018, section 8), a Run 3 working point
  for the b-jet cut of the two ttbar control regions (0.7100 is the tight DeepJet point of 2018), the Run 3 list of
  MET filters (JME does not require the two HBHE noise filters in Run 3), and a production at scale of 2022 and
  2023 (section 8; the 2024 data and background were produced in December 2026, `s5/crab/README.md`). Since
  2026-12-07 the ntuples made from MiniAOD carry the 2018 identification itself under its 2018 name,
  `Electron_mvaFall17V2noIso_WPL`, which is a Run 2 training without Run 3 support from EGM (section 4).

What the group has to decide is in section 7.

## In more detail

**Outcome.** Ntuples made from MiniAOD work for the selections the analysis runs today, with one group of columns
rebuilt and tested. Five table groups of EXONanoAOD that no selection reads are not made: two need what MiniAOD
drops, three were left out by choice (second-to-last bullet).

- Standard MiniAOD keeps the displaced standalone (DSA) muon tracks. The `DSAMuon` kinematic and quality columns
  made from them are identical to those of EXONanoAOD on the same events (all 24,659 DSA muons of two central 2024
  simulation samples).
- MiniAOD does not keep the hits of those tracks. The AOD-level producer uses the hits to count the muon segments
  a DSA track shares with each PF muon, and the DSA cross-cleaning of the processor reads those counts (cut `all`
  of the DSA muons in `sidm/definitions/cuts.py`: it removes a DSA muon that is the same muon as a PF muon). Our
  producer in [`cmssw/`](cmssw/README.md) rebuilds the counts from what MiniAOD has, by propagating the DSA track to
  the chambers where the PF muon has segment matches.
- The rebuilt cut was tested with a definition committed before the test files were read (section 3). It takes the
  same decision as the AOD-level cut for 1,537 of 1,547 selected DSA muons on five files of collimated 2024 signal
  (light dark photons, whose two muons are close together; 99.35%), for 3,892 of 3,900 on central TTALPto2Mu simulation (99.79%) and for 5,092 of 5,101 on 2024 data
  (99.82%). Summed over the five signal files the processor selects 118 events in the 4mu channel and 37 in the
  2mu2e channel with either set of columns; on two of the files the 4mu yield differs by one event, in opposite
  directions. These runs skipped the electron identification `MVANonIsoWPL`, which Run 3 NanoAOD does not have
  (section 7, item 6).
- Read after the test, for information only: 22,400 further events of 2024 signal at eight mass and lifetime points
  (the condor jobs of [`s4/`](s4/README.md)). The rebuilt cut takes the decision of the AOD-level cut for
  24,730 of 24,813 selected DSA muons (99.67%, and 99.5% or more at every point), and the processor selects
  858 events in the 4mu channel against 865 with the reference columns, 149 against 149 in 2mu2e (last
  section of [`frozen_test/README.md`](frozen_test/README.md)). With the selection of the main branch at 727bca88, which
  has the MET filters in the base selection, the same runs give 677 against 686 and 182 against 182
  ([`selection_on_main/`](selection_on_main/README.md)).
- Known difference: on data more DSA muons next to a PF muon survive the rebuilt cut. 386 against 345 in 45,201
  events of 2022F (12% more: above the 10% the requirement allows, below its fail line of 50%) and 308 against
  292 in 29,836 events of 2023D (5.5% more). A PF muon and a surviving DSA muon within 0.4 of it can form a
  two-muon lepton jet, so these muons are candidates for fake lepton jets. How many pass the rest of the
  selection, and what they do to the background yields, has not been measured.
- Cost: 0.025 to 0.030 s per event on 2024 data, 33 times less than the EXO flavour run on the same MiniAOD. The
  2024 data and background simulation with a trigger filter take 44,000 to 46,000 CPU-hours. The filter is not
  yet an option of the job script, and on simulation it needs a change in the processor (section 4).
- Not made in our ntuples, of the tables EXONanoAOD adds to NanoAOD: the dimuon vertex tables (the central producer
  needs `generalTracks`) and the muon-detector-shower cluster tables (muon rec hits), whose central producers need
  what MiniAOD drops; and, left out by choice, the electron vertex table, the displaced-jet tables (`DispJet*`) and
  the extra CHS jet collection `JetCHS` (listed in
  [`cmssw/README.md`](cmssw/README.md#what-our-configuration-leaves-out-of-the-central-exo-customisation)). The EXO
  flavour of the NANO step writes those three from 2024 MiniAOD; their content there was not checked
  ([`probes/nano_flavours/`](probes/nano_flavours/README.md)). The analysis selections read none of the five. The
  vertex-fit study on main (`sidm/tools/lj_vertex_chi2.py`) reads the vertex tables and cannot run on these ntuples.
  The lepton-jet isolation and the b-jets read `Jet`, which holds PUPPI jets in Run 3 NanoAOD in either kind of ntuple;
  should the group want CHS jets in Run 3, `JetCHS` can be added. In the EXONanoAOD-format files read here it has
  PNet and displaced-tau scores but no DeepJet score.
- Our existing signal samples (the second private production, v2, kept as EXONanoAOD made from AOD) do not have to
  be made again. Their stored `nSegments` is wrong: the central producer counts the DT segments twice and the CSC segments not at all (section 6). The
  correction is one line to be added to the processor; it is not on the main branch yet.

What the group has to decide is listed in section 7, and what is not established in section 8.

## Contents

| directory | what it holds |
|---|---|
| [`cmssw/`](cmssw/README.md) | our producer: CMSSW package `SIDMNano/MiniAODDSA` (DSA muon table and PF muon extension from MiniAOD), job script, condor files |
| `validation/` | development of the definition: comparison scripts and the notes of each development round (`round1.md`, `round2.md`, `round3_diagnostics.md`) |
| [`frozen_test/`](frozen_test/README.md) | the test of the definition committed in advance: the evaluation code as it was run (with checksums), sample lists, reference jobs, every result file |
| [`probes/`](probes/README.md) | the measurements besides our producer: MiniAOD content, identity of the DSA columns, cost of the nano flavours, dataset inventory, production cost, the columns of the existing signal ntuples, the 2022-23 LLPNanoAOD, where the AOD is kept, the `nSegments` error of central EXONanoAOD, the columns added for the analysis, the HLT objects, and two inputs of the selection whose content changed in Run 3 (the muon pixel-hit column, the photon bitmap) |
| [`y2018/`](y2018/README.md) | 2018: same-event sample of UL18 MiniAOD and the 2018 LLPNanoAOD data ntuples (inventory and identity checks), and the rebuilt cross-cleaning columns against the hit-based ones of LLPNanoAOD, on 2018 data and on one 2018 signal point with MiniAOD made from its AOD (`y2018/rebuild_check/`) |
| [`s4/`](s4/README.md) | condor job that makes 2024 signal with AODSIM, MINIAODSIM and EXONanoAOD kept for the same events |
| [`selection_on_main/`](selection_on_main/README.md) | the processor comparison of the test, repeated with the selection of the main branch at 727bca88, and the counts of the MET-filter flags |
| [`short_lxy/`](short_lxy/README.md) | the rebuilt cross-cleaning columns against the reference on the 2024 and 2022EE signal with mean transverse decay lengths of 0.3 and 3 cm |
| [`link_comparison/`](link_comparison/README.md) | the other ways to tie a DSA muon to a PF muon (CMSSW-style matching, the stored matches of the displaced PAT muon, segment identity with CMSSW's arbitration) against our windows, on signal, background simulation, data, Z -> μμ and J/ψ -> μμ; the window-size scan, the pull calibration and the DSA availability on Z probes |

Terms: *reference* always means the cross-cleaning columns as an AOD-level producer writes them (EXONanoAOD or
LLPNanoAOD: `DSAMuon_muonMatch1..5`, their indices, `DSAMuon_nSegments`, and `outerEta`, `outerPhi` of both muon
tables), except that on the 2024 signal EXONanoAOD the stored `nSegments` is replaced by the correction of
section 6. A *selected* DSA muon has pT > 10 GeV, abs(eta) < 2.4 and passes the displaced ID. A *good* PF muon is
a loose PF muon with pT > 5 GeV, abs(eta) < 2.4 and more than three DT plus CSC hits, as in the processor. A
*duplicate* is a selected DSA muon that is the same muon as a PF muon. *Development* samples were used while the
definition was chosen; *test* samples were read only after it was committed.

## Samples and MiniAOD versions

Run 3 was tested on the newest central MiniAOD of each year from 2022 to 2024, which comes in two versions, and on
the MiniAOD written by our own signal chain:

- MiniAODv6 for 2024: the `MINIv6NANOv15` reprocessing of the data and the `RunIII2024Summer24MiniAODv6`
  simulation (CMSSW_15_0_X).
- MiniAODv4 for 2022 and 2023: the `22Sep2023` reprocessing of the data and the `Run3Summer22MiniAODv4`,
  `Run3Summer22EEMiniAODv4`, `Run3Summer23MiniAODv4` and `Run3Summer23BPixMiniAODv4` simulation; every dataset of
  these that the study read was made in CMSSW_13_0_13.
- The MINIAODSIM of our signal chain, written in CMSSW_16_0_10 by the job that also writes its EXONanoAOD
  ([`s4/`](s4/README.md)).

Newest means as listed by DAS on 2026-12-01 for the `Muon` and `Muon0` data and for TTto2L2Nu and DYto2Mu
simulation; in particular there is no v6 reprocessing of 2022 or 2023. A suffix such as `_v4` in `22Sep2023_v4` or
`_v2` in `MINIv6NANOv15_v2` names the PromptReco version of the parent AOD, not a newer MiniAOD. Not read by this
study: the `19Dec2023` re-reconstruction of 2022F and 2022G from RAW (CMSSW_13_0_17), and the 2025 and 2026 data,
which have only PromptReco MiniAOD (CMSSW_15_0_X and 16_0_X) besides a special `TrkRadDamage` processing of 2025C.
MiniAODv2 is the Ultra-Legacy MiniAOD of Run 2; it enters only through the 2018 cross-check. The ntuples of the
study were made in CMSSW_16_0_10 ([`cmssw/`](cmssw/README.md)), whatever release wrote the MiniAOD. Releases are
those DAS gives for each dataset.

| samples (tags of [`frozen_test/`](frozen_test/README.md)) | MiniAOD (release) | reference, same events |
|---|---|---|
| 2024 data: `T24I` (run 386604, lumi section 223); `Muon0_2024D` (development) | `/Muon0/Run2024I-MINIv6NANOv15-v1/MINIAOD`, `/Muon0/Run2024D-MINIv6NANOv15-v1/MINIAOD` (CMSSW_15_0_2) | AOD-based producer run on `/Muon0/Run2024I-PromptReco-v1/AOD` and `/Muon0/Run2024D-2024CDEReprocessing-v1/AOD` |
| 2024 simulation: TTALPto2Mu, m(ALP) 7 GeV, ctau 1000 mm (`T1000`; `s2b`, development) and 100 mm (`s2a`, development) | `RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2` (CMSSW_15_0_20) | AOD-based producer run on the parent AODSIM, `RunIII2024Summer24DRPremix-140X_mcRun3_2024_realistic_v26-v2` |
| 2022 and 2023 data: `T22F`, `T23D`; `Muon_2022D`, `Muon0_2023C` (development) | `/Muon/Run2022F-22Sep2023-v2/MINIAOD`, `/Muon0/Run2023D-22Sep2023_v1-v1/MINIAOD`, `/Muon/Run2022D-22Sep2023-v1/MINIAOD`, `/Muon0/Run2023C-22Sep2023_v4-v1/MINIAOD` (CMSSW_13_0_13) | stored columns of the private 2022-23 LLPNanoAOD (`LLPnanoAODv1`, DBS phys03; [`probes/llpnano_2022_2023/`](probes/llpnano_2022_2023/README.md)) |
| 2022 and 2023 simulation: one DYto2Mu file of each of the four MiniAODv4 campaigns | MiniAODv4 (CMSSW_13_0_13) | central NanoAODv15 of the same events, standard NanoAOD content only; no cross-cleaning reference (sections 5 and 8) |
| our signal: `TP1`, `TP2`, `TA1`, `TA2`, `TB1` (test); `S1`, `P1`, `P2`, `PA` to `PD` and one 200-event file per era, `era_2022` to `era_2024` (development); the 52 condor jobs of `s4/` (read after the test) | MINIAODSIM of the chain (CMSSW_16_0_10) | EXONanoAOD of the same production job, `nSegments` corrected (section 6) |
| 2018 data: `DoubleMuon` 2018C | `/DoubleMuon/Run2018C-UL2018_MiniAODv2_GT36-v1/MINIAOD` (CMSSW_10_6_30) | the 2018 LLPNanoAOD data ntuples; inputs of the cross-cleaning, and definitions G and G2 against the hit-based LLPNanoAOD columns ([`y2018/`](y2018/README.md)) |
| 2018 signal: 4Mu, m(Bs) 500 GeV, m(Zd) 1.2 GeV, ctau 19 mm | made here from 30 of the 126 files of its private AOD with the PAT step of RunIISummer20UL18MiniAODv2 (CMSSW_10_6_20) | the 2018 signal LLPNanoAOD of the same events; definitions G and G2 against the hit-based columns ([`y2018/rebuild_check/signal/`](y2018/rebuild_check/signal/README.md)) |

The measurements in `probes/` read files of these versions only, apart from one 2024 PromptReco MiniAOD file
(CMSSW_14_0_X) in `probes/miniaod_content/`; the dataset inventories of `probes/` work on DAS and DBS records. Each
measurement's README lists its inputs.

## 1. What MiniAOD keeps

Measured on ten MiniAOD files, 2,000 events each: one of data and one of simulation for 2018, 2022 and 2023, three
of data and one of simulation for 2024 (`probes/miniaod_content/`):

- 2022, 2023 and 2024 MiniAOD hold the DSA tracks (`displacedStandAloneMuons`, as `reco::Track`) for every event,
  together with `slimmedDisplacedMuons`. UL18 MiniAOD holds the tracks only: it has no `slimmedDisplacedMuons`.
- The tracks come without their hits (no `TrackExtra`), except for those that became a displaced PAT muon with
  stored extras: 1.3 to 4.0% of the selected DSA tracks in data (all of them in one atypical 2024 run, 383033,
  whose file holds no displaced tracker tracks), 53 to 63% in simulation, none in UL18. Track parameters,
  covariance and the hit pattern are complete for all of them.
- PF muons (`slimmedMuons`) keep their chamber and segment matches.

The `DSAMuon` columns that need only the track are therefore exact. On two central TTALPto2Mu samples of the 2024
campaign, the columns made from MiniAOD equal those of the central EXONanoAOD on 13,240 of 13,240 and 11,419 of
11,419 DSA muons, with a largest relative difference of 6e-8 (`probes/dsa_identity_central/`). The same holds for
our own signal (`probes/dsa_identity_signal/`), for the private 2022-23 LLPNanoAOD against the central 22Sep2023
MiniAOD (four pairs of files holding the same events, seven LLPNanoAOD files against twelve MiniAOD files: 120,658 events, 359,024 DSA
muons; `probes/llpnano_2022_2023/same_event/`) and for 2018 (the 18 DSA columns compared are identical for
345,722 DSA muons in 114,133 events of UL18 MiniAOD and the 2018 LLPNanoAOD data ntuples;
`y2018/results/compare_2018.txt`). Generator particles keep their production vertices in the ntuples made from MiniAOD:
`GenPart_vx`, `vy`, `vz` are filled in all 7,029 rows of a 300-event signal sample, and the 10%, 50% and 90%
quantiles of the transverse displacement of the dark-photon muons are the same as from AOD
(`probes/signal_columns/genvtx_S1.txt`).

Running the unmodified `NANO:@EXO` step on MiniAOD fails on the first event. With the three failing modules removed
it runs, but writes empty cross-cleaning columns (`nSegments` 0 in every row) and costs about 1 s per data event,
almost all of it in displaced-jet vertexing that the processor does not read (`probes/nano_flavours/`). The study
therefore uses its own producer, run after the standard NANO step.

## 2. The rebuilt cross-cleaning columns

The cut removes a selected DSA muon when, for a good PF muon among the first five PF muons of the event, the two
share at least one segment, lie within 0.1 of each other in outer direction, and share at least 0.34 of the DSA
muon's segments; it also removes the muon when the two share all of them. Its inputs are the number of shared
segments per PF muon, the number of segments of the DSA muon, and the direction of both muons at their outermost
muon station.

The reference counts shared segments by comparing the hits of the two tracks. Without the hits, our producer uses
geometry (full statement in [`cmssw/README.md`](cmssw/README.md)):

- `nSegments` from the hit pattern of the DSA track: DT stations with valid hits, plus ceil(valid CSC hits / 6)
  summed over CSC stations.
- A segment match of a PF muon counts as shared when the DSA track, propagated to that chamber, passes within
  abs(dx) < 3 cm x s and abs(dy) < 5 cm x s of it, in a station where the DSA track has hits. Two definitions were
  tested: **fixed windows** (s = 1) and **pT-scaled windows** (s = max(1, 20 GeV / pT of the DSA muon)), called
  scaled windows below. Above
  20 GeV the two are the same. The scaled windows can only add shared segments, so they remove every muon the
  fixed windows remove.
- Outer directions from the propagated track at the outermost station with hits. For the PF muon this is the
  global track propagated from the vertex, where the reference has the measured direction of the outer track.

The first five PF muons of the event are tried, as in the AOD-based producer. In production the columns are written
under the standard names, so the processor reads them without any change.

## 3. The test

**Protocol.** The fixed-window definition was tuned on two samples (one file of 2024 signal and central
TTALPto2Mu with ctau 100 mm) and committed (2da1fcd0) before it was run on anything else. Its first pass over
samples held back for testing met the agreement requirements but left more duplicates on 2022-23 data than the
pass threshold allows. A pT-dependent window was then studied on those samples, so they became development samples.
The scaled-window definition was then committed together with its evaluation code (13 files, sha256 in
`frozen_test/tools.sha256`), the pass and fail thresholds, the list of test files and the rule for choosing
between the two definitions. Only after that were the test files read with the two definitions. A requirement that is
not met is reported as not met; no threshold was moved.

Limits of that protocol:

- The test files are not all new samples. The five signal files are further jobs (statistically independent
  events) of mass points that also have a development file, and the TTALPto2Mu test events are four other lumi
  sections of a dataset that has development lumi sections.
- The 2022F and 2023D pairs had been read once before the definition was fixed, by the column comparison of
  section 1: DSA columns and the reference's own decisions, nothing of either definition.
- The results come from the first pass over each file with the committed code. The files were read again
  afterwards to verify the numbers and to study the muons that differ.
- The per-Lxy-bin clause of the agreement requirement was evaluated after the test, by a script that is not one
  of the 13 (`frozen_test/results/g3a_lxy_bins.py`).

**Samples and references.**

| sample | events | reference |
|---|---|---|
| five files of collimated 2024 signal: 4mu and 2mu2e, m(Bs) 1000 GeV, m(Zd) 0.25 and 1.2 GeV | 5 x 200 | EXONanoAOD of the same chain job (from AOD), segment count corrected |
| central TTALPto2Mu, ctau 1000 mm, m(ALP) 7 GeV, four lumi sections | 4,183 | the AOD-based producer run on the AODSIM of the same events |
| data, Muon0 Run2024I, run 386604, lumi section 223 | 7,900 | the AOD-based producer run on the AOD of the same events |
| data, Muon Run2022F, one file | 45,201 | stored columns of the private 2022-23 LLPNanoAOD (section 5) |
| data, Muon0 Run2023D, three files | 29,836 | stored columns of the private 2022-23 LLPNanoAOD (section 5) |

Data were read at object level only: counts of DSA muons kept and removed. No event selection was run on data.

**Results**, scaled windows, with the fixed windows in brackets where they differ. "Kept next to a PF muon" counts
the selected DSA muons that survive the cut and have a good PF muon within dR < 0.4: the population in which a
surviving duplicate would sit.

| sample | selected DSA muons | same decision as the reference | reference removes, rebuilt keeps | reference keeps, rebuilt removes | kept next to a PF muon: rebuilt / reference |
|---|---|---|---|---|---|
| collimated signal, five files | 1,547 | 1,537 = 99.35% (1,536) | 3 (4) | 7 | 358 / 362 (359) |
| TTALPto2Mu | 3,900 | 3,892 = 99.79% | 7 | 1 | 279 / 273 |
| data 2024I | 5,101 | 5,092 = 99.82% (5,090) | 9 (11) | 0 | 65 / 62 (67) |
| data 2022F | 28,787 | 28,697 = 99.69% (28,678) | 76 (97) | 14 (12) | 386 / 345 (409) |
| data 2023D | 20,405 | 20,361 = 99.78% (20,349) | 36 (48) | 8 | 308 / 292 (320) |

Against the requirements fixed beforehand (full text in `frozen_test/README.md`):

- Decision agreement of at least 99% on signal and on the same-event 2024 pairs: met on every sample. These are
  point estimates: the 95% interval of the five signal files together is 98.81 to 99.69%, so it includes the 99%
  line (TTALPto2Mu: 99.60 to 99.91%; 2024I: 99.67 to 99.92%). Per signal file the agreement is 99.06 to 99.72%
  for the scaled windows; the fixed windows are at 98.78% on the 2mu2e file. The requirement also asks for 98%
  in every Lxy bin with more than 500 muons. Only TTALPto2Mu has such bins (three, at 100%, 100% and 99.65%),
  and the five signal files added together have one (99.43%).
- At least 99% of the reference-removed muons also removed: met on TTALPto2Mu (99.67%) and on the three data
  samples (2024I 99.81%, 2022F 99.73%, 2023D 99.82%).
- Generator truth on simulation: the rebuilt cut removes 914 of 998 true duplicates on the collimated files where
  the reference removes 911, and keeps 488 of 524 distinct muons where the reference keeps 489. On TTALPto2Mu:
  2,062 against 2,065 of 2,189 duplicates removed, 1,569 against 1,566 of 1,596 distinct muons kept. Met pooled and
  on four of the five files; on one file the rebuilt cut keeps 92 of 101 distinct muons against 94.
- Processor yields within 2% of the reference: 118 against 118 events (4mu) and 37 against 37 (2mu2e) over the
  five files. Per file two 4mu yields differ by one event (22 against 23, 33 against 32), which is more than 2%
  of a yield of 23 or 32 events.
- Kept next to a PF muon, at most 1.10 times the reference (fail above 1.5): met on TTALPto2Mu (1.022) and on
  2023D (1.055 +- 0.019). On 2022F the ratio is 1.119 +- 0.024, between pass and fail. On 2024I it was not
  evaluated because the reference count is below 100 (65 against 62). The three data samples together give
  759 / 699 = 1.086 +- 0.014 for the scaled windows and 796 / 699 = 1.139 +- 0.017 for the fixed ones.

Nothing fails. For the scaled windows four results fall between pass and fail: the truth requirement on one
signal file, the 4mu yield on two signal files (one event each), and the 2022F ratio.

**Choice between the two definitions.** The rule fixed beforehand has two conditions. (a) For no requirement and
no test sample (for the collimated signal: for no file and not for the five files together) is the result of the
scaled windows worse than that of the fixed windows on the same muons; "met" ranks above "between pass and fail",
which ranks above "fail". (b) Summed over the three test data samples, the count of muons
kept next to a PF muon is smaller for the scaled windows by more than twice its uncertainty, the uncertainty
being the square root of the number of muons counted with one definition and not with the other. Both hold. Of
the 35 results (one per requirement and sample) fixed in advance, two have no pass or fail (no 4mu events on the
2mu2e file; the ratio on 2024I, not evaluated). Of the other 33, none is worse for the scaled windows and one is
better (the agreement on the 2mu2e file). The count
falls from 796 to 759: 37 muons are kept by the fixed windows only and none by the scaled windows only, against
twice the uncertainty of 12.2. The scaled windows are therefore the definition proposed here. The rule has
little power: any wider window that removes a few more muons meets its second condition, and on simulation the
two definitions differ on one muon of 5,447, so the first condition was hardly tested there. Support from outside
the rule: the reference also removes 35 of those 37 muons.

**Where the remaining differences come from** (`frozen_test/results/discordant_muons/`):

- The outer direction of the PF muon. The reference has the measured direction of the outer track, our producer
  propagates the global track from the vertex. For good PF muons of 5 to 10 GeV the two differ by a median of
  0.060 and by more than the cut value of 0.1 for 24% of them; above 10 GeV the median is 0.009 and 0.5% are
  above 0.1 (137,946 PF muons of the four 2022-23 pairs, `pf_outer_medians.txt`). All 8 differences on
  TTALPto2Mu (PF muons of 10 to 30 GeV) and 7 of the 9 on 2024I (5 to 10 GeV) are muons where the shared count
  agrees and the rebuilt direction falls on the other side of the 0.1 cut. This points to a better definition,
  which would be a third one and would need its own test files.
- The shared count. The scaled windows recover two 10 GeV DSA tracks of 2024I whose PF muons have 32 and 51 GeV.
  No common cause was found for the count differences that remain.
- On 2022F, 76 muons are removed by the reference and kept by the rebuilt cut. When the rebuilt cut is given the
  reference's inputs, the reference's decision comes back for 36 of them with the reference's shared count only, for
  25 with its outer directions only, and for 15 with either of the two (2023D: 9, 20 and 7 of 36;
  `cause_split.txt`). In all 25 direction-only cases of
  2022F the PF muon that removes the DSA muon in the reference is below 10 GeV.

The truth labels on the collimated files are fragile. For 97.6% of the selected DSA muons both generated muons of
the pair lie within 0.3, so the class is decided by the reconstructed charge of the DSA muon (measured during the
verification of the test; that output was not kept). The reference itself removes only 91% of the true
duplicates there.

The scaled-window decisions of the test were computed by the evaluation code in `frozen_test/tools/` from a
diagnostic table written by our producer. The producer's own implementation of the scaled windows, as used in
production, was compared with that code afterwards (`frozen_test/maker_closure/`). None of 182,643 DSA muons of six
development samples and none of 269,422 of the nine test samples (88,120 events) differs in a slot or a segment
count, and no (DSA muon, slot) pair lies on the other side of 0.1 in dR_outer. As a check of the comparison itself,
it reports differences on a file made with a scale of 30 and on a file set with half of the events missing.

## 4. Cost and layout of a production

Our configuration: the standard NANO step of CMSSW_16_0_10 plus the two rebuilt tables, the extended PF muon
columns and, on simulation, the generator vertex columns. CPU per event on one thread, initialisation excluded
(`probes/production_cost/`; the second 2024 data file and DYto2Mu are in its `check/`):

| input | standard NANO | our configuration | the same with a trigger filter |
|---|---|---|---|
| 2024 data (two files, 20,000 and 10,000 events) | 0.026, 0.020 s | 0.030, 0.025 s | 0.006 to 0.009 s |
| 2024 TTto2L2Nu, DYto2Mu | | 0.053, 0.039 s | 0.013, 0.018 s |
| 2022D and 2023C data, 22Sep2023 MiniAOD | | 0.123, 0.143 s | 0.013 to 0.028 s |

- The EXO flavour costs 1.01 s per event on the same 2024 data file. Our output is 2.4 kB per data event.
- 2022-23 inputs cost four to five times more because the era modifier needed to read the 22Sep2023 MiniAOD in
  this release (`run3_nanoAOD_pre142X`) runs PUPPI, the jet clustering and the taggers again.
- With one input file per job and 500 slots: all 2024 muon data unfiltered take 30,000 CPU-hours (2.9 days,
  8 TB). The 2024 data and background simulation together take 166,000 CPU-hours unfiltered (16 days) and 44,000
  to 46,000 with a trigger filter on both (about 5 days, 6.1 to 6.8 TB). The sizing script (`sizing.py`) gives
  every background sample the filtered cost of TTto2L2Nu, which makes 41,000 to 43,000 CPU-hours and 4.8 to
  5.5 TB. DYto2Mu, a quarter of the background events, passed the four-path filter in 29.7% of the first 5,000
  events of one MLL-50to130 powheg file, against 8.6% for TTto2L2Nu. Applied to all 2.24 billion DYto2Mu events
  this adds about 3,300 CPU-hours and 1.3 TB (the check job writes about 960 bytes of event data per event read,
  against 389 for TTto2L2Nu). The madgraph samples (69% of the DYto2Mu events) and the 10 to 50 GeV bins (29%)
  were not measured, and no DYto2Mu job ran with the second filter (any `HLT_DoubleL2Mu*` path), so the same
  increment is used at both ends of the range. Unfiltered data with filtered simulation take about 68,000
  CPU-hours (7 days, 13.5 TB). All of Run 3, data and background, with the filter: 97,000 to 107,000 CPU-hours
  before that DYto2Mu correction, with the Summer22, Summer22EE and Summer23BPix simulation given the cost
  measured on Summer23 (those campaigns were not timed in this configuration).
- The days assume 500 slots held throughout, a wall-clock to CPU ratio of 1.10 (the unfiltered QCD job, which
  read its input remotely) and 120 s of overhead per job. The twelve filtered jobs that read remotely gave 1.02
  to 1.37, with a median of 1.14, and one of them 2.67. Reading the 997 TB of 2024 input once takes 11.5 days at
  1 GB/s and 23 days at 0.5 GB/s, so the read rate, which was not measured, can bound the production where the
  CPU does not. About 29% of the 2024 muon data (file-level placement) and about 41% of the background
  simulation (dataset-level placement, DAS queries not kept) are not on FNAL disk, so roughly 385 of the 997 TB
  would be read from other sites. CRAB was not tried in this test (it ran the 2024 production, `s5/crab/`).
- A trigger filter on simulation is valid only with the generator weights summed before the filter, and
  only for uses that apply the trigger anyway. It removes the denominator of a trigger efficiency measured in
  simulation. Three pieces are missing for it. The filter is not an option of the job script: the cost jobs used a
  configuration fragment (`make_g5_cfgs.py`). The job wrapper `cmssw/run_job.sh` fails a job whose output holds
  fewer events than its input, as every filtered job does. And the normalisation needs a number per sample. The
  processor normalises by the `genWeight` sum of the events it reads divided by the sample's `skim_factor`
  (`scaled_sum_weights` in `sidm/tools/sidm_processor.py`; the 2018 skims carry one per sample in
  `sidm/configs/ntuples/`). A filtered sample therefore needs `skim_factor` set to the fraction of the
  generator-weight sum that passes the filter, which the job has to record and which nothing computes yet. With the
  default of 1.0 the sample is normalised to the filtered sum without a warning: 3.4 times too high for DYto2Mu at
  the 29.7% measured above, 11.6 times for TTto2L2Nu at 8.6%. Since 2026-12-13 the job script has the filter and,
  on simulation, the weights path (`make_nano_job.py --hlt-paths`), and `s5/crab/skim_factor.py` computes the
  `skim_factor` of a filtered sample from its files; a filtered job runs through CRAB (`s5/crab/`), as `run_job.sh`
  still fails it.
- A trigger filter on data of the four analysis paths alone removes the events that the efficiency measurements
  use: the Z tag-and-probe sample of the 2018 measurement is selected with `HLT_Mu37_TkMu27` on unskimmed 2018C
  DoubleMuon data (campaign `condor/campaign_configs/dsa_prompt_data_v1.yaml` of the group's open pull request for
  that measurement, 2026-12-11; `HLT_IsoMu24` enters there as an alternative trigger), not with the analysis paths. A data filter would have to be the OR of the analysis paths and those reference paths;
  its pass rate was not measured.
- One output file per input file does not fit the group area: `/eos/uscms/store/user/lpcmetx` had about 71,000
  of its 1.5 million files free on 2026-11-24 (quota printout, not kept), and the 2024 data and background are
  320,000 input files. The job script takes several input files per job (`--inputs`), which lowers the count; a
  stage-out, merge and bookkeeping step did not exist at the time of this test. In the 2024 production CRAB did
  the stage-out with up to 400 input files per job, and `s5/crab/scan_outputs.py` and `make_locations.py` the
  bookkeeping; nothing is merged.

### Columns added after the test (2026-12-07)

Asked for by the analysis after the test. The production layout now also writes (list and doc strings in
[`cmssw/README.md`](cmssw/README.md), "Output"):
- `Electron_mvaFall17V2Iso`, `Electron_mvaFall17V2noIso` and their `_WP80`, `_WP90`, `_WPL` flags under their 2018
  names, among them the `Electron_mvaFall17V2noIso_WPL` that the cut `MVANonIsoWPL` reads (section 7, item 6);
- the time of the PF muons (`Muon_time*`, `Muon_rpcTime*`) and of the DSA muons (`DSAMuon_time*`,
  `DSAMuon_rpcTime*`, from the displaced PAT muon linked to the DSA track);
- the PF candidates of the AK4 jets, through the option of standard NANO for them: they join the AK8 candidates in
  `PFCand`, with `JetPFCand` pairing each jet with its candidates.

`Muon_numberInnerHitsMissing`, also asked about, was already written; it is 0 for a muon without an inner track
too, so it is read for tracker or global muons only. On the same events of six MiniAOD files (2022F, 2023D and 2024F
data, DYto2Mu, two signal points) every column outside `PFCand` and `FatJetPFCand` is identical to the output of
the configuration tested above, and the new columns are filled in all three years
([`probes/analysis_columns/`](probes/analysis_columns/README.md)). The output grows by about 0.5 kB per data event,
measured on 300-event files; the sizes and production totals above were measured before and do not include it.

On 2026-12-08 `TrigObj` gained the HLT muons of the four paths of the trigger selection (bits 32 to 35 of
`TrigObj_filterBits`), which standard NANO and EXONanoAOD leave out. On the same six files no branch outside
`TrigObj` changes, and per event and path the new rows equal the HLT objects that MiniAOD holds, apart from objects
closer than ΔR = 0.001, which NANO merges into one row (two events of the 4mu signal). `TrigObj` grows by 1 to 2
bytes per data event ([`probes/trigger_objects/`](probes/trigger_objects/README.md)).


## 5. 2022 and 2023

Our configuration runs on the 22Sep2023 MiniAOD data of 2022 and 2023 in CMSSW_16_0_10, and the test above
includes one data sample of each year. For the central simulation of those years the cost was measured on one
Summer23 TTto2L2Nu file, and one DYto2Mu file of each of the four campaigns went through the job script (next
paragraph). The cross-cleaning decisions of central simulation were compared with a hit-based reference later, on
18 file pairs of Summer22 and Summer23 (section 8); Summer22EE and Summer23BPix were not.

The job script `make_nano_job.py` has two sets of simulation settings (`--kind` values) for these years. The
`*_sidmchain` settings carry the era and the global tags of our private signal production and are for its
MINIAODSIM only. Each was run on the 200-event signal file of its era (development files); for none of the 3,326
DSA muons does the output differ from the offline evaluation code in a match slot or a segment count
(`frozen_test/maker_closure/own_closure2_era.log`). The `*_central` settings carry the era list (with `run3_nanoAOD_pre142X`) and the tags of central NanoAODv15 and are for central
MiniAODv4. Each was run on one DYto2Mu file and compared with the central NanoAODv15 of the same events
(tables in `validation/records/`):

| `--kind` | events | shared branches | equal | unequal |
|---|---|---|---|---|
| `mc2022_central` | 743 | 2,022 | 1,985 | 37 |
| `mc2022EE_central` | 2,000 | 1,885 | 1,859 | 26 |
| `mc2023_central` | 2,000 | 1,968 | 1,944 | 24 |
| `mc2023BPix_central` | 2,000 | 1,968 | 1,928 | 40 |

The 77 shared `Muon` branches are equal in 2022 and 2022EE; one value of `Muon_pnScore_prompt` (2023) and four
of `Muon_pnScore_tau` (2023BPix) differ, by less than 1e-37. The other unequal branches are ParticleNet outputs,
areas and masses of jets (up to 5% of the jets; the largest change of a score is 0.22), tau scores in two of the
files, a generator photon mass and two generator-level collections whose multiplicities differ (`GenProton`,
`TrackGenJetAK4`); the releases differ (CMSSW_16_0_10 here). The differences per branch, in absolute value,
are in `frozen_test/maker_closure/own_checks/` (a second comparison of the same files). The cross-cleaning
columns of these four outputs have nothing to be compared with; the comparison with a reference was made on other
files (section 8).

For data, the test ran with the release default global tag (`150X_dataRun3_v8`), where central NanoAODv15 used
`150X_dataRun3_v5`. The two tags differ in two jet-correction records only (`conddb diff`), not in the muon
alignment, and the two data test samples made with either tag are equal in every branch (1,853 and 1,934
branches). The job script uses `150X_dataRun3_v5` for these years (see [`cmssw/README.md`](cmssw/README.md)).

The alternative for those years is the private LLPNanoAOD data published in DBS phys03 (`LLPnanoAODv1`;
presumably the data of EXO-25-022, which no document read for this study confirms). Measured in
`probes/llpnano_2022_2023/`:

- On four pairs of files it holds the same events and DSA muons as the central MiniAOD, with the `Muon`
  kinematics equal within the NanoAOD storage precision, and its `nSegments` is the DT plus CSC count the
  analysis expects. The processor, with a patch for the absent `Photon_mass`, ran on four of its simulation
  files; on data only the objects were built, and `rho_PFIso` is not built on any of these files (the branch
  has another name). One of the seven LLPNanoAOD files of the pairs was written again at its site after its
  DBS record was made (`probes/llpnano_2022_2023/README.md`, Caveats); its events are in the comparison.
- It covers 0.98 of the golden luminosity of each year by a pileup-JSON proxy (brilcalc was not run). Missing:
  DoubleMuon 2022 up to run 356386 and 2023B, about 0.6 fb^-1 each.
- Two datasets hold duplicated events. A golden-JSON mask does not remove them; a list of 492 files to drop does.
- The 96,557 files (4.94 TB) belong to another analysis. DBS names one origin site, T2_DE_DESY, for every
  block and DAS finds no Rucio replica record, so no second copy is known. The commit of the code that made
  them is not recorded in the files.
- Its simulation is incomplete for this analysis: QCD and TT samples exist, DY has 10,000 to 21,000 events per
  campaign (`probes/datasets_and_triggers/results/summary.md`). With this option the 2022-23 simulation would still
  be made from MiniAOD.

## 6. Signal

Our existing signal (v2) was kept as EXONanoAOD only, so our producer cannot run on it. It does not need to: every
cross-cleaning input of those files equals the reference, except `nSegments`. The central
`DSAMuonTableProducer` (CMSSW_16_0_10 for this production; the same in every release, below) tests the DT
condition twice, so `nCSCSegments` equals `nDTSegments` and `nSegments` is twice the DT count, 0 for a DSA muon
with CSC segments only. The correction proposed here is one line in the processor,
`nSegments = nDTSegments + ceil(trkNumCSCHits / 6)`, for EXONanoAOD only. It is not in the
processor on main; in this study it is applied by `frozen_test/tools/run_proc_alias.py`. Measured in
`probes/signal_columns/`:

- With the corrected count the decision of the cut equals the reference on 674 of 674 selected DSA muons of one
  2024 signal sample of 300 events.
- On 2018 signal LLPNanoAOD, where the stored count is right, the same formula gives the decision of the stored
  count for 159,150 of 159,155 selected DSA muons (18 samples). Twice the DT count would change 2,755 of them
  (2,666 when the PF muons must also pass the `eta-phi_veto` cut of the 2018 selection).
- Uncorrected, the error moves 0 to 2 selected events per file of 200 or 300 events, in both directions. Over
  eight 2024 signal files the 4mu and 2mu2e sums are unchanged at 200 and 36.

Every central EXONanoAOD dataset in DAS on 2026-12-03 (41, all simulation) has the error, and the producer is the
same file, with the error, in all 27 releases on cvmfs that have it (CMSSW_16_0_9 to 20_1_0_pre6, two of them
patch releases) and on master.
Rerun on 3,973 events of a central AOD file (four of its eight lumi sections), the release reproduces the
`DSAMuon` table of the central file in all 56 columns, and the one-line fix of the producer changes only
`nCSCSegments` and `nSegments` of that table; the correction above gives the fixed `nSegments` for 13,127 of
13,240 DSA muons and is one or two lower for the other 113 (`probes/exonano_nsegments/`). The same correction
applies to any EXONanoAOD made with this producer, data included. A search of the cms-sw/cmssw issues and pull
requests on 2026-12-03 found no report of the error. It was reported with the fix on 2026-12-08
(cms-sw/cmssw#52768 for master, #52767 for 16_0_X; both open on 2026-12-11).

Data made from MiniAOD and signal made from AOD then differ in how these columns are computed. That difference is
what section 3 measures on signal: 10 of 1,547 muon decisions and equal yield sums on the five test files; on the
22,400 events read after the test, 83 of 24,813 decisions and a 4mu yield about 1% lower with the rebuilt columns
(858 against 865, and 677 against 686 with the selection of main), 2mu2e unchanged. Both selections give a lower 4mu yield. A
paired comparison of the same 22,400 events made in the group with separate code (branch `run3_task3` of the fork
`sathabbott/SIDM`, at d0bcd803, with its own region definition) finds 659 events in its nominal region A in 4mu with
the AOD-level columns and 650 with the rebuilt ones, and repeats the comparison on seven further mass points
generated for it. Which of the two sets of columns is closer to the truth there is not established (section 8): in
all 9 events lost on the 22,400 events (9 of 10 with the selection of main), the decision differs for one DSA muon
next to one PF muon of a dark photon, where only a charge-based truth label speaks (`link_comparison/`). With the signal kept
as EXONanoAOD and the data made from MiniAOD, the difference is a correction to the 4mu signal yield of about 1%,
with its uncertainty, to be measured per signal point.
Making the signal again with MINIAODSIM kept would remove the difference at 65,000 to 80,000 core-hours for
2024, or 320,000 to 400,000 for five eras (0.017 to 0.021 core-hours per event in the two private productions;
their job records are not kept here). The MINIAODSIM of the present chain job carries the process name `NANO`,
so our producer has to run on it under another process name.

## 7. For the group to decide

1. Whether Run 3 ntuples are made from MiniAOD, and for which samples: the data alone, with the background taken
   from the central EXONanoAOD production if it delivers the samples in time, or data and background. If so: whether
   the data are filtered (unfiltered 2024 data take 2.9 days at 500 slots; a filter has to keep the reference paths
   of the efficiency measurements), and which trigger filter the simulation gets (a filter needs the job script
   option, the wrapper change and the normalisation factor per sample of section 4).
2. 2022 and 2023: ntuples made from MiniAOD as well (one ntuple flavour, four to five times the CPU per event, cross-cleaning of
   central simulation checked against a reference for Summer22 and Summer23 only) or the private LLPNanoAOD for data (available now, two flavours in
   one analysis, files of another analysis with no known second copy, simulation made from MiniAOD
   anyway).
3. Signal: keep v2 with the corrected `nSegments` and a correction per signal point for the different
   cross-cleaning inputs (section 6), or make it again with MINIAODSIM kept, so that signal, data and background
   share one definition. This is tied to item 6: v2 has no `Electron_mvaFall17V2noIso_WPL`, so keeping the 2018
   electron identification means making the signal again.
4. Whether the effect of the surviving duplicates on the background is measured before a production or in
   parallel with it (section 8).
5. The `nSegments` error of the central producer was reported upstream with a fix on 2026-12-08
   (cms-sw/cmssw#52768, backport #52767; both open on 2026-12-11). Still to report: the unfilled
   `Muon_trkNumPixelHits` and `Muon_trkNumTrkLayers` of `MuonExtendedTableProducer` (section 8).
6. The electron identification of the lepton-jet sources: the cut `MVANonIsoWPL` reads
   `Electron_mvaFall17V2noIso_WPL`, which Run 3 NanoAOD does not write (it has the Winter22 WP80 and WP90 only),
   EXONanoAOD included. Since 2026-12-07 the ntuples made from MiniAOD write it (section 4): the Run 3 NANO step
   computes this Fall17V2 identification but does not write it. It is a Run 2 training, and EGM gives no Run 3
   support or scale factor for it (the analysis had no scale factor for it in 2018 either). The choice is between
   keeping it in Run 3 and moving to a Winter22 working point.
7. The pixel-hit column of the displacement cut (first item of section 8): the processor reads
   `Muon_numberOfValidPixelHits` on EXONanoAOD-format ntuples, or the ntuples made from MiniAOD also fill
   `Muon_trkNumPixelHits` as LLPNanoAOD does, or both. Only the first covers the existing signal.
8. The Run 3 form of the custom photon identification: which cuts of the Run 3 bitmap stand in for the two that the
   2018 selection leaves out (second item of section 8).
9. The eta-phi veto of the object selections (`eta-phi_veto`: -0.1 < eta < 1.4, 0.4 < phi < 0.8, on electrons,
   photons, PF and DSA muons). It was introduced for 2018 and is applied in every year: dropped, or defined again
   per era.

The other changes the processor needs before it runs on Run 3 ntuples are in section 8.

## 8. Not established

- The displacement cut of the muon-type lepton jets in Run 3 (found 2026-12-11). The cut `displaced` asks for at
  most 2 pixel hits on every muon of the lepton jet and reads `Muon_trkNumPixelHits`; `inverse displaced`,
  `reverse_displaced`, `pf_pixelhits <= 2` and the PF-muon cut `trkNumPixelHits <= 2` read the same column, and
  so do 35 histograms (25 named for pixel hits, the 8 2mu2e mass histograms split by pixel hits, and 2 of the PF
  muons of lepton jets); `Muon_trkNumTrkLayers`, the other unfilled column, is read by 7 of them and by 28 other
  histograms. The central
  `MuonExtendedTableProducer` (CMSSW_16_0_10 and 16_0_11) declares that column and `Muon_trkNumTrkLayers` with -1
  and never assigns them, and our producer follows it. Both are -1 for every muon of the v2 signal, of a central
  2022 EXONanoAOD sample made with CMSSW_16_0_11 (10,724 of 10,724 muons) and of the ntuples made here; the 2018
  LLPNanoAOD and the private 2022-23 LLPNanoAOD fill them (the second checked on a 2022F file, which has no
  `Muon_numberOfValidPixelHits`). With -1 the cut passes every muon-type lepton jet and
  `inverse displaced` none. The column that is filled in EXONanoAOD and in our ntuples is
  `Muon_numberOfValidPixelHits`, the valid pixel hits of the inner track. On the 2022F data pair of section 3 it
  equals the `Muon_trkNumPixelHits` of the LLPNanoAOD of the same events for all 83,421 muons, except that a muon
  without an inner track has 0 where LLPNanoAOD has -1 (2,496 muons), which none of these cuts tells apart. Read in
  its place on the 22,400 events of eight 2024 signal points (reference columns, selection of main at 727bca88, raw
  events), the signal-region channels select 382 events instead of 611 (`4mu_sr`) and 62 instead of 71
  (`2mu2e_sr`); the channels `4mu` and `2mu2e`, which do not have the cut and which every yield of this study
  comes from, are unchanged at 686 and 182
  ([`probes/selection_inputs_run3/`](probes/selection_inputs_run3/README.md)). Seven of the eight points have a
  mean transverse decay length in the lab of 3 m (proper decay length times the `labframe_factor` of
  `sidm/configs/signal_grid.yaml`) and one has 30 cm; that one carries 178 of the 229 events lost in `4mu_sr`. The
  size follows the decay length, as the cut intends. On three mass points of the v2 signal at the five lifetimes of
  the grid (36,000 events, same probe), the signal region with the filled column keeps 1 of 840 and 0 of 894 events
  (4mu) and 3 of 72 (2mu2e) at 0.3 cm, 4 to 23% at 3 cm, 58 to 75% at 30 cm and 81 to 94% at 150 and 300 cm. In
  the same files the two PF muons of a dark photon both have at most 2 hits in the filled column for 3% of the
  decays within 2.5 cm of the beam line, 20% between the first and the second barrel layer, 81% between the second
  and the third and more than 95% beyond; the stored column is -1 for all 56,339 PF muons matched to a
  dark-photon muon in these files. A Run 3
  signal-region yield computed with the stored column has the cut passing everything. In 4mu a ranking of signal
  points made with it puts the shortest lifetimes first; in 2mu2e, where the electron-type lepton jet has its own
  displacement cut, it raises the yield at 0.3 cm 24-fold (72 events against 3) and the 30 cm point stays first. Not done: background, data, and the regions that invert
  the cut. A scan of every column of eight Run 3 files (v2 signal, central EXONanoAOD, our job) for columns that
  hold one value finds no other unfilled column among those the selection reads. Against the 2018 LLPNanoAOD the
  only other column of that kind is the `isDSAMuon` flag of the refitted-track tables of EXONanoAOD (0 for every
  track, DSA legs included), in tables the processor does not read and our job does not make (same probe, last
  section).
- The custom photon identification in Run 3 (found 2026-12-11). `'Custom Cutbased'` reads
  `Photon_vidNestedWPBitmap` through `select_numbersPhoton` (`sidm/tools/utilities.py`), which has the bit
  positions of the 2018 bitmap written in (Fall17V2: H/E at bits 4-5, sigma_ietaieta at 6-7, then the charged,
  neutral and photon isolations) and leaves out sigma_ietaieta and the photon isolation. The Run 3 bitmap
  (RunIIIWinter22V1) has sigma_ietaieta at bits 4-5 and H/E at 6-7, then the charged, ECAL-cluster and HCAL-cluster
  isolations. Read with the 2018 positions, the cut requires sigma_ietaieta and the ECAL-cluster isolation and
  leaves out H/E and the HCAL-cluster isolation. Of the 1,911 photons with pT > 20 GeV, |eta| < 2.5 and no pixel
  seed in the 13 files of the two 2mu2e points, 1,402 pass as coded and 1,380 with the Run 3 positions (leaving out
  sigma_ietaieta and the ECAL-cluster isolation); the decision differs for 130 of them (6.8%). At event level the
  change is a few events in either direction (`2mu2e` 182 to 187, `2mu2e_sr` 62 to 61; same probe). The processor
  needs a bit map per era, and the group a choice of the Run 3 cuts (section 7, item 8).
- The yield of the search selection on Run 3 ntuples of either kind. The processor ran here with three changes
  (`frozen_test/build/pkg_provenance.txt`: placeholder luminosities, a guard for the absent `Muon_dsaMatch*`, a
  zero mass for photons, which have no `Photon_mass`). The package was that of commit 27598a2d, whose selection
  is that of main at de6c7aec. The runs were repeated afterwards with the package of main at 727bca88
  ([`selection_on_main/`](selection_on_main/README.md)): it needs the same three changes to run, and no other. Its
  selection has, among other changes, the MET filters in the base selection. With it the processor selects 686
  (reference columns), 679 (fixed windows) and 677 (scaled windows) of the 22,400 events read after the test in 4mu and
  182 with every set of columns in 2mu2e, against 865, 860, 858 and 149 before. The MET filters remove 873 of the
  10,523 triggered events; of all 22,400 events 1,165 fail at least one of the ten flags, 1,132 of them
  `BadPFMuonDzFilter`. This is not particular to Run 3: on the 2018 signal ntuples of the same ten samples that
  flag fails for 8.3% of the triggered events, against 8.5% here. There `HBHENoiseIsoFilter` fails as well, for 14
  and 17% of the triggered events of the two displaced 2mu2e samples; it fails for no event of the 2024 files
  (table in `selection_on_main/README.md`). How much of the change in the yields each change of the selection
  accounts for was not traced. In every run, with either package, it skipped the electron identification
  `MVANonIsoWPL` (Run 3 NanoAOD has no `Electron_mvaFall17V2noIso_WPL`) and did not build `bs`, `met` and
  `rho_PFIso` (`BS`, `MET` and `fixedGridRhoFastjetAll` are absent or named otherwise). The processor skips, with a
  warning, an object it cannot build and every cut that needs it. In the channels run here the only cut skipped is
  `MVANonIsoWPL` (the same four warnings in all 32 runs of `probes/selection_inputs_run3/`). `bs` is needed by the
  cut `|rho| < 0.02 cm` on the primary vertex, which no channel of `sidm/configs/selections.yaml` uses on main, and
  by the `dxy` the processor computes for objects that have a vertex and no stored `dxy` (generator-level
  particles). The runs also had the corrections switched off (`corrections=None`; `sidm/configs/corrections.yaml` has a 2018 block
  only). Both sets of columns were
  treated alike, so the comparison of section 3 stands. The processor was not run on Run 3 data. There it would
  stop first where it loads the golden JSON (`sidm/tools/sidm_processor.py`): when these runs were made,
  `sidm/configs/run_periods.yaml` named one for 2018 only (it now also has the lumi mask and luminosity of the 2024
  ntuples, `s5/crab/README.md`, and none for 2022 and 2023). On ntuples without `MET` it would stop next
  where it takes the event weights from `met`. The processor logs are not kept here. The electron
  identification, `rho_PFIso`, the photon mass, the golden JSON and the corrections concern every Run 3 ntuple.
  `met` is a matter of names: the NanoAODv15-based ntuples (ours and EXONanoAOD) call the table `PFMET`, the
  LLPNanoAOD of 2022-23 `MET`. The beam spot is not. NanoAODv15 writes `BeamSpot` with z and its width only
  (`BeamSpot_z`, `_zError`, `_sigmaZ`, `_sigmaZError`, `_type`), where LLPNanoAOD has `BS_x`, `BS_y` and `BS_z`; a
  rename gives the processor no x and y. The ntuples made from MiniAOD could carry them from `offlineBeamSpot`,
  which MiniAOD keeps; EXONanoAOD as produced cannot. `Jet_jetId`, which the cut `tightID` of the jets and b-jets
  reads in the two top-pair control-region channels (`ttjets_2j2btag`, `ttjets_4j2btag`), is not written by
  NanoAODv15 either (the LLPNanoAOD of 2022-23 has it); the energy fractions
  and multiplicities it is computed from are.
- The cross-cleaning decisions of central Summer22EE and Summer23BPix simulation against a reference. Summer22 and
  Summer23 were compared after the test, on 18 file pairs of central MiniAODv4 and the private LLPNanoAOD of the
  same events (DYJetsToLL M-50 of both campaigns, TTto2L2Nu and QCD MuEnriched 50-80 of Summer22;
  [`link_comparison/`](link_comparison/README.md)). Of the 62,786 selected DSA muons that duplicate a PF muon by
  generator matching, the rebuilt cut removes 62,247 and the hit-based reference 62,266; of the 624 that do not, it
  keeps 555 and the reference 554. The four `*_central` settings of the job script each ran on one DYto2Mu file,
  where only the standard NanoAOD content was compared, with central NanoAODv15 (section 5).
- The effect of the surviving duplicates on background yields. At object level it is measured. On the 18
  background file pairs 539 duplicates survive the rebuilt cut and 520 the reference; 406 of the 539 belong to PF
  muons without any segment match, which neither the hit-based reference nor our windows remove (segment identity
  removes 29 of them, 128 with a position cut, and loses most of the distinct muons doing so; `link_comparison/`).
  On 2022F data the rebuilt cut keeps 386 muons next to a PF muon where the reference keeps 345, in 45,201 events.
  On Z -> μμ probes of 2022F the DSA muon of the probe survives for 0.45% of the probes in data and 0.36% in
  simulation (ratio 1.24 [1.15, 1.34]). Through the full selection on the 18 pairs the rebuilt and the reference
  columns select the same events up to 2 of 146,382 (`link_comparison/`); since both keep these muons, that
  comparison does not measure what they add to the background yields.
- Why 2022F and 2023D differ (1.119 against 1.055). The 2023D LLPNanoAOD is the only one of the four made
  directly from the central AOD; the other three were made from a private LLPminiAOD
  (`probes/llpnano_2022_2023/same_event/samples.json`). On 2023D the DSA outer direction of the reference in the
  endcap is closer to the MiniAOD-based one: 2.6% of the muons differ by more than 0.05, against 6.9 to 7.0% on the
  three other pairs. Whether that production or the 2023D conditions make the difference was not tested.
- Why the collimated test files show more disagreements than the development signal files: 11 of 1,547 against
  10 of 4,230 for the fixed windows (p = 0.012), and 10 of 1,547 for the scaled windows. No cause was found.
- Which set of columns is right where the two disagree on signal (section 6: 83 of 24,813 decisions, and a 4mu
  yield about 1% lower with the rebuilt columns in both comparisons made). The truth labels on the collimated files rest on
  the reconstructed charge of the DSA muon (section 3) and cannot decide it. A count per generated dark photon of
  the PF and DSA muons reconstructed for it, and of the DSA muons each cut keeps, needs no label per muon; it was
  not made.
- Signal with short decay lengths. The signal files of the development and of the test have a mean transverse
  decay length in the lab of 30 cm (proper decay lengths of 0.2 to 4.8 mm; 0.2 and 0.96 mm in the test), and those
  read after it 30 cm (one point) and 3 m (seven). The grid also has 0.3 and 3 cm, where most dark photons decay
  inside the pixel detector, the muons are PF muons and a DSA muon is usually a duplicate. They were compared
  afterwards on the 2024 and 2022EE grids, 48 points and 96,000 events each ([`short_lxy/`](short_lxy/README.md)), with
  the requirements of the test: the cut takes the same decision as the reference for 99.74 to 99.82% of the selected
  DSA muons, and all requirements are met in both eras. The rebuilt columns keep 0.66 +- 0.05 point fewer of the muons
  that are not duplicates, and the 4mu yield is 0.2 to 0.3% lower. Why was not studied, and the signal of 2022, 2023 and
  2023BPix was not compared.
- The generated Lxy of `frozen_test/` and `link_comparison/` is the distance from the detector origin, not from the
  generated primary vertex, which lies 0.03 cm from the origin in the 2024 signal and 0.10 cm in 2022EE. This
  matters for the bins below 1 cm. In the test two such bins count, with every decision equal (1028 of 1028 and
  541 of 541 muons), so its result stands; `short_lxy/` uses the corrected distance.
- The ratio of kept muons next to a PF muon on 2024 data. It has no test result: the test sample holds 62 such
  muons in the reference (65 rebuilt), below the 100 the requirement asks for. Together with the 2024D sample on
  which the windows were chosen the two give 166 against 158. A test that needs no reference, the removal of the
  DSA muon of Z -> μμ probes in data against simulation, was made on 2022F only (`link_comparison/`).
- Sustained read rates, and a production at scale of 2022 and 2023 (the 2024 data and background were produced
  through CRAB in December 2026, `s5/crab/README.md`).
- The trigger efficiency in Run 3. The four trigger paths of the 2018 analysis ran unprescaled: per lumisection of
  the golden JSONs they were live at a total prescale of 1 for 99.97% of the 2022, 99.91% of the 2023 and more than
  99.99% of the 2024 luminosity (the luminosity database, and for three 2024 runs that have no trigger table in
  it the trigger bits in data; `probes/trigger_prescales_run3/`, added 2026-12-11). Their L1 seeds are not those of
  2018 (read from the HLT menus kept in CMSSW). In 2018 the seed is `L1_DoubleMu_12_5`, `L1_DoubleMu_15_5_SQ`, `L1_DoubleMu_15_7` or
  `L1_TripleMu_5_3_3`. From 2022 (menu v1.2 on) and in 2023 it is `L1_DoubleMu_15_5_SQ`, `L1_DoubleMu_15_7`,
  `L1_TripleMu_5_3_3`, the low-mass seeds `L1_DoubleMu0er1p5_SQ_OS_dR_Max1p4` and `L1_DoubleMu4p5_SQ_OS_dR_Max1p2`,
  and two seeds on the muon pT measured without the vertex constraint, `L1_DoubleMu0_Upt15_Upt7` and
  `L1_DoubleMu0_Upt6_IP_Min1_Upt4`; `L1_DoubleMu_12_5` is gone. The 2024 menus add `L1_DoubleMu0er1p4_SQ_OS_dR_Max1p4`,
  `L1_DoubleMu{6_Upt6,7_Upt7,8_Upt8}_SQ_er2p0` and `L1_DoubleMu0_{Upt6,Upt7,Upt8}_SQ_er2p0`. Which of these
  seeds were enabled changed during 2023 and during 2024 (same probe): the two `Upt` seeds of the 2022 list were
  off for 14.4% of the 2023 luminosity, the three `L1_DoubleMu0_{Upt6,Upt7,Upt8}_SQ_er2p0` seeds came on after the
  first 7.9% of 2024, `L1_DoubleMu0er1p5_SQ_OS_dR_Max1p4` was on for 35% of 2024, and
  `L1_DoubleMu{6_Upt6,7_Upt7,8_Upt8}_SQ_er2p0` were never enabled. In simulated 2024 signal the seeds that changed
  carry at most 1.1% of the events passing the paths, and the three seeds shared with 2018 alone accept more than
  98%, so the seed list by itself is a percent-level effect. The L2 filters
  of the four paths have the same settings in the 2022, 2023 and 2024 menus (the frozen menus
  `HLTrigger/Configuration/python/HLT_20XXvNN_cff.py` kept in CMSSW, read on 2026-12-11; not kept as an output here): two L2 muons with at least two
  chambers, above 23 GeV within |eta| < 2.0 for the two `Mu23` paths and above 25 GeV within |eta| < 2.4 for the two
  `Mu25_Eta2p4` paths. Within 2024 the
  paths change version twice (menus `HLT_2024v10`, `HLT_2024v12` and `HLT_2024v14` of CMSSW_14_0_4, 14_0_7 and
  14_0_15 compared): from v8 to v9 only the L1 object map differs, from v9 to v10 the inputs of the local
  muon reconstruction at HLT (the RPC digis come from a merger of three readouts; the CSC rechit builder has a
  narrower wire time window and other noise, crosstalk and uncertainty constants; the CSC segment builder loses one
  option). What is not measured is the efficiency itself, in data against simulation and per period: the
  response of the Run 3 L1 and L2 muon reconstruction to close and to displaced muon pairs, which is what the
  signal has. The trigger efficiency of 2018 cannot be assumed to carry over. This is the same for any Run 3
  ntuple.
- The 2024 data inputs. `Muon0` and `Muon1` are one stream split event by event (the HLT menu sends alternate
  events to each, with the same path list), so both are needed, or half the luminosity is read. The 2024B MiniAOD
  exists as PromptReco only (CMSSW_14_0_4), on which the job was not run.
- The jet energy corrections. The ntuples carry the corrections of the global tag of the NANO step, as central
  NanoAODv15 does: for 2024 simulation the Winter24 corrections and a placeholder resolution (the Summer19UL18
  payload); in 2022 before EE and in 2023 before BPix the tags of our signal production give Winter22 and Winter23
  corrections where the central tags give Summer22 and Summer23, and in 2022EE and 2023BPix the two agree; the
  placeholder resolution is also in our 2022, 2023 and 2023BPix signal tags and in the central 2023BPix tag
  (`conddb list` on the global tags, AK4PFPuppi). The recommended
  corrections would be applied in the processor from the raw jet momentum, for every sample alike; the processor
  does not do it.
- The b-jet cut of the two ttbar control regions (`ttjets_2j2btag`, `ttjets_4j2btag`) in Run 3. It reads
  `Jet_btagDeepFlavB`, which Run 3 NanoAOD still writes for its PUPPI jets in both kinds of ntuple, next to PNet and
  UParT scores; its threshold, 0.7100, is the tight working point of 2018. This is the same for any Run 3 ntuple.
- The MET filters in Run 3. The cut `pass flags` applies the same ten flags in every year. The JME recommendation
  for 2022 to 2026 ([noise filters](https://cms-jme-jmar.docs.cern.ch/recommendations/met/noise_filters/), behind
  the CERN login; read 2026-11-30) lists eight of them: it does not require `HBHENoiseFilter` and
  `HBHENoiseIsoFilter` in Run 3, and it asks for a special treatment of `ecalBadCalibFilter` in the prompt
  reconstruction of 2022 and 2023. The two HBHE flags fail for no event of the 2024 simulation read here; on the
  2018 signal `HBHENoiseIsoFilter` removes 14 and 17% of the triggered events of two displaced 2mu2e samples (first
  bullet of this section). JME also asks for the efficiency of the filters to be checked on signal simulation of
  unusual signatures, which the counts of the first bullet are. This is the same for any Run 3 ntuple.
- The dimuon vertex tables: whether a reduced version can be built from MiniAOD (the DSA tracks are there with
  their covariance) was not tried.
