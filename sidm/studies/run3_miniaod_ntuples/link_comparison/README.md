# Ways to remove a DSA muon that duplicates a PF muon

A muon from near the beam line is usually reconstructed twice: as a PF muon and as a DSA muon. The cross-cleaning cut
removes the DSA copy. Our ntuples rebuild the cut's inputs from MiniAOD with windows around each chamber where the PF
muon has a segment (section 2 of the study README). This directory compares that choice with the other ways a
DSA muon can be tied to a PF muon. The comparison runs on collimated signal, on background simulation and on data,
and uses two samples where the answer is known: Z -> μμ, where the DSA muon of a probe is a duplicate, and boosted
J/ψ -> μμ, where the DSA muon of one muon must not be removed because of the other.

**Short answer.**

- The window family is equivalent to the hit-based reference on every sample:
  - our pT-scaled windows;
  - windows without the y cut;
  - CMSSW-style matching with a calibrated pull.

  Ours takes the reference's decision for 99.35% (collimated signal) to 99.89% (background simulation) of the
  selected DSA muons. The chosen window size sits in a flat region of the scan, away from both edges.
- Segment identity after CMSSW's muon-segment arbitration (D1: a DSA muon is tied to a prompt muon when at least half
  of its segments are arbitrated to it) loses 30% of the distinct DSA muons in the collimated signal and 70% in
  background simulation; with a position cut added (D2pp), 61% and 79%. In background most of D1's loss comes from
  its candidates: 408 of the 624 distinct DSA muons belong to a generated muon that is also reconstructed as a prompt
  muon that is not a good PF muon, and D1 removes 320 of them. On our candidates (D3) segment identity keeps 562 of
  the 624, slightly more than ours (555), but it keeps 433 of 524 in the collimated signal (ours 488) and leaves twice as
  many duplicates in background (1,095 against 539).
- What survives the window cut in background simulation is mostly duplicates whose PF muon has no segment match at all
  (406 of the 539 that survive ours). The reference, our windows and the stored matches (D0) remove none of them.
  Segment identity removes 29 of them (D1), or 128 with the position ΔR added (D2pp), and loses most of the distinct
  muons doing so.
- Through the full selection the two column sets give the same background events up to 2 of 146,382. On collimated
  signal our 4mu yield is about 1% lower (858 against 865 events, 677 against 686 with the current selection). All
  nine lost events (nine of ten with the current selection) turn on a dark photon with one PF and one DSA muon, the
  DSA muon removed by ours and kept by the reference. Whether that DSA muon is the PF muon's sibling or its
  duplicate is not established: only a charge-based truth label speaks to it, and it says sibling for eight. Seven
  of those eight DSA muons carry under half of the generated muon's pT, so the J/ψ control, which asks for a
  well-measured DSA muon, does not cover them.
- On Z -> μμ the removal efficiency in data and simulation agrees to better than 0.1% for probes with a segment match
  (inclusive; at DSA pT 10-20 GeV the ratio is 0.9974 [0.9961, 0.9986]).
- Our windows remove a distinct DSA muon because of the other muon when its track passes within about 5 cm of that
  muon's segment at the first station both cross: every such removal in signal, and 10 of the 14 in J/ψ data (10 of
  16 in simulation), the rest within 20 cm. Below 5 cm J/ψ data and simulation agree within their errors (ratio
  0.81 [0.54, 1.29]). This distance is close to the cut's own variable; it is not the separation of the two muons,
  which for 12 of the 14 J/ψ removals in data is 10 to 100 cm.
- An efficiency for the window cut therefore rests on two control samples: Z -> μμ for the removal of duplicates,
  and J/ψ -> μμ for the removal of a distinct muon whose DSA track passes near the other muon's segment. Whether the
  J/ψ result carries over to the collimated pairs of the signal is not established (last section).

## Methods

Tags are those of the scripts and of `results/results_final.csv`.

| tag | method |
|---|---|
| ref | hit-based reference: the AOD-level columns of LLPNanoAOD (shared hits of the DSA and PF tracks) |
| Ours | windows of 3 cm in x and 5 cm in y around each segment of the PF muon, widened by max(1, 20 GeV / pT) for soft DSA muons; first five Muon rows; one count per chamber |
| Wnoy | the same windows without the y cut |
| Wcms | CMSSW-style matching: abs(dx) < 3 cm, or else a pull below 3, no y cut. The pull uses the track error propagated to the chamber |
| Wcms_cal | Wcms with the track error scaled per station so the pull has width 1 on Z -> μμ simulation (`pull_calib.py`) |
| D0 | the segment matches stored with the displaced PAT muon of MiniAOD |
| D1 | segment identity with CMSSW's arbitration (`BestInChamberByDR`, `BelongsToTrackByDR`): removed if at least half (fraction > 0.49) of the DSA muon's segments are arbitrated to one prompt muon (global, or arbitrated tracker muon) |
| D2pp(x) | D1, or ΔR < x between the DSA and PF positions at the muon system |
| D3 | D1 restricted to the first five Muon rows, our candidates |

The arbitration is computed from AOD-level information by a development table producer,
`cmssw/SIDMNano/MiniAODDSA/plugins/ArbitratedLinkTableProducer.cc` (configuration `python/arbitrated_links_cff.py`),
which the analysis does not read.

## Samples

| sample | what it gives |
|---|---|
| five collimated signal files (frozen-test samples) and `TTALPto2Mu` cτ 1000 mm (`T1000`) | truth: duplicate or distinct, by generator matching |
| background simulation: 18 file pairs of DY 2022 and 2023, TTto2L2Nu 2022, QCD MuEnriched 50-80 2022 (central MiniAODv4 with the LLPNanoAOD of the same events) | truth as above, and the hit-based reference |
| data: the three frozen-test files (2022F, 2023D, 2024I) | agreement with the reference, and the DSA muons kept next to a good PF muon |
| Z -> μμ: 40 files of `/Muon/Run2022F-22Sep2023-v2/MINIAOD`, 6 DYto2Mu files | removal of the probe's DSA muon (tag and probe, 81 < m < 101 GeV) |
| J/ψ -> μμ: the same data files with `HLT_Dimuon25_Jpsi`, 20 J/ψ simulation files, both muons pT > 10 GeV | sibling removal: the DSA muon owned by one muon, removed because of the other |
| the 52 signal chunks of the frozen test's out-of-sample check (22,400 events) | per generated dark photon, the PF and DSA muons and each method's decision; the 4mu events that move |

Ownership of a DSA muon by muon i of the J/ψ pair requires all three of:

- it shares at least one segment with i, or its outer ΔR to i is below 0.1;
- 0.67 < pT(DSA) / pT(i) < 1.5;
- ΔR(DSA, i) < 0.5 ΔR(DSA, j).

Simulation is weighted with the sign of genWeight and with pileup reweighted to the data's number of vertices.
Intervals on J/ψ quantities come from a bootstrap over events.

## Results

The numbers below are from `results/results_final.csv`, built by `results_tables.py` (printout in
`results/results_tables.md`). Intervals are 68%; a zero count carries its one-sided upper bound (the 95% bound is
in the CSV column `upper95`).

Truth samples, duplicates removed and distinct kept:

| method | signal, five files: duplicates removed / distinct kept | `T1000` | background: distinct kept / surviving duplicates |
|---|---|---|---|
| ref | 911/998, 489/524 | 2,065/2,189, 1,566/1,596 | 554/624, 520 |
| Ours | 914/998, 488/524 | 2,062/2,189, 1,569/1,596 | 555/624, 539 |
| Wnoy | 915/998, 487/524 | 2,064/2,189, 1,569/1,596 | 555/624, 533 |
| Wcms | 921/998, 476/524 | 2,066/2,189, 1,563/1,596 | 552/624, 520 |
| Wcms_cal | 915/998, 487/524 | 2,064/2,189, 1,569/1,596 | 555/624, 549 |
| D0 | 903/998, 426/524 | 2,036/2,189, 1,560/1,596 | 558/624, 913 |
| D1 | 916/998, 368/524 | 2,044/2,189, 1,398/1,596 | 190/624, 845 |
| D2pp(0.1) | 967/998, 204/524 | 2,109/2,189, 1,352/1,596 | 133/624, 706 |
| D3 | 898/998, 433/524 | 2,020/2,189, 1,563/1,596 | 562/624, 1,095 |

Background simulation holds 62,786 duplicates and 624 distinct muons among 64,781 selected DSA muons.

- **Data.** Our decision agrees with the reference for 99.74% of the selected DSA muons of the three files. Ours keeps
  759 next to a good PF muon, against the reference's 699; Wcms_cal keeps 779. By era Wcms_cal agrees for 99.65 /
  99.75 / 99.78% (2022F / 2023D / 2024I) and keeps 397 / 315 / 67, against the reference's 345 / 292 / 62 and ours
  386 / 308 / 65.
- **The pull.** Without calibration the pull of CMSSW-style matching has a width of 0.01 to 0.1, so its fallback
  accepts nearly every segment in the chamber: Wcms loses 12 more distinct signal muons than ours. The track error is
  propagated from the point of closest approach outward and counts the multiple scattering twice. Calibrated factors
  on the track error, from Z -> μμ simulation:
  - DT stations 1-4: 0.0064, 0.0197, 0.0449, 0.0568;
  - CSC stations 2-4: 0.0277, 0.0531, 0.0599.

  CSC station 1 has no factor that reaches width 1: its segment error alone gives 0.42. In data the calibrated widths
  are larger at the inner stations: 3.2 at DT1, 5.3 at CSC1. With the calibration, Wcms_cal behaves like our windows.
- **Window size.** All window sizes are scaled by k from 0.33 to 5:
  - in data, k below 0.67 lets duplicates through: the lower edge;
  - signal loses distinct muons from about k = 2 (488 at k = 1, 472 at k = 2, 368 at k = 5): the upper edge;
  - between the edges, the Z data/simulation ratio is 0.9991-0.9995 for k ≥ 0.83;
  - the J/ψ sibling removal in data rises from 0.10% at k = 1 to 0.63% at k = 5.

  k = 1 sits in the middle of a flat region.
- **Z -> μμ** (72,014 probes in data, 116,260 in simulation).
  - All probes: the probe's DSA muon is removed for 99.55% in data and 99.64% in simulation. Our cut can remove a
    duplicate only when its PF muon has at least one segment match. Probes with one: 99.86% in data and 99.90% in
    simulation, ratio 0.9996 [0.9994, 0.9998].
  - By pT, on probes with a match: the ratio is 0.9974 [0.9961, 0.9986] at 10-20 GeV, and between 0.9998 and
    1.0003 in every bin above 20 GeV. Over all probes at 10-20 GeV it is 1.0035 [1.0008, 1.0062]: there the share of
    probes without a match differs between data and simulation.
  - The duplicates that survive are mostly probes without any segment match: 223 of 323 in data, 294 of 399 in
    simulation. The surviving rate is 0.45% against 0.36%, ratio 1.24 [1.15, 1.34].
- **No-match class.** A duplicate is in this class when every good PF muon matched to its generated muon has no
  segment match. The reference and our windows remove none of them; the methods that tie the DSA muon to a prompt
  muon by segment identity or by position remove some. In signal the class grows with the decay length: about 1%
  below 30 cm and 7 to 59% beyond. Duplicates in the class:

  | sample | in the class | removed by ref / ours / D0 / D1 / D2pp / D3 | share of the duplicates surviving ours |
  |---|---|---|---|
  | collimated signal | 16 of 998 | 0 / 0 / 1 / 1 / 10 / 1 | 16 of 84 |
  | `T1000` | 74 of 2,189 | 0 / 0 / 0 / 1 / 31 / 0 | 74 of 127 |
  | background | 406 of 62,786 | 0 / 0 / 0 / 29 / 128 / 0 | 406 of 539 (75%) |

  Per-muon flags: `nomatch_class` in the per-muon tables.
- **J/ψ sibling removal.**
  - Inclusive, with the ownership requirements: 0.10% (14/13,809) in data, 0.27% (16/5,892) in simulation.
  - By the distance between the DSA track of muon i, propagated to the first station both muons cross, and the
    segment of muon j there (close to the variable the windows cut on):

    | distance [cm] | J/ψ data | J/ψ simulation | collimated signal | `T1000` |
    |---|---|---|---|---|
    | 0-5 | 27.8% [20.5, 35.1] of 36 | 34.2% [22.8, 45.2] of 28 | 58.2% [50.5, 65.5] of 55 | 56.0% [44.1, 67.4] of 25 |
    | 5-10 | 2.6% of 39 | 2.5% of 26 | 0 of 75 | 0 of 3 |
    | 10-20 | 1.8% of 163 | 5.4% of 107 | 0 of 116 | 0 of 7 |
    | above 20 | 0 of 13,439 | 0 of 5,658 | 0 of 46 | 0 of 57 |

    Simulation rates are weighted; the J/ψ rows count entries, the signal rows distinct muons.
  - This is not the separation of the two muons. By the distance between the two PF muons at their first common
    station, the J/ψ removals lie at 10-100 cm: in data 2 of the 14 below 10 cm, 7 at 10-30 cm, 5 at 30-100 cm; in
    simulation 1, 7 and 5, and 3 beyond 100 cm. Only 9 data entries (3 in simulation) have the two muons closer than
    10 cm. At 10-30 cm the data/simulation ratio is 0.42 [0.24, 0.80].
  - The inclusive ratio, 0.38 [0.25, 0.58], mixes two differences: the simulation has a larger share of entries
    within 20 cm of j's segment (2.8% against 1.7% of the entries with a distance), and removes more of those at
    10-20 cm (5.4% against 1.8%). Below 5 cm the ratio is 0.81 [0.54, 1.29].
  - The ratio depends on how ownership is defined. Without the first requirement it is 1.12 [0.86, 1.47]; without
    the third, 1.02 [0.79, 1.39]; without the second, 0.60 [0.43, 0.87]. Dropping the first adds 56 data entries,
    52 of them removed by j: DSA muons that share no segment with i and are not near it at the muon system, more
    likely j's own duplicates than i's.
  - The hit-based reference loses nearly the same signal muons. Of the 55 distinct muons closer than 5 cm in the
    five files, both remove 29, only the reference 1, only ours 3; in `T1000` (25), both remove 14, only the
    reference 2.
- **Per dark photon** (`results/pair_census.md`). For each generated dark photon with both muons in acceptance, the
  good PF muons and the selected DSA muons near it are counted, and each method's kept DSA muons are compared with
  the count that removes every duplicate and keeps every sibling. With two PF muons (3,207 dark photons) ours and the
  reference reach that count for 93.58% and 93.55%; with one PF muon and two DSA muons (1,983), 84.37% and 84.22%,
  the stored matches (D0) 69.19%. On the 52 chunks the two disagree on 83 of 24,813 DSA muons. Where the class fixes the right
  answer, ours is closer to it in 13 and further in 11. Most of the rest have one PF muon and one DSA muon, where
  the counts cannot tell a duplicate from a sibling. There ours removes 31 DSA muons the reference keeps and keeps 8
  that the reference removes. The truth label that matches each muon to a generated muon of the same charge calls 23
  of the 31 siblings and 6 of the 8 duplicates.
- **Background selection** (`results/background_selection.md`). Both column sets go through the full selection on the
  18 background pairs, reading the same ntuple and differing only in the cross-cleaning columns. Events with two
  lepton jets: 5,378 with the reference's columns, 5,377 with ours; 2mu2e 29 and 30; 4mu 1 and 1; none in the signal
  regions. The two events that differ are both top pairs. In one, ours removes a duplicate the reference keeps and the
  event loses its second muon above 26 GeV. In the other, ours keeps a DSA muon the reference removes, with no
  generated muon.
- **Signal 4mu events** (`results/pair_census.md`, last section). Rerun event by event on the 52 chunks: 865 events
  with the reference's columns against 858 with ours (9 lost, 2 gained), 686 against 677 with the current selection
  (10 lost, 1 gained). Each event that moves has exactly one DSA muon whose decision differs. All nine lost events
  (nine of ten with the current selection) are the case above: a dark photon with one PF and one DSA muon, the DSA
  muon removed by ours and kept by the reference. The charge-based label calls the DSA muon the sibling in eight of
  them and a duplicate in one. Seven of the nine are at `4Mu_1000GeV_1p2GeV_0p96mm`. In this class the census cannot
  tell a duplicate from a sibling, and the label is the only truth information on it. The event table gives the DSA
  muon's truth. Every DSA muon whose decision differs lies at nearly the same ΔR from the two generated muons of its
  dark photon (the two ΔR differ by at most 0.013), so position cannot assign it to either. In seven of the eight
  lost events labelled sibling it carries 4 to 45% of the pT of the generated muon the label assigns it, so the track
  does not measure that muon well and the charge the label rests on cannot be taken at face value (the quoted pT
  error is half the pT at the median, about 10% for two of the eight). Only one (pT 83 GeV against 87 GeV generated)
  has a ratio inside the range the J/ψ ownership requirement asks of pT(DSA) / pT(i), 0.67 to 1.5. The J/ψ control
  therefore does not cover these muons.
- **DSA availability.** On Z probes this is not a property of the overlap removal. A selected DSA muon within ΔR 0.2 of
  the probe exists for 65.3% of the probes in 2022F data and 84.2% in simulation. The deficit has two parts:
  - no DSA muon within 0.2: 12.5% against 4.8%;
  - a failed displaced ID: 20.6% against 10.2%, mostly ptError/pt < 1 (passed by 85.9% against 95.8%).

  It is worst for probes with |η| > 1.2: 48.7% against 79.6%. It is similar on the 2023D and 2024I files of the
  frozen test, and LLPNanoAOD finds the same DSA muons (1,767 of 1,767 probes). A Z -> μμ tag-and-probe measurement
  of the DSA reconstruction and ID is in progress in the group for 2018. Run 3 needs its own.

## Reproducing

### One driver

`build_all.py` makes every table from the stored ntuples into a fresh directory. Environment (all required):

| variable | content |
|---|---|
| `STUDY_DIR` | `sidm/studies/run3_miniaod_ntuples` of a checkout |
| `PYTHON` | the analysis interpreter (uproot, awkward, pandas, scipy) |
| `OUT_DIR` | output directory |
| `FROZEN_DIAG_DIR`, `FROZEN_G2_DIR` | the frozen test's diagnostic files and scaled-window files |
| `FROZEN_JOBS_DIR` | the frozen-test jobs rerun with the window sets (TP1 TA1 TB1 TP2 TA2 T1000 T22F T23D T24I) |
| `BG_JOBS_DIR`, `BG_PAIRS_JSON` | the 18 background jobs and the pairing file of `pick_bg_pairs.py` |
| `CONTROL_JOBS_DIRS` | colon-separated directories of the Z and J/psi control-sample jobs (Data_*, DY_*, Jpsi_*) |
| `OOS_EVENTS_DIR` | the event lists of `jobs/oos_events/run_oos_events.sh` (census step) |

Steps, in order (`python build_all.py`, or `--steps a,b,...`):

| step | script | output in `OUT_DIR` |
|---|---|---|
| `g2` | `frozen_test/tools/g2_make.py` (unchanged) on the background and control-sample jobs | `g2/` scaled-window columns |
| `methods` | `methods_eval.py` on the frozen-test files and the background pairs (same-event identity check, window controls) | `methods/` |
| `export` | `export_segments.py` | `export/` per-muon tables with the truth class, per-segment tables |
| `control` | `control_samples.py` on the control-sample jobs | `control/` Z pairs, Z segments, J/psi pairs |
| `entries` | `entry_tables.py zj` on the control-sample jobs and the three frozen-test data files | `entries/` |
| `calib` | `pull_calib.py` on the Z segment tables | `cal.json`, `pull_widths.md` |
| `vscan` | `variant_scan.py` with that calibration, every file | `vrows/` per-DSA decisions of the window variants |
| `sib`, `d1` | `entry_tables.py sib`, `truthd1` on the frozen-test simulation and the background pairs | `entries/` |
| `wscan` | `window_scan.py`, every file | `scan/` |
| `refprobe` | `entry_tables.py refprobe` for T22F | `entries/` |
| `tables` | `results_tables.py` | `results/results_tables.md`, `results/results_final.csv`, `results/provenance.json`; `muons/` per-muon tables with the no-match class |
| `census` | `pair_census.py`, `pair_census_table.py` on the five collimated files and the 52 chunks of `frozen_test/out_of_sample/` | `census/`, `results/pair_census.md`, `results/pair_census.csv` |

Each chain leaves `logs/<chain>.ok` with the commit, the sha256 of every script it ran and of the calibration it used;
a rerun skips a chain only when those hashes match. `results/provenance.json` lists the sha256 of every input of the
tables. The calibration used by every W-cms-cal row (frozen-test, background and control files alike) is the one of the
`calib` step of the same run.

Signal events whose 4mu decision differs: `jobs/oos_events/run_oos_events.sh` reruns the processor on the 52 chunks
of `frozen_test/out_of_sample/` with the selected events recorded; `census_events.py` in the census step turns them into
the section "Signal events whose 4mu decision differs" of `results/pair_census.md`.

### Background selection

`bg_selection_files.py` writes, per background pair, our ntuple with the reference's and our cross-cleaning columns
added (`DSAMuonMA_ref_*`, `DSAMuonMA_G_*`, `MuonMA_*`) and checks the per-muon decisions against the per-muon tables;
`jobs/bg_selection/run_bg_selection.sh` runs the processor twice per sample on them (presets `ref_pix`, `g_pix`);
`bg_selection_table.py` makes `results/background_selection.md` and `.csv`. Paths from required environment variables.

### The jobs that made the ntuples

`jobs/`: the configurations and runners of the frozen-test reruns and the background pairs (`mk_cfg.sh`, `run_local.sh`,
`run_all.sh`, `run_rest.sh`, `post.sh`; `pick_bg_pairs.py`, `bg_job_lines.py`), `jobs/control_samples/` (the first Z and
J/psi jobs), `jobs/extra_files/` (the extra Z and J/psi files: their choice, configurations and runner),
`jobs/window_scan/`. They take their paths from required environment variables.

### Scripts run outside the driver

`frozen_test_eval.py` on its own command line, with `frozen_test_table.py`: the stored-matches decision against the
frozen diagnostic build (the methods, export and census steps import `frozen_test_eval.py` as a module).
`methods_table.py`, `control_samples_table.py`, `window_scan_table.py`: earlier summary tables (the tables step records
`control_samples_table.py` in its provenance). `compare_csv.py`: two CSVs of `results_tables.py`, key by key.

The per-entry tables and the processor outputs are not in the repository. They are kept in
`/uscms_data/d3/murtazas/run3_miniaod_notebooks/linkcmp/final_9dacffb0/` (`tables_inputs/`, `background_selection/`,
`signal_events/`), with checksums in its `SHA256SUMS`.

## Not established

- **The one-PF, one-DSA dark photons.** Whether ours removes a duplicate or the sibling there rests on the charge
  label, that is on the DSA muon's charge measurement, which is the weakest part of a standalone track at high pT.
  Where the class decides it (dark photons with two PF muons), the label agrees for 5,047 of 5,120 DSA muons.
- **Transfer from J/ψ to signal.** Using the J/ψ data/simulation comparison for the signal assumes that the removal
  probability at a given distance between the DSA track and the other muon's segment changes alike in both. The
  rates themselves differ (below 5 cm: 58% in the collimated signal, 28 to 34% in J/ψ), so only the ratio could carry
  over. The J/ψ sample has 36 data and 28 simulation entries below 5 cm, and few entries whose two muons are within
  10 cm of each other (9 in data, 3 in simulation).
- **The no-match class in background yields.** Both cuts keep it, so the comparison of the two column sets does not
  see it. Its effect on background yields was not measured. It is three quarters of the duplicates that survive our
  cut and the reference's (406 of 539 and of 520).
- **The Z ratio at 10-20 GeV.** The ratio departs from 1 in both probe classes, in opposite directions: 0.9974 with
  a match, 1.0035 over all probes. Whether the first comes from the DSA resolution in data (the calibrated pull widths
  are larger in data) was not traced.
- **Data per era.** The per-era data numbers rest on the three frozen-test files only.
