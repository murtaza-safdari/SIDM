# Cost of making the ntuples from MiniAOD

On this branch only the Markdown files of this measurement are kept. The scripts and output files named below
are on the author's development branch of the study ([`../README.md`](../README.md)).

**Question.** What does it cost, per event and for a whole production, to make the analysis ntuples from standard
MiniAOD with our configuration (job name `lean`: standard NANO plus the tables of our producer), with and without
a trigger filter? The requirement was fixed before the
measurement: making the 2024 data and background simulation within about two weeks on 500 condor slots counts as
met, more than two months as failed (`sizing.py`). The scripts call this measurement and its requirement "G5",
which is also the name of its work directory, `/uscms_data/d3/murtazas/miniaod_probe/G5` (below: the measurement
area).

**Result.**

- 2024 data, one thread: 0.0304 s per event for our configuration (`lean`), 0.0261 s for standard NANO and 0.9896 to
  1.0371 s for the EXO flavour (`NANO:@EXO`) on the same file; 2,377 bytes per written lean event
  (`results/summary_<job>.json`). A second 2024 data file gave 0.0250 s (`check/`).
- 2024 data plus background simulation at 500 slots (`results/sizing.md`): unfiltered 165,626 CPU-hours, 16.1
  days, 43.18 TB of output: neither met nor failed. With a trigger filter on both, 40,692 CPU-hours (4.6 days,
  4.80 TB) for the four analysis paths and 43,008 (4.8 days, 5.54 TB) for any `HLT_DoubleL2Mu*` path: met.
- `check/` found that DYto2Mu passes the filter in 29.7% of events against 8.6% for TTto2L2Nu, whose filtered cost
  the sizing gives to every background sample. Section 4 of the study README adds 3,300 CPU-hours and 1.3 TB for
  it: 44,000 to 46,000 CPU-hours and 6.1 to 6.8 TB for the filtered 2024 production.

## What was run

CMSSW_16_0_10 (el8_amd64_gcc13, inside `cmssw-el8`) with a copy of our producer's package `SIDMNano/MiniAODDSA` taken
from its development area at 13:05 CST on 2026-11-24: commit f41dd06a, with four of the package's six files
modified and a fifth not yet committed (`package_copy.txt`, with the SHA-256 of every file). The 35 jobs ran on the
interactive node cmslpc338.fnal.gov on 2026-11-24 between 13:14 and 14:27 CST, one thread each, `nice 10`, at most
three `cmsRun` at a time (`run_jobs.sh`). CPU, memory and event counts come from the framework job report
(TimeMemorySummary customisation), `/usr/bin/time -v`, the TrigReport and TimeReport summaries and the output file
(`summarise.py`). A job name is `<input>_<configuration>` (`make_g5_cfgs.py`, `jobs.txt`):

| input part | file | cmsDriver era, conditions | events per job |
|---|---|---|---|
| `d24` | `/Muon0/Run2024F-MINIv6NANOv15-v1/MINIAOD`, file 202d742f, local copy | `Run3_2024`, 150X_dataRun3_v2 | first 20,000 |
| `tt24` | TTto2L2Nu, RunIII2024Summer24MiniAODv6 `150X_mcRun3_2024_realistic_v2_ext1-v2`, file 003b7369, local copy | `Run3_2024`, 150X_mcRun3_2024_realistic_v2 | first 10,000 (3,000 for `trigN*`) |
| `qcd24` | QCD_Bin-PT-50to80_Fil-MuEnriched, RunIII2024Summer24MiniAODv6 `150X_mcRun3_2024_realistic_v2-v2`, file 00045f22, read over xrootd (FNAL site redirector) | as `tt24` | first 5,000 |
| `sig24` | private 2024 signal test file `SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8_2024_t000_MINIAODSIM`, local copy (process renamed: the file was written by a process named NANO) | as `tt24` | all 200 |
| `data22` | `/Muon/Run2022D-22Sep2023-v1/MINIAOD`, file 00ed5885 (69,820 events); the dataset had no file on FNAL disk, so a file held at T2_US_MIT was read over the US regional redirector | `Run3,run3_nanoAOD_pre142X`, auto:run3_data | first 500; `_3k`: 3,000 after skipping 500 |
| `data23` | `/Muon0/Run2023C-22Sep2023_v4-v1/MINIAOD`, file 56f4d283 (79,957 events), FNAL site redirector | `Run3_2023,run3_nanoAOD_pre142X`, auto:run3_data | as `data22` |
| `tt23` | TTto2L2Nu, Run3Summer23MiniAODv4 `130X_mcRun3_2023_realistic_v14-v2`, file 002f0920, FNAL site redirector | `Run3,run3_nanoAOD_pre142X`, auto:phase1_2023_realistic | first 3,000 (`_3k`) |
| `exo_d24_N` | the `d24` file | `NANO:@EXO`, otherwise as `d24` | 1,000, after skipping 1,000 x N |
| suffix `_rep` | a repeat of the same job on the same events | | |

| configuration part (a variant in `make_g5_cfgs.py`) | what the configuration does |
|---|---|
| `std` | standard NANO step |
| `lean` | standard NANO plus our producer's tables, added by `add_lean_tables` of the package copy: the `DSAMuon` table with the rebuilt cross-cleaning columns and extended PF `Muon` columns (`results/content_d24_lean.json`); this copy also wrote development columns |
| `trigC` | `lean` with a TriggerResultsFilter, first on the NANO path, on the OR of the four analysis paths `HLT_DoubleL2Mu23NoVtx_2Cha`, `HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed`, `HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4`, `HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4`; only passing events are written, and the table producers run only for them |
| `trigD` | as `trigC` with any `HLT_DoubleL2Mu*` path |
| `trigN` | as `trigC` with a pattern that matches no path: every event is read and rejected, so the job measures the cost of reading the input (the "floor" of `sizing.py`) |
| `_w` (simulation) | the same plus `genWeightsTable` on a path of its own that runs on every event, so the Runs-tree generator counters count every input event |
| `exo` | `NANO:@EXO` with `remove_aod_only_tables`, the EXO flavour on MiniAOD as in `../nano_flavours/` |

## Results per job

Loop CPU per event on one thread, initialisation excluded (14.0 to 20.9 s of CPU per job, `TotalInitCPU`), from
`results/summary_<job>.json`; in brackets the events written where a filter ran:

| input (events read) | `std` | `lean` | `trigC` | `trigD` | `trigN` | `trigC_w` | `trigD_w` | `trigN_w` |
|---|---|---|---|---|---|---|---|---|
| `d24` (20,000) | 0.0261 | 0.0304; `_rep` 0.0300 | 0.0063 (964) | 0.0085 (2,612) | 0.0045 (0) | | | |
| `tt24` (10,000; `trigN*`: 3,000) | 0.0513 | 0.0533 | 0.0128 (859) | 0.0126 (877) | 0.0073 (0) | 0.0132 (859) | 0.0132 (877) | 0.0076 (0) |
| `sig24` (200) | 0.0729 | 0.0868 | 0.0730 (143) | 0.0758 (153) | | 0.0732 (143) | | |
| `qcd24` (5,000) | 0.0426 | 0.0452 | | | | | | |
| `data22` (`_3k`: 3,000) | | 0.1230; 500-event test: 0.1312 | 0.0127 (193) | 0.0198 (407) | | | | |
| `data23` (`_3k`: 3,000) | | 0.1427; 500-event test: 0.1576 | 0.0134 (155) | 0.0284 (469) | | | | |
| `tt23` (`_3k`: 3,000) | | 0.2210 | | | | 0.0275 (242) | 0.0293 (256) | |
| `exo_d24_0`, `_1`, `_2` (1,000 each) | `exo`: 0.9896, 1.0371, 1.0042 | | | | | | | |

Output size and memory. File bytes per written event include a fixed part per file (file size minus Events-tree
bytes, `size` minus `ev_comp_bytes`: 2.2 to 3.6 MB over the jobs; the `d24_trigN` file, with no event, has 3.01 MB),
which is 32% to 83% of the file in the filtered jobs that wrote events; the Events-tree bytes exclude it. Peak RSS
is `PeakValueRss` of the framework job report, over the jobs of the row.

| input | file bytes per written event, `std` / `lean` | Events-tree bytes per written event, `lean` / `trigC` | peak RSS [MB] |
|---|---|---|---|
| `d24` | 1,650 / 2,377 | 2,219 / 2,881 | 1,822 to 2,169 |
| `tt24` | 3,503 / 4,045 | 3,808 / 4,526 | 1,566 to 1,906 |
| `sig24` | 16,099 / 17,275 | 5,561 / 6,761 | 1,641 to 1,670 |
| `qcd24` | 2,475 / 2,947 | 2,480 / - | 1,880 to 1,938 |
| `data22` (`_3k`) | - / 3,140 | 1,931 / 3,923 | 2,346 to 2,433 |
| `data23` (`_3k`) | - / 3,308 | 2,115 / 4,796 | 2,426 to 2,526 |
| `tt23` (`_3k`) | - / 4,993 | 4,079 / 6,105 (`trigC_w`) | 2,470 to 2,715 |
| `exo_d24_*` | `exo`: 6,365 to 6,400 | `exo`: 3,251 to 3,287 | 2,085 to 2,262 |

- The 2022-23 jobs need the era modifier `run3_nanoAOD_pre142X`, which runs PUPPI, the jet clustering and the
  taggers again (study README, section 4).
- In `d24_lean` the DSA table producer (`miniAODDSAMuonTable`) took 3.5 ms per event of real time (`time_watch`)
  and the development columns about 114 bytes per event (sum of the `ref_`, `ex_`, `rb3_`, `rb_`, `dispMu*` groups
  in `results/content_d24_lean.json`).
- In the unfiltered outputs the four analysis paths fired in 964 of 20,000 data, 859 of 10,000 TTto2L2Nu, 143 of
  200 signal and 1 of 5,000 QCD events (`results/trigfrac_<job>.json`), as many as the filtered jobs wrote where
  there is one. The Runs-tree `genEventCount` is 859 in `tt24_trigC` and 10,000 in `tt24_trigC_w`; `d24_trigN`
  lists its three lumi sections in the LuminosityBlocks tree with no event written.

## Sizing

`sizing.py` (output `results/sizing.md`, `results/sizing.json`, printout `results/sizing_stdout.txt`) assumes one
input file per job. CPU per event = loop CPU per event of the cost-source job plus its initialisation CPU spread over
the mean events per file of each dataset; output per event = Events-tree bytes per event read in the cost-source job
plus the rest of its file (file size minus Events-tree bytes) spread over the same mean events per file; wall = CPU x
1.1045 (loop wall over CPU of `qcd24_lean`, which read over xrootd) plus 120 s per job (an assumption for start-up
and stage-out), on 500 slots held throughout. Events, bytes and files are DAS counts (`inputs/sizing_das_counts.txt`)
for the dataset lists of the inventory in `../datasets_and_triggers/` (DoubleMuon, Muon, Muon0, Muon1: nominal and
prompt-only processings; background MINIAODSIM: nominal rows). Cost sources: 2024 data `d24_*`; 2022 and 2022EE data
`data22_*_3k`; 2023 and 2023BPix data `data23_*_3k`; all 2024 background `tt24_*` (one row `qcd24_lean`); all
2022-23 background `tt23_*_3k`.

| sample | datasets, files | input | configuration | CPU-hours | days at 500 slots | output TB |
|---|---|---|---|---|---|---|
| 2024 muon data | 22, 58,189 | 3.550 billion events, 203 TB | lean, unfiltered | 30,205 | 2.9 | 8.06 |
| | | | lean, four paths (c) | 6,460 | 0.8 | 0.67 |
| | | | lean, `HLT_DoubleL2Mu*` (d) | 8,576 | 1.0 | 1.35 |
| 2024 background simulation | 50, 261,931 | 9.061 billion events, 794 TB | lean, unfiltered | 135,421 | 13.2 | 35.12 |
| | | | lean, unfiltered, QCD-MuEnriched cost | 114,995 | 11.3 | 23.08 |
| | | | (c) with weights path | 34,232 | 3.9 | 4.13 |
| | | | (d) with weights path | 34,432 | 3.9 | 4.19 |
| 2024 data + background | 72, 320,120 | 997 TB | unfiltered | 165,626 | 16.1 | 43.18 |
| | | | (c) on both | 40,692 | 4.6 | 4.80 |
| | | | (d) on both | 43,008 | 4.8 | 5.54 |
| Run 3 data + background | 221, 495,292 | 1,533 TB | unfiltered | 620,652 | 58.5 | 73.17 |
| | | | (c) on both | 96,615 | 10.3 | 8.87 |
| | | | (d) on both | 107,024 | 11.2 | 9.99 |

Datasets and files are the totals of `results/sizing_stdout.txt` (summed for the combined rows). Reading the 997 TB
of 2024 input once takes 23.1, 11.5 and 5.8 days at 0.5, 1 and 2 GB/s (`results/sizing.md`), at each of these
rates longer than the 4.6 to 4.8 days of the filtered production at 500 slots. Whole-file copies of the two 2024
inputs through the FNAL site redirector ran at 324.7 and 302.9 MB/s on one node (`inputs/read_rates.txt`).

## The check (`check/`)

The measurement was repeated in a directory `verify/` of the measurement area. Its script headers call the original
measurement "the probe" and the check "the verifier".

- A second 2024 data file, `/Muon1/Run2024G-MINIv6NANOv15-v2/MINIAOD` file 72cbe838 (74,637 events), first 10,000
  events over xrootd (`check/results/v_d.jsonl`, `v_d_rep.jsonl`): standard 0.0200 s, lean 0.0250 s (repeat
  0.0237 s), four paths 0.0056 s with 448 written, `HLT_DoubleL2Mu*` 0.0066 s with 964, floor 0.0039 s; 2,359 bytes
  per written lean event. `v_d_lean_frozen`, with six matching parameters of the DSA table set to the values in the
  producer's development area at 14:40 CST (windows of 3 and 5 cm), took 0.0241 s.
- DYto2Mu (`DYto2Mu_Bin-MLL-50to130_TuneCP5_13p6TeV_powhegMINNLO-pythia8-photos`, RunIII2024Summer24MiniAODv6
  `150X_mcRun3_2024_realistic_v2-v2`, file 4172791b, 14,229 events), first 5,000 events over xrootd
  (`check/results/v_dy.jsonl`): lean 0.0394 s, four paths 0.0180 s with 1,487 written (29.7%), the same with the
  weights path 0.0185 s (Runs-tree `genEventCount` 5,000), floor with the weights path 0.0062 s.
- `vsum.py` re-read 25 of the 35 original jobs (`check/results/probe_jobs_vsum*.jsonl`): events read and written,
  loop and initialisation CPU, peak RSS, file size and `genEventCount` agree with `results/summary_<job>.json` for
  all.
- `vsizing.py` recomputed the 2024 rows with its own DAS query of the 22 data datasets (the same 3,549,585,373
  events and 58,189 files; the background counts are taken from `inputs/sizing_das_counts.txt`) and reproduced
  165,626, 40,692 and 43,008 CPU-hours (`check/results/vsizing_out.txt`). At wall-over-CPU ratios of 1.5, 2 and 3
  the four-path production takes 6.0, 7.7 and 11.1 days, the unfiltered one 21.6, 28.5 and 42.3; reading the
  996.8 TB in 14 days needs 0.824 GB/s sustained. The check's filtered jobs, all reading over xrootd, had ratios of
  1.02 to 1.27 (`loop_wall_over_cpu` in `v_d.jsonl` and `v_dy.jsonl`).
- Correction: DYto2Mu, about a quarter of the 2024 background events, passed the four paths in 29.7% of the
  first 5,000 events of one MLL-50to130 powheg file (1,487), against 8.6% (859 of 10,000) for TTto2L2Nu. The
  madgraph samples (69% of the DYto2Mu events of the sizing) and the 10 to 50 GeV bins (29%) were not measured,
  and no DYto2Mu job ran with the `HLT_DoubleL2Mu*` filter: the increment is applied to all DYto2Mu events and
  to both filters.
  Section 4 of the study README adds 3,300 CPU-hours and 1.3 TB for it
  to the filtered 2024 totals (44,000 to 46,000 CPU-hours, 6.1 to 6.8 TB, about 5 days) and gives about 68,000
  CPU-hours (7 days, 13.5 TB) for unfiltered data with filtered simulation. The 1.3 TB are the event data the
  DYto2Mu check jobs write per event read, 955 to 970 bytes against 389 for TTto2L2Nu, times the 2,235,962,130
  DYto2Mu events of the sizing; no script of this folder does that sum.

## Files

| file | what it is |
|---|---|
| `make_g5_cfgs.py`, `jobs.txt` | writes the cmsDriver base configurations, one file per configuration variant and one per job; the list of the 35 jobs |
| `setup_g5.sh`, `g5env.sh`, `package_copy.txt` | release area with the package copy; runs a command in that environment; which copy was built |
| `run_jobs.sh`, `queue_after.sh` | runs jobs, three at a time, with `/usr/bin/time` and a job report; starts a batch when the running one ends |
| `summarise.py`, `content.py`, `trigfrac.py`, `sizing.py`, `table.py` | write `results/summary_<job>.json`, `content_<job>.json` (bytes per branch group of the lean outputs), `trigfrac_<job>.json` (trigger-bit counts) and `sizing.*`; `table.py` prints one line per summary |
| `das_inputs.sh`, `das_old_eras.sh`, `das_sizing.sh`, `old_eras_files.sh`, `fetch_inputs.sh`, `fetch_tt.sh` | DAS lookups (2024 inputs, 2022-23 MiniAOD processings and releases, counts and FNAL disk placement for the sizing), choice of the 2022D and 2023C files, copies of the 2024 inputs with read times |
| `condor_concurrency.py`, `inspect_base.py`, `inspect_base2.py` | peak number of running condor jobs of the account from `condor_history`; path and Task structure of a NANO configuration (inputs and printouts not kept) |
| `prod_config_recommendation.md` | production configuration proposed during the measurement; read its status block first |
| `inputs/sizing_dataset_list.txt`, `sizing_das_counts.txt`, `sizing_fnal_filecheck.txt` | the 221 datasets of the sizing with DAS events, bytes and files; files on T1_US_FNAL_Disk per 2024 muon dataset |
| `inputs/muon2024_miniaod_datasets.txt`, `old_eras_releases.txt`, `old_eras_nanov15_parents.txt` | the 24 2024 `MINIv6NANOv15` MiniAOD datasets of Muon0, Muon1 and MuonEG; the 77 MiniAOD datasets of Muon, Muon0, Muon1 in 2022-23 with release and events; four 2022-23 NanoAODv15 datasets with their parent MiniAOD and release (none returned for the fourth; no script here writes the file) |
| `inputs/old_eras.txt`, `old_eras_files.txt`, `qcd_lfn.txt`, `tt_*candidates.txt`, `read_rates.txt` | the 2022D and 2023C files with sites and events; the QCD file (no script here writes it); TTto2L2Nu candidates; whole-file copy times |
| `results/summary_<job>.json` (35), `content_<job>.json` (9), `trigfrac_<job>.json` (4) | per job: events, CPU, wall, memory, sizes, Runs tree, TrigReport and TimeReport; content and trigger counts |
| `results/sizing.md`, `sizing.json`, `sizing_stdout.txt` | sizing tables; the same in JSON; the printout with the dataset totals and the wall-over-CPU ratio |
| `check/make_verify_cfgs.py`, `jobs.txt`, `run_verify.sh`, `vsum.py`, `vsizing.py`, `das_counts.sh`, `check_params.py` | the check's 11 jobs (two at a time); independent re-read of job outputs; recomputation of the 2024 rows; DAS counts of the 2024 data and three background datasets; window parameters of two job configurations (outputs of the last two not kept) |
| `check/results/v_d.jsonl`, `v_d_rep.jsonl`, `v_dy.jsonl`, `v_d_a.jsonl` | the check's jobs; `v_d_a.jsonl` is an earlier read of three of them, identical |
| `check/results/probe_jobs_vsum*.jsonl`, `vsizing_out.txt` | re-read of 25 original jobs (`tt23_trigC_w_3k` is in two files); printout of `vsizing.py` |

## How to rerun

Paths in the script headers are relative to the measurement area: the scripts sat in `scripts/` and wrote `cfg/`,
`logs/`, `fjr/`, `out/`, `results/`, `das/` and `inputs/` (the files kept from the last two are merged in `inputs/`
here). The area path is set at the top of each script; `<MAKER_WORKTREE>` in `setup_g5.sh` is the development
area of our producer.

1. `setup_g5.sh` inside `cmssw-el8` (release area, package copy, `scram b`).
2. `das_inputs.sh`, `fetch_inputs.sh`, `fetch_tt.sh`, `das_old_eras.sh`, then `old_eras_files.sh` in `g5env.sh`.
3. In `g5env.sh` inside `cmssw-el8`: `make_g5_cfgs.py` (it adds the QCD jobs only if `inputs/qcd_lfn.txt` exists
   and the 2022 and 2023 data jobs only if `inputs/old_eras.txt` does), then `run_jobs.sh <jobs>` or
   `queue_after.sh <jobs>`.
4. With the `sidm_venv` python (uproot, awkward): `summarise.py`, `table.py`, `content.py`, `trigfrac.py`.
5. `das_sizing.sh` (it reads copies of the inventory's CSV files from a directory it calls `inputs_from_L`), then
   `sizing.py`.
6. `check/`, from `verify/`: `make_verify_cfgs.py`, `run_verify.sh` in `../scripts/g5env.sh`, `vsum.py <area or
   area/verify> <jobs>` into `results/*.jsonl`, `das_counts.sh`, `vsizing.py`.

## Caveats

- One interactive node, one thread, up to three jobs at once, with node load averages of 3.1 to 8.9 at the job
  starts and ends (`node` in `results/summary_<job>.json`); one file per sample, 200 to 20,000 events per job; no
  condor job was timed. The two 2024 data files differ by 0.0054 s per lean event (0.0304 and 0.0250 s), more than
  their repeats (0.0300 and 0.0237 s).
- The wall-over-CPU ratio of the sizing comes from one job. Among the original jobs that read over xrootd (`qcd24`,
  `data22`, `data23`, `tt23`) the ratio of loop wall to loop CPU ranged from 1.03 to 2.67 (`tt23_trigD_w_3k`;
  `TotalLoopTime` over `TotalLoopCPU` in `results/summary_<job>.json`). The read rate from sites other than FNAL was
  not measured; about 29% of the 2024 muon data (file-level placement) and about 41% of the background simulation
  (dataset-level placement) are not on FNAL disk (study README, section 4). The first TTto2L2Nu candidate, held at
  T1_US_FNAL_Tape and three other sites, could not be copied through the FNAL site redirector (`fetch_tt.sh`).
- Not run in this folder: Summer22, Summer22EE and Summer23BPix simulation (given the Summer23 cost), the 2022
  and 2023 data eras other than 2022D and 2023C, 2022EE and 2023BPix included (given the 2022D and 2023C cost),
  and every background sample except TTto2L2Nu, one QCD-MuEnriched file and, in `check/`, one DYto2Mu file. The
  Run 3 totals do not include the DYto2Mu correction.
- The configuration timed is the package copy of `package_copy.txt`, with development columns; our producer's
  production layout and the scaled-window definition (study README, section 3) were not timed here. The job
  script `make_nano_job.py` later ran one DYto2Mu file of each 2022-23 campaign unfiltered in that layout
  (`../../validation/records/central_dy_jobs.txt`): 0.23 to 0.43 s of user plus system time per event read,
  initialisation and remote reads included, so not comparable with the loop times of this folder.
  `make_g5_cfgs.py` calls `add_lean_tables`, which the producer has since replaced by `add_production_tables`.
- In the `_w` summaries `events_total` and `events_passed` both equal the events read, because the weights path
  accepts every event; the written events are `n_out` (and `paths.nanoAOD_step.passed`). `sum_genw` sums
  `genWeight` over the written events, while the Runs-tree counters of a `_w` job count every input event.
- The trigger filter and the weights path are not options of the job script of `../../cmssw/`; the cost jobs
  took them from `make_g5_cfgs.py` (`prod_config_recommendation.md`, status block).
- `prod_config_recommendation.md` is a proposal, written during the measurement before the cross-cleaning
  definition was fixed.
