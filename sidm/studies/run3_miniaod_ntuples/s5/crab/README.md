# CRAB configuration of the 2024 data and background ntuple production from MiniAOD

Configuration only: nothing here has been submitted to CRAB, `crab submit --dryrun` included. The samples are the 2024
rows of the cost measurement (`../../probes/production_cost/`, `results/sizing.md`): 22 Muon0/Muon1 MINIAOD datasets
(Run2024C-I MINIv6NANOv15, Run2024A, B, J PromptReco; 3.55 billion events in 58,189 files) and 50
RunIII2024Summer24MiniAODv6 MINIAODSIM datasets (DY, QCD, TT, dibosons; 9.06 billion events in 261,931 files), listed
with their DAS file and event counts in `datasets_2024.txt`.

## Files

- `../../cmssw/make_nano_job.py --crab --name NAME [--hlt-paths P1,P2,...]`: the pset, one per kind (data2024,
  mc2024) and filter. `--crab` leaves the input files to CRAB and writes no job line. `--hlt-paths` puts a
  TriggerResultsFilter on the paths given first on the NANO path, so that only events that fired one of them are
  written; on simulation the generator-weight table also runs on a path of its own, so that the `Runs` tree
  (`genEventCount`, `genEventSumw`, the LHE and parton-shower sums) counts every event read. The path list is the
  parameter; versions are written `_v*`.
- `make_crab_tasks.py`: one CRAB task configuration per dataset of a kind (FileBased splitting, a number of input
  files per job, one output file per job, no publication, no job logs copied to EOS), or `--summary`, the number of
  output files and the mean CPU and size per job for several splittings (`results/splitting_summary.txt`). By default
  it makes the pset itself with `make_nano_job.py --crab`, with the filter chosen on 2026-12-13 for data and
  simulation alike (`--filter l2novtx_mu37`: the four L2 NoVtx paths of the trigger selection OR `HLT_Mu37_TkMu27`,
  the reference trigger of the efficiency measurement; `--hlt-paths` replaces the list) and the splitting chosen the
  same day (50 input files per data job, 100 per simulation job). The definition tag is `SIDMNano/MiniAODDSA@<commit>`
  with `--def-commit` (default b61f9e2e, the signal pilot's), and the script stops if the checkout's `SIDMNano/`
  differs from that commit. `--test --total-units N` writes test tasks of N input files under `crabtest/`.
- `skim_factor.py FILES`: the `skim_factor` of a filtered simulation sample, the `genWeight` sum of the written events
  over the `genEventSumw` of the `Runs` tree. The processor divides the `genWeight` sum of the events it reads by it
  (`scaled_sum_weights` in `sidm/tools/sidm_processor.py`); left at its default of 1.0, a filtered sample is
  normalised too high by the inverse of the pass fraction.
- `trigger_fractions.py`: the pass fractions of the candidate filters in an unfiltered ntuple
  (`results/trigger_fractions.txt`, below).

Making the psets and the tasks, in the environment of a release area built with `../../cmssw/setup.sh` (the area
CRAB ships):

    python3 make_crab_tasks.py --kind data --out-dir tasks/data
    python3 make_crab_tasks.py --kind mc --out-dir tasks/mc

These give 22 data tasks (1,177 jobs) and 50 simulation tasks (2,645 jobs), with their psets in `tasks/<kind>/pset/`;
all 72 configurations (filter l2novtx_mu37) load with `CRABClient.UserUtilities`
(CMSSW_16_0_10, `crab-setup.sh`).

Output, at T3_US_FNALLPC (the part after the processed dataset is CRAB's):

    /store/group/lpcmetx/SIDM/run3_ntuples/<def-tag>/<filter>/<data|mc>/2024/<primary dataset>/<processed dataset>/<YYMMDD_HHMMSS>/000N/<name>_<job>.root

with `<def-tag>` = `b61f9e2e_ws20` (the SIDMNano commit of the definition and the window scale).

## Checks of the filter (2026-12-13, CMSSW_16_0_10, one thread, on an interactive node)

- Data, first 2,000 events of a Run2024G Muon1 file, four-path filter: 96 events written, every one with one of
  the four paths fired, and the same events as those of the unfiltered output of that file that fired one of them.
- DYto2Mu (MLL 50 to 130, powheg, RunIII2024Summer24MiniAODv6), first 1,000 events: 294 written, the same events as
  in the unfiltered output; the `Runs` tree of the filtered output holds `genEventCount` 1,000 and the
  `genEventSumw` of the unfiltered output; `skim_factor.py` gives 0.3158 (1.0000 on the unfiltered output).
- The pilot configuration of `../` regenerated with the changed `make_nano_job.py` (no `--hlt-paths`, no `--crab`) is
  byte-identical to the one the pilot jobs ran.

## CRAB test (2026-12-13)

Two tasks made with `make_crab_tasks.py --test --total-units 4 --files-per-job 2` (filter l2novtx_mu37, the
production pset otherwise, `maxMemoryMB` 3000), submitted at 19:46-19:47 UTC:
`261213_194655:musafdar_crab_crabtest_sidmnano_l2novtx_mu37_Muon1_87872e46` on `/Muon1/Run2024G-MINIv6NANOv15-v2/MINIAOD`
and `261213_194705:musafdar_crab_crabtest_sidmnano_l2novtx_mu37_DYto2Mu_Bin-MLL-50to130_TuneCP5_13p6TeV_powhegMINNLO-pythia_084236c2`
on the DYto2Mu MLL 50 to 130 powheg dataset. All jobs finished at the first attempt; the outputs are under
`/store/group/lpcmetx/SIDM/run3_ntuples/b61f9e2e_ws20/crabtest/l2novtx_mu37/{data,mc}/2024/<primary dataset>/<processed
dataset>/<task time>/0000/`. The DYto2Mu task made 3 jobs, not 2: CRAB gave one of its four files a job of its own.
Events read: from DAS per input file (data) and the `Runs` tree (DYto2Mu); CPU: user plus system time of the job;
RSS: the job's peak (`crab status --json`).

| job | site | files | events read | written | fraction | wall s per file | CPU ms per event | peak RSS MB | output bytes per event read |
|---|---|---|---|---|---|---|---|---|---|
| data 1 | T1_US_FNAL | 2 | 113,691 | 6,235 | 5.48% | 639 | 9.8 | 2,358 | 183 |
| data 2 | T2_ES_CIEMAT | 2 | 150,910 | 8,339 | 5.53% | 908 | 11.4 | 2,479 | 176 |
| DY 1 | T2_BE_IIHE | 2 | 59,427 | 20,384 | 34.30% | 1,354 | 33.0 | 2,087 | 1,114 |
| DY 2 | T2_UK_London_IC | 1 | 25,110 | 8,689 | 34.60% | 1,330 | 44.3 | 2,030 | 1,198 |
| DY 3 | T2_BE_IIHE | 1 | 25,110 | 8,655 | 34.47% | 1,027 | 33.4 | 2,071 | 1,193 |

- The fractions agree with the interactive ones (5.3% and 34.1%, below): 5.51% of 264,601 data events and 34.41% of
  109,647 DYto2Mu events; every written event fired one of the five paths.
- The `Runs` tree of each DYto2Mu output counts every event read (`genEventCount` 59,427, 25,110, 25,110, the events
  of its input files in DAS), and `skim_factor.py` on the three files gives 0.3667 (the generator-weight fraction of
  this filter in the interactive file: 0.368). Every DYto2Mu event has |genWeight| = 2458.78, so the sums depend
  only on the numbers of positive and negative weights; jobs 2 and 3 have equal sums (1,912 negative weights each in
  25,110 events) on disjoint events and lumi sections.
- The per-event CPU is 1.5 to 1.7 times the interactive estimate for data (6.8 ms) and 2 to 3 times the TTto2L2Nu
  cost used for simulation (13.6 ms): DYto2Mu passes the filter three to four times as often. At the measured
  values a data job of 50 files takes about 10 CPU hours, and a simulation job of 100 files 14 to 54 (median 38,
  with the DYto2Mu cost for every simulation sample); `make_crab_tasks.py` now sets the run-time limit from these
  values, which reaches CRAB's maximum of 2,750 minutes for 41 of the 50 simulation tasks.
- Memory: the data jobs peaked at 2,358 and 2,479 MB, at the 2,500 MB that CRAB guarantees at every site; the data
  tasks ask for 3,000 MB (CRAB warns that fewer sites may run them; both jobs ran), the simulation tasks for 2,500.

## Pass fractions of the candidate data filters

From the HLT bits of unfiltered ntuples of the study (`results/trigger_fractions.txt`): (a) the OR of the four L2
NoVtx paths, (b) (a) OR `HLT_Mu37_TkMu27`, (c) (b) OR `HLT_IsoMu24`.

| sample | events | (a) | (b) | (c) |
|---|---|---|---|---|
| T24I, Muon0 Run2024I, run 386604 lumi section 223 | 7,900 | 4.38% | 5.29% | 46.6% |
| Muon1 Run2024G, one file (the cost check's) | 10,000 | 4.48% | 5.31% | 51.9% |
| DYto2Mu MLL 50 to 130 powheg 2024 (generator-weight fraction) | 5,000 | 29.7% (32.1%) | 34.1% (36.8%) | 59.5% (63.2%) |

No unfiltered 2024 TTto2L2Nu ntuple of the study was kept, so TT has the four-path fraction of the cost measurement
only (8.6%). Adding `HLT_Mu37_TkMu27` keeps about a fifth more data events than the four paths; adding `HLT_IsoMu24`
keeps about half of all events, close to no filter. Scaled from the measured costs (a filter's cost taken as the
cost of reading plus the pass fraction times the cost of the tables, which gives 0.0058 s for the four paths
against the measured 0.0066), 2024 data take about 6,700 CPU-hours and 0.8 TB with (b) and about 17,500 CPU-hours and
4 TB with (c), against 6,460 and 0.67 TB measured with (a) and 30,200 and 8.1 TB unfiltered. These two are estimates,
not measurements.

## Splitting and the file quota

The group area (`/store/group/lpcmetx` is `/eos/uscms/store/user/lpcmetx`) had 6,769 free file entries of 1,500,000
on 2026-12-13 (`eos quota`, files "exceeded") and 155.8 TB of free logical space. One output file per job
(`results/splitting_summary.txt`, CPU per job from the measured cost per event, filtered with the four paths):

| input files per job | data jobs | simulation jobs | output files | CPU hours per job, filtered | MB per file, filtered |
|---|---|---|---|---|---|
| 10 | 5,830 | 26,214 | 32,044 | 1.1 to 1.3 | 115 to 158 |
| 20 | 2,923 | 13,121 | 16,044 | 2.2 to 2.6 | 229 to 315 |
| 50 | 1,177 | 5,263 | 6,440 | 5.5 to 6.5 | 569 to 785 |
| 100 | 596 | 2,645 | 3,241 | 10.9 to 12.9 | 1,124 to 1,561 |
| 50 data, 100 simulation | 1,177 | 2,645 | 3,822 | 5.5, 12.9 | 569, 1,561 |

The last row is what the commands above write. It fits the free entries with about 2,900 to spare, at jobs of 6 to 13
CPU hours that each read 50 to 100 files (about 175 and 300 GB) through xrootd; a failed job reruns all of them. Without a
filter no splitting fits both the quota and a sane job length (200 files per job: 1,640 files of about 26 GB, jobs of
about 100 CPU hours). Smaller jobs need more file entries: a quota increase for the group area or a merge step after
the jobs (none exists).

`../../cmssw/run_job.sh` is unchanged: it still fails a job that writes fewer events than it reads, which a filtered
job does, but CRAB jobs do not use it.
