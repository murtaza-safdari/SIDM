# CRAB configuration of the 2024 data and background ntuple production from MiniAOD

The production ran from 2026-12-13 to 2026-12-19; its outcome and the file lists for the analysis are in "Production
result and file lists" below. The samples are the 2024 rows of the cost measurement (`../../probes/production_cost/`,
`results/sizing.md`): 16 Muon0/Muon1 MINIAOD datasets
(Run2024C-I MINIv6NANOv15; 3.54 billion events in 57,885 files; the A, B and J PromptReco of the measurement are left
out, "Data list" below) and 50
RunIII2024Summer24MiniAODv6 MINIAODSIM datasets (DY, QCD, TT, dibosons; 9.06 billion events in 261,931 files), listed
with their DAS file and event counts in `datasets_2024.txt`.

## Data list

The 16 MINIv6NANOv15 datasets of Muon0 and Muon1, eras C to I: all VALID in DAS on 2026-12-13; Muon1 G and H are
the `-v2` processings (their `-v1` is INVALID); 2024I has two reprocessings, `MINIv6NANOv15-v1` (runs 386478 to
386693) and `MINIv6NANOv15_v2-v1` (386694 to 386951), on disjoint runs, so both are in. Left out, on 2026-12-13:
- Run2024A PromptReco (runs 378919 to 378968; 62 and 51 events): no lumi section in any 2024 certification JSON.
- Run2024J PromptReco (run 387343; 1 and 2 events): no lumi section in any 2024 certification JSON.
- Run2024B PromptReco (runs 378981 to 379391; 4.36 million events in each primary dataset, PD): PromptReco only,
  there is no reprocessing of 2024B; it holds about 2% of the golden lumi sections (5,907 of 287,601), at low
  instantaneous luminosity (360 events per lumi section in Muon0, against 6,094 in C to I).

JSONs: `/cvmfs/cms-griddata.cern.ch/cat/metadata/DC/Collisions24/2026-08-04/` (the same files as `latest/`),
`Cert_Collisions2024_378981_386951_Golden.json` (287,601 lumi sections, 475 runs) and `..._Muon.json` (291,793).

## Data luminosity

The lumi mask of the data ntuples is the golden JSON intersected with the lumi sections processed in both Muon0 and
Muon1: the `processedLumis.json` of every Muon0 task, merged, intersected with that of every Muon1 task, merged
(`crab report` writes it into each task's `results/`). The two PDs split the events of every lumi section between
them, so a lumi section present in only one of them holds only part of its events; the same mask goes on the events
of both PDs. It is `sidm/data/Cert_Collisions2024_378981_386951_Golden_processed_Muon0_Muon1.json` (279,913 lumi
sections in 456 runs), which `sidm/configs/run_periods.yaml` gives for 2024 with its luminosity. `make_lumi_mask.py`
builds it from the golden JSON and the 31 `processedLumis.json` files (15 Muon0 tasks, 16 Muon1 tasks; task records,
not kept in the repository), and stops if two tasks of a PD processed the same lumi section, if the PDs with tasks
are not the two named on its command line, if a file holds no lumi section or a range that ends before it starts,
or if the mask comes out empty. The luminosity is that of the two PDs read together, all 14 data samples: one PD
alone holds about half of the events of every lumi section.

Recorded luminosity from brilcalc with `normtag_PHYSICS.json` (`/cvmfs/cms-bril.cern.ch/cms-lumi-pog/Normtags/`, the
calibration approved for physics; the file is dated 2025-12-19), run on lxplus from the brilws container in
`/cvmfs/unpacked.cern.ch` (`brilcalc lumi --normtag .../normtag_PHYSICS.json -u /fb -i MASK.json`, with the container
line of `../../probes/trigger_prescales_run3/run_lumi.sh`; the mask again on 2026-12-21, by lumi section, with
`--byls -u /pb` in place of `-u /fb` and brilcalc 3.9.4: 109,379.548 /pb):

| lumi sections | /fb |
|---|---|
| golden JSON | 109.947 |
| golden, processed in Muon0 | 109.454 |
| golden, processed in Muon1 | 109.612 |
| golden, processed in both (the mask) | 109.380 |

brilcalc returns a luminosity for 279,838 of the mask's lumi sections. The other 75, in 12 runs, are outside the
lumi sections that the normtag holds for their runs (brilcalc warns, for exactly these 12 runs, that the normtag does
not cover the selection), and a query for them without the normtag returns no row either (the golden JSON has 77
that the query with the normtag does not return). They stay in the mask, as they do in any analysis that takes the
golden JSON as it is. The 75 (`results/lumi_sections_without_luminosity_2024.json`) hold 27,862 of the 194,285,990
written events of the mask (0.014%; `results/data_lumi_sections_2024.txt`): 27,546 in 39 lumi sections of runs
379774, 381113 and 385618, which hold 17 to 21% more written events per lumi section than the other lumi sections of
their runs (665 against 558, 816 against 676, 806 against 689), and 316 in the other 36. At the written events per
/fb of their runs the 27,862 are 0.016 /fb of data without a luminosity.

Another 42 lumi sections of the mask, in 10 runs, have a row with zero recorded luminosity
(`results/lumi_sections_with_zero_luminosity_2024.json`). They hold 776 written events: 451 in lumi section 107 of
run 381113 (0.288 /pb delivered; the luminosity database flags it as CMS not running: brilcalc writes 0 as its CMS
lumi section number, the second number of the `ls` column) and 325 in the other 41, 3 to 13 each, which have no beam
(`brilcalc beam -r RUN`: at most 1.2e10 protons per beam where their runs have 1.5e14 to 3.7e14): the golden JSON
keeps a few lumi sections after the beam dump of these fills.

Per era (the mask's runs in the era's datasets, brilcalc per run; written events of the two PDs in the mask from
`results/data_lumi_sections_2024.txt`):

| era | runs | lumi sections | /fb | written events | million per /fb |
|---|---|---|---|---|---|
| 2024C | 43 | 24,227 | 7.239 | 12,554,640 | 1.734 |
| 2024D | 37 | 23,107 | 7.951 | 13,719,364 | 1.725 |
| 2024E | 46 | 30,917 | 11.184 | 19,600,552 | 1.753 |
| 2024F | 121 | 69,774 | 28.030 | 50,297,798 | 1.794 |
| 2024G | 143 | 92,201 | 38.037 | 67,713,479 | 1.780 |
| 2024H | 21 | 13,029 | 5.490 | 9,808,575 | 1.787 |
| 2024I | 45 | 26,658 | 11.449 | 20,591,582 | 1.799 |
| all | 456 | 279,913 | 109.380 | 194,285,990 | 1.776 |

Per run, over the lumi sections with a recorded luminosity (the last table of
`results/events_against_luminosity_2024.txt`), the written events per /fb are between 1.57 and 1.92 million in the 399
runs above 0.02 /fb. They depend on the luminosity per lumi section of the run, its recorded luminosity over the number
of its lumi sections with one (correlation 0.66): the runs at 0.25 to 0.30 /pb per lumi section have 1.66 million
together and the runs above 0.40 have 1.80 million, while the 16 runs below 0.25 (1.76 million together below 0.20, 1.73
million from there up) hold the lowest and the highest run. A loss common to both PDs and to every lumi section of a
run, which the comparisons lumi section by lumi section below cannot see, would show here as a low run: none is more
than 10% below the rate of its row of that table (3% in the 236 runs above 0.40, which hold 69% of the luminosity). The
four L2 NoVtx paths of the filter ran at a total prescale of 1 for 99.996% of the golden luminosity
(`../../probes/trigger_prescales_run3/`, where three runs without rows in the prescale database are taken from the
trigger bits). For `HLT_Mu37_TkMu27`, the fifth path of the filter, `brilcalc lumi --hltpath "HLT_Mu37_TkMu27_v*"` over
the mask returns the luminosity of the mask in the 453 runs with rows, less the 3.9 /pb of the 13 lumi sections flagged
as CMS not running. In the other three (380126 to 380128, 0.653 /fb) the written events with the path are 810, 780 and
766 per /pb, against 797 in run 380115 and 832 +- 17 in run 380195, the runs of the mask before and after them.

`check_data_lumis.py` compares the two PDs lumi section by lumi section in the files themselves: it reads the
`LuminosityBlocks` tree, one entry per lumi section processed, and the run, lumi section and event number of every
written event of all 978 data files (`results/data_lumi_sections_2024.txt`; 10 to 13 minutes with 4 processes on a
shared node, the largest process at 2.6 GiB of memory). The files hold as many lumi sections as the
`processedLumis.json` files, 290,331 in Muon0 and 290,676 in Muon1; every lumi section of the mask is among them in each
PD and none is in two files of a PD. No event is written twice: by run and event number, none of the 99,038,112 Muon0
and 99,186,481 Muon1 events is repeated within its PD or is in both, and no run is in the files of two eras. The events
of a lumi section are split evenly between the PDs, so the written events n0 and n1 should differ by counting statistics
only: z = (n0 - n1) / sqrt(n0 + n1) has mean -0.0002 and standard deviation 0.991 over the 279,913 lumi sections, 12
beyond 4 (17.7 for a unit Gaussian) and none beyond 4.6. At the mean of 347 events per PD, a lumi section whose events
were missing in one PD would be at about 19 and one that lost a third of them at about 5; a smaller loss in one lumi
section does not stand out. Per run the largest are -3.4 and -3.2 (382922 and 383694; 1.2 of 456 runs expected beyond
3), per era all are below 0.8, and the mask holds 97,143,092 Muon0 and 97,142,898 Muon1 events. 1,895,020 and 2,043,583
written events (2.0%) are outside the mask. 113 lumi sections of the mask have no written event in either PD and 60 in
one of them (101 events in the other; all listed in the results file): together they carry 1.1 /pb, 0.96 /pb of it in
two lumi sections of run 384614 that are part of what follows.

A loss common to both PDs does not show in that comparison. `compare_events_luminosity.py` holds the written events
of every lumi section against its recorded luminosity (`results/events_against_luminosity_2024.txt`; its inputs are
the table per lumi section that `check_data_lumis.py` writes beside its results and the output of
`brilcalc lumi --normtag .../normtag_PHYSICS.json -u /pb -i MASK.json --byls`, and it also writes the two lists
above, of the lumi sections without a luminosity and with zero luminosity). At the written events per /pb of its
run, the luminosity predicts 20 events or more in 279,211 of the 279,796 lumi sections with a luminosity (all but
2.5 /pb), and the written events are between 0.85 and 1.11 times the prediction in 98% of them. 66 lumi sections
hold fewer than half: 12.90 /pb with 1,428 written events where 23,378 are predicted, so at least 12.1 /pb of the
109.380 /fb (0.011%) is luminosity without events. At least: a lumi section that lost less than half of its events
is not among the 66 (the 154 below 0.7 times the prediction lack 13.8 /pb together, with the tail of the ordinary
spread among them: 0.1% of the lumi sections are below 0.755), and the prediction is the rate of the lumi section's
own run (the rates of the runs are above).
- 23 of them (9.92 /pb, 205 events) are among the last lumi sections of the mask in runs 384579 (from 559) and 384614
  (from 1276): the beams had been dumped (`brilcalc beam`: both intensities fall from about 3e14 protons to 1.3e10 or
  less in lumi sections 559 and 1276) and brilcalc still gives these lumi sections a luminosity. The MINIAOD datasets
  of both PDs hold as few events there (DBS: 22 to 68 per lumi section in each, 7,300 to 7,900 in the last lumi
  sections before that of the dump).
- The other 43 (2.98 /pb, 1,223 events where about 5,300 are predicted) are one or two lumi sections per run. 38 of
  them (2.07 /pb) are among the first 50 lumi sections of their run. Three are the last lumi section with beam
  before a dump (451 of run 380377, 2131 of run 384981 and 322 of run 385012; 0.80 /pb: the beam is there in it and
  gone in the next). They hold 11 to 13% of the events their recorded luminosity predicts, where the last lumi
  sections with beam of runs 384579 and 384614 (558 and 1275) hold 84% and 94%. The other two are 69 of run 384591
  and 93 of run 385567 (0.10 /pb), where the event count changes by factors from one lumi section to the next. In
  these five the ntuples hold 4 to 7% of the events of the MINIAOD datasets (DBS), as in the lumi sections around
  them (5 to 6%): the events are missing upstream of this production, for a reason not looked into. Over the 43,
  the two PDs, processed in separate tasks, hold 630 and 593 of the events.

Two lumi sections hold more than twice the prediction (142 and 178 of run 381113, 1,537 events against 364): the
luminosity database flags them as CMS not running and records 0.20 /pb of the 0.91 /pb delivered in them. The
number in `run_periods.yaml` is brilcalc's for the mask as it is: it includes the 0.012 /fb or more without events
and leaves out the lumi sections without a luminosity, whose events are worth 0.016 /fb. The two are of opposite
sign and each is about 0.01% of the total.

The golden luminosity not processed is 0.493 /fb in Muon0 and 0.335 /fb in Muon1, almost all of it in lumi sections
that no MINIv6NANOv15 dataset holds:
- era B (0.132 /fb in each PD): PromptReco only, left out ("Data list");
- Muon0 run 381164 (era E, 0.219 /fb): 499 of its golden lumi sections are not in
  `/Muon0/Run2024E-MINIv6NANOv15-v1/MINIAOD`; Muon1 has them;
- runs 386615 to 386617 (era I, about 0.1 /fb in each PD): only in `Run2024I-PromptReco-v1`;
- elsewhere at most 0.030 /fb per era in a PD, mostly a few lumi sections per run; the largest are run 383854 (era
  G; 45 lumi sections, 0.020 /fb, in both PDs) and Muon1 run 380531 (era D; 36 lumi sections, 0.012 /fb);
- Muon1 run 380470 (era D): 9 golden lumi sections (274 to 277, 315 to 319) are in one input file that DAS marks
  invalid, so they were not processed.

## Files

- `../../cmssw/make_nano_job.py --kind KIND --window-scale 20 --out-dir DIR --crab --name NAME [--hlt-paths P1,P2,...]`:
  the pset, one per kind (data2024, mc2024) and filter. `--crab` leaves the input files to CRAB and writes no job line.
  `--hlt-paths` puts a TriggerResultsFilter on the paths given first on the NANO path, so that only events that fired
  one of them are written; on simulation the generator-weight table also runs on a path of its own, so that the `Runs`
  tree (`genEventCount`, `genEventSumw`, the LHE and parton-shower sums) counts every event read. The path list is the
  parameter; versions are written `_v*`.
- `make_crab_tasks.py`: one CRAB task configuration per dataset of a kind (FileBased splitting, one output file per job,
  no publication, no job logs copied to EOS), or `--summary`, the sizing of every task
  (`results/sizing_l2novtx_mu37.txt`, below). It makes the pset itself with `make_nano_job.py --crab`, with the filter
  chosen on 2026-12-13 for data and simulation alike (`--filter l2novtx_mu37`: the four L2 NoVtx paths of the trigger
  selection, `HLT_DoubleL2Mu23NoVtx_2Cha`, `HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed`, `HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4`
  and `HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4`, OR `HLT_Mu37_TkMu27`, the reference trigger of the efficiency
  measurement; `--hlt-paths` replaces the list). Files per job: per task the largest of 100 and 50 (data) or 400, 200,
  100, 50 and 25 (simulation) whose job is expected to take at most 20 CPU hours (sizing below): few, large jobs keep
  the number of output files, and so of entries in the group area's file quota, low. `--files-per-job` sets one value
  for every task. `--def-commit C` (required) tags the outputs: the pset's definition tag is `SIDMNano/MiniAODDSA@C` and
  the output directory `C_ws20`. The script stops unless the SIDMNano sources of the release area CRAB ships
  (`$CMSSW_BASE/src/SIDMNano`) are those of C file by file, and `make_nano_job.py` and `make_crab_tasks.py` are those of
  C, so that C holds the whole configuration chain. `--test --total-units N` writes test tasks of N input files under
  `crabtest/`.
- `pass_fractions_nano.py`: the pass fraction of the filter in one central NanoAODv15 file per simulation sample
  (`results/pass_fractions_mc2024.txt`).
- `disk_replicas.py`: complete disk replicas of the input datasets in Rucio, read-only
  (`results/disk_replicas_2024.txt`).
- `skim_factor.py FILES`: the `skim_factor` of a filtered simulation sample, the `genWeight` sum of the written events
  over the `genEventSumw` of the `Runs` tree. FILES are all the outputs of the sample, those without written events
  included: the location YAMLs do not list those, and from a YAML's list alone the factor of
  `DYto2E-4Jets_Bin-MLL-10to50_13p6TeV` comes out 19% too high. The processor divides the `genWeight` sum of the
  events it reads by it (`scaled_sum_weights` in `sidm/tools/sidm_processor.py`); left at its default of 1.0, a
  filtered sample is normalised too high by the inverse of the pass fraction. It takes the last `Runs` entry of each
  run, as `scan_outputs.py` does ("Production result and file lists"), and names a file that has several. It
  also prints the relative uncertainty of `genEventSumw` with a WARNING where `make_locations.py` leaves a sample
  out, and stops on a path given twice or on a sum that is not finite. The events read that it prints are to be
  compared with the DAS count: it cannot know that a file is missing, or given under two names.
- `trigger_fractions.py`: the pass fractions of the candidate filters in an unfiltered ntuple
  (`results/trigger_fractions.txt`, below).
- `scan_outputs.py task_output_dirs.txt OUT.tsv [WORKERS]`: one row per output file of the production (the path EOS
  resolves it to, events, branches; on simulation the sums of `genWeight` and of its square over the written events
  and the `Runs` sums; on data the runs of the written events), read over xrootd. It stops before it reads a file if
  a line of the list is not three fields, or if a directory cannot be listed, holds no file, has a file under a
  `failed/` directory (where CRAB puts the output of failed jobs), or has a file in common with another line of
  the list (the same directory twice, under the other name of its area, or inside another). It does not start if
  `OUT.tsv` exists, or `OUT.tsv.part`, the table of a scan that is running or that stopped; it takes the `.part`
  before it lists anything and never replaces an `OUT.tsv`, so two scans cannot write one table. A file in which
  the event count of a run's `Runs` entries goes down from one entry to the next gets an ERROR row, and
  `make_locations.py` stops on any ERROR row.
  `task_output_dirs.txt`: the output directory of each CRAB task, the two tasks without output as comments.
- `make_locations.py OUT.tsv datasets_2024.txt excluded_inputs.txt OUT_DIR`: writes four files into OUT_DIR. The two
  location YAMLs of the production, with the `skim_factor` of each simulation sample, go to `sidm/configs/ntuples/`.
  `samples_left_out_2024.yaml` (the entries of the simulation samples that cannot be normalised) and
  `locations_summary_2024.txt` go to `results/`: a YAML in `sidm/configs/ntuples/` is one that
  `condor/run_sidm_chunk.py` takes the metadata of a sample from. The script stops and writes nothing if a check fails
  (listed in its docstring). `excluded_inputs.txt`: the input file left out of the production (below).
- `make_lumi_mask.py GOLDEN.json TASK_LUMIS.txt OUT.json Muon0 Muon1`: the lumi mask of the data ntuples ("Data
  luminosity"). `TASK_LUMIS.txt` has one line per data task, `<PD> <path of its processedLumis.json>`.
- `check_data_lumis.py DATA.yaml MASK.json OUT.txt [WORKERS [LIST.json ...]]`: the lumi sections and the written
  events per lumi section in the data files of the two PDs, compared, the events written twice and the lumi sections
  of the mask without a written event ("Data luminosity"); with `LIST.json` files, also the events in the lumi
  sections each lists. Its inputs are the location YAML, the mask and the lists; it reads the data files over
  xrootd. Beside `OUT.txt` it writes `OUT_per_lumi_section.tsv`, the written events of each PD in every lumi section
  of the mask (5 MB, not kept in the repository). The lists come from `compare_events_luminosity.py`, which needs
  that table and not the lists: a first run without lists gives the table, a second with them the counts of
  `results/data_lumi_sections_2024.txt`.
- `compare_events_luminosity.py PER_LS.tsv BYLS.csv OUT.txt [NO_LUMINOSITY.json ZERO_LUMINOSITY.json]`: the written
  events of every lumi section, from that table, against its recorded luminosity, and the written events per /pb of
  the runs ("Data luminosity"). `BYLS.csv` is the output of
  `brilcalc lumi --normtag .../normtag_PHYSICS.json -u /pb -i MASK.json --byls -o BYLS.csv` (25 MB, not kept in the
  repository); the script stops on one that is not in /pb. With the last two arguments it writes the lumi sections of
  the mask without a luminosity and with zero luminosity (`results/lumi_sections_without_luminosity_2024.json` and
  `results/lumi_sections_with_zero_luminosity_2024.json`).

Making the psets and the tasks: in the environment of a release area built with `../../cmssw/setup.sh` from a
checkout of this repository (the area CRAB ships; `setup.sh` links `SIDMNano/` of the checkout into it), the
configurations of 2026-12-13 were made with

    /cvmfs/cms.cern.ch/common/cmssw-el8 -B /uscms_data -- bash -c 'source /cvmfs/cms.cern.ch/cmsset_default.sh &&
      cd AREA/CMSSW_16_0_10/src && eval $(scramv1 runtime -sh) && cd OUT &&
      python3 CHECKOUT/sidm/studies/run3_miniaod_ntuples/s5/crab/make_crab_tasks.py --kind data --def-commit 65e6969a --out-dir tasks/data &&
      python3 CHECKOUT/sidm/studies/run3_miniaod_ntuples/s5/crab/make_crab_tasks.py --kind mc --def-commit 65e6969a --out-dir tasks/mc'

(AREA, OUT, CHECKOUT: the release area, the output directory, the checkout). 65e6969a is the commit that introduced
this version of `make_crab_tasks.py` and of its inputs `datasets_2024.txt` and `results/pass_fractions_mc2024.txt`;
any later commit with the same SIDMNano sources, `make_nano_job.py`, `make_crab_tasks.py` and inputs passes the check
as well, and a merge that keeps the commit (not a rebase or squash) keeps the tag resolvable. The commands write 16
data tasks (588 jobs) and 50 simulation tasks (2,408 jobs), the psets in `tasks/<kind>/pset/` with the definition tag
`SIDMNano/MiniAODDSA@65e6969a`; all 66 configurations load with `CRABClient.UserUtilities` (`crab-setup.sh`). With
an earlier tag (b61f9e2e, 8076de14, 2d6c381e) or a dataset list other than the committed one the script stops.

Output, at T3_US_FNALLPC (the part after the processed dataset is CRAB's):

    /store/group/lpcmetx/SIDM/run3_ntuples/<def-tag>/<filter>/<data|mc>/2024/<primary dataset>/<processed dataset>/<YYMMDD_HHMMSS>/000N/<name>_<job>.root

with `<def-tag>` = `65e6969a_ws20` (the tagging commit and the window scale, `--window-scale 20` of
`make_nano_job.py`). The CRAB test below ran before the tag was an argument and wrote under
`b61f9e2e_ws20/crabtest/`.

## Production result and file lists

The 66 tasks and the reruns of their failed jobs (further tasks over the same datasets) make 159 tasks, 157 of them
with output (two reruns, of DYto2Tau-4Jets MLL-50 ext2 and of TTto4Q ext2, were killed before a job of theirs
finished), 9,712 files in all: those of 140 tasks under the group area (path above), those of 17 later reruns under
`/store/user/musafdar/SIDM/run3_ntuples/` with the same layout. Checked for every dataset after its last task, against
the records of its CRAB tasks (`crab report` and `crab status`, which are not kept in the repository): the
input files of its tasks together are its DAS file list and none was read twice; every finished job has its output on
EOS and there is no other output; on data, every golden lumi section of the dataset was processed except the 9 of
Muon1 run 380470 (above). One input file of TTto4Q ext2 is left out (18,000 events; its name is in
`excluded_inputs.txt`), where every read stops at the same record with a ROOT basket error; its replicas carry the
checksum DAS records, so the file was written that way.

File lists, version `sidmnano_65e6969a_ws20_l2novtx_mu37`, for `utilities.make_fileset`:
`sidm/configs/ntuples/data_run3_2024.yaml` (14 samples, one per PD and era, 978 files; the two 2024I datasets of a PD
cover disjoint runs and make one sample) and `sidm/configs/ntuples/backgrounds_run3_2024.yaml` (34 samples, one per
primary dataset with its extensions, 8,459 files; two more samples cannot be normalised and are kept out of it, in
`results/samples_left_out_2024.yaml`, below: 36 samples and 8,546 files in all). A simulation sample is named by its
primary dataset without tune and generator and with the collision energy kept (`WW_13p6TeV`,
`DYto2Mu-4Jets_Bin-MLL-50_13p6TeV`): `sidm/configs/cross_sections.yaml` is keyed by sample name alone, and its `WW`,
`WZ` and `ZZ` are the 13 TeV cross sections of the 2018 samples, which 2024 samples of those names would be given
without a warning. The names carry no year: a 2022 or 2023 production named the same way gives the same names, and
`make_fileset` replaces a sample of the `fileset` it is given that has the same name, so each year needs a `fileset`
of its own. `bkg_group` in `sidm/studies/limit_plotting/datacard_tools.py` matches QCD, DY and TT by the start of the
name and the dibosons by the whole name, so `WW_13p6TeV`, `WZ_13p6TeV` and `ZZ_13p6TeV` go to its "other" group until
its diboson rule knows them. 188 simulation outputs without written events are not listed; their `Runs` sums are in
the skim factors. Samples with files in both areas have an empty `path` and file names that start below `/store/`
(`group/lpcmetx/...`, `user/musafdar/...`). File names repeat within a sample, since the outputs of every task are
numbered from 1 (in 28 of the 36 simulation samples and 11 of the 14 data samples, up to ten files of one name): a
list of files to skip has to hold whole paths, and `utilities.apply_census_veto`, which matches the last path
component, would drop every file of that name. Per dataset and per sample: `results/locations_summary_2024.txt`. Made
on cmslpc with the `sidm_venv` python on 2026-12-21 (the table `files_2024.tsv`, one row per file, is not kept in the
repository; the scan took 58 minutes with its 4 processes, and gave the same table byte for byte when run again
twice, in 86 and 68 minutes, the second time with the script as it is here; the four files that the second command
writes into OUT_DIR go where "Files" says):

    python scan_outputs.py task_output_dirs.txt files_2024.tsv
    python make_locations.py files_2024.tsv datasets_2024.txt excluded_inputs.txt OUT_DIR

Checks in `make_locations.py`: on simulation, the `Runs` `genEventCount` of a dataset's outputs equals its DAS event
count (minus the excluded file's 18,000 events for TTto4Q ext2) for all 50 datasets, and the datasets of a sample are
one primary dataset in one processing; on data, the datasets of a sample have no run in common (2024I: runs 386478 to
386693 and 386694 to 386951); no file is in the table twice by the path EOS resolves it to (it serves the group area
as `/store/group/lpcmetx` and as `/store/user/lpcmetx`), lacks an `Events` tree or lies outside the directories of its
dataset; every file name rebuilt from the YAMLs as `make_fileset` builds it is one of the scanned files; no dataset or
excluded input is listed twice, every generator-weight sum is a finite number, and no comment line of a YAML is a
list item with a file name (`sidm/tools/file_census.py` takes such a line for a file retired from the sample above
it, and its list of files to skip would then drop live files of that sample). A data output lost after its job
finished would pass these checks; the comparison with the CRAB records above excludes it, and so does
`check_data_lumis.py`, which finds every lumi section of the mask in the files of both PDs ("Data luminosity"). Read
through `make_fileset` on cmslpc, the YAMLs give 48 samples (14 data, 34 simulation) with their files and metadata and
a `KeyError` for each of the two samples left out (the same call reads them, 78 and 9 files, from
`results/samples_left_out_2024.yaml`), files of both areas open, and in 17 data files (the first of each sample in
each area) the lumi mask keeps the events of 13,996 of the 14,204 lumi sections that have written events, as a direct
lookup in the JSON does.

The skim factor of a sample is exact for its whole file list: the `genWeight` sum of its written events over the
`Runs` `genEventSumw` of all its outputs, the 188 without written events included (a `genEventSumw` rebuilt from the
`Runs` trees of the listed files alone would miss those). A part of the list can be read with the same factor: an
event then weighs luminosity x cross section x its `genWeight` x skim factor / (the `genWeight` sum of the written
events read), and a yield comes out as that of the whole list, with the statistical precision of the part, wherever
the part is a fair sample of the list (a fraction of every file, or files taken without regard to their dataset).
The case to look at is a part that takes the datasets of a merged sample in other proportions than the list does.
`make_fileset(max_files=N)` is one: it takes the first N files of a list, and the lists are ordered by dataset (the
first 652 files of `DYto2Mu-4Jets_Bin-MLL-50_13p6TeV` and the first 554 of `DYto2Tau-4Jets_Bin-MLL-50_13p6TeV` are
those of the dataset; the extensions follow). What such a part gets wrong is the difference, between its datasets
and the whole list, of the efficiency of the selection on the written events; the factors of the datasets, below,
say how alike the datasets are and are not that difference. Nine samples are merged from a dataset and its
extensions, 23 datasets in all. The factors of the 20 datasets with more than 100,000 written events are within
0.4% of their sample's; those of the three of `DYto2E-4Jets_Bin-MLL-50_13p6TeV` (6,212 written events together)
within 3.6%, at about 2% precision each. In two samples the datasets differ beyond statistics, and the
generator-level sums show that they were not generated identically (all files of the two samples for the `Runs`
sums, 2,213, and 1,557 of them for the written events; the errors of the `Runs` sums are from the scatter between
files, those of the pass rates are counting errors):
- `DYto2Mu-4Jets_Bin-MLL-50_13p6TeV`: the dataset passes the filter 0.07% and 0.08% (relative) more often than its
  two extensions (7 and 8 standard deviations; the extensions agree with each other, 0.5), each of the five paths by
  0.07% to 0.14%, for a reason not understood. Over all events read, `LHEScaleSumw` with both scales halved,
  relative to `genEventSumw`, is 0.895301 in the dataset, 0.895216 in ext2 (19 standard deviations away) and
  0.895873 in ext1 (108). Of the written events, 71.27%, 71.42% and 70.25% have no LHE jet, and the mean LHE boson
  pT is 11.98, 11.91 and 12.39 GeV. These generator-level differences set ext1 apart, while the pass rate sets the
  dataset apart from both extensions, as the dates of production do (below): they do not explain it. The pileup
  distributions agree (mean 45.43 in each).
- `DYto2Tau-4Jets_Bin-MLL-50_13p6TeV`: the dataset passes 0.7% less often than its two extensions together (3.4
  standard deviations). The same sum is 0.895221 in the dataset and 0.895958 and 0.896012 in the extensions (158
  and 169 standard deviations); 61.71% of the written events have no LHE jet against 60.57% and 60.53%, the mean boson
  pT is 26.6 GeV against 27.4 and 27.5, and `HLT_Mu37_TkMu27` fires 1.8% and 1.6% more often in the extensions (3.2
  and 2.9 standard deviations). Here every difference sets the dataset apart from both extensions.

DAS dates the two datasets to April and September 2025 (prepids `GEN-RunIII2024Summer24MiniAODv6-00266` and `-00267`,
CMSSW_15_0_2) and their four extensions to October 2026 (`-00699`, `-00702`, `-00700`, `-00703`, CMSSW_15_0_21). The
samples merge them, as extensions are meant to be used: the differences are below 0.1% in the pass rate of the first
sample, 0.7% in that of the second, and at the percent level in jet multiplicity and boson pT, so a study that is
sensitive to those should compare the datasets of these two samples first. In the other seven samples the largest
difference of a dataset from the rest of its sample is 2.6 standard deviations (WW, 0.6%; its `PSSumw` agree, and it
has no LHE weights).

No factor makes a normalisation better known than `genEventSumw` itself. `make_locations.py` computes, per sample, the
relative statistical uncertainty of that sum over the n events read, sqrt(genEventSumw2 / genEventSumw^2 - 1/n): zero
for equal weights, 1/sqrt(k) when k events carry the sum (genEventSumw^2 / genEventSumw2, and likewise for any set
of events, is its effective number of events). A yield from the whole list is a ratio to `genEventSumw`,
and how much of this uncertainty comes on top of the statistical error of its histogram depends on where the large
weights are: the relative variance on top is 1 - 2 f/p times genEventSumw2 / genEventSumw^2, with f and p the shares
of the sum of squares and of the sum of weights that the selected events carry. That is all of it when the events
that carry the sum of squares fail the selection (f = 0), and a negative number when the selected events are typical
of the sample (f = p): their fluctuations are in the error of the histogram already and cancel in part in the ratio,
so the error of the histogram alone then overstates that of the yield. For a selection whose weights sum to a
positive number the term is never more than the whole uncertainty; where they sum to a negative number (p < 0) it
is more. A part of the list is normalised by the `genWeight` sum of its own written events, which is known less
well, and by the skim factor, a ratio of two sums over the whole list with an uncertainty of its own: for a
selection whose weights sum to a positive number the term on top is then at most about the two added in quadrature,
1/sqrt of the effective number of the written events of the part and the uncertainty of the skim factor (below, for
`MLL-4000to6000`).

The uncertainty is below 0.25% in 33 of the 36 samples; the other three, all `DYto2Mu_Bin-MLL-*` (powheg MiNNLO),
have a WARNING, and the first two below are left out of the location YAML: `make_locations.py` writes their
entries, in the format of a location YAML, to `results/samples_left_out_2024.yaml` and leaves a comment in their
place, so `make_fileset` does not know them. A study of the two samples themselves reads them with
`location_cfg='../../studies/run3_miniaod_ntuples/s5/crab/results/samples_left_out_2024.yaml'` in `make_fileset`; a
condor job does not find them there, since `condor/run_sidm_chunk.py` looks the metadata of a sample up in the YAMLs
of `sidm/configs/ntuples/` only and falls back, with a warning, to a `skim_factor` of 1 and the year 2018.
- `MLL-10to50`: a few input events with enormous `genWeight` (up to about 1e21, against about 1e4 for the written
  events), none of which pass the filter, carry `genEventSumw`: the whole uncertainty is on top of any histogram. The
  175 million events read have an effective number of 7, and 47 of the 78 outputs fewer than 10 each. The sample
  cannot be normalised from these ntuples; `DYto2Mu-4Jets_Bin-MLL-10to50_13p6TeV` (madgraph) covers the same mass
  range.
- `MLL-6000to13600`: the weights of the 972,131 events read sum to a negative number (-0.0488, known to 1.6%), so the
  weight the sample is normalised with, luminosity x cross section / `genEventSumw`, is negative and every event would
  count with the opposite sign. The weights of its written events sum to a negative number as well, so its skim factor
  (0.92) and a yield made with it look ordinary: 73.5% of the written weights are negative, and they sum to a
  negative number in every slice of the LHE dimuon mass.
- `MLL-4000to6000`: 1.8% (an effective number of 3,037 for 996,927 events read). It stays. Its written events carry 70%
  of the sum of squares and 93% of the sum of weights, and 31.5% of their weights are negative. Read as a whole list, a
  selection whose weights sum to a positive number adds at most about that 1.8%, as estimated, to the error of its
  histogram. A part adds more: the six files hold 700 to 699,854 written events with effective numbers of 10 to 2,515
  (3,709 together) and the skim factor is known to 1.0%, so a file read alone adds up to about 2.1% (the largest file)
  to 31% (the first of the list, the one `max_files=1` reads). Above an LHE dimuon mass of 5.25 TeV the written weights
  sum to a negative number (-0.026 +- 0.003, against 1.140 below it): a yield from the upper part of the mass range of
  this sample is negative. The cause was not looked into.

The uncertainty is itself estimated from the weights that were drawn, so where few events carry the sum of the squares
it is poorly known itself, and more likely too small than too large. In the written events of `MLL-1500to2000`,
`MLL-2000to4000`, `MLL-4000to6000` and `MLL-6000to13600` the ten largest weights carry 45%, 70%, 72% and 95% of the
sum of squares, and the largest is about 610, 920, 3,100 and 5,200 times the median: a selection that keeps one of
them has that event's weight as its statistical error, and one that keeps none underestimates it. In `MLL-800to1000`
and `MLL-1000to1500` the ten largest carry less than 4% (the largest is about 150 and 120 times the median), and in
the five bins from 50 to 800 GeV less than 0.1% (at most 32 times the median). The written events of `MLL-10to50`
are regular (the largest weight is 24 times the median, the ten largest carry 0.9% of the sum of squares, 1.9% of
the weights are negative): only its `genEventSumw` is unusable.

The two `DYto2Mu` sets simulate the same process: `DYto2Mu-4Jets_Bin-MLL-*` (madgraph; 10 to 50 GeV and above 50 GeV)
and `DYto2Mu_Bin-MLL-*` (powheg; twelve mass bins from 10 GeV up). Do not use two samples for the same mass range. One
WZ output has three `Runs` entries for run 1 (its job wrote the run in fragments, each entry with the counts up to
that point); `scan_outputs.py` takes the last entry of each run. The `Runs` trees also hold the sums for the scale,
PDF and parton-shower variations (`LHEScaleSumw`, `LHEPdfSumw`, `PSSumw`), in the 188 outputs without written events
as well. NanoAOD stores each of them divided by the `genEventSumw` of its entry, so the value of a sample is their
average over every output of the sample (`task_output_dirs.txt`, not the files a YAML lists) weighted by
`genEventSumw`, from the last entry of each run as for `genEventSumw`. The skim factor does not carry them: a
variation normalised to its own total has `genEventSumw` times that average as its denominator.

Not yet in the processor for 2024: cross sections for these sample names (`sidm/configs/cross_sections.yaml` has
none of the 36, so the processor stops on each until its 13.6 TeV value is entered), the corrections
(`sidm/configs/corrections.yaml` has none for 2024), and the MET of these ntuples is `PFMET` (Run 3 NanoAOD has no
`MET` collection; `sidm/definitions/objects.py` reads `MET`). The skim factors are sums in double precision; the
processor sums `genWeight` in single precision (`ak.sum` of the float32 branch, chunk by chunk), which differs from
the double-precision sum by up to about 5e-4 (relative) per 50,000-event chunk (five of these samples, awkward
2.8.7). In a file of TTto2L2Nu and in one of DYto2Mu 50 to 130 GeV (both powheg) every full chunk is low by the same
amount (5.2e-4 and 3.4e-4), and the sum of the file by nearly as much (5.0e-4 and 3.3e-4); in a file of
DYto2Mu-4Jets (madgraph) the chunks differ in sign and the sum is right to 1e-6.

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
  with the DYto2Mu cost for every simulation sample). This led to the per-task sizing below.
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

## Sizing of the production and the file quota

Cost per event read with the filter: CPU = 5.8 ms + 87 ms x f, output 3.3 kB per written event, f the pass fraction.
The line goes through the CRAB test (data 10.6 ms at 5.5%, DYto2Mu 35.7 ms at 34.4%, means of its jobs) and the
TTto2L2Nu cost measurement (13.6 ms at about 9%); the output per written event is 3.3 kB in both test tasks. f: 5.5%
for data (the test); for each simulation dataset the unweighted fraction in the first file (by name) of its central
RunIII2024Summer24NanoAODv15 dataset (the child dataset in DAS with the same processing version; all 50 datasets have
one; 776 to 821,000 events per file), from the HLT bits of the five paths, all present in every file
(`results/pass_fractions_mc2024.txt`, generator-weighted fraction beside it). The DYto2Mu MLL 50 to 130 file gives
34.23%, the CRAB test 34.41% on four other files of that dataset.

Totals (`results/sizing_l2novtx_mu37.txt`): data 588 output files, 0.64 TB, 10,400 CPU hours; simulation 2,408 output
files, 2.29 TB, 31,400 CPU hours; together 2,996 files, 2.9 TB and 41,800 CPU hours. Data tasks: all 16 at 100 files
per job, longest expected job 19.7 CPU hours. Simulation tasks: 1 at 400 files per job, 33 at 200, 2 at 100, 13 at 50,
1 at 25 (DYto2Mu-4Jets MLL-50 v3, 558 jobs); longest expected job 19.2 CPU hours. The run-time limits of the tasks
are 1,208 to 2,361 minutes. The group area (`/store/group/lpcmetx` is `/eos/uscms/store/user/lpcmetx`) had 6,435
free file entries of 1,500,000 on 2026-12-13 at 16:47 (`eos quota`, files "exceeded"; 6,769 the same morning) and
155.8 TB of free logical space: the production leaves about 3,400 entries. The five paths are muon triggers: 12 simulation
tasks pass less than 0.1% of their events (DYto2E, DYto2Tau, QCD below 120 GeV and DYto2Mu below 50 GeV); they are
kept, since the analysis has to show what they contribute.

Each task reads its input where CRAB finds it. In Rucio on 2026-12-13 (`results/disk_replicas_2024.txt`, which also
lists the six data datasets left out since) every block of the 66 datasets has a complete disk replica and none is on
tape only; 65 datasets are complete at a single disk RSE, and DYto2Mu MLL 50 to 130 has 761 of its 765 blocks at
T1_US_FNAL_Disk and the other four complete at other disk RSEs. 33 datasets are complete on FNAL disk and 12 more in
part. Nothing was requested in Rucio.

| kind | primary dataset (simulation: shortened) | processing | pass (weighted) | files per job | jobs | CPU h per job | output TB | disk RSEs with all of it | FNAL disk blocks |
|---|---|---|---|---|---|---|---|---|---|
| data | Muon0 | Run2024C-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 17 | 17.6 | 0.018 | 3 | 20/20 |
| data | Muon0 | Run2024D-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 20 | 18.1 | 0.022 | 2 | 46/46 |
| data | Muon0 | Run2024E-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 28 | 18.2 | 0.031 | 2 | 0/91 |
| data | Muon0 | Run2024F-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 75 | 17.4 | 0.080 | 2 | 138/138 |
| data | Muon0 | Run2024G-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 106 | 17.9 | 0.117 | 3 | 210/210 |
| data | Muon0 | Run2024H-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 17 | 16.9 | 0.017 | 2 | 0/30 |
| data | Muon0 | Run2024I-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 18 | 16.3 | 0.018 | 2 | 0/63 |
| data | Muon0 | Run2024I-MINIv6NANOv15_v2-v1 | 5.5% (CRAB test) | 100 | 19 | 16.7 | 0.019 | 2 | 82/82 |
| data | Muon1 | Run2024C-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 17 | 17.6 | 0.018 | 2 | 19/19 |
| data | Muon1 | Run2024D-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 20 | 18.1 | 0.022 | 2 | 38/38 |
| data | Muon1 | Run2024E-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 28 | 18.5 | 0.031 | 2 | 25/25 |
| data | Muon1 | Run2024F-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 73 | 17.9 | 0.080 | 2 | 0/64 |
| data | Muon1 | Run2024G-MINIv6NANOv15-v2 | 5.5% (CRAB test) | 100 | 99 | 19.3 | 0.117 | 2 | 41/41 |
| data | Muon1 | Run2024H-MINIv6NANOv15-v2 | 5.5% (CRAB test) | 100 | 15 | 19.7 | 0.017 | 2 | 9/9 |
| data | Muon1 | Run2024I-MINIv6NANOv15-v1 | 5.5% (CRAB test) | 100 | 18 | 16.7 | 0.018 | 2 | 0/19 |
| data | Muon1 | Run2024I-MINIv6NANOv15_v2-v1 | 5.5% (CRAB test) | 100 | 18 | 17.5 | 0.019 | 2 | 0/23 |
| mc | DYto2E-4Jets_Bin-MLL-10to50_madgraphMLM | -v2 | 0.00% (0.00%) | 200 | 54 | 12.1 | 0.000 | 2 | 360/360 |
| mc | DYto2Mu-4Jets_Bin-MLL-10to50_madgraphMLM | -v2 | 0.17% (0.17%) | 200 | 67 | 11.7 | 0.003 | 1 | 748/748 |
| mc | DYto2Tau-4Jets_Bin-MLL-10to50_madgraphMLM | -v2 | 0.01% (0.01%) | 200 | 64 | 12.5 | 0.000 | 1 | 0/753 |
| mc | DYto2E-4Jets_Bin-MLL-50_madgraphMLM | -v3 | 0.00% (0.00%) | 200 | 64 | 12.6 | 0.000 | 2 | 0/328 |
| mc | DYto2E-4Jets_Bin-MLL-50_madgraphMLM | ext1-v2 | 0.00% (0.00%) | 200 | 43 | 12.0 | 0.000 | 3 | 6/151 |
| mc | DYto2E-4Jets_Bin-MLL-50_madgraphMLM | ext2-v2 | 0.00% (0.00%) | 200 | 46 | 10.1 | 0.000 | 1 | 12/344 |
| mc | DYto2Mu-4Jets_Bin-MLL-50_madgraphMLM | -v3 | 37.07% (37.07%) | 25 | 558 | 10.1 | 0.650 | 2 | 0/461 |
| mc | DYto2Mu-4Jets_Bin-MLL-50_madgraphMLM | ext1-v2 | 37.00% (37.00%) | 50 | 132 | 19.2 | 0.292 | 2 | 154/154 |
| mc | DYto2Mu-4Jets_Bin-MLL-50_madgraphMLM | ext2-v2 | 37.22% (37.22%) | 50 | 207 | 15.5 | 0.372 | 2 | 57/948 |
| mc | DYto2Tau-4Jets_Bin-MLL-50_madgraphMLM | -v5 | 0.08% (0.08%) | 200 | 72 | 12.2 | 0.001 | 2 | 687/687 |
| mc | DYto2Tau-4Jets_Bin-MLL-50_madgraphMLM | ext1-v2 | 0.09% (0.09%) | 200 | 34 | 13.5 | 0.001 | 2 | 95/143 |
| mc | DYto2Tau-4Jets_Bin-MLL-50_madgraphMLM | ext2-v2 | 0.08% (0.08%) | 200 | 42 | 10.6 | 0.001 | 2 | 19/505 |
| mc | DYto2Mu_Bin-MLL-10to50_powhegMINNLO | -v2 | 0.15% (0.19%) | 200 | 28 | 10.4 | 0.001 | 2 | 0/526 |
| mc | DYto2Mu_Bin-MLL-1000to1500_powhegMINNLO | -v2 | 85.05% (85.30%) | 50 | 2 | 12.3 | 0.003 | 2 | 0/54 |
| mc | DYto2Mu_Bin-MLL-130to200_powhegMINNLO | -v2 | 46.22% (48.52%) | 50 | 14 | 14.2 | 0.023 | 2 | 0/212 |
| mc | DYto2Mu_Bin-MLL-1500to2000_powhegMINNLO | -v2 | 87.20% (86.31%) | 50 | 2 | 14.2 | 0.003 | 2 | 42/42 |
| mc | DYto2Mu_Bin-MLL-2000to4000_powhegMINNLO | -v2 | 89.68% (90.20%) | 50 | 2 | 13.5 | 0.003 | 2 | 48/48 |
| mc | DYto2Mu_Bin-MLL-200to400_powhegMINNLO | -v2 | 54.66% (56.70%) | 50 | 4 | 11.8 | 0.005 | 2 | 90/90 |
| mc | DYto2Mu_Bin-MLL-4000to6000_powhegMINNLO | -v2 | 91.63% (92.75%) | 50 | 2 | 17.2 | 0.003 | 2 | 24/24 |
| mc | DYto2Mu_Bin-MLL-400to600_powhegMINNLO | -v2 | 66.52% (66.91%) | 50 | 2 | 14.0 | 0.002 | 2 | 2/33 |
| mc | DYto2Mu_Bin-MLL-50to130_powhegMINNLO | -v2 | 34.23% (36.40%) | 50 | 318 | 15.4 | 0.560 | none (every block on some disk RSE) | 761/765 |
| mc | DYto2Mu_Bin-MLL-6000to13600_powhegMINNLO | -v2 | 91.89% (91.91%) | 50 | 2 | 18.4 | 0.003 | 2 | 23/23 |
| mc | DYto2Mu_Bin-MLL-600to800_powhegMINNLO | -v2 | 74.44% (75.56%) | 50 | 2 | 11.8 | 0.002 | 2 | 45/45 |
| mc | DYto2Mu_Bin-MLL-800to1000_powhegMINNLO | -v2 | 79.26% (80.10%) | 50 | 2 | 14.3 | 0.003 | 2 | 38/38 |
| mc | QCD_Bin-PT-1000_Fil-MuEnriched_pythia8 | -v2 | 7.39% (7.39%) | 200 | 20 | 15.6 | 0.021 | 2 | 0/173 |
| mc | QCD_Bin-PT-120to170_Fil-MuEnriched_pythia8 | -v2 | 0.38% (0.38%) | 200 | 16 | 10.9 | 0.001 | 2 | 134/134 |
| mc | QCD_Bin-PT-15to20_Fil-MuEnriched_pythia8 | -v2 | 0.00% (0.00%) | 200 | 19 | 11.1 | 0.000 | 2 | 0/191 |
| mc | QCD_Bin-PT-170to300_Fil-MuEnriched_pythia8 | -v2 | 0.92% (0.92%) | 200 | 17 | 10.3 | 0.003 | 2 | 154/154 |
| mc | QCD_Bin-PT-20to30_Fil-MuEnriched_pythia8 | -v2 | 0.00% (0.00%) | 200 | 14 | 11.4 | 0.000 | 2 | 136/136 |
| mc | QCD_Bin-PT-300to470_Fil-MuEnriched_pythia8 | -v2 | 2.22% (2.22%) | 200 | 15 | 11.5 | 0.006 | 2 | 0/128 |
| mc | QCD_Bin-PT-30to50_Fil-MuEnriched_pythia8 | -v2 | 0.01% (0.01%) | 200 | 14 | 11.1 | 0.000 | 2 | 0/204 |
| mc | QCD_Bin-PT-470to600_Fil-MuEnriched_pythia8 | -v2 | 3.72% (3.72%) | 200 | 15 | 12.4 | 0.009 | 3 | 132/132 |
| mc | QCD_Bin-PT-50to80_Fil-MuEnriched_pythia8 | -v2 | 0.04% (0.04%) | 200 | 16 | 11.3 | 0.000 | 3 | 153/153 |
| mc | QCD_Bin-PT-600to800_Fil-MuEnriched_pythia8 | -v2 | 4.89% (4.89%) | 200 | 19 | 12.8 | 0.014 | 2 | 205/205 |
| mc | QCD_Bin-PT-800to1000_Fil-MuEnriched_pythia8 | -v2 | 5.97% (5.97%) | 200 | 18 | 13.9 | 0.016 | 2 | 0/133 |
| mc | QCD_Bin-PT-80to120_Fil-MuEnriched_pythia8 | -v2 | 0.14% (0.14%) | 200 | 15 | 10.5 | 0.000 | 2 | 0/168 |
| mc | TTto2L2Nu_powheg | -v3 | 9.52% (9.52%) | 100 | 110 | 16.8 | 0.148 | 3 | 0/81 |
| mc | TTto2L2Nu_powheg | ext1-v2 | 9.53% (9.53%) | 100 | 70 | 11.2 | 0.063 | 2 | 6/151 |
| mc | TTto4Q_powheg | -v2 | 0.28% (0.28%) | 200 | 55 | 14.8 | 0.004 | 2 | 89/89 |
| mc | TTto4Q_powheg | ext1-v2 | 0.29% (0.28%) | 200 | 32 | 10.6 | 0.002 | 2 | 5/119 |
| mc | TTto4Q_powheg | ext2-v2 | 0.27% (0.27%) | 400 | 20 | 17.5 | 0.002 | 2 | 6/225 |
| mc | TTtoLNu2Q_powheg | -v2 | 2.07% (2.06%) | 200 | 56 | 18.6 | 0.033 | 2 | 0/73 |
| mc | TTtoLNu2Q_powheg | ext1-v2 | 2.05% (2.04%) | 200 | 32 | 13.5 | 0.013 | 2 | 6/123 |
| mc | TTtoLNu2Q_powheg | ext2-v2 | 2.10% (2.09%) | 200 | 36 | 11.8 | 0.014 | 2 | 219/219 |
| mc | WW_pythia8 | -v2 | 0.58% (0.58%) | 200 | 9 | 13.0 | 0.001 | 2 | 186/186 |
| mc | WW_pythia8 | ext1-v2 | 0.69% (0.69%) | 200 | 13 | 11.8 | 0.002 | 2 | 7/182 |
| mc | WZ_pythia8 | -v2 | 1.70% (1.70%) | 200 | 5 | 13.2 | 0.002 | 2 | 123/123 |
| mc | WZ_pythia8 | ext1-v2 | 1.75% (1.75%) | 200 | 4 | 12.2 | 0.001 | 3 | 36/36 |
| mc | ZZ_pythia8 | -v2 | 3.27% (3.27%) | 200 | 1 | 12.6 | 0.001 | 2 | 0/58 |
| mc | ZZ_pythia8 | ext1-v2 | 3.61% (3.61%) | 200 | 4 | 15.4 | 0.002 | 2 | 101/101 |

`../../cmssw/run_job.sh` is unchanged: it still fails a job that writes fewer events than it reads, which a filtered
job does, but CRAB jobs do not use it.
