# The private 2022-23 LLPNanoAOD as an alternative for those years

On this branch only the Markdown files of this measurement are kept. The scripts and output files named below
are on the author's development branch of the study ([`../README.md`](../README.md)).

For 2022 and 2023 data a private LLPNanoAOD production exists in DBS phys03 (`LLPnanoAODv1`). This folder asks
whether the analysis could read these files for the 2022-23 data instead of making ntuples from MiniAOD: how much of
the certified luminosity they hold, whether the processor reads them, and whether their muons are those of the
central MiniAOD of the same events. Summary in section 5 of [`../../README.md`](../../README.md).

- Coverage: 0.98 of the golden luminosity of each year by a pileup-JSON proxy (0.9816 for 2022, 0.97699 for 2023).
  Missing: DoubleMuon 2022 up to run 356386 (0.6328 fb^-1) and 2023B (0.6045 fb^-1).
- Two datasets hold the same lumi sections in two files; a golden-JSON mask keeps both copies, dropping 492 files
  removes them. One dataset is INVALID in DBS. DBS gives T2_DE_DESY as origin site of every block of the 17 VALID
  datasets (96,557 valid files, 4.94 TB).
- Every object of `preLj_objs` builds on these files except `rho_PFIso`, whose branch has another name here. The
  processor ran on four simulation files with a patch for the absent `Photon_mass`. `nSegments` is DT plus CSC.
- On four pairs of files (120,658 events, seven LLPNanoAOD files) every event and every DSA muon (359,024) is the
  same as in the central 22Sep2023 MiniAOD of the same events, and the 221,721 `Muon` rows agree with it within the
  NanoAOD storage precision.

The 18 private datasets (Muon 2022C to G; Muon0 and Muon1 2023C and D) are those of role `private` in
`availability/datasets.txt`. The scripts ran on cmslpc: `content/` in `/uscms_data/d3/murtazas/miniaod_probe/R/B`,
`same_event/` in `/uscms_data/d3/murtazas/miniaod_probe/R/C` (`R/B`, `R/C` are only the work-directory names).
File names in sections 1 to 3 are relative to the subfolder of the section.

## 1. `availability/`: coverage, duplicates, access

**Question.** How much of the golden 2022-23 data do the private datasets hold, once only, and can they be read?

**What was run.** `fetch_dbs.py` dumped from DBS the status, blocks, files and per-file lumi lists of the 18 private
datasets and of 23 central AOD datasets of the trigger primary datasets (role `ref` in `datasets.txt`). `analyze.py`
compared them with the golden JSONs, with the recorded luminosity per lumi section of the pileup JSONs as luminosity
proxy (brilcalc was not run). The trigger primary dataset is DoubleMuon for 2022 runs up to 356386 and Muon from run
356426; in 2023 a lumi section counts when Muon0 and Muon1 both hold it. The coverage uses DBS records only
(`out/coverage.json`, `coverage.golden.totals`; by lumi sections the fractions are 0.90714 and 0.92474):

| year | golden lumi sections in the central AOD lists | present in private files | fraction of the luminosity |
|---|---|---|---|
| 2022 | 122,857, 35.1638 fb^-1 | 111,449, 34.5169 fb^-1 | 0.9816 |
| 2023 | 89,979, 27.0469 fb^-1 | 83,207, 26.4246 fb^-1 | 0.97699 |

- Missing (lumi sections in `out/missing_golden.json`, key `golden`; per era in `out/coverage.json`): DoubleMuon
  2022, runs 355374 to 356386, 11,320 lumi sections, 0.6328 fb^-1 (there is no private DoubleMuon dataset); 2023B,
  6,705 lumi sections, 0.6045 fb^-1, in Muon0 and in Muon1 (no private 2023B dataset). Smaller gaps: Muon 2022, 88
  lumi sections (0.0141 fb^-1) in runs 356466, 356581 (all of it), 357271 and 361475; 2023C and D, 40 lumi sections
  in Muon0 and 27 in Muon1. Golden lumi sections absent from the central AOD lists (33 DoubleMuon and 292 Muon in
  2022, 383 Muon0 and 384 Muon1 in 2023) are not in the denominator (`out/golden_not_in_reference.json`).
- Duplicates (`out/duplicates.json`): files of a dataset were linked when they share a lumi section. Muon1 2023D
  PromptReco-v1 has 934 lumi sections in two files (two CRAB tasks), Muon0 2023C PromptReco-v4 has 39 (one task).
  All are golden (`present_in_2plus_files_ls` in `out/coverage.json`). No lumi section is in two datasets of one
  primary dataset. `out/dedup_plan.json` drops the later task's files (473, Muon1 2023D) and the file with the
  higher output number (19, Muon0 2023C): 492 files, 3,983,579 events, 13,909,301,458 bytes, nothing unresolved.
  `out/dup_confirm.json` read two linked groups of each dataset: every event read is in exactly two files (11,680,
  11,862, 21,431 and 12,153 extra copies), none twice in one file.
- Without a shared lumi section, single files still differ from the AOD's per-lumi DBS event counts: 35 files of Muon
  2022C hold 496 events more and 98 hold 499 fewer, one of Muon0 2023D PromptReco-v2 56 more, one of Muon1 2023D
  PromptReco-v1 5 fewer and two there 13 more (3,758,486 events above the AOD in `duplicates.json` against 3,758,473
  dropped in `dedup_plan.json`, which treats groups of two or more files only). In four of the 2022C files and the
  2023D file with 5 fewer (`out/lumi_check.json`) no event repeats, and the per-lumi counts differ from the AOD's
  by up to 13 events either way.
- Validity (`out/coverage.json`, `out/invalid_stat.txt`): one dataset is INVALID in DBS, a second 2022D publication
  of 1,767 files whose 7,441 lumi sections are all in VALID datasets too. Three VALID datasets contain invalidated
  files: Muon 2022D (2,030), Muon1 2023D PromptReco-v2 (2,267), Muon0 2023D PromptReco-v1 (2). `xrdfs stat` on the
  first and last invalid file of these four datasets gave no size; the three valid control files gave theirs.
- Size and site: the 17 VALID datasets hold 96,557 valid files, 4,942,568,928,750 bytes, 1,555,983,223 events. DBS
  gives T2_DE_DESY as origin site of every block; DAS finds no Rucio replica record (`out/das_sites.txt`).
- Access through `cms-xrd-global.cern.ch`: the first, middle and last file of each VALID dataset, 51 of 51, opened
  with uproot and gave the DBS entry count, in 1.83 to 6.58 s, plus 1.18 to 1.79 s to read the branch `run`
  (`out/access_uproot.json`). Whole-file copies (`out/xrdcp_*.txt`): four files copied at 5.75 to 10.44 MB/s; one
  of them had first been stopped after 666 s at 0.12 MB/s and then copied in 8.78 s.
- With the muon JSON instead of the golden JSON, Muon 2022C is covered at 0.79439 (4.5294 of 5.7018 fb^-1): the
  2022C dataset lacks 7,703 of the 26,862 lumi sections of its AOD, 83 of them golden (`out/coverage.json`).

| file | what it is |
|---|---|
| `datasets.txt`, `datasets_extra.txt` | input lists `<instance> <dataset> <role>`; the extra list adds the 2022C MINIAOD |
| `fetch_dbs.py` | DBS dump (status, blocks with origin site, files, per-file lumi lists) with curl and the grid proxy |
| `analyze.py`, `notref.py` | coverage, duplicates, missing golden lumi sections; golden lumi sections absent from the AOD lists |
| `dedup_plan.py` | file-level de-duplication from DBS records |
| `dup_confirm.py`, `lumi_check.py` | event identifiers of linked groups, and per-lumi event counts of single files, read with uproot |
| `comp_check.py` | linked-group check of one dataset against any reference; `comp_check_2022C_vs_MINIAOD.json` uses `/Muon/Run2022C-27Jun2023-v1/MINIAOD` |
| `lumi_events_dbs.py` | per-lumi event counts of given lumi sections in global datasets (printed) |
| `access_test.py`, `xrdcp_test.sh`, `das_sites.sh`, `invalid_stat.sh` | read and copy tests, DAS site and summary, `xrdfs stat` of invalid files |
| `out/*.json`, `out/*.txt` | outputs named after the scripts; `coverage.json` and `missing_golden.json` also hold an earlier golden JSON (`golden_before_TrkML2026_review`) and the muon JSON (`muon_json`) |

**Rerun.** `fetch_dbs.py --list datasets.txt --out OUT` with `X509_USER_PROXY` set, then `analyze.py --out OUT
--golden22 G22 --golden23 G23 --pu22 PU22 --pu23 PU23` (optional `--alt22/23`, `--muon22/23`), `notref.py OUT G22
G23`, `dedup_plan.py OUT`, `comp_check.py PRIVATE_DUMP REFERENCE_DUMP` (python3 standard library, curl).
`dup_confirm.py`, `lumi_check.py`, `access_test.py` need uproot and the proxy, `lumi_events_dbs.py` curl and the
proxy, `das_sites.sh` dasgoclient (it sources `cmsset_default.sh`), `invalid_stat.sh` and `xrdcp_test.sh` xrdfs,
xrdcp and the proxy. The DBS dumps are not kept.

## 2. `content/`: what the files hold and whether the processor reads them

**Question.** Can the processor read the files, and are their DSA segment columns the ones the analysis expects?

**What was run.** One file per dataset, the first in LFN order with events (`das_sample.sh`, `sample_files.tsv`):
eight data datasets (Muon 2022C to G, Muon0 2023C and D, Muon1 2023C; 173,009 events) and seven simulation datasets
of the `LLPnanoAODv1` tag (QCD_PT-120to170_MuEnrichedPt5 Summer22, Summer22EE, Summer23; TTto2L2Nu Summer22,
Summer22EE, Summer23, Summer23BPix; 50,993 events), listed in `datasets.txt`, plus one 2018 LLPNanoAOD DoubleMuon
data file of the group area and one 2022 v2 signal EXONanoAOD file (`fetch.sh`). No Summer23BPix QCD file was read;
the Summer23BPix TT file is from a second phys03 dataset, taken after the first gave "No servers are available"
(`das_sample_extra.sh`). The processor ran on four simulation files (QCD Summer22EE, TT Summer22, Summer22EE,
Summer23BPix; `remaining.sh procs`), never on data (`run_proc_rb.py` refuses it); on data the checks are object
level, without event selection.

- Branches (`objects_all.json`): of the 307 branches the processor read on simulation, every simulation file has all,
  with the types of the Summer22 QCD file; every data file lacks 16, all generator level (`GenPart_*`, `nGenPart`,
  `genWeight`, `*_genPartIdx`, `*_genPartFlav`). Each object of `preLj_objs` (`sidm/definitions/objects.py`) builds
  on every file except the generator objects, `weight` and `pileup` on data, and `rho_PFIso` on all 2022-23 files:
  it reads `fixedGridRhoFastjetAll`, which these files carry as `Rho_fixedGridRhoFastjetAll`. `Photon_mass` is
  absent from the 2022-23 data files (`tables/data_vs_ref2018.txt`). Between the eight data files only HLT (297)
  and L1 (501) branches differ (`tables/data_eras_presence.txt`).
- `processor_minimal.patch` was applied to a copy of the package (`pkg_patched/`) for these runs; it is not applied
  to `sidm/`. In `sidm_processor.py` a collection without a `mass` field gets mass 0 (Run 3 NanoAOD has no
  `Photon_mass`). In `cross_sections.yaml` and `run_periods.yaml` it adds placeholder values 1.0, marked as not real,
  for two 13.6 TeV simulation samples and for 2022, 2022EE, 2023 and 2023BPix, so that postprocessing could scale.
- `nSegments` (`xclean_all.json`): in all 453,977 DSA rows of the data files `nSegments = nDTSegments +
  nCSCSegments`; of the 230,893 rows with CSC hits and no DT segment, none has `nSegments = 2 nDTSegments`. In the
  EXONanoAOD signal file all 664 such rows have `nSegments = 2 nDTSegments = 0`. Simulation: 98,557 rows, 48,437 such
  rows, none. The stored count is the DT plus CSC count, as in the 2018 LLPNanoAOD file. In the 2022-23 files no
  match slot exceeds `nSegments` and no match index points beyond row 4 or beyond `nMuon`, and no PF muon has the
  outer-position placeholder (-5, -5), which 16,180 muons of the 2018 file have (`summary_tables.txt`).
- Skim (`skim_all.json`): for seven of the eight data files (not 2022F) each of the 10 AOD files holding their lumi
  sections is contained whole, with its DBS event count: 130,280 of 130,280 events.

| file | what it is |
|---|---|
| `datasets.txt`, `sample_files.tsv`, `das_sample*.sh`, `fetch.sh`, `fetch2.sh` | tags and datasets; choice and copy of the sampled files |
| `remaining.sh` | the last runs as executed: processor on four simulation files (`procs`), branch tables and 2022F skim test (`tables`), object and segment-count checks (`objects`) |
| `run_proc_rb.py` | `SidmProcessor` on simulation as `condor/run_sidm_chunk.py` runs it, recording the branches read |
| `branches.py`, `branch_tables.py` -> `tables/` | branch presence per data era, per simulation campaign, against the 2018 and EXONanoAOD files; `Flag_*` per file |
| `data_objects.py` -> `objects_all.json` | branch presence and types, object building, multiplicities, trigger-bit fractions |
| `xclean_cols.py` -> `xclean_all.json`; `outer_check.py` -> `outer_check.json` | segment-count identities and match slots; PF-muon outer-position placeholder (-5, -5) |
| `skim_check.py` -> `skim_all.json`; `skim_v1_perlumi.json` | file-level skim test against the input AOD in DAS; output of an earlier per-lumi-section version (script not kept) |
| `genvtx_check.py` -> `genvtx_check.log`; `summarize.py` -> `summary_tables.txt` | generator vertices in simulation; compact tables of the JSON outputs |
| `prov_dump.py`, `prov_parse.py` | process history, global tags and producer parameters of a file (outputs not kept) |
| `*.log`, `processor_minimal.patch` | logs of the runs above; the patch |

**Rerun.** `das_sample.sh` (dasgoclient, proxy), `fetch.sh`, `fetch2.sh` (xrdcp), then `remaining.sh procs`, `tables`
and `objects` in that order, in the analysis python environment; `procs` and `objects` set `PYTHONPATH` to
`pkg_patched/`, a copy of the package with `processor_minimal.patch` applied. `objects` reads
`proc/columns_union.json`, the union of the branch lists of the `procs` runs, which no kept script writes. Then
`outer_check.py`, `genvtx_check.py`, `summarize.py`. `skim_check.py` needs dasgoclient, `prov_dump.py` CMSSW. Not
kept: the copied files, the processor outputs, the union of the branches they read and the 2022F skim output.

## 3. `same_event/`: the same events in LLPNanoAOD and in central MiniAOD

**Question.** Do a private LLPNanoAOD file and the central 22Sep2023 MiniAOD of the same AOD hold the same muons?

**What was run.** `pick_pairs.py` chose per pair, among the first eight files of the private dataset, files whose
lumi sections hold at least 22,000 MINIAOD events, and the MINIAOD files of the same lumi sections; `pick_cfg.py`
copied those events, and `mini_dump_rc.py` (FWLite, CMSSW_16_0_10) dumped DSA tracks, `slimmedMuons` and
`slimmedDisplacedMuons`. `ref_build.py` built the cross-cleaning decision per muon from the stored columns (formulas
of branch `run3-miniaod-ntuples` at 27598a2d), and `compare_rc.py` tested 12 assertions per pair; a failed one sets
a non-zero exit code. Its `--selftest` mode perturbs the MiniAOD side; no result of that mode is in the kept files.

| pair | run, lumi sections | LLPNanoAOD files | MINIAOD files | events | DSA rows | Muon rows | LLPNanoAOD made from |
|---|---|---|---|---|---|---|---|
| `Muon_2022D` | 357803, 3 | 1 | 1 | 22,065 | 60,191 | 38,192 | private LLPminiAOD |
| `Muon_2022F` | 360391, 7 | 1 | 2 | 45,201 | 136,228 | 83,421 | private LLPminiAOD |
| `Muon0_2023C` | 368423, 4 | 2 | 4 | 23,556 | 69,490 | 43,783 | private LLPminiAOD |
| `Muon0_2023D` | 369999, 6 | 3 | 5 | 29,836 | 93,115 | 56,325 | central AOD |

Runs, files, parents: `samples.json`; events, rows: `results/compare_<pair>.json`. The 2023D LLPNanoAOD was made
directly from `/Muon0/Run2023D-PromptReco-v1/AOD`, the other three from an intermediate phys03 dataset of the same
production (`LLPminiAODv1` in its name) whose parent is the central AOD (`das/private_provenance.txt`, DAS queries
of 2026-11-24; DAS gives CMSSW_13_0_20 for all of them). The MINIAOD is CMSSW_13_0_13 (`das/mini_release.txt`) and
has the same AOD as parent (`das/parents.txt`). `Muon_2022F` and `Muon0_2023D` are the data samples `T22F` and
`T23D` of [`../../frozen_test/`](../../frozen_test/README.md), the other two are development samples there.

**Results.** All 12 assertions hold on all four pairs. The event sets are equal. The 359,024 DSA rows agree in order:
charge equal, pT, eta, phi, `ptErr`, `normChi2`, `chi2`, `ndof`, `dxy` and `dz` equal in float32, hit counts equal,
and the displaced ID recomputed from MiniAOD equal. The 221,721 Muon rows are the `slimmedMuons` passing the NanoAOD
muon cut, with charge equal, pT within 1e-4 relative, eta and phi within max(1e-4, 2^-11 |x|) (NanoAOD mantissa),
and equal ID bits and DT and CSC hit counts; the good-PF-muon decision differs for none. No DSA track in MiniAOD has
its hits (TrackExtra) kept.

Classes (`mini_dump_rc.py`, `compare_rc.py`), by the displaced PAT muon (`slimmedDisplacedMuons`) whose standalone
track is the DSA track: S, standalone-only, hits kept; S0, standalone-only without hits; T, a global or tracker
displaced muon (the class does not test whether hits are kept); N, no PAT muon. Of the 79,444 selected DSA muons
(pT > 10 GeV, abs(eta) < 2.4, displaced ID), 1,534 are S, 35 S0, 77,875 T, none N; of all DSA rows 14,182 S,
10,253 S0, 186,148 T, 148,441 N.

| file | what it is |
|---|---|
| `pick_pairs.py`, `pick_cfg.py`, `run_pick.sh` | choice of the pairs (DAS); copy of the MINIAOD events of the chosen lumi sections |
| `fetch_nano.sh`, `content.sh` | copies of the LLPNanoAOD files; `edmDumpEventContent` of one MINIAOD file per pair (output not kept) |
| `mini_dump_rc.py`, `run_dump.sh` | FWLite dump of the MINIAOD copy (adapted from [`../../y2018/`](../../y2018/README.md)) |
| `ref_build.py` -> `ref/ref_<pair>.json`; `xcheck_all.py` | reference decisions per muon (counts in the JSON); check of `ref_build.py` against `sidm/definitions/cuts.py` (output not kept) |
| `compare_rc.py` -> `results/compare_<pair>.json` | the 12 assertions, other DSA columns, classes, segment matches of the PF muons |
| `sdm_link_segments.py`, `matchidx_max.py` | segment matches through the linked displaced muon; largest match index (outputs not kept) |
| `assemble_samples.py` -> `samples.json`; `das/` | per pair datasets, parents, LFNs, lumi sections, events, checksums; DAS answers on releases and parents |

**Rerun.** On cmslpc in the work directory: `pick_pairs.py` (dasgoclient, proxy), `fetch_nano.sh`, `run_pick.sh
<pair>` and `run_dump.sh <pair>` (CMSSW_16_0_10), then `ref_build.py`, `xcheck_all.py`, `compare_rc.py`,
`sdm_link_segments.py`, `matchidx_max.py` in the analysis python environment, and `assemble_samples.py` last
(dasgoclient, xrdadler32). The pick lists (`das/pick_<pair>.json`), local copies, MINIAOD picks, dumps and
reference parquet tables are not kept.

## Caveats

- Golden JSON names and DBS dump dates are not in the kept files; four duplicate groups were read event by event.
- The luminosity proxy counts a golden lumi section without a pileup-JSON entry as zero: 181 DoubleMuon and 122 Muon
  lumi sections of 2022, 2,097 of 2023 (`golden_ls_without_pileup_json_entry` in `availability/out/coverage.json`).
- `content/` read one file per dataset; the processor ran on four simulation files only, and its outputs are not kept.
- `same_event/` covers one run per pair. The local copy of one 2023D LLPNanoAOD file (`output_347.root`) differs from
  DAS in size and adler32 (36,716,494 bytes against 36,719,322; `checksum_matches_das` in `samples.json`). The
  site serves a file of the size of the local copy, modified on 2025-02-14, 23 days after the two other files of
  the pair (`same_event/das/xrdfs_stat_2023D_files.txt`, read on 2026-11-27): the file was written again after its
  DBS record, and what changed in it is not known. Its 9,917 events, the number DBS lists, are in the comparison
  and matched. This pair is the test sample `T23D`.
- The study README (section 5) states that the commit of the code that made the files is not recorded in them; the
  provenance dumps are not kept here. The phys03 LLPNanoAOD datasets, data and simulation, are listed in
  [`../datasets_and_triggers/results/summary.md`](../datasets_and_triggers/results/summary.md).
