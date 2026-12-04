# Run 3 dataset inventory

On this branch only the Markdown files of this measurement are kept. The scripts and output files named below
are on the author's development branch of the study ([`../README.md`](../README.md)).

What exists in DBS for a Run 3 version of the analysis, as returned by DAS on 2026-11-24:
the data MINIAOD of the primary datasets the analysis would read, the background
MINIAODSIM of the processes used in 2018, every EXONanoAOD dataset (DBS global and phys03),
and the LLPNanoAOD datasets in phys03. One HLT menu check per year tells which primary datasets
record the DoubleL2Mu paths. Everything here is a read-only query; nothing was produced.

Note added 2026-12-03: the EXONanoAOD search below matches dataset names, so it missed the one central EXONanoAOD
dataset whose processed name lacks "EXONano", the first 2024 pilot
(`/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e0mm-MALP-2_TuneCP5_13p6TeV_madgraph-pythia8/RunIII2024Summer24NanoAODv15-pilot_150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM`,
CMSSW_16_0_9, created 2026-09-22). With it there were 41 central EXONanoAOD datasets on 2026-11-24, 36 of them for
2024 (`../exonano_nsegments/`).

Layout: `scripts/` holds the code, `results/` the outputs (CSV, JSON, text; no ROOT files).
The per-query DAS logs are gzipped (`results/das_query_log_*.json.gz`).

## How to rerun

On cmslpc, with a grid proxy in `$X509_USER_PROXY` and a `CMSSW_15_0_15_patch4` area
(`cmsrel CMSSW_15_0_15_patch4`) inside `$WORK` (used only for `edmProvDump` and FWLite in the
HLT step):

    WORK=/path/to/workdir OUT=$WORK/out bash scripts/run_all.sh

`run_all.sh` runs, in order:

| step | command | writes |
|---|---|---|
| DAS inventory | `python3 inventory.py --out $OUT --sections data,mc,exonano,llpnano,prov,sitectl` | `data_miniaod.csv`, `mc_miniaod.csv`, `exonano_datasets.csv`, `llpnano_datasets.csv`, `provenance_checks.csv`, `site_classifier_control.csv`, `*_queries.json`, `das_query_log_*.json` |
| LLPNanoAOD coverage and background simulation | `python3 llpnano_coverage.py --out $OUT` | `llpnano_data_2022_2023_coverage.csv`, `llpnano_mc_background_run3.csv`, `llpnano_coverage.txt` |
| EXONanoAOD in any DBS status | `dasgoclient -query="dataset dataset=/*/*EXONano*/<tier> status=*"` | `exonano_anystatus_*.txt` |
| HLT menus | `bash run_hlt.sh` (one `hlt_pd_map.py --only i` per dataset in parallel, then `--merge`) | `hlt_doublel2mu_paths.csv`, `hlt_summary.json` |
| tables | `python3 summarize.py --out $OUT` (last line of `run_hlt.sh`) | `summary.md`, `summary.json` |

A full run takes about 15 minutes for the DAS part and 20 to 30 minutes for the HLT part
(reading the HLT parameter set of a remote file over xrootd is slow). DAS answers change
with time (new datasets, replicas moved), so a rerun reproduces the method, not
necessarily every number.

## Inputs and choices

- Data, "nominal" processing: the MINIAOD produced in the same step as the NanoAODv12
  NANOAOD (2022, 2023: processing `22Sep2023`, CMSSW_13_0_13) and as the NanoAODv15 NANOAOD (2024:
  `MINIv6NANOv15`, CMSSW_15_0_2). In DBS both the NANOAOD and the MINIAOD of these
  processings have the AOD as parent (`provenance_checks.csv`); the later NANO-only reprocessings
  (`16Dec2023`, `24Jan2024`, and the `NanoAODv15` of 2022 and 2023) have the `22Sep2023` MINIAOD as
  parent. 2022F,G also have a separate re-reconstruction from RAW (`19Dec2023`), listed with role
  "alternate". For 2024, eras A, B and J exist only as PromptReco, listed as "prompt-only".
- Data primary datasets: DoubleMuon (2022A to run 356386 in 2022C), Muon (run 356426 in 2022C to 2022G),
  Muon0 and Muon1 (2023, 2024), and EGamma / EGamma0 / EGamma1 for control samples. Muon0 and
  Muon1 carry the same trigger paths and split the events between them (equal event counts per era).
- Eras: 2022 = Run2022A-D, 2022EE = E-G, 2023 = Run2023B-C, 2023BPix = Run2023D, 2024 = Run2024C-I.
- Background simulation: the 2018 processes of `sidm/configs/ntuples/backgrounds.yaml`
  (DYJetsToLL madgraphMLM M10-50 and M50, DYJetsToMuMu powheg-MiNNLO M10-50 and M50,
  QCD_Pt-*_MuEnrichedPt5 in 12 bins, TTJets madgraphMLM, WW, WZ, ZZ) mapped to Run 3 primary
  datasets in `MC_MAP` of `inventory.py` (same generator where one exists; for TTJets, which
  has no inclusive 13.6 TeV sample, the three powheg ttbar decay samples). Only standard
  processed names `<campaign>-<GT>[_extN]-vN` are kept (no FastSim, pilot, POG-special or
  no-pileup samples). Rows with role "alternate" (NLO DY, the older DYJetsToLL_M-50 name) are
  listed but not counted in the totals.
- Location of a dataset (`location` column), from `site dataset=...` (DAS, Rucio replicas):
  `disk` = at least one disk site holds 100% of the files; `disk-partial` = only incomplete
  disk copies; `tape-only`; `none`. `site_classifier_control.csv` shows the classification
  returning `disk-partial` and `tape-only` for older Run 2 datasets.
- HLT: for one file of each of these MINIAOD datasets (`DATASETS` in `hlt_pd_map.py`), the HLT
  process parameter set is read from the file provenance (`edmProvDump -i <id>`); its `datasets`
  PSet is the map from primary dataset to paths of that menu. The TriggerResults of the first 20
  events (FWLite) confirm the path names and give how many of those events fired one of the
  four 2018 analysis paths (`pass triggers` in `sidm/definitions/cuts.py`).

  | year | dataset of the file read |
  |---|---|
  | 2018 (reference) | /DoubleMuon/Run2018D-UL2018_MiniAODv2-v1 |
  | 2022 | /DoubleMuon/Run2022C-22Sep2023-v1, /Muon/Run2022D-22Sep2023-v1 |
  | 2022EE | /Muon/Run2022G-22Sep2023-v1 |
  | 2023 | /Muon0/Run2023C-22Sep2023_v4-v1 |
  | 2023BPix | /Muon0/Run2023D-22Sep2023_v2-v1 |
  | 2024 | /Muon0/Run2024C-MINIv6NANOv15-v1, /Muon0/Run2024I-MINIv6NANOv15_v2-v1 |

- EXONanoAOD search: `dataset=/*/*<spelling>*/<tier>` for spellings EXONano, ExoNano,
  EXONANO, exonano, ExoNANO and tiers NANOAOD, NANOAODSIM, USER, in prod/global and
  prod/phys03 (`exonano_queries.json`). LLPNanoAOD search: `dataset=/*/*<spelling>*/*` in
  prod/phys03 for ten spellings (`llpnano_queries.json`). The owner of a phys03 dataset is the
  user-name prefix of its processed name (CRAB convention); `created_by` in DBS is the CRAB
  service certificate.
- LLPNanoAOD data coverage: the input AOD is not a DBS parent of these USER datasets; it is
  read from the publication name, so the coverage column assumes the name is right.

## Files in results/

| file | content |
|---|---|
| `data_miniaod.csv` | every data MINIAOD dataset selected: events, files, size, sites, run range, parent, release, sibling NANOAOD |
| `mc_miniaod.csv` | every background MINIAODSIM dataset selected, with the 2018 process it stands for |
| `exonano_datasets.csv` | every EXONanoAOD dataset found, with data type, acquisition era, owner, events |
| `exonano_anystatus_*.txt` | EXONanoAOD datasets in prod/global in any DBS status; `_control.txt` shows `status=*` widening a query |
| `llpnano_datasets.csv` | every LLPNanoAOD dataset found in phys03 (events filled for data) |
| `llpnano_data_2022_2023_coverage.csv` | 2022-2023 data LLPNanoAOD events against the AOD named in the publication |
| `llpnano_mc_background_run3.csv` | 13.6 TeV LLPNanoAOD simulation of the 2018 background processes, with events |
| `hlt_doublel2mu_paths.csv`, `hlt_summary.json` | DoubleL2Mu paths of each menu, the primary datasets that contain them, and the FWLite read |
| `provenance_checks.csv` | DBS parent and release of selected NANOAOD and MINIAOD datasets |
| `site_classifier_control.csv` | location classification on older datasets (check that it can return tape) |
| `summary.md`, `summary.json` | the tables and per-era totals built from the above |
| `*_queries.json`, `das_query_log_*.json.gz` | the DAS queries issued and the number of records each returned |
