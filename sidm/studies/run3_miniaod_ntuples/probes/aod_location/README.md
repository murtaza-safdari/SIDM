# Where the AOD behind the Run 3 MiniAOD is kept, and its size

On this branch only the Markdown files of this measurement are kept. The scripts and output files named below
are on the author's development branch of the study ([`../README.md`](../README.md)).

Queried with `dasgoclient` on cmslpc on 2026-11-30 (Rucio replicas as DAS reports them). This is a snapshot:
disk copies of AOD are placed and removed over time. A *complete disk copy* is a disk site that holds 100% of the
files (`replica_fraction`), the classification of `../datasets_and_triggers/` (its `scripts/das.py`).

## Data

The AOD parents of the nominal Run 3 `Muon` and `Muon0` MiniAOD datasets of
`../datasets_and_triggers/results/summary.md`: 20 datasets, Run2022C to Run2024I.

- All 20 have a complete tape copy.
- 18 have at least one complete disk copy. 9 of them have exactly one: Run2022F and Run2022G (`PromptReco-v1`),
  Run2023B (`v1`), Run2023C (`v1`, `v2`), Run2023D (`v2`), Run2024E (`2024CDEReprocessing-v1`), Run2024F (`v1`)
  and Run2024I (`v2`). Run2024G has two, both at T1_FR_CCIN2P3 (`_Disk` and `_Disk_Test`).
- 2 have none: `/Muon/Run2022C-27Jun2023-v1/AOD` (6.0% of the files on disk) and `/Muon/Run2022E-27Jun2023-v1/AOD`
  (12.5%).

Every MiniAOD dataset of the same inventory, data and background simulation, has a complete disk copy
(`../datasets_and_triggers/results/summary.md`: 0 TB on tape only).

## Background simulation

| MiniAODSIM dataset | AODSIM parent | complete disk copies of the AODSIM |
|---|---|---|
| `QCD_PT-80to120_MuEnrichedPt5`, Run3Summer22EEMiniAODv4 | `Run3Summer22EEDRPremix-124X_mcRun3_2022_realistic_postEE_v1-v1` | none (tape only) |
| `TTto2L2Nu`, RunIII2024Summer24MiniAODv6 (`v2-v3`) | `RunIII2024Summer24DRPremix-140X_mcRun3_2024_realistic_v26-v2` | 5 |
| `DYto2Mu_MLL-50to130`, Run3Summer22EEMiniAODv4 | DAS returns no parent | |
| `TTto2L2Nu`, RunIII2024Summer24MiniAODv6 (`ext1-v2`) | DAS returns no parent | |

## Size per event

DAS `summary`: file size over events, for the AOD dataset and the MiniAOD dataset made from it.

| AOD dataset | AOD [kB/event] | MiniAOD [kB/event] | ratio | AOD size [TB] |
|---|---|---|---|---|
| `/Muon/Run2022F-PromptReco-v1/AOD` (MiniAOD `22Sep2023-v2`) | 392 | 53 | 7.4 | 176.2 |
| `/Muon0/Run2024F-PromptReco-v1/AOD` (MiniAOD `MINIv6NANOv15-v1`) | 452 | 59 | 7.7 | 201.7 |
| QCD_PT-80to120_MuEnrichedPt5 2022EE AODSIM | 408 | 58 | 7.0 | 36.1 |
| TTto2L2Nu 2024 AODSIM | 491 | 84 | 5.8 | 237.2 |

## Rerun

On cmslpc with a VOMS proxy: `bash das_aod2.sh` (sites of the 20 data AOD datasets listed in it) and
`bash das_mc.sh` (parents, sites and sizes of the MiniAOD datasets listed in it). The outputs of 2026-11-30 are
`das_aod2_out.txt` and `das_mc_out.txt`.
