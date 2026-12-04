# Central 2024 MiniAODv6 against central EXONanoAOD, same events

On this branch only the Markdown files of this measurement are kept. The scripts and output files named below
are on the author's development branch of the study ([`../README.md`](../README.md)).

Question: for the central 2024 `TTALPto2Mu` samples, which displaced standalone (DSA) muon tracks of the
central EXONanoAOD (`DSAMuon` rows) can be found, as the identical track, in the central standard
MiniAODv6 made from the same AODSIM; and, as a positive control, the same comparison against the AOD (C0).

## Inputs

DAS (all 34 central EXONanoAOD `TTALPto2Mu` datasets; summary `das/inventory_2024.csv`, the raw DAS output `das_inventory.txt` is not kept):
`/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-<ctau>-<mALP>_TuneCP5_13p6TeV_madgraph-pythia8/` with

| tier | processed dataset | release, global tag (provenance of the files used) |
|---|---|---|
| AODSIM (parent of both) | `RunIII2024Summer24DRPremix-140X_mcRun3_2024_realistic_v26-v2` | RECO: CMSSW_14_0_24_patch1, 140X_mcRun3_2024_realistic_v26 |
| MINIAODSIM (child) | `RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2` | PAT: CMSSW_15_0_20, 150X_mcRun3_2024_realistic_v2 |
| NANOAODSIM (child) | `RunIII2024Summer24NanoAODv15-EXONanoV15_150X_mcRun3_2024_realistic_v2-v1` | not read from the file (the nano `tag` is "untagged") |

Files compared (one AOD file, the MiniAOD and EXONanoAOD files that hold its lumi sections; lumi sections
are not split across files in any tier of these samples). Each AOD file holds eight lumi sections (7,950 and
8,335 events); the comparison reads the four lowest-numbered (`--lumis` in `run_c2.sh` and `run_c2b.sh`):

| sample | lumi sections read (run 1) | events read | AOD file | MiniAOD file | EXONanoAOD file |
|---|---|---|---|---|---|
| ctau-1e2mm-MALP-7 | 838, 843, 844, 846 | 3973 | `.../AODSIM/.../2520000/e0da859e-9580-4ee4-adf4-5908077daab6.root` | `.../MINIAODSIM/.../2520000/c36e07e4-6f6c-4061-b319-ecee54fd1166.root` | `.../NANOAODSIM/.../2520000/91a2867c-6ff0-465a-8ace-dc0f27a77414.root` |
| ctau-1e3mm-MALP-7 | 539, 555, 589, 625 | 4178 | `.../2520000/9cacf281-9cb2-416e-ad37-6e636b974eac.root` | `.../2520000/86c23577-85f4-463a-9b2f-72ef4e56e7e6.root` | `.../2520000/1526d8aa-56cd-4776-bfae-03eae1a6049d.root` |

Sample choice: c tau = 100 mm and 1000 mm, m(ALP) = 7 GeV. For c tau = 100 mm the generated transverse
decay length of the ALP muons has median 81 cm (10%/90% quantiles 9 cm / 390 cm, 10000 events,
`gen_lxy.py`). AOD and MiniAOD were read from T1_US_FNAL_Disk; the EXONanoAOD files are not at FNAL and
were copied once with `fetch_nano.sh`, `fetch_nano2.sh`.

## Matching

Identity: same event, same charge, |dpT|/pT < 1e-4, |d eta| < 1e-4, |d phi| < 1e-4. Loose: same charge,
dR < 0.05, counted only for rows without an identity match. Fractions are identity matches over EXONanoAOD
rows with 68% Clopper-Pearson intervals. Bins: DSA pT, |eta|, `muonMatch1` (== 0, > 0, and
muonMatch1 / max(nDTSegments + ceil(trkNumCSCHits/6), 1) > 2/3), generated transverse decay length of the
ALP muon matched within dR < 0.3, and the DSA cuts of `sidm/configs/selections.yaml` (pT > 10 GeV,
|eta| < 2.4, displacedID > 0; PF cross-cleaning and the eta-phi veto not applied).

Compared collections: AOD `displacedStandAloneMuons` (C0); MiniAOD `displacedStandAloneMuons` (a
`vector<reco::Track>` kept in MiniAODv6); MiniAOD `slimmedDisplacedMuons` through `standAloneMuon()` and
through the muon p4. Rows not retrieved by `slimmedDisplacedMuons` are classified with the AOD
`displacedMuons` and an emulation of `pat::DisplacedMuonFilterProducer` (CMSSW_15_0_20,
`PhysicsTools/PatAlgos/plugins/DisplacedMuonFilterProducer.cc`, minPtSTA = minPtTK = 3.5 GeV,
minMatches = 2).

## Results (both samples; tables in `results/*.md`, all bins in `results/results_summary.csv`)

| compared collection | c tau 100 mm (13240 rows) | c tau 1000 mm (11419 rows) |
|---|---|---|
| AOD `displacedStandAloneMuons` (C0) | 13240/13240 | 11419/11419 |
| MiniAOD `displacedStandAloneMuons` tracks | 13240/13240 | 11419/11419 |
| `slimmedDisplacedMuons`, SA track or p4 | 9663/13240 = 0.7298 +- 0.0039 | 7754/11419 = 0.6790 +- 0.0044 |
| same, rows passing pT > 10, abs(eta) < 2.4, displacedID > 0 | 5459/5459 | 3901/3901 |

Every row not retrieved by `slimmedDisplacedMuons` belongs to an AOD `displacedMuons` entry that the filter
emulation removes (standalone-only with pT < 3.5 GeV; standalone-only with fewer than 2 DT/CSC
segments; standalone plus inner track with both pT < 3.5 GeV), and the emulation reproduces the
`slimmedDisplacedMuons` multiplicity in every event (3973/3973, 4178/4178).

## Rerun (on cmslpc, in `/uscms_data/d3/murtazas/miniaod_probe/C2`, CMSSW_16_0_10 environment)

```
bash das_inventory.sh > das_inventory.txt && python3 parse_inventory.py das_inventory.txt > inventory_2024.csv
bash das_filelumis.sh ctau-1e2mm-MALP-7 && bash das_fnalfiles.sh ctau-1e2mm-MALP-7 && python3 pick_files.py lumis/ctau-1e2mm-MALP-7
bash data/fetch_nano.sh && bash data/fetch_nano2.sh          # EXONanoAOD copies into data/ (fetch_nano*.sh here)
bash run_c2.sh && bash run_c2b.sh                            # compare_dsa.py, about 4 min each
python3 summarise.py results/c2_ctau-1e2mm-MALP-7.json results/c2_ctau-1e3mm-MALP-7.json > results/results_summary.csv
bash das_data.sh > das_data.txt && bash das_data_files.sh > das_data_files.txt   # Run 3 data AOD/MINIAOD on disk
```

`das/mini_content.txt`, `das/aod_content.txt`: `edmDumpEventContent` of the two ctau-1e2mm files used.
