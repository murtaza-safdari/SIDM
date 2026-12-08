# HLT objects of the trigger-selection paths in `TrigObj` (2026-12-08)

Question: does MiniAOD keep the HLT objects of the four paths of the trigger selection (`DoubleL2Mu23NoVtx_2Cha`,
`DoubleL2Mu25NoVtx_2Cha_Eta2p4` and their `CosmicSeed` versions, the cut `pass triggers` in
`sidm/definitions/cuts.py`), does the `TrigObj` table of standard NANO write them, and once `add_analysis_columns`
adds them (`cmssw/SIDMNano/MiniAODDSA/python/miniaod_dsa_cff.py`), does the table hold all of them with the rest of
the output unchanged?

Method:
- `survey_hlt_objects.py` reads `slimmedPatTrigger` with FWLite. For each muon path without vertex constraint that
  fired, it takes the objects that passed the path's last filter and lists their collections, types and filter
  labels, and how many are in a collection that the muon selection of `TrigObj` takes (`hltIterL3MuonCandidates`,
  `hltHighPtTkMuonCands` above 45 GeV, `hltOldL3MuonCandidates` above 95 GeV). It ran on 3,000 events of a 2024F
  Muon0 MiniAOD file and on the 200 events of one file of a 2024 4mu signal point of our chain (m_A = 500 GeV,
  m_Zd = 0.25 GeV, ctau 4 mm); as a control, on `HLT_IsoMu24` and `HLT_Mu50` in 1,000 events of the data file.
- The package as committed before (2b8a53e4 of branch `run3-miniaod-ntuples-pr`) and the package with the change, each built in
  CMSSW_16_0_10, made ntuples of the six files of `../analysis_columns/` through `make_nano_job.py` (production
  layout, pT-scaled windows): 300 events each of 2022F, 2023D and 2024F muon data and of 2024 DYto2Mu, and 200 events
  each of two 2024 signal points of our chain (4mu and 2mu2e, m_A = 1000 GeV, m_Zd = 0.25 GeV, ctau 2 mm).
  `count_hlt_objects.py` counts, per event and path, the MiniAOD objects that passed the last filter and whether the
  path fired; `compare_trigobj.py` compares the two ntuples and the new rows with those counts; `inspect_trigobj.py`
  prints the events where they differ.
- `run_all.sh` runs it all (the ntuples through `../analysis_columns/run_extras.sh`). Scripts and their outputs
  (`results/`) are on the development branch of the study.

## Results

- MiniAOD keeps them. In every event that fired one of the four paths, at least two objects passed its last filter:
  91, 68, 110 and 62 events of the data file, 97, 76, 100 and 76 of the signal file (paths in the order above). They
  are L2 muons reconstructed without the vertex constraint (type 83), in `hltL2MuonCandidatesNoVtx` for the two
  standard-seed paths and `hltL2MuonCandidatesNoVtxMeanTimerCosmicSeed` for the two cosmic-seeded ones.
- Standard NANO leaves them out. None of these objects, nor any object of the other muon paths without vertex
  constraint that fired (40 paths in the data file), is in a collection that the muon selection of `TrigObj` takes.
  Control: all 436 objects of `HLT_IsoMu24` and all 87 of `HLT_Mu50` are in `hltIterL3MuonCandidates`. The EXO
  customisation (`custom_exo_cff.py`) does not change `TrigObj`, so central EXONanoAOD does not have them either.
- With the change, every branch outside `TrigObj` is identical, event by event, in all six files. Of the 9,188
  `TrigObj` rows written before, 9,185 are unchanged; the other 3 keep their kinematics and gain path bits (see
  merging below). The rows that are new (31, 37 and 37 in the data files, 305 in DYto2Mu, 368 and 136 in the signal
  files) all have `id` 13 and only bits 32 to 35. (`compare_trigobj.py` counts the 3 changed rows among the rows
  not found in the old table, hence its 307 and 137.)
- The `HLT_` branch of each path agrees with the trigger results read from MiniAOD in every event, no row carries
  the bit of a path that did not fire, and per event the rows with a path's bit equal its MiniAOD objects in every
  event but two of the 4mu signal (merging, below). The bits are 32 to 35 in 2022, 2023 and 2024 (doc string of
  `TrigObj_filterBits`).
- Merging: as for every `TrigObj` row, NANO merges objects of the same `id` closer than ΔR = 0.001 into one row,
  with the kinematics of the first and the bits of both. An L2 muon that close to an L3 muon adds its bits to the L3
  row: 2 rows in DYto2Mu, 1 in the 2mu2e signal. Two L2 muons that close give one row: in 2 of the 200 events of the
  4mu signal, for both standard-seed paths; in one of these events those paths, which need two muons, have one row.
  Whether such a pair is the two muons of one dark photon or two copies of one muon was not checked.
- Size: `TrigObj` grows by 1.1 to 1.5 bytes per event in the data files (compressed), by 8.7 in DYto2Mu, and by 20.7
  and 8.8 in the 4mu and 2mu2e signal.
