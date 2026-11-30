# Measurements made before the maker

Each directory is one measurement with its scripts and result tables. Where a directory has its own README it
gives the inputs, the commands and the list of outputs. Not every output a README lists is committed: ROOT files,
the job configurations and per-branch lists of `nano_flavours/` (`cfg/`, `branches/*.csv`), the raw DAS dump of
`dsa_identity_central/` (`das_inventory.txt`), gzipped query logs and per-event dumps above 160 kB are left out.
Two dataset inventories above that size are committed.

| directory | question | answer |
|---|---|---|
| `miniaod_content/` | Which muon, track, hit and segment products does central MiniAOD hold, 2018 and 2022 to 2024, data and simulation? | The DSA tracks are there in every year, without hits for all but a few percent. PF muons keep their chamber and segment matches. Table of what each `DSAMuon` column needs in `dsamuon_columns.md` |
| `dsa_identity_signal/` | On our 2024 signal, are the DSA tracks of the AOD all in MiniAOD, and do the `DSAMuon` columns agree? | Yes, track by track on the one 2024 point with AODSIM kept (300 events) and on a 200-event v2 test file |
| `dsa_identity_central/` | The same on central simulation with EXONanoAOD and MiniAOD of the same events | 13,240 of 13,240 and 11,419 of 11,419 DSA muons identical (TTALPto2Mu, ctau 100 mm and 1000 mm) |
| `nano_flavours/` | What does the unmodified `NANO:@EXO` step do on MiniAOD, and what does it cost? | It fails on the first event. With three modules removed it runs at about 1 s per data event and writes empty cross-cleaning columns. Standard NANO costs 0.03 s |
| `datasets_and_triggers/` | Which MiniAOD, EXONanoAOD and LLPNanoAOD datasets exist for Run 3, where are they, and which primary datasets carry the DoubleL2Mu paths? | Inventory as of 2026-11-24 in `results/summary.md` |
| `production_cost/` | CPU and bytes per event of the lean configuration, with and without a trigger filter, and the size of a production | Section 4 of the study README. `prod_config_recommendation.md` is the note written with the measurement (read its status lines first); `check/` repeats the measurement on a second 2024 data file and on DYto2Mu |
| `signal_columns/` | What do the existing signal ntuples (EXONanoAOD made from AOD) need before the same cut reads them, and do generator vertices survive the MiniAOD route? | Of the columns the cut reads, only `nSegments` needs a correction: the central producer stores twice the DT count. `nDTSegments + ceil(trkNumCSCHits / 6)` gives the reference's decision on 674 of 674 selected DSA muons of a 2024 sample and on 159,150 of 159,155 on 2018 LLPNanoAOD signal. `GenPart` vertices are filled on both routes |
| `llpnano_2022_2023/availability/` | Coverage of the certified 2022-23 data by the private LLPNanoAOD, duplicates, access | Section 5 of the study README |
| `llpnano_2022_2023/content/` | Can the processor read it, and are its segment columns the ones the analysis expects? | Every object the processor builds before the lepton jets is built, except `rho_PFIso` (the branch has another name). The processor ran on four simulation files with a patch for the absent `Photon_mass`. `nSegments` is the DT plus CSC count |
| `llpnano_2022_2023/same_event/` | Do a private LLPNanoAOD file and the central MiniAOD of the same AOD hold the same muons? | Four pairs, 120,658 events: the same events, all 359,024 DSA muons identical, the 221,721 `Muon` rows equal within the NanoAOD storage precision. The 2022F and 2023D pairs are test samples (`T22F`, `T23D`), the 2022D and 2023C pairs development samples |
| `aod_location/` | Where are the AOD datasets behind the Run 3 MiniAOD kept, and how large are they against MiniAOD? (added 2026-11-30) | All 20 `Muon`/`Muon0` data AOD datasets checked have a tape copy; 18 also have a complete disk copy, 9 of them exactly one; of two background AODSIM datasets, one is on tape only. AOD is 5.8 to 7.7 times larger per event than MiniAOD |
