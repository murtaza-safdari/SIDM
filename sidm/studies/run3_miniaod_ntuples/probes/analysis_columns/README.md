# Columns added for the analysis (2026-12-07)

Question: do the columns added on 2026-12-07 (`add_analysis_columns` in `cmssw/SIDMNano/MiniAODDSA/python/miniaod_dsa_cff.py`
and the DSA timing of the producer; list in `cmssw/README.md`, "Output") leave the columns written before unchanged,
are they filled, and how many bytes do they add?

Method: the package as committed before (6dd636d4 of branch `run3-miniaod-ntuples-pr`) and the package with the additions, each built
in CMSSW_16_0_10, run on the same events through `make_nano_job.py` (production layout, pT-scaled windows): 300 events
each of 2022F, 2023D and 2024F muon data and of 2024 DYto2Mu, and 200 events each of two 2024 signal points of our
chain (4mu and 2mu2e, m_A = 1000 GeV, m_Zd = 0.25 GeV, ctau 2 mm). Every branch of the old output is compared with
the new one event by event. Scripts: `run_extras.sh`, `compare_extras.py`, `ak8_pairs.py`, on the development branch
of the study.

## Results

- Unchanged: every branch outside `PFCand` and `FatJetPFCand` is identical, event by event, in all six files (1,850
  to 2,749 branches per file).
- `PFCand`, `FatJetPFCand`: the AK4 jet constituents are merged into the `PFCand` table of standard NANO, which
  changes its order, so `FatJetPFCand_pfCandIdx` changes. Compared by candidate kinematics, every AK8 jet-candidate
  pair of the old output is still there. Pairs are added for forward AK8 jets (|eta| > 2.5), whose candidates
  standard NANO leaves out of `PFCand` and which are now there as AK4 constituents: 9 pairs in 2 of the 300 2023D
  events, 14 in 2 of the 300 2024F events, 37 in 9 of the 200 2mu2e events, none in the other three files.
- Electrons: the Fall17V2 columns are filled in all three years. `mvaFall17V2noIso_WPL` passes 8 of 79, 6 of 61 and
  8 of 73 electrons of the 2022F, 2023D and 2024F data, and 15 of 55 in the 2mu2e signal (the Winter22
  `mvaNoIso_WP90`: 5, 7, 5 and 7).
- PF muons: a DT and CSC time (`timeNDof` > 0) for 470 of 533, 500 of 564 and 489 of 536 muons in data, 422 of 443 in
  DYto2Mu, 343 of 354 and 207 of 212 in signal; median uncertainty of `timeAtIpInOut` 1.1 ns in data, 0.95 ns in
  signal.
- DSA muons: 530 of the 923 DSA muons of the 2024F data are linked to a displaced PAT muon (the others get -999 and
  `timeNDof` = -1). Of the DSA muons with pT > 10 GeV and at least two segments, those with a time are 240 of 240,
  247 of 248 and 247 of 247 in data, 353 of 354 in DYto2Mu, 292 of 292 and 154 of 156 in signal. Median
  uncertainty 1.1 ns in data, 0.93 to 0.99 ns in signal.
- PF candidates: 26 to 31 per event in data, 15 in DYto2Mu, 27 in signal, and about as many jet-candidate pairs;
  `fromPV` is 3 (used in the vertex fit) for 64 to 70% of them; `puppiWeight` is within [0, 1] everywhere.
- Size: the Events tree grows by 0.49, 0.47 and 0.51 kB per event in the 2022F, 2023D and 2024F data, 0.31 kB in
  DYto2Mu and 0.46 to 0.47 kB in signal, about 70% of it the PF candidates. These files are small: the old
  output takes 2.9 to 3.7 kB per data event here against 2.4 kB on 20,000 events (`production_cost/`).
- The b-tagging option for the same candidates (`custom_btv_cff.addPFCands` with `addAK4=True`), run first, left
  every old branch unchanged but added 1.38 to 1.47 kB per data event: a second candidate table and b-tagging
  features per jet and candidate. It was replaced by the option of standard NANO.
