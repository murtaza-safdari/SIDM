# Processor comparison of the MiniAOD ntuple study, with the selection of main

The comparison of `frozen_test/` (SidmProcessor yields on signal simulation with three flavours of the DSA-muon
cross-cleaning columns) repeated with the `sidm` package of commit 948312e0 (main at 727bca88 plus this study
folder), on the same files. The earlier runs used the package of commit 27598a2d (selection of main at de6c7aec).
Nothing under `frozen_test/` was changed.

Flavours, per tag (same calls as `frozen_test/tools/run_g2_follow.sh`):

- `ref`: `run_proc_alias.py --flavour asprod --nseg-correction` on the NANO of the AOD route (reference);
- `G`: `run_proc_g2.py --prefix G_` on the diagnostic NANO with its friend file (rebuilt columns, fixed windows);
- `G2`: `run_proc_g2.py --prefix G2_`, same files (rebuilt columns, scaled windows).

Channels `base,4mu,2mu2e`, histogram collection `muon_base` (the tools' defaults). The counts below are raw
(unweighted) events.

## Files

- Tags: the list lines with a sample name of `frozen_test/samples/follow_test_coll{1,2,3,4}.txt` (5 test samples:
  TP1, TA1, TB1, TP2, TA2; 200 events each) and of `frozen_test/out_of_sample/oos_follow_{1,2}.txt` (52 condor
  chunks of eight 2024 points `Oa` to `Oh`; 22400 events). 57 tags; no list line lacked a sample name.
- Reference files: REFP of each list line, under `<test>/g4/in/`. Rebuilt files: `<test>/g5/out/<TAG>_diag.root`
  with friend `<test>/g_frozen/g2/<TAG>_g2.root`. All are signal simulation.
- Tools: `frozen_test/tools/run_proc_alias.py`, `run_proc_g2.py`, `cmp_coffea.py`, called unchanged
  (`sha256sum -c tools.sha256`: 13 OK).

## Package

`git archive 948312e0 sidm` into `<work>/pkg`, then the three changes of the earlier runs
(`frozen_test/build/pkg_provenance.txt`), each still needed: the guard for the absent `Muon_dsaMatch*`, mass 0 for
photons without `Photon_mass`, placeholder luminosities (1.0 /pb) for the Run 3 years in `run_periods.yaml`.
No other change. `pkg_provenance.txt`: 672 files, 670 identical to the commit, 2 different (diffs there).

## Commands

```
# step 1, control with the package of the earlier runs (control_old_package.txt)
PKG=<test>/g4/pkg OUT=<work>/control TOOLS=frozen_test/tools FRIEND=<test>/g_frozen/g2 DIAG=<test>/g5/out \
  VENV=<sidm_venv> run_selection_on_main.sh <work>/control_list.txt
# the runs (57 tags x 3 flavours; three processes at a time, nice -n 19, on the login node)
PKG=<work>/pkg OUT=<work>/new TOOLS=frozen_test/tools FRIEND=<test>/g_frozen/g2 DIAG=<test>/g5/out \
  VENV=<sidm_venv> run_selection_on_main.sh frozen_test/samples/follow_test_coll{1,2,3,4}.txt \
  frozen_test/out_of_sample/oos_follow_{1,2}.txt
python make_tables.py <work>/new . <the six lists>                       # yields.txt, cutflows/
PKG=<work>/pkg OUT=<work>/new TOOLS=frozen_test/tools VENV=<sidm_venv> \
  cmp_summary.sh <the six lists>                                         # cmp_summary.txt
pkg_provenance.sh <work>/pkg 948312e0                                     # pkg_provenance.txt
```

## Results

Control (step 1): with the package of the earlier runs, the cutflow files of TP1 and Oa_s000, three flavours each,
are byte-identical to the stored ones (6 of 6, `control_old_package.txt`).

Runs: 171 of 171 print `RESULT: OK`. The package needed the three changes above and nothing else.

Raw events after the last cutflow row (`yields.txt`; full cutflows in `cutflows/<group>.txt`), ref / G / G2:

| group | tags | events | 4mu | 2mu2e | 4mu, old selection | 2mu2e, old selection |
|---|---|---|---|---|---|---|
| Oa | 8 | 3100 | 0 / 0 / 0 | 42 / 42 / 42 | 0 / 0 / 0 | 42 / 42 / 42 |
| Ob | 5 | 2500 | 0 / 0 / 0 | 44 / 44 / 44 | 0 / 0 / 0 | 46 / 46 / 46 |
| Oc | 8 | 3100 | 15 / 15 / 15 | 16 / 16 / 16 | 22 / 22 / 22 | 14 / 14 / 14 |
| Od | 5 | 2500 | 403 / 398 / 396 | 39 / 39 / 39 | 501 / 498 / 496 | 20 / 20 / 20 |
| Oe | 5 | 2500 | 41 / 40 / 40 | 11 / 11 / 11 | 61 / 60 / 60 | 6 / 6 / 6 |
| Of | 5 | 2500 | 89 / 89 / 89 | 0 / 0 / 0 | 99 / 99 / 99 | 0 / 0 / 0 |
| Og | 8 | 3100 | 64 / 63 / 63 | 16 / 16 / 16 | 80 / 79 / 79 | 11 / 11 / 11 |
| Oh | 8 | 3100 | 74 / 74 / 74 | 14 / 14 / 14 | 102 / 102 / 102 | 10 / 10 / 10 |
| test samples | 5 | 1000 | 96 / 96 / 96 | 38 / 38 / 38 | 118 / 118 / 118 | 37 / 37 / 37 |
| condor chunks | 52 | 22400 | 686 / 679 / 677 | 182 / 182 / 182 | 865 / 860 / 858 | 149 / 149 / 149 |

The "old selection" columns are the same sums from the stored cutflows of the earlier runs
(`<test>/g_frozen/g2/proc/`, same `make_tables.py`).

- Condor chunks, 4mu: G - ref = -7 and G2 - ref = -9 of 686; 2mu2e: no difference (182 of 22400 in each flavour).
- Test samples: equal sums in both channels; per tag, 4mu differs in TA1 (18 / 17 / 17) and TP2 (24 / 25 / 25).
- Condor chunks, base cutflow: the flavours agree up to `pass flags` (9650 of 22400); then
  `>=2 muons (pf or dsa) pT > 26 GeV` 5520 / 5519 / 5519, `all cosAlpha(mu, mu) > -0.99` 5242 / 5240 / 5240,
  `>=2 LJs` 3359 / 3362 / 3362 (ref / G / G2).

Histograms (`cmp_summary.txt`, `cmp_coffea.py` per tag, 22 histograms per output):

- ref vs G: every histogram identical in 40 of 57 tags; 258 of 1254 histograms differ.
- ref vs G2: every histogram identical in 41 of 57 tags; 233 of 1254 differ.
- G vs G2: every histogram identical in 54 of 57 tags; 41 of 1254 differ.

## Skipped or not built (`skipped_and_missing.txt`)

Every one of the 171 runs prints the same messages. All branches named are absent from both the reference and the
rebuilt file of all 57 tags.

- `Muon_dsaMatch*`: `muons.good_matched_dsa_muons` not built (guard); histograms
  `muon_numOverlapSegments_matchedDSAMuons` and `muon_numOverlapSegments_goodMatchedDSAMuons` not filled.
- `Photon_mass`: photons get mass 0 (package change).
- Electron identification `MVANonIsoWPL` (`Electron_mvaFall17V2noIso_WPL`) skipped by the processor.
- Objects `bs` (`BS_*`), `met` (`MET_*`) and `rho_PFIso` (`fixedGridRhoFastjetAll`) not built.
- No gen-filter efficiency (the tools' fileset has no production tag): 1.0 assumed; raw counts do not use it.
- The new cut `pass flags` runs: its ten `Flag_` branches are present in both files of all 57 tags.

## The MET-filter flags (`flag_counts.txt`)

`python flag_counts.py <the six lists>` reads the ten flags of the cut `pass flags` in the reference file of each
of the 57 tags.

- Condor chunks: 21235 of 22400 events pass all ten. 1132 fail `BadPFMuonDzFilter` (742 of them no other flag)
  and 389 fail `BadPFMuonFilter` (none of them that flag alone). 21, 8 and 5 events fail
  `globalSuperTightHalo2016Filter`, `EcalDeadCellTriggerPrimitiveFilter` and `hfNoisyHitsFilter`.
- Test samples: 886 of 1000 events pass all ten. 110 fail `BadPFMuonDzFilter` (78 of them no other flag), 32
  `BadPFMuonFilter`, 3 `globalSuperTightHalo2016Filter` and 1 `ecalBadCalibFilter`.

In the cutflows the cut comes after the trigger and the PV filter: it removes 873 of 10523 events of the condor
chunks and 100 of 786 of the test samples, with the same count in the three flavours.

Paths: `<work>/` is the work directory of this measurement, `<test>/` the directory of the earlier test,
`<sidm_venv>` the notebook environment of the project.
