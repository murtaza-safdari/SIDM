# Explainer notebooks of the Run 3 ntuples from MiniAOD

Executed notebooks that show, as figures computed from the stored files, what the write-ups of the study state in
numbers ([`../README.md`](../README.md), [`../frozen_test/README.md`](../frozen_test/README.md)). They add no
measurement and change no definition. Each ends with a cell that compares the numbers it shows with the committed
files and stops on a difference.

Start with `00_overview.ipynb`: the short answer and one figure per question, for readers who have not followed
the study. Notebooks 01 to 03 give the detail behind each step.

| notebook | question | figures | inputs |
|---|---|---|---|
| `00_overview.ipynb` | Can the ntuples be made from standard MiniAOD, what had to be rebuilt, how well does it work, what does it cost and what is missing? | where the ntuples come from (1); the cross-cleaning schematic `cross_cleaning_cartoon.svg` (shown); status of the column groups (1); agreement with the reference per sample (1); yields of the three sets of columns (1); data N(rebuilt)/N(reference) (1); CPU per event, AOD and MiniAOD size, AOD disk copies (1); the list of missing pieces | the committed reports of `../frozen_test/`, `../selection_on_main/yields.txt`, `../probes/production_cost/README.md`, `../probes/aod_location/README.md`, the schematic `../cross_cleaning_cartoon.svg`; the five test cutflows |
| `01_miniaod_content.ipynb` | Are the `DSAMuon` columns of the ntuples made from MiniAOD the same as those of EXONanoAOD on the same events, and what does the cross-cleaning cut read that MiniAOD does not keep? | per sample (TTALPto2Mu cτ 100 and 1000 mm, SIDM signal): column overlays with the per-muon difference (6); summary of differing values (1); the reference's shared fraction and outer dR with the cut values (1); fraction removed by the reference against generated Lxy and dR to the nearest good PF muon, signal and data (2) | maker outputs (production layout) and EXONanoAOD of the same events; reference and evaluator files of the 15 development samples of section 2 |
| `02_rebuilt_cross_cleaning.ipynb` | How does the maker count the segments a DSA muon shares with a PF muon without the hits, and why are the windows scaled with the DSA muon's pT? | residuals dx, dy at the PF muon's segments, shared and not shared in the reference, simulation and data (2); width of the own-segment residuals against pT with both windows (1); own segments outside the window against pT (1); segment-level and muon-level agreement with the reference (2); the window-rule study against the scale constant (1); outer directions of DSA and PF muons, rebuilt minus reference (2), and the PF outer direction against pT (1) | AOD-route reference files of `S1`, `s2a`, `s2b`, `Muon0_2024D` (the only files with the reference's verdict per segment, `isRef`); reference and evaluator files of the 17 development samples; one MiniAOD-route diagnostic file (`s2a`) for the row check; `../frozen_test/window_rule/*.txt` |
| `03_frozen_test.ipynb` | On files not used to choose it, does the rebuilt cut take the reference's decisions? | timeline of the readings (1); scorecard of the registered requirements, both definitions (1); agreement against Lxy, pT, η and dR to the nearest good PF muon (4); causes of the discordant muons (1) and their kinematics (1); data: kept DSA muons near a good PF muon (1); processor cutflows (1) and 4mu histograms (1) of the three sets of columns | reference and evaluator files of the nine test samples; truth tables, discordant-muon tables, `g3a_lxy_bins.txt` and `report_test_final.txt` of `../frozen_test/results/`; cutflows and processor outputs of the five collimated files (unpickled with the package of the test) |
| `04_beyond_the_test.ipynb` | What was measured after the test, as information: further signal, the selection of main, the MET-filter flags? | agreement per point on 22,400 further signal events (1) and against generated Lxy (1); yields per point with the selection of main and of the test (1); cutflow of the selection of main, three sets of columns (1); MET flags failing per sample, 2018 and 2024 (1) and all ten flags summed (1); the JME list of Run 3 (quoted) | committed files only: `../frozen_test/out_of_sample/report_oos_pooled.txt`, `oos_lxy_bins.txt`, `../selection_on_main/` (`yields.txt`, `cutflows/`, `flags_*_by_sample.txt`, `README.md`), `sidm/definitions/cuts.py` |
| `05_production.ipynb` | Does the production code make what was tested, how do the ntuples compare with central NanoAODv15, which settings does each era get, and what does a production cost? | closure of the production layout against the evaluator on 19 samples, with the two controls (1); branches equal and unequal against central NanoAODv15 for the four 2022-23 campaigns (1); the job maker's kinds (quoted table and printout) and the two data global tags; CPU and size per event (1); days, CPU-hours and output of a production at 500 slots (1) | committed files only: `../frozen_test/maker_closure/*.log`, `../frozen_test/build/build_snapshot_*.txt`, `../validation/records/`, `../cmssw/README.md`, `../cmssw/make_nano_job.py`, `../probes/production_cost/` (README, `results/sizing.md`), `../probes/aod_location/README.md` |
| `06_central_nsegments.ipynb` | What does the `nSegments` error of the central EXONanoAOD producer of CMSSW_16_0_10 do, how is it corrected, and why does the MiniAOD route not inherit it? | the two code excerpts (central `getSegments`, the maker's hit-pattern count); the column as produced against the reference, and CSC hits against CSC segments (1); decisions with six ways of filling `nSegments` (1); the same on the 2018 signal (1); event yields as produced and corrected (1) | `proto_work/s1/aod_nano.root` (the probe's input) and `r4s1f/S1_production_ws20.root`; the central producer's source on cvmfs; outputs of `probes/signal_columns/` read with `git show` from `run3-miniaod-ntuples` |
| `07_check_2018.ipynb` | On the same 2018 events, are the cross-cleaning inputs of the LLPNanoAOD data ntuples those of UL18 MiniAOD, and what does MiniAOD lack? | columns identical, DSA and PF muons (1); stored `nSegments` against the hit-pattern station count and against nDT + ceil(CSC/6) (1); cut `all` from the stored columns by veto configuration (1); the five controls (printout) | committed files only: `../y2018/results/` (`compare_2018.json`, `compare_2018.txt`, `controls.txt`, `compare_2018_control*.txt`) and `../y2018/README.md` |

## Running

On cmslpc, with the analysis environment and the repository root on the path, a notebook is executed again with

    source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
    export PYTHONPATH=<repository root>
    cd sidm/studies/run3_miniaod_ntuples/notebooks
    nice -n 19 jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.kernel_name=sidm_venv NN_<name>.ipynb

The scripts that write the notebooks, `_build_NN_<name>_notebook.py`, are kept on branch
`run3-miniaod-ntuples-notebooks-dev`.

`nb_lib.py` holds the shared reading, caching and plotting code. The decisions of cut `all` come from the fixed
tools of `../frozen_test/tools/` (`g_vs_ref.load`, `g_vs_ref.decide`, `g2lib`), imported unchanged. Per-muon
tables are cached as parquet files in `$RUN3_MINIAOD_NB_DATA` (default
`/uscms_data/d3/murtazas/run3_miniaod_notebooks/cache`); a missing table is rebuilt from the input files
(about 1 minute for all samples). `inputs.txt` lists every input file outside the repository with its size and the
notebooks that read it. Figures are also written as PDF to `figures/` (not tracked).
