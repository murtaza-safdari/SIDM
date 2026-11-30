# Explainer notebooks of the Run 3 ntuples from MiniAOD

Executed notebooks that show, as figures computed from the stored files, what the write-ups of the study state in
numbers ([`../README.md`](../README.md), [`../frozen_test/README.md`](../frozen_test/README.md)). They add no
measurement and change no definition. Each ends with a cell that compares the numbers it shows with the committed
files and stops on a difference.

| notebook | question | figures | inputs |
|---|---|---|---|
| `01_miniaod_content.ipynb` | Are the `DSAMuon` columns of the ntuples made from MiniAOD the same as those of EXONanoAOD on the same events, and what does the cross-cleaning cut read that MiniAOD does not keep? | per sample (TTALPto2Mu cτ 100 and 1000 mm, SIDM signal): column overlays with the per-muon difference (6); summary of differing values (1); the reference's shared fraction and outer dR with the cut values (1); fraction removed by the reference against generated Lxy and dR to the nearest good PF muon, signal and data (2) | maker outputs (production layout) and EXONanoAOD of the same events; reference and evaluator files of the 15 development samples of section 2 |
| `02_rebuilt_cross_cleaning.ipynb` | How does the maker count the segments a DSA muon shares with a PF muon without the hits, and why are the windows scaled with the DSA muon's pT? | residuals dx, dy at the PF muon's segments, shared and not shared in the reference, simulation and data (2); width of the own-segment residuals against pT with both windows (1); own segments outside the window against pT (1); segment-level and muon-level agreement with the reference (2); the window-rule study against the scale constant (1); outer directions of DSA and PF muons, rebuilt minus reference (2), and the PF outer direction against pT (1) | AOD-route reference files of `S1`, `s2a`, `s2b`, `Muon0_2024D` (the only files with the reference's verdict per segment, `isRef`); reference and evaluator files of the 17 development samples; one MiniAOD-route diagnostic file (`s2a`) for the row check; `../frozen_test/window_rule/*.txt` |

## Running

On cmslpc, with the analysis environment and the repository root on the path:

    source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
    export PYTHONPATH=<repository root>
    cd sidm/studies/run3_miniaod_ntuples/notebooks
    python _build_NN_<name>_notebook.py        # writes NN_<name>.ipynb, unexecuted
    nice -n 19 jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.kernel_name=sidm_venv NN_<name>.ipynb

`nb_lib.py` holds the shared reading, caching and plotting code. The decisions of cut `all` come from the fixed
tools of `../frozen_test/tools/` (`g_vs_ref.load`, `g_vs_ref.decide`, `g2lib`), imported unchanged. Per-muon
tables are cached as parquet files in `$RUN3_MINIAOD_NB_DATA` (default
`/uscms_data/d3/murtazas/run3_miniaod_notebooks/cache`); a missing table is rebuilt from the input files
(about 1 minute for all samples). `inputs.txt` lists every input file outside the repository with its size and the
notebooks that read it. Figures are also written as PDF to `figures/` (not tracked).
