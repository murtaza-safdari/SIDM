# Signal ntuples made from AOD: what the cut needs from their columns

On this branch only the Markdown files of this measurement are kept. The scripts and output files named below
are on the author's development branch of the study ([`../README.md`](../README.md)).

The Run 3 signal of the second private production exists only as EXONanoAOD made from AOD in CMSSW_16_0_10 (one
`PAT,NANO:@EXO` step). Two questions: what do these files need before the DSA cross-cleaning cut reads them next
to data made from MiniAOD, and do the generator vertices survive in ntuples made from MiniAOD?

Answer to the first: of the columns the cut reads, one needs a correction. As produced, `DSAMuon_nCSCSegments`
equals `DSAMuon_nDTSegments` and `DSAMuon_nSegments` is twice the DT count in every row of the file of check 1
(`nseg_as_produced.py`, `nseg_as_produced_S1.txt`). Replacing it by `nDTSegments + ceil(trkNumCSCHits / 6)` gives
the decision of the reference (the same algorithm with the CSC segments counted) on all 674 selected DSA muons of
check 1, and the decision of the stored count on 159,150 of 159,155 selected DSA muons of 2018 signal (check 2).
The replacement is a proposal: it is not in the processor on `main`, and here it is applied by
`../../frozen_test/tools/run_proc_alias.py --nseg-correction`.
Answer to the second: yes, on the one 300-event sample compared (check 4).

"Our producer" below is the CMSSW producer of this study (`../../cmssw/`), which writes the rebuilt
cross-cleaning columns from MiniAOD.

## The four checks

**1. As produced against the reference, in the same file** (`asprod_vs_ref.py`, `asprod_vs_ref_S1dev.json`).
The input file holds, for the same AOD events, the central `DSAMuon` and `Muon` columns as produced and the
reference columns that a development version of our producer writes beside them from the AOD (`DSAMuonMA_ref_*`,
`MuonMA_*`). Sample: 300 events of the 2024 signal point 4mu, m(bound state) 200 GeV, m(dark photon) 1.2 GeV,
ctau 4.8 mm (the sample of `../dsa_identity_signal/`); 1,279 DSA rows, 674 selected (pT > 10 GeV,
abs(eta) < 2.4, displaced ID).

- `nSegments` and `nCSCSegments` differ from the reference in 1,206 rows (645 selected). `nDTSegments`,
  `outerEta`, `outerPhi` and the five `muonMatch` counts and indices are equal in every row, and so are the four
  PF muon extension columns the cut reads (`trkNumDTHits`, `trkNumCSCHits`, `outerEta`, `outerPhi`; 962 rows).
- Decision of the cut on the 674 selected DSA muons, with `nSegments` replaced in turn:

| `nSegments` taken as | selected muons with `nSegments` equal to the reference | decisions that differ |
|---|---|---|
| as produced (twice the DT count) | 29 | 17: 16 kept that the reference removes, 1 removed that it keeps |
| `nDTSegments` | 399 | 2 |
| `nDTSegments + ceil(trkNumCSCHits / 6)` | 673 | 0 |
| `nDTSegments + ceil(trkNumCSCHits / 5)` | 442 | 2 |
| `nDTSegments + round(trkNumCSCHits / 5)` | 556 | 1 |
| `nDTSegments + ceil(trkNumCSCHits / 4)` | 406 | 2 |

  The numbers are the same with and without the 2018 eta-phi veto on the PF muons (`v` and `nv` in the JSON).
- Selected DSA muons with one reference CSC segment have 3 (1 muon), 4 (6), 5 (12) or 6 (29) CSC hits.

**2. The same formula on 2018 signal** (`ceil6_llpnano.py`, `run_ceil6_2018.sh`, `ceil6_2018_signal.json`,
`ceil6_2018_signal.log`). In the 2018 LLPNanoAOD the stored `nSegments` is the DT plus CSC count in every row
read, so the stored column is the reference. First two files of each of 18 samples (4Mu and 2Mu2e; bound-state
mass 150, 500 and 1000 GeV; dark-photon mass 0.25, 1.2 and 5.0 GeV): 394,172 DSA rows, 159,155 selected, 60,077
of those with CSC segments. `nDTSegments + ceil(trkNumCSCHits / 6)` equals the stored count for 158,574 selected
muons and gives the decision of the stored count for 159,150; the other five are kept with the stored count and
removed with the formula (with and without the eta-phi veto). Without the veto, twice the DT count would change
2,755 decisions (999 removed that the stored count keeps, 1,756 kept that it removes), and the DT count alone
1,078 (all removed that the stored count keeps); with the veto these are 2,666 and 1,058.

**3. Effect on the event selection** (`nseg_event_table.py`, `nseg_event_table.txt`, `cutflows/`). The processor
on eight 2024 signal files, with the columns as produced and with the corrected count
(`run_proc_alias.py --flavour asprod`, without and with `--nseg-correction`); `cutflows/` holds the two cutflow
files of each, in the format and under the names that `run_proc_alias.py` writes (the command lines are not kept).
Six are 200-event files of the collimated points made by `../../frozen_test/signal_chain/` (bound-state mass
1000 or 500 GeV, dark-photon mass 0.25 or 1.2 GeV), one is the 300-event sample of check 1, one a 200-event test
file of the signal production. Per selection step and file the count changes by 0 to 2 events. Summed over the
eight files (1,700 events) the step `>=2 LJs` goes from 559 to 557 and the selected yields stay at 200 (4mu) and
36 (2mu2e); per file the 4mu yield moves by up to two events in either direction and the 2mu2e yield by up to one
(`nseg_event_table.txt`).

**4. Generator vertices** (`genvtx_mini.py`, `genvtx_S1.txt`). `GenPart_vx`, `vy`, `vz` in two ntuples of the
same 300 events, one made from AOD (`aod_nano.root`) and one made from MiniAOD by our producer in its production
layout, which writes the rebuilt columns under the standard names (`S1_production_ws20.root`): 7,029 `GenPart`
rows in both, none with an all-zero vertex. The 952 status-1 muons whose direct mother is the dark photon
(pdgId 32) have the same quantiles of transverse displacement in both (10% quantile 2.81 cm, median 18.74 cm,
90% quantile 76.25 cm); every line the script prints is the same for the two files.

## Running the scripts

- `asprod_vs_ref.py`, `ceil6_llpnano.py`, `genvtx_mini.py` and `nseg_as_produced.py` need python with `numpy`,
  `uproot` and `awkward`. Usage: `asprod_vs_ref.py TAG FILE [FILE ...]` (writes `asprod_vs_ref_<TAG>.json`; the
  files must hold both `DSAMuon_*` and `DSAMuonMA_ref_*`),
  `ceil6_llpnano.py OUT.json LABEL=file[,file...] [LABEL=...]`, `genvtx_mini.py FILE [FILE ...]` and
  `nseg_as_produced.py FILE [FILE ...]` (both print to the terminal).
- `asprod_vs_ref.py` and `ceil6_llpnano.py` import `load` and `decide` from `g_vs_ref.py` and look for it in
  `../g_frozen/`, the layout of the area they ran in. In this repository the file is
  `../../frozen_test/tools/g_vs_ref.py`.
- `asprod_vs_ref_S1dev.json` names its input as `<PROTO_WORK>/s1/aod_nano.root`: a file of the producer's
  development area, not kept here. `genvtx_S1.txt` and `nseg_as_produced_S1.txt` name their inputs by file name
  only (`aod_nano.root`, `S1_production_ws20.root`); neither file is kept here.
- `run_ceil6_2018.sh` ran on cmslpc: it changes to its working directory and activates the analysis venv by
  absolute paths, lists the 2018 signal under `/store/group/lpcmetx/SIDM/ULSignalSamples/2018_v10` on the FNAL
  EOS with `xrdfs`, and needs a grid proxy.
- To remake the cutflows of check 3: `../../frozen_test/tools/run_proc_alias.py` runs the SIDM processor and
  needs `coffea` and the `sidm` package on `PYTHONPATH` (usage in its header).
- `nseg_event_table.py` needs only python: `python3 nseg_event_table.py` prints the table from `cutflows/`; its
  output is `nseg_event_table.txt`.

## Caveats

- Check 1 is one signal point with 674 selected DSA muons; of the replacements tried on it, only
  `nDTSegments + ceil(trkNumCSCHits / 6)` changes no decision. Check 2 applies the same formula to other files,
  and there the reference is the stored column of the 2018 LLPNanoAOD, another format and year.
- Among the files of this study, the formula was compared with a correct stored count on data for 2018 only, and
  as a count, not as a decision: equal for 97,797 of 97,987 selected DSA muons
  (`../../y2018/results/compare_2018.txt`). This folder holds no test on data or background ntuples of
  CMSSW_16_0_10.
- The yields of check 3 are simulation event counts without weights, from files of 200 or 300 events.
