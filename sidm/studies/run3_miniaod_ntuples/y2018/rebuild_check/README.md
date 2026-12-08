# 2018: the rebuilt cross-cleaning columns of the MiniAOD route against the hit-based LLPNanoAOD columns

This directory validates the rebuild. The 2018 analysis stays on LLPNanoAOD.

Question: on 2018 data, how often does the rebuild of the MiniAOD route give the same cross-cleaning decision
(cut "all") as the LLPNanoAOD columns? LLPNanoAOD is made from AOD and counts `nSegments` and `muonMatch1..5` from
the hits of the DSA track. The rebuild counts segments from the hit pattern and shares a PF muon's segment match when
the propagated DSA track passes within a window of it. The definition stays as frozen. The numbers below are a
measurement, and no threshold was set for them in advance.

## Sample

The same-event sample of [`../README.md`](../README.md): 114,133 events of 2018C DoubleMuon (runs 319639 to 320039, 87
luminosity blocks, `results/lumis_ref.json`). The reference is the LLPNanoAOD files `output_300`, `output_420` and
`output_556`. The MiniAOD is the three GT36 files of the same luminosity blocks
(`/DoubleMuon/Run2018C-UL2018_MiniAODv2_GT36-v1/MINIAOD`, read with `root://cmsxrootd-site.fnal.gov/`). There are
345,722 DSA rows and 256,283 Muon rows. 97,987 DSA muons are selected (pT > 10 GeV, |eta| < 2.4, displaced ID).

## Files

| file | what |
|---|---|
| `rebuild_2018_cfg.py` | cmsRun configuration, CMSSW_16_0_10 with the SIDMNano package of `../../cmssw/`. Era Run2_2018, GT 106X_dataRun2_v36. Muon = slimmedMuons passing the NanoAODv9 `finalMuons` cut, in slimmedMuons order. Writes the DSA and PF muon tables of the package in the production layout (standard column names) plus the auxiliary table `DSAMuonSeg`. Displaced PAT muons are not read, because UL MiniAOD has none. |
| `run_2018.sh` | the two runs as made: windowScalePt 0 (definition G) and 20 (its successor, G2), interactive, 114,133 events each |
| `compare_rebuild.py` | the comparison. It uses the decision of the frozen test (`g_vs_ref.decide`, imported unchanged; the script checks its sha256 against `../../frozen_test/tools.sha256`), the line-up checks, the controls and the exit code |
| `compare_branches.py` | branch-by-branch comparison of two NanoAOD files (the Run 3 before/after check of the producer change) |
| `results/` | `compare_rebuild.txt` (the printed tables), `.json`, `discordant.txt` (every muon on which the decisions differ, G and G2, analysis configuration outside the region), `run3_before_after.txt`, `run3_control_ws0.txt` |

Each rebuilt record is the reference record with only the rebuilt columns replaced: DSAMuon `nSegments`, `outerEta`,
`outerPhi`, `muonMatch1..5`, `muonMatch1..5idx`, and Muon `outerEta`, `outerPhi`. Kinematics, displaced ID, loose ID
and hit counts all come from the ntuple. So a difference in the decision comes from the rebuilt columns only.

```bash
# in the CMSSW_16_0_10 area (cmsenv), then in the SIDM notebook venv
cmsRun rebuild_2018_cfg.py inputFiles=<3 MiniAOD files> outputFile=rebuild_ws0.root windowScalePt=0 lumiJSON=results/lumis_ref.json
cmsRun rebuild_2018_cfg.py inputFiles=<3 MiniAOD files> outputFile=rebuild_ws20.root windowScalePt=20 lumiJSON=results/lumis_ref.json
python -I compare_rebuild.py --ref output_300.root output_420.root output_556.root --g0 rebuild_ws0.root \
    --g20 rebuild_ws20.root --json compare_rebuild.json --discordant discordant.txt   # exit 0: checks pass
```

## Result (`results/compare_rebuild.txt`, exit code 0)

Line-up, all PASS:
- same 114,133 events on the three sides, with no duplicated key;
- same DSA and Muon multiplicity in every event;
- DSA pt, eta and phi identical in 345,722 of 345,722 rows, and Muon pt and charge in 256,283 of 256,283 rows, so the
  NanoAODv9 Muon selection and order are reproduced;
- offline rebuild of the match columns from `DSAMuonSeg` equal to the stored G and G2 columns (0 values differ);
- selection identical on both sides.

Cut decision agreement. The errors are binomial standard errors and the brackets are Clopper-Pearson 68% intervals.
K→R: kept by the stored columns, removed by the rebuilt ones. R→K: the other way. KN: kept and within dR < 0.4 of a
good PF muon (the `G3f` count of the frozen test).

| population | n | G | K→R / R→K | KN ref / G (ratio) | G2 | K→R / R→K | KN G2 (ratio) |
|---|---:|---|---|---|---|---|---|
| analysis configuration (PF eta-phi veto), DSA outside the veto region | 95,568 | 0.99779 ± 0.00015 | 24 / 187 | 1200 / 1327 (1.106) | 0.99842 ± 0.00013 | 29 / 122 | 1263 (1.052) |
| same, DSA inside the veto region (removed by the veto in any case) | 2,419 | 0.99917 ± 0.00058 | 1 / 1 | 79 / 79 | 0.99959 ± 0.00041 | 1 / 0 | 78 |
| no eta-phi veto, all selected | 97,987 | 0.99777 ± 0.00015 | 25 / 194 | 1231 / 1364 (1.108) | 0.99842 ± 0.00013 | 30 / 125 | 1296 (1.053) |

By the DSA hit pattern (analysis configuration, outside the region):

| | n | G | K→R / R→K | G2 | K→R / R→K |
|---|---:|---|---|---|---|
| DT hits only | 47,597 | 0.99826 ± 0.00019 | 1 / 82 | 0.99882 ± 0.00016 | 2 / 54 |
| CSC hits only | 37,046 | 0.99757 ± 0.00026 | 16 / 74 | 0.99819 ± 0.00022 | 19 / 48 |
| DT and CSC (overlap) | 10,925 | 0.99652 ± 0.00056 | 7 / 31 | 0.99744 ± 0.00048 | 8 / 20 |

The Muon rows 5 and later confounder: both producers try Muon rows 0 to 4 only. 610 selected muons (analysis
configuration, outside the region) are in events with more than five Muon rows, and they agree in 610 of 610 for G
and G2. The 29 muons of `../README.md` (kept, every good PF muon within dR < 0.4 at row 5 or later) are found again
(29) and agree in 29 of 29. Without both groups the agreement is 0.99778 (G) and 0.99841 (G2) on 94,958 muons.
Because both sides are blind to those rows in the same way, this check cannot see a disagreement there.

What the disagreements are (`results/discordant.txt`):
- Most are R→K: the stored columns remove the muon and the rebuild keeps it.
- In 141 of the 187 R→K muons of G (75 of 122 for G2), the rebuild shares fewer segments with the first-slot PF muon
  than the hit-based count does. The window misses segments of the DSA track.
- In most of the rest the counts are equal, and the decision differs through the outer direction or the order of the
  slots.
- With the stored PF-muon outer direction in place of the propagated one (`G_pfref`, analysis configuration outside the
  region), G's R→K falls from 187 to 130 and its agreement rises to 0.99839 ± 0.00013. So the propagated PF direction
  accounts for about a quarter of G's disagreements.

Per-column agreement on the 97,987 selected muons, (G / G2):

| column | G | G2 |
|---|---:|---:|
| nDTSegments | 97,987 (100%) | same |
| nCSCSegments and nSegments | 97,984 (99.997%) | same |
| muonMatch1 | 94,119 (96.05%) | 94,939 (96.89%) |
| muonMatch2 | 97,711 (99.72%) | 97,733 (99.74%) |
| muonMatch3 / 4 / 5 | 97,956 / 97,986 / 97,987 | 97,951 / 97,986 / 97,987 |
| muonMatch1idx … 5idx | 97,956, 97,925, 97,947, 97,976, 97,985 | 97,953, 97,917, 97,942, 97,975, 97,984 |
| all ten match columns, and shared count per PF index | 94,033 (95.97%) | 94,818 (96.77%) |

The counts differ in definition: LLPNanoAOD counts matched hits and the rebuild counts chambers. So exact column
agreement is about 96%, while the decision (a fraction cut at 0.34 and 1, combined with an outer-direction dR < 0.1)
agrees in 99.8%.

Positive controls, both required by the exit code to lower the agreement (analysis configuration, outside the region):

| control | agreement | K→R / R→K |
|---|---|---|
| G with both windows halved (1.5 x 2.5 cm), offline from `DSAMuonSeg` | 0.99243 ± 0.00028 (16.8 σ below G) | 19 / 704 |
| G with every segment moved by one window half-width (dx + 3 cm, dy + 5 cm) | 0.33858 ± 0.00153 | 4 / 63,207 |

For comparison, the frozen test (`../../frozen_test/README.md`) read the agreement on its data pairs as information.
`G3f` there: a ratio of 1.10 to 1.5 counts as the "band". On this sample G gives KN ratio 1.106 (just inside the band)
and G2 gives 1.052. This is a reading, not a test of either definition.

## Producer change (optional displaced-muon inputs)

`MiniAODDSAMuonTableProducer` now accepts empty `displacedMuons` and `displacedMuonTrackExtras` tags. With empty tags,
no link is made (index -1, timing -999, NDof -1) and `ex_` and `rb3_` are not available. The G block uses only the
DSA track, the PF muons, the geometry and the propagator. Run 3 is unchanged: the 300-event Muon0 2024F file through
`make_nano_job.py --kind data2024 --window-scale 20`, before and after the change, gives 2791 of 2791 branches
identical (`results/run3_before_after.txt`). Only the 10 doc strings that carry the commit tag differ. Control: the
same file at window scale 0 against scale 20 differs in 6 match branches (`results/run3_control_ws0.txt`).

## Signal

The same check on 2018 simulated signal (4Mu, 500 GeV, 1.2 GeV, 19 mm), with MiniAOD made from its AOD:
[`signal/README.md`](signal/README.md).

## Caveats

- One run (2018C), three files, one detector-condition period.
- The doc strings of the 2018 output name the commit of the producer change (d3341b6f). The configuration was
  committed after the runs, unchanged.
- No 2018 signal: no MINIAODSIM of the LLPNanoAOD signal samples was found (see below).

## 2018 signal MiniAOD: not found

Searched on 2026-12-08:
- EOS `/store/group/lpcmetx/SIDM/ULSignalSamples/2018_v10/{BsTo2DpTo4Mu,BsTo2DpTo2Mu2e}/*/`: each of the 180 sample
  directories holds only `LLPnanoAODv2/`. `SignalMerged/` holds only `LLPnanoAODv2/`.
- `RECOAOD/2018_v10/` holds AOD (126 `*_aod.root` files) of one point only, 4Mu MBs 500 GeV, MDp 1.2 GeV, ctau 19 mm,
  which is in `signal_4mu_v10.yaml`. `RECOAOD/2018_v1` holds 3 RECO files of an older sample.
- No MiniAOD directory under the top level of `/store/group/lpcmetx/SIDM/*`, except
  `Backgrounds/MiniAOD`, `EGamma/LLPminiAODv1_Run2018D…` and `run3_samplegen/miniaod_study`. None of these is 2018
  signal. `private_sig/2018` holds `CRAB_PrivateMC` and `SIDM_XXTo2ATo2Mu2E` (an older model).
- DAS, `prod/global` and `prod/phys03`: `/CutDecayFalse*/*/*`, `/*BsTo2DpTo*/*/MINIAODSIM`, `/*BsTo2DpTo*/*MiniAOD*/*`
  and `/*BsTo2DpTo*/*MINIAOD*/*` give nothing. As a check that these queries work, `/*BsTo2DpTo*/*/*` in phys03 does
  list USER datasets. In global, only the 2018 non-UL `SIDM_XXTo2ATo2Mu2E…RunIIAutumn18MiniAOD` exists, which is a
  different model and reconstruction.
