# 2018: same-event identity check of central UL18 MiniAOD and the LLPNanoAOD data ntuples

Event matching and identity checks of the DSA and PF muon inputs of the cross-cleaning between the 2018 LLPNanoAOD
data ntuples (made from AOD) and the central UL18 MiniAOD of the same events. 2018 analysis stays on the existing
LLPNanoAOD ntuples; no cross-cleaning definition is run here.

## Inputs

- Ntuples: `DoubleMuon_2018C` of `llpNanoAOD_v2` in `sidm/configs/ntuples/data.yaml`,
  `root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/Data/2018data/NanoAOD/DoubleMuon/LLPnanoAODv1_Run2018C-15Feb2022_UL2018-v1/251125_125646/0000/`
  (636 files, `output_1..637` without `output_600`; 34,509,869 events in 27,684 luminosity blocks).
- Their AOD is `/DoubleMuon/Run2018C-15Feb2022_UL2018-v1/AOD` (CMSSW_10_6_30). DAS lists two MiniAOD children
  of it (`dasgoclient -query="child dataset=/DoubleMuon/Run2018C-15Feb2022_UL2018-v1/AOD"`):
  - `/DoubleMuon/Run2018C-UL2018_MiniAODv2_GT36-v1/MINIAOD`, on T1_US_FNAL_Disk and T2_CH_CERN (and T0_CH_CERN_Tape);
  - `/DoubleMuon/Run2018C-UL2018_MiniAODv2_BParking-v1/MINIAOD`, on T2_BE_UCL (and T0_CH_CERN_Tape).
  A third MiniAOD of the same reconstruction, `/DoubleMuon/Run2018C-15Feb2022_UL2018-v1/MINIAOD`, is not listed
  as a child (DAS gives `/DoubleMuon/Run2018C-v1/RAW` as its parent) and is on T0_CH_CERN_Tape only.
  `/DoubleMuon/Run2018C-UL2018_MiniAODv2-v1/MINIAOD` comes from a different reconstruction,
  `/DoubleMuon/Run2018C-12Nov2019_UL2018-v2/AOD`.
- The RECO pass of a MiniAOD file is identified by its parent in DAS
  (`dasgoclient -query="parent dataset=/DoubleMuon/Run2018C-UL2018_MiniAODv2_GT36-v1/MINIAOD"` gives
  `/DoubleMuon/Run2018C-15Feb2022_UL2018-v1/AOD`) and by its process history
  (`edmProvDump <file>`: process RECO in CMSSW_10_6_30 with global tag `106X_dataRun2_v36`, the release of that AOD
  in DAS).
- The study reads the GT36 MiniAOD over `root://cmsxrootd-site.fnal.gov/`. The comparison is a reference for
  MiniAOD of the 15Feb2022 RECO pass (the GT36 dataset) only.
- Column definitions were read from the LLPNanoAOD producers (`DSAMuonTableProducer`, `MuonExtendedTableProducer`,
  github.com/kerstinlovisa/LLPNanoAOD) at commit `277cd694c9`, their last change in that repository. The ntuples
  name no producer version (their `tag` object reads `untagged`).

## Steps

Ntuple scripts run in the SIDM notebook venv (`source /uscms_data/d3/<user>/SIDM/sidm_venv/bin/activate`); the
MiniAOD dump runs with FWLite after `cmsenv` in a CMSSW_16_0_10 area.

```bash
NT=root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/Data/2018data/NanoAOD/DoubleMuon/LLPnanoAODv1_Run2018C-15Feb2022_UL2018-v1/251125_125646/0000
DS=/DoubleMuon/Run2018C-UL2018_MiniAODv2_GT36-v1/MINIAOD
# 1. run/lumi/event-count inventory of the ntuples
xrdfs root://cmseos.fnal.gov ls ${NT#root://cmseos.fnal.gov/} | sed 's#.*/##' > ntuple_files.txt
python3 ntuple_lumis.py $NT ntuple_files.txt ntuple_lumis_2018C.json 4
# 2. per-file lumis of the MiniAOD (DAS)
dasgoclient -query="file dataset=$DS" > mini_files.txt
mkdir -p mini_filelumis; while read f; do dasgoclient -query="lumi file=$f" -json > mini_filelumis/$(basename $f .root).json; done < mini_files.txt
# 3. map and pick (default: the three ntuple files covered by the fewest MiniAOD files)
python3 pick_sample.py ntuple_lumis_2018C.json mini_filelumis pick
# 4. dump the MiniAOD events of those lumis (FWLite, one process per file)
python3 mini_dump.py mini/<stem>.npz pick/lumis_selected.json root://cmsxrootd-site.fnal.gov/<MINI file>
# 5. compare (config: {ntuples: [URL, ...], mini: [npz, ...]}, see results/compare_config.yaml);
#    ends with RESULT: identical (exit 0) or RESULT: NOT identical (exit 1)
python3 compare_2018.py --config compare_config.yaml --json compare_2018.json
# 6. negative control: one npz with the DSA rows shifted by one event (results/compare_config_control.yaml)
python3 make_control.py mini/<stem>.npz control/<stem>_dsa_shifted.npz
python3 compare_2018.py --config compare_config_control.yaml
# 7. release check: cmsRun in CMSSW_16_0_10, era Run2_2018, GT auto:run2_data (resolves to 150X_dataRun2_v1)
cmsRun release_check_cfg.py inputFiles=root://cmsxrootd-site.fnal.gov/<MINI file> maxEvents=3
```

## Result

All numbers are read from `results/compare_2018.txt` (`results/compare_2018.json`), the output of step 5 on
`results/compare_config.yaml`.

- Sample: ntuple files `output_300.root`, `output_420.root`, `output_556.root` (runs 319639, 319687, 319912,
  319941, 320039; 87 luminosity blocks) and the GT36 MiniAOD files `81B440EF-75AF-CA42-B423-3D7C892E0304.root`,
  `AD383BBF-7094-A041-9224-2C879B22C5A0.root`, `D3643C71-4596-3748-9625-461DC989F61A.root` of
  `/store/data/Run2018C/DoubleMuon/MINIAOD/UL2018_MiniAODv2_GT36-v1/2530000/`.
- Events: 114,133 in the ntuples, 114,133 in the MiniAOD luminosity blocks, 114,133 common.
- DSA tracks: 345,722 rows on each side; equal multiplicity in every event; every row matches the MiniAOD
  `displacedStandAloneMuons` track in the same position (same charge; relative pT, eta, phi within 1e-4), so the
  ntuple applies no selection to the collection. Columns compared, 18: charge, pt, eta, phi (the match variables;
  also equal in float32), ptErr, normChi2, chi2, ndof, dxy, dz, vx, vy, vz, trkNumPlanes, trkNumHits, trkNumDTHits,
  trkNumCSCHits, and displacedID (recomputed from the MiniAOD track): identical in float32 in all rows.
- PF muons: 256,283 `Muon` rows; 556,271 `slimmedMuons`, of which 256,283 pass the NanoAOD Muon selection
  (`pt > 15 || (pt > 3 && (loose|soft|softMva|highPt|trkHighPt))`, the `nMuon` branch title); equal multiplicity
  in every event; 256,281 rows match exactly one selected slimmedMuon (2 match two), all in the same position.
  Columns compared: charge, pt (identical), eta and phi (the ntuple stores them with 12 mantissa bits: identical
  in 141 and 120 rows, all within 4.6e-4), looseId, isGlobal, isTracker, isStandalone, isPFcand, trkNumDTHits,
  trkNumCSCHits, trkNumPlanes, trkNumHits (identical in all rows), outerEta and outerPhi (see below).
- Good PF muons (`muons` cuts of `ljsource_cuts`): 178,944 from the ntuple and 178,940 from MiniAOD without the
  eta-phi veto (175,138 and 175,134 with it); the 4 differ through the eta rounding, of 11 matched muons whose
  rounding crosses |eta| = 2.4.
- What MiniAOD does not keep: the TrackExtra of the DSA tracks (0 of 345,722), so `outerEta/Phi`, `nSegments`,
  `nDTSegments`, `nCSCSegments` and the `muonMatch` columns of the DSA muons cannot be recomputed from it; the
  TrackExtra of the PF muon tracks for most muons (`Muon_outerEta == -5` in 96.4% of matched rows from MiniAOD
  against 11.9% in the ntuple; where MiniAOD has it, the values agree). For good PF muons 98.9% carry at least one
  DT or CSC chamber match with a segment match, whose x, y, xErr, yErr, dXdZ, dYdZ are all finite.
- The cut "all" from the stored columns, on DSA muons passing pT > 10 GeV, |eta| < 2.4 and the displaced ID, split by
  the DSA eta-phi veto region; "near" = with a good PF muon of the same PF cuts within dR < 0.4 at the vertex:

  | PF cuts | DSA muons | selected | kept | near | kept and near |
  |---|---|---:|---:|---:|---:|
  | with eta-phi veto (analysis configuration) | outside the veto region | 95,568 | 3,882 | 92,672 | 1,200 |
  | with eta-phi veto | inside the veto region | 2,419 | 2,169 | 324 | 79 |
  | without eta-phi veto | outside the veto region | 95,568 | 3,634 | 92,896 | 1,182 |
  | without eta-phi veto | inside the veto region | 2,419 | 144 | 2,320 | 49 |

  In the analysis the DSA eta-phi veto follows "all", so DSA muons inside the region are removed whatever "all"
  decides. 559 events have more than 5 `Muon` rows; the producer tries only rows 0 to 4, and 29 selected DSA muons
  kept in the analysis configuration have all their good PF muons within dR < 0.4 at row 5 or later.
- Negative control: `results/compare_2018_control.txt` (step 6 on `81B440EF...`) ends with `RESULT: NOT identical`.

## Notes

- `nSegments` and `muonMatchN` read the DSA track's rechits, so they need its TrackExtra. The muon index of a
  segment match refers to the NanoAOD Muon collection.
- In PyROOT, `reco::Muon` selector names evaluate to bit positions (`CutBasedIdLoose` is 0), so
  `pat::Muon::passed(name)` always returns true; `mini_dump.py` tests `selectors()` bits instead.
- `EventContentAnalyzer` with `verbose` crashes in 16_0_10 while printing the CSC segment RangeMap of
  `slimmedMuons`; `release_check_cfg.py` reads the products without printing them. The release check also runs with
  the RECO global tag `106X_dataRun2_v36` (`globalTag=106X_dataRun2_v36`).
