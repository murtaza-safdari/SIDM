# 2018: same-event identity check of central UL18 MiniAOD and the LLPNanoAOD data ntuples

Event matching and identity checks of the DSA and PF muon inputs of the cross-cleaning between the 2018 LLPNanoAOD
data ntuples (made from AOD) and the central UL18 MiniAOD of the same events. 2018 analysis stays on the existing
LLPNanoAOD ntuples. [`rebuild_check/`](rebuild_check/README.md) runs the rebuild of the MiniAOD route on these events
and compares its cross-cleaning decision with the one from the hit-based LLPNanoAOD columns: the same for 99.779% of
the 95,568 selected DSA muons outside the veto region with definition G and 99.842% with G2. On one 2018 signal
point (4Mu, 500 GeV, 1.2 GeV, 19 mm), with MiniAOD made from its AOD, the same for 99.744% of 6,252 (G) and 99.728%
(G2); there the control with halved windows changes the decision of only 10 muons and fails its condition
([`rebuild_check/signal/`](rebuild_check/signal/README.md)).

## Inputs

- Ntuples: `DoubleMuon_2018C` of `llpNanoAOD_v2` in `sidm/configs/ntuples/data.yaml`,
  `root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/Data/2018data/NanoAOD/DoubleMuon/LLPnanoAODv1_Run2018C-15Feb2022_UL2018-v1/251125_125646/0000/`
  (636 files, `output_1..637` without `output_600`; 34,509,869 events in 27,684 luminosity blocks, from the
  inventory of step 1, which is not kept here).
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
- The study reads the GT36 MiniAOD over `root://cmsxrootd-site.fnal.gov/`. The comparison holds for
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
# 4. dump the MiniAOD events of those lumis (FWLite, one process per MiniAOD file of pick/selected.txt)
mkdir -p mini control
python3 mini_dump.py mini/<stem>.npz pick/lumis_selected.json root://cmsxrootd-site.fnal.gov/<MINI file>
# 5. compare, from the directory holding mini/ and control/ (the mini: entries of the configuration are relative
#    to --mini-dir, default the current directory); ends with RESULT: identical (exit 0) or NOT identical (exit 1)
set -o pipefail   # so that a pipeline returns the exit code of compare_2018.py, not that of tee
python3 compare_2018.py --config results/compare_config.yaml --json compare_2018.json | tee compare_2018.txt
# 6. negative controls: one copied npz changed in one way each; every run must end RESULT: NOT identical
S=81B440EF-75AF-CA42-B423-3D7C892E0304
for m in dsa_shifted dsa_pt dsa_pterr mu_flag drop_event; do
  python3 make_control.py $m mini/$S.npz control/${S}_$m.npz
done | tee controls.txt
python3 compare_2018.py --config results/compare_config_control.yaml | tee compare_2018_control.txt
for m in dsa_pt dsa_pterr mu_flag drop_event; do
  python3 compare_2018.py --config results/compare_config_control_$m.yaml | tee compare_2018_control_$m.txt
done
# 7. release check: cmsRun in CMSSW_16_0_10, era Run2_2018, GT auto:run2_data (resolves to 150X_dataRun2_v1)
cmsRun release_check_cfg.py inputFiles=root://cmsxrootd-site.fnal.gov/<MINI file> maxEvents=3
```

The configurations are in `results/` (`compare_config.yaml`, `compare_config_control*.yaml`). The exit code of
`compare_2018.py` is 0 only when all of these hold, each printed as one `PASS`/`FAIL` line:

1. event sets: no event only in the ntuples, none only in MiniAOD, no duplicated (run, luminosity block, event) key
   on either side;
2. every common event has the same number of DSA tracks on both sides;
3. every DSA row matches the MiniAOD row in the same position: same charge; |dpT|/pT(MiniAOD), |deta|, |dphi| <=
   0.0001;
4. each of the 18 DSA columns is identical in every matched row (integers equal, floats equal in float32;
   displacedID recomputed from the MiniAOD track);
5. every common event has as many `Muon` rows as `slimmedMuons` passing the NanoAOD Muon selection;
6. in those events, `Muon` row i against the i-th selected slimmedMuon: charge, pt (float32) and the other 9
   integer and flag columns identical;
7. in the same rows, eta and phi equal to float32(MiniAOD value) after the 12-bit mantissa reduction NanoAOD applies
   (`MiniFloatConverter::ReduceMantissaToNbitsRounding`, `DataFormats/Math/interface/libminifloat.h`, rewritten in
   numpy in `reduce_mantissa`);
8. at least 20000 common events.

## Result

Every number below is in a file of `results/`: the inputs in `inputs.txt`, the comparison in `compare_2018.txt`
(and `compare_2018.json`), the controls in `controls.txt` and `compare_2018_control*.txt`.

- Sample (`inputs.txt`): ntuple files `output_300.root`, `output_420.root`, `output_556.root` and the GT36 MiniAOD
  files `81B440EF-75AF-CA42-B423-3D7C892E0304.root`, `AD383BBF-7094-A041-9224-2C879B22C5A0.root`,
  `D3643C71-4596-3748-9625-461DC989F61A.root`. The common events are in runs 319639, 319687, 319912, 319941 and
  320039, in 87 distinct (run, luminosity block) pairs.
- Events: 114133 in the ntuples, 114133 in the MiniAOD luminosity blocks, 114133 common; none only on one side, no
  duplicated key.
- DSA tracks: 345722 rows on each side; equal multiplicity in every event; every row matches the MiniAOD
  `displacedStandAloneMuons` track in the same position (same charge; |dpT|/pT(MiniAOD), |deta|, |dphi| <= 0.0001),
  so the ntuple applies no selection to the collection. All 18 columns are identical in the 345722 matched rows:
  charge, pt, eta, phi (the match variables, equal in float32, more than the match tolerance requires), ptErr,
  normChi2, chi2, ndof, dxy, dz, vx, vy, vz, trkNumPlanes, trkNumHits, trkNumDTHits, trkNumCSCHits, and displacedID
  recomputed from the MiniAOD track.
- PF muons: 256283 `Muon` rows; 556271 `slimmedMuons`, of which 256283 pass the NanoAOD Muon selection
  (`pt > 15 || (pt > 3 && (loose|soft|softMva|highPt|trkHighPt))`, the `nMuon` branch title); equal multiplicity
  in every event. Row by row (`Muon` row i against the i-th selected slimmedMuon, 256283 rows): charge, pt, looseId,
  isGlobal, isTracker, isStandalone, isPFcand, trkNumDTHits, trkNumCSCHits, trkNumPlanes and trkNumHits identical in
  256283 of 256283 rows; eta and phi equal to the 12-bit reduction of the MiniAOD value in 256283 of 256283 rows.
  The largest differences, 0.0004539 in eta (at |eta| = 4.89994, where one 12-bit step is twice as large as below
  |eta| = 4) and 0.0002441 in phi, are at most half a step (the phi one is a tie, rounded up by the reduction).
  Matching in any position instead (same charge, pT within 1e-4 relative, eta and phi within
  max(1e-4, 2^-11 |value|)), 256281 rows match exactly one selected slimmedMuon and 2 match more than one
  (`several 2`).
- Good PF muons (`muons` cuts of `ljsource_cuts`): 178944 from the ntuple and 178940 from MiniAOD without the
  eta-phi veto (175138 and 175134 with it). The 4 differ through the eta rounding: of the compared rows, 11 cross
  |eta| = 2.4 through it; 4 of them change the good-PF-muon decision, the other 7 fail another PF cut.
- What MiniAOD does not keep: the TrackExtra of the DSA tracks (0/345722), so `outerEta/Phi`, `nSegments`,
  `nCSCSegments` and the `muonMatch` columns of the DSA muons cannot be recomputed exactly from it. The hit
  pattern, which MiniAOD keeps, gives part of it on this sample: `nDTSegments` equals `dtStationsWithValidHits`
  in 345722 of 345722 matched rows and `nCSCSegments` equals `cscStationsWithValidHits` in 318399 (92.097%);
  within the ntuple `nSegments` equals `nDTSegments + ceil(trkNumCSCHits/6)` in 343905 rows (99.474%; 97797 of
  the 97987 selected rows, 99.806%). Nor does MiniAOD keep the
  TrackExtra of most PF muon tracks (`outerEta == -5` in 96.438% of the compared rows from MiniAOD against 11.913%
  in the ntuple; in the 9128 rows where MiniAOD has it, outerEta and outerPhi are identical in 9128). outerEta and
  outerPhi are therefore not part of the conditions. Of the 178940 slimmedMuons passing the PF cuts, 177014
  (98.924%) carry at least one DT or CSC chamber match with a segment match. The fields were tested on the first
  segment match of each of those muons only: x, y, xErr, yErr, dXdZ, dYdZ are all finite in 177014 of them; in
  10221 that segment has no z measurement (hasZed false), and there y, yErr and dYdZ are 0 (in 10221 of
  10221).
- The cut "all" from the stored columns, on DSA muons passing pT > 10 GeV, |eta| < 2.4 and the displaced ID, split by
  the DSA eta-phi veto region; "near" = with a good PF muon of the same PF cuts within dR < 0.4 at the vertex:

  | PF cuts | DSA muons | selected | kept | near | kept and near |
  |---|---|---:|---:|---:|---:|
  | with eta-phi veto (analysis configuration) | outside the veto region | 95568 | 3882 | 92672 | 1200 |
  | with eta-phi veto | inside the veto region | 2419 | 2169 | 324 | 79 |
  | without eta-phi veto | outside the veto region | 95568 | 3634 | 92896 | 1182 |
  | without eta-phi veto | inside the veto region | 2419 | 144 | 2320 | 49 |

  In the analysis the DSA eta-phi veto follows "all", so DSA muons inside the region are removed whatever "all"
  decides. 559 events have more than 5 `Muon` rows; the producer tries only rows 0 to 4 (its loop over the muons
  ends with `if (j > 4) break;`; not tested on these files), and 29 selected DSA muons
  kept in the analysis configuration have all their good PF muons within dR < 0.4 at row 5 or later.
- Controls (`controls.txt` for the change, `compare_2018_control*.txt` for the result), each one copy of
  `81B440EF-75AF-CA42-B423-3D7C892E0304.npz` with one change; every run ends `RESULT: NOT identical`, exit code 1:

  | control | change | condition lines reading FAIL |
  |---|---|---|
  | `dsa_shifted` (`compare_2018_control.txt`) | DSA rows of each event moved to the next event | equal DSA multiplicity (90154/114133); DSA rows matching in order (249806/345722) |
  | `dsa_pt` | pt of DSA row 0 times 1.01 | DSA rows matching in order (345721/345722) |
  | `dsa_pterr` | ptErr of DSA row 0 times 1.01 | DSA columns identical (17/18 columns; not identical: ptErr) |
  | `mu_flag` | isGlobal flipped on slimmedMuon row 0 | Muon rows: charge, pt and the other 9 columns identical (256282/256283) |
  | `drop_event` | event (319912, 51, 107224883) removed | event sets (1, 0, 0, 0: one event only in the ntuples) |

## Notes

- `nSegments` and `muonMatchN` read the DSA track's rechits, so they need its TrackExtra. The muon index of a
  segment match refers to the NanoAOD Muon collection.
- In PyROOT, `reco::Muon` selector names evaluate to bit positions (`CutBasedIdLoose` is 0), so
  `pat::Muon::passed(name)` always returns true; `mini_dump.py` tests `selectors()` bits instead.
- `EventContentAnalyzer` with `verbose` crashes in 16_0_10 while printing the CSC segment RangeMap of
  `slimmedMuons`; `release_check_cfg.py` reads the products without printing them. The release check also runs with
  the RECO global tag `106X_dataRun2_v36` (`globalTag=106X_dataRun2_v36`).
