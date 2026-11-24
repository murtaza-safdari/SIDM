# 2018: same-event sample of central UL18 MiniAOD and the LLPNanoAOD data ntuples

Inventory, event matching and identity checks for running a MiniAOD-based DSA / PF-muon cross-cleaning on 2018
data and comparing it with the columns the 2018 LLPNanoAOD ntuples (made from AOD) store. No new definition here.

## Inputs

- Ntuples: `DoubleMuon_2018C` of `llpNanoAOD_v2` in `sidm/configs/ntuples/data.yaml`,
  `root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/Data/2018data/NanoAOD/DoubleMuon/LLPnanoAODv1_Run2018C-15Feb2022_UL2018-v1/251125_125646/0000/`
  (636 files, `output_1..637` without `output_600`).
- Their AOD is `/DoubleMuon/Run2018C-15Feb2022_UL2018-v1/AOD`. Its MiniAOD children in DAS are
  `/DoubleMuon/Run2018C-UL2018_MiniAODv2_GT36-v1/MINIAOD` (CMSSW_10_6_30, RECO GT `106X_dataRun2_v36`; on
  T1_US_FNAL_Disk and T2_CH_CERN) and `..._MiniAODv2_BParking-v1` (T2_BE_UCL). The plain
  `/DoubleMuon/Run2018C-UL2018_MiniAODv2-v1/MINIAOD` comes from a different reconstruction,
  `/DoubleMuon/Run2018C-12Nov2019_UL2018-v2/AOD`. The study uses the GT36 MiniAOD, read with
  `root://cmsxrootd-site.fnal.gov/`.

## Steps

Ntuple scripts run in the SIDM notebook venv (`source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate`); the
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
# 5. compare (config: {ntuples: [URL, ...], mini: [npz, ...]}); exit 0 with >= 20000 common events
python3 compare_2018.py --config compare_config.yaml --json compare_2018.json
# 6. release check: cmsRun in CMSSW_16_0_10, Run2_2018 era, GT auto:run2_data
cmsRun release_check_cfg.py inputFiles=root://cmsxrootd-site.fnal.gov/<MINI file> maxEvents=3
```

## Notes

- Column definitions come from the LLPNanoAOD producers (`DSAMuonTableProducer`, `MuonExtendedTableProducer`,
  github.com/kerstinlovisa/LLPNanoAOD, main branch). The muon index of the segment matches refers to the NanoAOD
  Muon collection, and only its first five rows are tried. `nSegments` and `muonMatchN` read the DSA track's
  rechits, so they need its TrackExtra, which MiniAOD does not keep.
- In PyROOT, `reco::Muon` selector names evaluate to bit positions (`CutBasedIdLoose` is 0), so
  `pat::Muon::passed(name)` always returns true; `mini_dump.py` tests `selectors()` bits instead.
- `EventContentAnalyzer` with `verbose` crashes in 16_0_10 while printing the CSC segment RangeMap of
  `slimmedMuons`; `release_check_cfg.py` reads the products without printing them.
