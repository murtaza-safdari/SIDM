# SIDM DSA muon tables from MiniAOD (SIDMNano/MiniAODDSA)

NanoAOD from MiniAOD with the columns the SIDM cross-cleaning cut "all" reads (`sidm/definitions/cuts.py`): per DSA
muon the segments shared with the PF muons and the segment count, and the outer directions of DSA and PF muons. The
central EXO tables compute these from the TrackExtras and hits of the tracks, which MiniAOD does not keep; this package
computes them from what MiniAOD keeps (track parameters and covariance, hit patterns, the PAT muons' chamber and
segment matches).

## Build

CMSSW_16_0_10, `el8_amd64_gcc13`, inside the el8 container:

```
/cvmfs/cms.cern.ch/common/cmssw-el8 -B /uscms_data/d3 -- bash setup.sh [WORK_AREA]
```

`setup.sh` creates `WORK_AREA/CMSSW_16_0_10` (default `/uscms_data/d3/murtazas/miniaod_proto`), links
`SIDMNano/MiniAODDSA` from this directory into `src/` and runs `scram b`.

## Package

- `plugins/MiniAODDSAMuonTableProducer.cc`: the DSA muon table (one row per `displacedStandAloneMuons` track).
- `plugins/MiniAODMuonExtendedTableProducer.cc`: the PF muon extension (copy of the central `MuonExtendedTableProducer`
  with the outer direction rebuilt).
- `interface/GeometricMatchTools.h`: segment counts from the hit pattern, propagation to chambers, the window, the outer
  direction. `interface/MuonSegmentTools.h`, `interface/DiagnosticsV2Tools.h`: development and diagnostic columns.
- `python/miniaod_dsa_cff.py`: `add_production_tables(process, windowScalePt, definitionTag, diagnostics=False)`, the
  production content; `add_lean_diag_tables`, `add_miniaod_dsa_tables`: development layouts used in the validation.

## The definition and its parameters

For every DSA track and each of the first five PF muons of the event (as in the central producer):
- `nDTSegments` = DT stations with valid hits; `nCSCSegments` = sum over CSC stations of ceil(valid CSC hits / 6);
  `nSegments` = their sum (hit pattern of the DSA track).
- A segment match of the PF muon is shared when the DSA track, propagated from its reference point (stepping helix,
  along momentum) to that chamber, lies within |dx| < 3 cm x s and |dy| < 5 cm x s of it, in a station where the DSA
  track has valid hits of that subdetector; s = max(1, `windowScalePt` / pT of the DSA muon). A DT segment without a
  phi (z) projection is not tested in x (y); a failed propagation is never shared. `muonMatchN` is the number of
  chambers with a shared segment; slots are sorted by count, then by PF muon index, both downwards, and padded with -1.
- Outer directions: the momentum direction of the propagated track at the outermost station layer with valid hits
  (DSA track; for the PF muon the global track, else standalone, else tuneP; tracker layer if it has no muon hits).

| parameter (module) | values |
|---|---|
| `windowScalePt` (DSA table) | **0: definition G** (commit 2da1fcd0); **20: its successor** |
| `layout` (both) | `production` (set by `add_production_tables`), `full` (development) |
| `definitionTag` (both) | written into the doc strings; the job maker sets `SIDMNano/MiniAODDSA@<commit>` |
| `writeAux`, `writeDiagnosticsV2` | off in production; `diagnostics=True` turns both on |

The window half-widths (3, 5 cm), the CSC count (`ceil6`) and the hit-station requirement are parameters of the module
too; they are part of the definition and are not meant to be changed.

## Running: the job maker

`make_nano_job.py` writes one expanded configuration per job; era and global tag come from its table of sample kinds,
and the window scale must be given:

| kind | era list | global tag | run on |
|---|---|---|---|
| data2022 | `Run3,run3_nanoAOD_pre142X` | `auto:run3_data` (`150X_dataRun3_v8` in CMSSW_16_0_10) | development: Muon_2022D (22,065 events); test: T22F (Run2022F, 45,201) |
| data2023 | `Run3_2023,run3_nanoAOD_pre142X` | `auto:run3_data` | development: Muon0_2023C (23,556); test: T23D (Run2023D, 29,836) |
| data2024 | `Run3_2024` | `150X_dataRun3_v2` | development: Muon0_2024D (run 380624, lumis 616-617); test: T24I (run 386604, lumi 223) |
| mc2022_sidmchain / mc2022EE_sidmchain | `Run3` | `130X_mcRun3_2022_realistic_v5` / `..._postEE_v6` | the SIDM chain's 2022 / 2022EE test MINIAODSIM (200 events each, analysis side) |
| mc2023_sidmchain / mc2023BPix_sidmchain | `Run3_2023` | `130X_mcRun3_2023_realistic_v15` / `..._postBPix_v6` | the SIDM chain's 2023 / 2023BPix test MINIAODSIM (200 events each, analysis side) |
| mc2022_central | `Run3,run3_nanoAOD_pre142X` | `150X_mcRun3_2022_realistic_v1` | one DYto2Mu Run3Summer22MiniAODv4 file (743 events) |
| mc2022EE_central | `Run3,run3_nanoAOD_pre142X` | `150X_mcRun3_2022_realistic_postEE_v1` | never run |
| mc2023_central | `Run3_2023,run3_nanoAOD_pre142X` | `150X_mcRun3_2023_realistic_v1` | never run |
| mc2023BPix_central | `Run3_2023,run3_nanoAOD_pre142X` | `150X_mcRun3_2023_realistic_postBPix_v1` | never run |
| mc2024 | `Run3_2024` | `150X_mcRun3_2024_realistic_v2` | development: S1 (300), TTALPto2Mu ctau 100 mm (3,973) and 1000 mm (4,178), the SIDM chain's 2024 samples; test: TTALPto2Mu ctau 1000 mm other lumis (T1000), five SIDM chain samples (TP1, TP2, TA1, TA2, TB1) |

Use the `*_sidmchain` kinds only for MINIAODSIM written by the SIDM signal chain (CMSSW_16_0_10 PAT, process `NANO`:
give `--process-name SIDMNANO`), and the `*_central` kinds for central 2022-23 MiniAODv4. The `*_central` era lists and
tags are those of the central NanoAODv15 of each campaign (cmsDriver lines of the request configurations).

Compared with an AOD-route reference (the central algorithm on the hits, for the same events): mc2024 on S1 and the
two TTALPto2Mu development samples, data2024 on Muon0_2024D (AOD and MiniAOD jobs of this package); data2022 on
Muon_2022D and data2023 on Muon0_2023C (by the analysis side, against private LLPNanoAOD of the same AOD); the four
`*_sidmchain` kinds on the chain's 2022-2023BPix test samples (by the analysis side, against the chain's EXONanoAOD of
the same job). The test samples (T22F, T23D, T24I, T1000, TP1, TP2, TA1, TA2, TB1) were compared with the offline
evaluator of the definition; whether each also has an AOD-route reference is not recorded here. Never compared with an
AOD-route reference: `mc2022_central` (its only run was checked against the central NanoAODv15 of the same events,
which has no hit-based DSA columns), and the other three `*_central` kinds, which have not been run.

Inside the CMSSW environment:

```
python3 make_nano_job.py --kind mc2024 --window-scale 20 --out-dir jobs --inputs /store/mc/.../MINIAODSIM/.../file.root
python3 make_nano_job.py --kind mc2023_sidmchain --window-scale 20 --process-name SIDMNANO --out-dir jobs --inputs SIDM_..._MINIAODSIM.root
python3 make_nano_job.py --kind data2024 --window-scale 20 --out-dir jobs --inputs /store/data/.../MINIAOD/.../a.root /store/data/.../b.root
python3 make_nano_job.py --kind data2022 --window-scale 0 --out-dir jobs --lumi-mask 357900:1-357900:50 --inputs ...
cmsRun -j jobs/<name>_fjr.xml jobs/<name>_cfg.py
```

Options: `--layout production|production-diag|development`, `--max-events`, `--threads`, `--name`, `--process-name`,
`--conditions-override` (another tag, for comparisons only), `--condor`
(a local input is transferred by condor; the line appended to `jobs/jobs.txt` feeds `job.sub`). The output is
`<name>.root`, `<name>` being the first input's base name (`+N` for N more files), the layout and the scale.
`run_job.sh` (condor worker) runs `cmsRun -j` and fails the job unless the events read equal the events written.

## Output (production layout)

Standard NANO of the release and era, plus:
- `DSAMuon_*`: the kinematics of the central simple table (pt, eta, phi, charge, dxy, dz, chi2, ...), hit-pattern and
  impact-parameter columns (`trkNum*Hits`, `trkNumPlanes`, `dzPV*`, `dxyPV*`, `ip3DPV*`, `displacedID`), and the
  definition under the standard names: `nSegments`, `nDTSegments`, `nCSCSegments`, `muonMatch1..5`,
  `muonMatch1..5idx`, `outerEta`, `outerPhi`. The central algorithm's hit-based columns are not written.
- `Muon_*`: the central PF muon extension (simple and C++ tables of the EXO customisation) with `outerEta/outerPhi`
  replaced by the rebuilt direction; one `Muon_jetIdx` (the standard one).
- MC: the generator vertex and momentum precision of the EXO customisation (`GenPart_vx`, `px`, ...); `genWeight`,
  LHE and parton-shower weights and the `Runs` tree as in standard NANO.

Every definition column says in its doc string what it is, including the window, the scale and the definition tag, and
the configuration is stored in the file (`ParameterSets` tree; `../validation/read_definition.py FILE.root` prints the parameters of the DSA table).

## Counters

| column | meaning |
|---|---|
| `DSAMuon_outerStatus` | 0: outer direction found; 1: propagation failed (`outerEta/Phi` = -999, the outer dR is then infinite and the muon is kept) |
| `DSAMuon_nPropFailNear` | chambers of PF muons within dR < 0.5 of the DSA muon (directions at the reference point), in stations with DSA hits, whose propagation failed (those are never shared) |
| `Muon_outerStatus` | 0: outer direction found; 1: none (`outerEta/Phi` = -5) |
| `Muon_nDupChamber` | chambers that appear in more than one chamber match of the PF muon (each counts once) |

## What the lean sequence leaves out of the central EXO customisation

The SIDM processor reads none of these (no reference in `sidm/tools`, `sidm/definitions`):
- MDS cluster tables (`cscMDSshowerTable`, `dtMDSshowerTable`): need DT/CSC rechits, which MiniAOD does not keep;
- `DSAmuonVertexTable` (`DSAMuonVertex`, `PatMuonVertex`, ...): needs `generalTracks`, not in MiniAOD;
- electron vertex table, displaced-jet tables (`DispJet*`, inclusive vertexing), displaced-tau CHS tables: not used.
