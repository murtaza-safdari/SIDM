# Production configuration proposed by the cost measurement (2026-11-24)

Status: a proposal, not a decision. This note was written during the cost measurement, before the cross-cleaning
definition was fixed and tested. It is kept as written except for the lines marked "[later]" and for the
citations, which now name the result files of this directory. What changed afterwards:

- The maker's entry point is `add_production_tables(process, windowScalePt, definitionTag)`, and the
  configurations are written by `../../cmssw/make_nano_job.py`. `add_lean_tables`, which this note used, was
  replaced in maker commit ad962585.
- The production layout writes no development columns (maker commit 6c1ed9d5), so the stripping asked for in
  section 1 is done.
- The trigger filter and the weights path of section 3 were not options of the job maker; the cost jobs took them
  from `make_g5_cfgs.py` in this directory. Since 2026-12-13 they are: `make_nano_job.py --hlt-paths` inserts the
  same fragment (the weights path on simulation only).
- The processor change that section 4 asks for (generator-weight sum from the Runs tree) does not exist yet.
- Two corrections were found when the sizing was checked (`check/`): DYto2Mu passes the trigger filter more than
  three times as often as TTto2L2Nu, and the group area has too few free file entries for one output file per
  input file. Both are in section 4 of the study README.

The numbers are those of `results/sizing.md` and `results/summary_<job>.json` (CMSSW_16_0_10, one thread, one
interactive node, 2026-11-24).

## 1. Release and package

- CMSSW_16_0_10, SCRAM_ARCH el8_amd64_gcc13 (run inside `cmssw-el8` on the EL9 nodes and workers).
- `src/SIDMNano/MiniAODDSA` = the frozen maker package; `scram b`. The window parameters are whatever the freeze
  fixes; this proposal does not set them. [later] The definition tested and proposed is the scaled windows,
  `windowScalePt = 20` (study README, section 3).
- Before production: strip the development columns (`ref_`, `ex_`, `rb3_`, `rb_`, `dispMu*`, the empty
  `DSAMuonSeg` aux branches) from the lean output. They cost 114 B per event in data (4.8% of the 2,377 B/ev lean
  output) and part of the 3.5 ms/event of `miniAODDSAMuonTable` (not split by column set in this probe).
  [later] Done: the production layout has none of them. The 114 B are the five column groups; the empty
  `DSAMuonSeg` branches add 2 B (`results/content_d24_lean.json`).

## 2. cmsDriver (2024; one per data / simulation)

Data:

    cmsDriver.py sidmnano --step NANO --data --conditions 150X_dataRun3_v2 --era Run3_2024 \
      --datatier NANOAOD --eventcontent NANOAOD --scenario pp --nThreads 1 -n -1 --no_exec \
      --filein file:in.root --fileout file:out.root --python_filename sidmnano_data24_cfg.py

Simulation (2024):

    cmsDriver.py sidmnano --step NANO --mc --conditions 150X_mcRun3_2024_realistic_v2 --era Run3_2024 \
      --datatier NANOAODSIM --eventcontent NANOAODSIM --scenario pp --nThreads 1 -n -1 --no_exec \
      --filein file:in.root --fileout file:out.root --python_filename sidmnano_mc24_cfg.py

2022 and 2023 data (22Sep2023 MiniAOD, made in CMSSW_13_0_13): the same with `--era Run3,run3_nanoAOD_pre142X`
(2022) or `--era Run3_2023,run3_nanoAOD_pre142X` (2023), as relval_nano.py does for those inputs; the conditions
used in the probe were `auto:run3_data` (to be replaced by the GT the group uses for 2022-2023 NANO). 2023
simulation (Run3Summer23MiniAODv4) ran with `--mc --era Run3,run3_nanoAOD_pre142X --conditions
auto:phase1_2023_realistic` (relval_nano.py `NANO_mc13.0`; again to be replaced by the group's GT); Summer22,
Summer22EE and Summer23BPix were not tried. The era modifier re-runs PUPPI, jet clustering and the taggers: 2022/2023
cost four to five times 2024 per unfiltered event (data 0.12-0.14 s, TT 0.22 s) and peak RSS 2.35-2.72 GB.

Our own signal MINIAODSIM was written by a process named NANO: rename ours, `process.setName_('SIDMNANO')`
(or `--process SIDMNANO`).

## 3. Customisation calls (inserted before `# Add early deletion`)

    # [later] the entry point as it is now; make_nano_job.py writes this call, with the package commit as the tag
    from SIDMNano.MiniAODDSA.miniaod_dsa_cff import add_production_tables
    process = add_production_tables(process, windowScalePt=20.0, definitionTag='SIDMNano/MiniAODDSA@<commit>')

    # trigger filter: first module of the NANO path; tables run on demand, so rejected events cost only the filter
    from HLTrigger.HLTfilters.triggerResultsFilter_cfi import triggerResultsFilter as _trf
    process.sidmHLTFilter = _trf.clone(hltResults = cms.InputTag('TriggerResults', '', 'HLT'),
        l1tResults = cms.InputTag(''), throw = cms.bool(False),
        triggerConditions = cms.vstring('HLT_DoubleL2Mu23NoVtx_2Cha_v*', 'HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed_v*',
            'HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4_v*', 'HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4_v*'))
    process.nanoAOD_step.insert(0, process.sidmHLTFilter)
    for _o in process.outputModules_().values():
        _o.SelectEvents = cms.untracked.PSet(SelectEvents = cms.vstring('nanoAOD_step'))

    # simulation only: generator-weight sums over ALL input events (see section 4)
    process.sidmWeightsPath = cms.Path(process.genWeightsTable)
    process.schedule.insert(0, process.sidmWeightsPath)

## 4. Filter choice and weight-sum handling

- Data: filter (c), the OR of the four analysis paths, or (d), any `HLT_DoubleL2Mu*`, if the group wants the
  lower-threshold and L3-veto paths for control regions. The choice is the group's; the cost of both is in
  `results/sizing.md` (2024 data: 0.8 and 1.0 days at 500 slots; unfiltered 2.9 days).
- The filter is what brings 2024 data plus simulation under two weeks at 500 slots (4.6-4.8 days filtered, 16.1
  days unfiltered; `results/sizing.md`).
- Simulation: the same filter only together with the weights path. Without it the Runs-tree counters
  (`genEventCount`, `genEventSumw`, `genEventSumw2`, `LHEScaleSumw`, `LHEPdfSumw`, `PSSumw`) count only the selected
  events (`genEventCount` 859 in `results/summary_tt24_trigC.json`, 10,000 with the weights path in
  `summary_tt24_trigC_w.json`), and the processor's normalisation (sum of generator weights over all generated events)
  would be wrong. With the weights path they count every input event; Events still hold only the selected ones.
  The processor must then take the sum from the Runs tree, not from Events.
- Data lumi bookkeeping: the LuminosityBlocks tree lists every processed lumi section even when the filter
  rejects all its events (`results/summary_d24_trigN.json`: a filter that rejects everything, three lumi
  sections listed, no event written). Job failures are not
  covered by that: use CRAB's processed-lumi report, or record per job the lumis of its input file.

## 5. Job shape (LPC condor)

- One input MiniAOD file per job, one thread. `request_memory` 2,500 MB for 2024 inputs (peak RSS 1.6-2.2 GB) and
  3,000 MB for 2022/2023 inputs (2.35-2.72 GB), both above the 2 GB used in earlier campaigns; `request_disk`
  about 1 GB (output only; input read over xrootd).
- With the filter the jobs are read-bound (the reject-all floor is 53-71% of the filtered cost). Ramp the slot
  count up while watching the aggregate read rate: 2024 data plus simulation (997 TB) needs a sustained 0.82 GB/s
  to finish in two weeks.
- Input over `root://cmsxrootd-site.fnal.gov/` for files on T1_US_FNAL_Disk; everything else over the regional or
  global redirector. Filtered outputs are small (data: a few MB per input file): merge with `haddnano.py` per
  dataset block before analysis.
- Output to LPC EOS (`/store/group/lpcmetx/SIDM/...`), one directory per dataset, with the cmsDriver config, the
  package commit and the input file list kept next to it.
