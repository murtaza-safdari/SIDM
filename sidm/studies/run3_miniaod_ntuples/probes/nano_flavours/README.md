# The EXO nano step run on central 2024 MiniAOD, and its cost

On this branch only the Markdown files of this measurement are kept. The scripts and output files named below
are on the author's development branch of the study ([`../README.md`](../README.md)).

Question: what happens when the unmodified EXONanoAOD step (`--step NANO:@EXO`, CMSSW_16_0_10) is run on
central 2024 MiniAOD instead of AOD, which EXO tables survive once the failing modules are removed, how the
output compares with the EXONanoAOD 2024 files of our second signal production (v2), and what it costs in CPU and bytes per event compared with
the standard nano step on the same events.

## Inputs

| role | file | events used |
|---|---|---|
| data | `/store/data/Run2024F/Muon0/MINIAOD/MINIv6NANOv15-v1/2530002/202d742f-0058-4cd8-b2a6-ddf446cba90a.root` (run 382580) | first 300 (100 for the main runs) |
| MC | `/store/mc/RunIII2024Summer24MiniAODv6/DYto2Mu-2Jets_Bin-0J-MLL-50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/MINIAODSIM/150X_mcRun3_2024_realistic_v2-v3/2520001/de9e09f4-6655-4dfc-b011-00f69bc4853f.root` | first 300 (100 for the main runs) |
| v2 reference | `/store/group/lpcmetx/SIDM/run3_samplegen/outputs_v2/2024/SIDM_BsTo2DpTo4Mu_MBs-100_MDp-0p25_ctau-2p0/SIDM_BsTo2DpTo4Mu_MBs-100_MDp-0p25_ctau-2p0_2024_j000.root` (listed in `sidm/configs/ntuples/signal_run3_v2_2024.yaml`) | 500 |

The first 300 events of each central file were copied to a local file (all products kept) so that timing
is not affected by remote reads. Provenance of the inputs: `results/input_provenance.txt` (MiniAOD made in
CMSSW_15_0_2 with 150X_dataRun3_v2 / 150X_mcRun3_2024_realistic_v2).

## Configurations (`results/cmsdriver_lines.txt`)

Era Run3_2024; conditions = the global tag of the PAT process of each input (the MC one is also the
global tag of the v2 EXONano 2024 step); NANOAOD(SIM) event content; one thread.

    cmsDriver.py exo_data --step NANO:@EXO --data --conditions 150X_dataRun3_v2 --datatier NANOAOD --eventcontent NANOAOD --filein file:.../inputs/data_Muon0_2024F_300ev.root --scenario pp --era Run3_2024 -n 100 --nThreads 1 --no_exec --customise Validation/Performance/TimeMemorySummary.customiseWithTimeMemorySummary --fileout file:out/exo_data.root --python_filename cfg/exo_data_cfg.py
    cmsDriver.py exo_mc --step NANO:@EXO --mc --conditions 150X_mcRun3_2024_realistic_v2 --datatier NANOAODSIM --eventcontent NANOAODSIM --filein file:.../inputs/mc_DYto2Mu0J_2024_300ev.root (same other options) --fileout file:out/exo_mc.root
    std_data / std_mc: identical with --step NANO

The EXO customisation (`custom_displacedtau_cff.py`, called from `custom_exo_cff.add_exonanoTables`) replaces
`process.options` with 4 threads / 4 streams; the module-removal and timing runs set it back to one thread.

## Commands (on cmslpc, work directory `/uscms_data/d3/murtazas/miniaod_probe/E`)

`bash scripts/rerun_all.sh` chains every step below (about 25 minutes):

| step | command | output |
|---|---|---|
| inputs | `scripts/copy_inputs.sh` (uses `copy_events_cfg.py`) | `inputs/` |
| configurations | `scripts/make_cfgs.sh` | `cfg/` |
| unmodified EXO run | `scripts/run_cfg.sh exo_data`, `exo_mc` | `results/unmodified_exo_*_first_exception.txt` |
| remove failing modules one at a time | `scripts/run_iter.sh exo_data` (runs `strip_iterate.py`) | `results/strip_steps_exo_*.json`, `results/strip_exo_*_step*_exception.txt` |
| timing, 100 and 300 events | `scripts/timing_runs.sh 1 100`, `scripts/timing_runs.sh 2 300`, then `timing_table.py`, `marginal.py`, `module_timing.py` | `results/timing_r1.csv`, `results/timing_r2_300ev.csv`, `results/marginal.csv`, `results/breakdown_*_300ev_{modules,collections}.csv` |
| branch lists and comparisons | `scripts/run_compare.sh` (runs `dump_branches.py`, `compare_branches.py`, `content_summary.py`, `dsa_defaults.py`) | `branches/*.csv`, `results/cmp_*.{md,json}`, `results/content_*.csv`, `results/dsa_defaults.txt` |

## Results in brief

- Unmodified `NANO:@EXO` fails on the first event, data and MC alike: `cscMDSshowerTableProducer/'cscMDSshowerTable'`,
  ProductNotFound for `edm::RangeMap<CSCDetId,edm::OwnVector<CSCRecHit2D>>` with label `csc2DRecHits`.
- Three modules had to be removed, in this order, identical for data and MC; nothing else fails on 300 events:
  `cscMDSshowerTable` (csc2DRecHits), `dtMDSshowerTable` (dt1DRecHits), `DSAmuonVertexTable`
  (MuonVertexTableProducer; `generalTracks`). Lost with them: cscMDSCluster, cscMDSClusterRechits, dtMDSCluster,
  dtMDSClusterRechits, and all six dimuon-vertex tables (PatMuonVertex, PatDSAMuonVertex, DSAMuonVertex and
  their RefittedTracks).
- Surviving EXO tables: DSAMuon, the extended Muon columns, ElectronVertex(+RefittedTracks), DispJet*, JetCHS
  (displaced tau), GenPart vx/vy/vz/px/py/pz. The MC branch set is a strict subset of the v2 file's:
  2302 of 2589 names; the 287 missing are the 10 tables above (with their counters) and `Flag_trackingFailureFilter`.
- The DSAMuon table is filled because 2024 MiniAOD keeps `displacedStandAloneMuons` (reco::Track), but without
  their TrackExtras: in every DSAMuon row (923 data, 670 MC, 300 events each) nSegments = nDTSegments =
  nCSCSegments = 0, outerEta = outerPhi = -999, and muonMatch1..5 are 0 or -1 only. In the v2 file (AOD
  input, same code) 49.8 ± 1.1 % of rows have nSegments > 0 and 64.5 ± 1.1 % have muonMatch1 > 0.
- CPU (single thread, AMD EPYC, cmslpc338), marginal per event from the 100- and 300-event runs: standard nano
  0.031 s (data) and 0.051 s (MC); EXO nano without the three modules 0.96 s (data) and 0.52 s (MC). About 90 %
  of the EXO cost is the displaced-jet inclusive vertexing (displacedInclusiveVertexFinder, TrackVertexArbitrator,
  VertexMerger); the DSAMuon tables take about 0.1 ms per event.
- Output size, marginal per event: standard 1.6 kB (data) and 1.7 kB (MC); EXO 2.9 kB (data) and 2.6 kB (MC).
  The per-event values of 100-event files are 10-20 times larger because the fixed per-file cost dominates.
