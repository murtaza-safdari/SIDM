# Private 2024 signal: positive control (C0) and same-event comparison (C1)

On this branch only the Markdown files of this measurement are kept. The scripts and output files named below
are on the author's development branch of the study ([`../README.md`](../README.md)).

Question: which displaced standalone muon (DSA) tracks of the AOD survive into standard 2024 MiniAOD, compared
track by track, in the same events, with the AOD `displacedStandAloneMuons` and the EXONanoAOD `DSAMuon` rows.

## Inputs (what exists, checked 2026-11-24)

- `outputs_v2/2024/` (the second private production): 180 samples, 4896 files, all flat EXONanoAOD
  (2448 2Mu2E, 2448 4Mu). **No AODSIM and no MiniAOD were kept.** No 2Mu2E AODSIM exists anywhere under
  `/store/group/lpcmetx/SIDM/run3_samplegen/`.
- `outputs/2024_aodsim/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8/..._2024_t000.root`: the only 2024 AODSIM,
  a test file of the production setup: 300 events, 4Mu, m(bound state) = 200 GeV, m(dark photon) = 1.2 GeV,
  cτ = 4.8 mm; SIM, HLT and RECO in CMSSW_14_0_21 with 140X_mcRun3_2024_realistic_v26. Generator Lxy of the
  dark-photon muons: median 18.7 cm, 67% above 10 cm, maximum 225 cm (1200 muons). It was used
  because it is the only one; no 2Mu2E sample could be measured.
- `outputs_v2/test/2024/SIDM_BsTo2DpTo4Mu_MBs-200_MDp-1p2_ctau-4p8/` (`results/eos_outputs_v2_test_files.txt`):
  the EXONanoAOD and MiniAOD of a test job of the second production (v2), written by the same cmsRun (PAT,NANO:@EXO in CMSSW_16_0_10),
  200 other events of the same point. Used to compare EXONanoAOD rows of the v2 production with MiniAOD.

## MiniAOD recipe

From the McM public `get_setup` of `EXO-RunIII2024Summer24MiniAODv6-06591`
(`configs/mcm_get_setup_EXO-RunIII2024Summer24MiniAODv6-06591.sh`), the request that produced
`/TTALPto2Mu_..._MALP-0p35_.../RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM`;
release and global tag cross-checked with `edmProvDump` of a file of that dataset (PAT in CMSSW_15_0_20,
150X_mcRun3_2024_realistic_v2; its RECO in CMSSW_14_0_24_patch1). Run in CMSSW_15_0_20, el8_amd64_gcc12:

    cmsDriver.py --era Run3_2024 --customise Configuration/DataProcessing/Utils.addMonitoring --step PAT \
      --geometry DB:Extended --conditions 150X_mcRun3_2024_realistic_v2 --datatier MINIAODSIM \
      --eventcontent MINIAODSIM1 --filein file:<AODSIM> -n -1 --no_exec --mc

The product list of the output (`content/miniv6_content.txt`) is identical, by type, label, instance and
process, to that of the central file (`content/central_miniv6_content.txt`, 133 products).
The EXONanoAOD of the same events is made with the v2 production nano step (`chain_job_v2.sh` step 4:
CMSSW_16_0_10, `--step PAT,NANO:@EXO --era Run3_2024 --conditions 150X_mcRun3_2024_realistic_v2`), writing
flat NANOAODSIM directly instead of NANOEDM plus merge, and also its MiniAOD (`mini16`; product list =
central + `l1bits`). Both configurations are in `configs/`.

## Criteria

- Track identity: same event, same charge, |ΔpT|/pT < 1e-4, |Δη| < 1e-4, |Δφ| < 1e-4. The nano stores
  pt/eta/phi as full float32 (`custom_exo_cff.py`, `DSAmuonsSimpleTable`), so the criterion is not limited
  by the nano precision. Loose: ΔR < 0.05 to a non-identical candidate, counted separately.
- For `slimmedDisplacedMuons` (pat::Muon) the standalone track is read with `standAloneMuon()`
  (then `outerTrack()`); it was non-null and available for every muon that has one.
- Signal muons: final-state muons whose ancestry reaches the dark photon (pdgId 32). Lxy = transverse distance
  from the dark-photon production vertex to its decay vertex. Matched one-to-one (greedy in ΔR) to AOD DSA
  tracks with ΔR(track η, φ at its reference point; generator η, φ at production) < 0.2.
- Segment sharing from the EXONanoAOD row of the same track: `muonMatch1 == 0`, `> 0`, and
  `muonMatch1 / max(nDTSegments + ceil(trkNumCSCHits/6), 1) > 2/3`.
- Intervals: Clopper-Pearson 68.3%.
- Cause of a loss: the decision of `DisplacedMuonFilterProducer` (CMSSW_15_0_20,
  `PhysicsTools/PatAlgos/plugins/DisplacedMuonFilterProducer.cc`, parameters in
  `recoLayer0/filteredDisplacedMuons_cfi.py`: minPtSTA = minPtTK = 3.5 GeV, minMatches = 2) is recomputed
  from the AOD `displacedMuons` entry that owns the DSA track and from the valid DT+CSC rechits of the track.

## Results (300 events, 1279 AOD DSA tracks; `results/C1_4Mu_MBs200_MDp1p2_ctau4p8_tables.md`)

| comparison | retrieved |
|---|---|
| positive control: AOD DSA -> EXONanoAOD DSAMuon | 1279/1279 = 1.0000 (-0.0014); 0 nano rows without an AOD track; `DSAMuon_idx` = AOD index for all |
| AOD DSA -> MiniAOD `recoTracks_displacedStandAloneMuons__RECO` (both recipes) | 1279/1279 = 1.0000 (-0.0014) |
| AOD DSA -> MiniAOD `slimmedDisplacedMuons` standalone track (both recipes) | 1018/1279 = 0.796 (-0.012 +0.011) |
| same, v2 test pair, nano rows -> MiniAOD (200 events, 855 rows) | 668/855 = 0.781 (-0.015 +0.014); recoTracks 855/855 |
| signal DSA (gen-matched) -> `slimmedDisplacedMuons` | 865/872 = 0.992 (-0.004 +0.003); pT > 10 GeV: 759/759 |

All 261 losses are the PAT-level filter: standalone-only with pT < 3.5 GeV (103), standalone-only with fewer
than 2 valid DT/CSC rechits (88), standalone plus inner track with both pT < 3.5 GeV (70). The recomputed
decision agrees with the observation for 1279 of 1279 tracks. No track is lost at RECO (all 1279 are the
standalone track of an AOD `displacedMuons` entry) and none by an overlap with a prompt muon.
The MiniAOD DSA tracks have no reachable TrackExtra (0/1279; 0 of 719 in 200 events of the central file);
their hit-pattern counts (trkNumHits, trkNumDTHits, trkNumCSCHits, trkNumPlanes) and dxy, dz, ptErr,
normChi2 equal the nano values for 1279/1279 (`results/dsa_track_content_miniv6.log`).

## Rerun

`rerun.sh` (on a cmslpc el9 node, with a grid proxy) fetches the inputs, makes both MiniAODs and the
EXONanoAOD (`make_mini_nano.sh` in `cmssw-el8`), then runs `compare_dsa.py`, `compare_nano_mini.py`,
`dsa_track_content.py` and `central_dsa_count.py` in CMSSW_16_0_10. The main table alone:

    python3 compare_dsa.py --aod <AODSIM> --nano <exo16_inNANOAODSIM.root> \
      --mini miniv6=<miniv6.root> --mini mini16=<exo16.root> --out results/C1_4Mu_MBs200_MDp1p2_ctau4p8
