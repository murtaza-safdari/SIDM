# 2018 signal: the rebuilt cross-cleaning columns against the hit-based LLPNanoAOD columns

This is the check of [`../README.md`](../README.md) on simulated signal, where collimated muon pairs make the
cross-cleaning cut matter most. The point is 4Mu, m(Bs) 500 GeV, m(Zd) 1.2 GeV, ctau 19 mm
(`CutDecayFalse_SIDM_BsTo2DpTo4Mu_MBs-500_MDp-1p2_ctau-19p0_v3`, `4Mu_500GeV_1p2GeV_19p0mm` of
`sidm/configs/ntuples/signal_4mu_v10.yaml`). It is the only 2018 signal point whose AOD was kept
(`/store/group/lpcmetx/SIDM/ULSignalSamples/RECOAOD/2018_v10/`, 126 files). No MiniAOD of it existed, so it was made
here from a subset of that AOD.

## Result in one paragraph

The comparison ends `RESULT: checks FAIL` (exit 1), and the only FAIL is the halved-window control. Everything else
passes. Events and rows line up (15,265 of 15,265 DSA rows with identical pt, eta and phi), and the offline rebuild
reproduces the stored G and G2 columns. On the 6,252 selected DSA muons outside the veto region (analysis
configuration), the cut decision agrees for 0.99744 ± 0.00064 (G) and 0.99728 ± 0.00066 (G2) of the muons. The
kept-and-near ratio is 0.996 (G) and 0.994 (G2). Moving the segments by one window half-width lowers the agreement to
0.83493 (34 σ). Halving the windows lowers `muonMatch1` for 337 of the 7,333 DSA muons that share segments with a PF
muon, but changes the decision of only 10 muons, in both directions: 8/8 kept→removed/removed→kept become 3/13. The
agreement stays exactly 0.99744, so this control does not pass its pre-registered condition on this sample. On data
it does pass ([`../README.md`](../README.md): 0.99779 → 0.99243, 16.8 σ). The control was left as registered.

## Steps

All the files of the steps are in this directory, and their outputs in `results/`.

1. **Event overlap** (`aod_keys.sh`, then `event_overlap.py`; output `results/event_overlap.txt`).
   - Every job of the private production numbered its events from 1: run 1, luminosity blocks 1 and 2, events 1 to
     250. So run:lumi:event repeats across jobs: 250 distinct keys for the 16,608 AOD events and for the 144,262
     LLPNanoAOD events of the point.
   - An event is therefore identified by its key plus the list of its DSA track pt (float32, rounded to 1e-4 GeV).
   - With that key, all 16,608 AOD events are found in the LLPNanoAOD. 16,579 match exactly one LLPNanoAOD event. The
     other 29 match several, and all 29 have no DSA track.
   - No LLPNanoAOD event is claimed by two AOD events. Every AOD file's events land in a single LLPNanoAOD file.
   - The AOD's processing history (`edmProvDump`) shows a standard UL18 chain: GEN CMSSW_10_6_27; SIM, DIGI and RECO
     CMSSW_10_6_17_patch1 with RECO global tag 106X_upgrade2018_realistic_v11_L1v1; HLT CMSSW_10_2_16_UL. Its RECO
     PSet id, `a5d501e738bc46974ac8d371aaff19e9`, is that of the `RunIISummer20UL18_RECO` step of private SIDM samples
     in DAS phys03.
   - The LLPNanoAOD files name no parent. Parentage rests on the content match: the DSA pt of every track of 16,579
     events is identical.
2. **Subset.** From the LLPNanoAOD of the point (12 of its 56 files read, parts 0, 5, ..., 55: 29,373 events): 1.62 selected DSA muons outside the veto
   region per event, about 214 per AOD file of 132 events. That makes 14 files for 3,000 muons.
   - Taken: the first 30 AOD files in name order among the 102 whose events all match exactly one LLPNanoAOD event
     (`results/aod_subset.txt`). They hold 3,937 events, and their LLPNanoAOD events are in parts 49 to 55
     (`results/nano_parts.txt`).
   - The excluded 24 files are those holding one of the 29 events without DSA tracks and with an ambiguous match.
3. **MiniAOD** (`make_pat_cfg.sh`, `run_pat.sh`, `pat_all.sh`; output `results/pat_runs.txt`).
   - The PAT step of the UL18 MiniAODv2 campaign, from McM (`get_setup` of `EGM-RunIISummer20UL18MiniAODv2-00004`):
     `cmsDriver.py --step PAT --mc --eventcontent MINIAODSIM --datatier MINIAODSIM --conditions
     106X_upgrade2018_realistic_v16_L1v1 --procModifiers run2_miniAOD_UL --geometry DB:Extended --era Run2_2018
     --runUnscheduled`, in CMSSW_10_6_20 (slc7_amd64_gcc700, in the el7 container). McM's job-monitoring
     customisation (`Utils.addMonitoring`) is left out.
   - The same release and global tag appear in the processing history of a central file of
     `/DYJetsToLL_M-50_TuneCP5_13TeV-amcatnloFXFX-pythia8/RunIISummer20UL18MiniAODv2-106X_upgrade2018_realistic_v16_L1v1-v2/MINIAODSIM`
     (PAT in CMSSW_10_6_20; its RECO with 106X_upgrade2018_realistic_v11_L1v1, as here).
   - Ran interactively, one file at a time: 30 of 30 files exit 0, 3,937 events read and written, 36.5 CPU minutes,
     at most 1.79 GB peak memory per file.
   - Four logs carry `JetPtMismatch` messages of the jet flavour clustering, which do not concern muons.
4. **Rebuild** (`run_signal.sh`). `../rebuild_2018_cfg.py` in CMSSW_16_0_10 with `globalTag=106X_upgrade2018_realistic_v16_L1v1`
   and no luminosity mask, at windowScalePt 0 and 20, over the 30 MiniAOD files. That gives 3,937 events each.
   - CMSSW_16_0_10 loads the global tag.
   - Each run prints one `TkDetLayers` error at the first event, from the tracker reconstruction geometry with the
     simulation alignment: "ForwardDiskSectorBuilderFromDet: Trying to build Petal Wedge from Dets at different z
     positions !! Delta_z = -1.03584". The data runs of `../README.md` print none. The tracker layers serve only the
     outer direction of tracks whose outermost valid hit is in the tracker.
5. **Comparison** (output `results/compare_signal.txt`, `.json`, `discordant_signal.txt`):
   `python -I ../compare_rebuild.py --sim --gen-lxy 0 10 100 --ref <parts 49-55> --g0 rebuild_ws0.root --g20 rebuild_ws20.root`.
   - `--sim` keys the events as in step 1 and drops events without DSA tracks on both sides (42 in the reference, 1 in
     each rebuild).
   - It allows the reference to hold more events: the seven LLPNanoAOD files hold 12,227 events of other AOD files.
   - It requires every rebuilt event to be found once in the reference: 3,936 of 3,936.
   - `--gen-lxy`: the transverse decay length of the dark photon (pdgId 32) whose daughter muon is nearest to the DSA
     muon within dR < 0.3 (directions at the vertex). Bins 0-10, 10-100 and above 100 cm, plus a bin for no such muon.

## Numbers (`results/compare_signal.txt`)

Line-up checks, all PASS:
- no duplicated key;
- 3,936 of 3,936 rebuilt events found once in the reference;
- same DSA and Muon multiplicity in every event;
- DSA pt, eta, phi identical in 15,265 of 15,265 rows, and Muon pt and charge in 9,817 of 9,817;
- offline rebuild equal to the stored G and G2 match columns (0 values differ);
- selection identical on both sides.

Cut decision agreement (binomial standard errors; K→R kept by the stored columns and removed by the rebuilt ones,
R→K the other way; KN kept and within dR < 0.4 of a good PF muon):

| population | n | G | K→R / R→K | KN ref / G (ratio) | G2 | K→R / R→K | KN G2 (ratio) |
|---|---:|---|---|---|---|---|---|
| analysis configuration, DSA outside the veto region | 6,252 | 0.99744 ± 0.00064 | 8 / 8 | 682 / 679 (0.996) | 0.99728 ± 0.00066 | 9 / 8 | 678 (0.994) |
| same, inside the veto region | 217 | 0.99539 ± 0.00460 | 0 / 1 | 4 / 4 | 0.99539 ± 0.00460 | 0 / 1 | 4 |
| no eta-phi veto, all selected | 6,469 | 0.99737 ± 0.00064 | 8 / 9 | 702 / 699 (0.996) | 0.99722 ± 0.00065 | 9 / 9 | 698 (0.994) |

Splits (analysis configuration, outside the region), G / G2:

| | n | G | K→R / R→K | G2 | K→R / R→K |
|---|---:|---|---|---|---|
| DT hits only | 3,955 | 0.99823 ± 0.00067 | 2 / 5 | 0.99823 ± 0.00067 | 2 / 5 |
| CSC hits only | 1,533 | 0.99413 ± 0.00195 | 6 / 3 | 0.99348 ± 0.00206 | 7 / 3 |
| DT and CSC | 764 | 1.00000 (CP 68% ≥ 0.99759) | 0 / 0 | same | 0 / 0 |
| gen Lxy 0-10 cm | 431 | 0.99768 ± 0.00232 | 1 / 0 | same | 1 / 0 |
| gen Lxy 10-100 cm | 2,620 | 0.99580 ± 0.00126 | 5 / 6 | 0.99542 ± 0.00132 | 6 / 6 |
| gen Lxy above 100 cm | 3,110 | 0.99871 ± 0.00064 | 2 / 2 | same | 2 / 2 |
| no gen muon within dR < 0.3 | 91 | 1.00000 | 0 / 0 | same | 0 / 0 |
| events with more than 5 Muon rows | 31 | 1.00000 | 0 / 0 | same | 0 / 0 |

- The Muon rows 5 and later group of the data (kept, every good PF muon within dR < 0.4 at row 5 or later) is empty
  here.
- With the stored PF-muon outer direction (`G_pfref`), the agreement is 0.99824 ± 0.00053 (7 / 4).

Per-column agreement on the 6,469 selected muons:

| column | G | G2 |
|---|---:|---:|
| nDTSegments, nCSCSegments, nSegments | 6,469 of 6,469 | same |
| muonMatch1 | 6,275 (97.00%) | 6,286 (97.17%) |
| muonMatch2 | 6,447 (99.66%) | 6,440 (99.55%) |
| muonMatch3 / 4 / 5 | 6,468 / 6,469 / 6,469 | same |
| muonMatch1idx … 5idx | 6,463, 6,459, 6,464, 6,467, 6,469 | 6,460, 6,453, 6,461, 6,466, 6,469 |
| all ten match columns, and shared count per PF index | 6,264 (96.83%) | 6,268 (96.89%) |

Controls (analysis configuration, outside the region):

| control | agreement | K→R / R→K | condition (> 3 σ below G) |
|---|---|---|---|
| windows halved (1.5 x 2.5 cm) | 0.99744 ± 0.00064 | 3 / 13 | FAIL (0.0 σ) |
| segments moved by one window half-width | 0.83493 ± 0.00470 | 3 / 1,029 | PASS (34.3 σ) |

## Reading

- On this signal point the decision agrees at the same level as on the 2018 data (0.9974 against 0.9978 for G).
- Unlike the data, the disagreements are balanced (8 / 8 against 24 / 187), and the kept-and-near count matches the
  reference (ratio 0.996 against 1.106).
- G2 does not improve on G here: 0.99728 against 0.99744, a difference of one muon. On the data it did.
- With the 6,252 muons of this sample, the halved-window control cannot show that the decision is sensitive to the
  window size. The decision moves (10 muons), but the moves cancel. A larger subset (the remaining 72 AOD files with
  unique matches) would give about 15,000 more muons.

## Caveats

- One signal point and 30 of its 126 AOD files.
- Files were chosen in name order among those whose events all match uniquely. The 24 left out differ only by holding
  an event without DSA tracks.
- The gen-Lxy match uses DSA directions at the vertex. 91 selected muons have no dark-photon muon within dR < 0.3.
