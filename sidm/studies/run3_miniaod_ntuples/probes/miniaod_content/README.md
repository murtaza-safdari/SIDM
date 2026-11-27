# Muon content of central MiniAOD, 2018 and Run 3

On this branch only the Markdown files of this measurement are kept. The scripts and output files named below
are on the author's development branch of the study ([`../README.md`](../README.md)).

What was measured: which muon, track, track-extra, hit and segment products central MiniAOD files carry (A),
and, object by object, what can be reached from the displaced standalone muon tracks and from `slimmedMuons`
(B). One data file and one MC file per era, the first 2000 events of each.

## Inputs
- `datasets.txt`: the datasets (era, tag, DAS name). MC is `HTo2LongLivedTo2Mu2Jets` MH-1000 MFF-150 ctau 1000 mm
  in Run 3 (2022 uses the 2022EE campaign: the 2022 pre-EE dataset is on tape only) and DY to mumu in 2018.
- `results/files_selected.txt`: the file of each dataset (LFN, size, events). 2024 and 2023: the smallest file
  with at least 2000 events. 2022 and 2018: the smallest such file at a US disk site. 2024 PromptReco: the file
  holding run 383173, lumi 457, the same lumi section as the MINIv6NANOv15 file, read over xrootd. The first
  PromptReco pick (run 383033, tag `data_prompt_run383033`) is an atypical run (11 kB/event, no
  `displacedGlobalMuons` or `displacedTracks` filled) and is listed only for completeness.
- Release used to read every file: CMSSW_15_0_22 (el9_amd64_gcc12), FWLite.

## Commands
On the cluster, in a work directory holding these scripts and a CMSSW_15_0_22 area (`inventory.sh` and
`run_probe.sh` set up its runtime environment themselves):

    bash select_files.sh; python3 assemble_selection.py; python3 fix_prompt_selection.py   # file choice -> files_selected.txt
    bash fetch_files.sh                     # xrdcp of the chosen files to files/
    bash inventory.sh                       # A: content/<sample>.content.txt and .prov.txt, inventory.json, inventory_products.md
    bash run_probe.sh                       # B: probe/<sample>.json, _examples.txt, .log (2000 events each, 3 in parallel)
    python3 zero_hit_pattern.py files/2024_mc.root 300 > zero_hit_pattern_2024_mc.txt   # hit-pattern entries of DSA tracks without valid muon hits

Then, with the probe JSONs copied to `results/` (any python3, no CMSSW needed):

    python3 summarize_probe.py results > results/probe_summary.md

`probe_muons.py` and `zero_hit_pattern.py` need the CMSSW runtime (`cd CMSSW_15_0_22/src && cmsenv && cd ../..`).
One file by hand: `python3 probe_muons.py <file.root> <out_prefix> --nevents 2000 --examples 6`. A file not copied
locally is read over xrootd, which needs a valid grid proxy.

## Outputs
- `content/`: full `edmDumpEventContent` of each file. The `edmProvDump` listings (about 1 MB each) are kept on
  the cluster in `/uscms_data/d3/murtazas/miniaod_probe/AB/content/`.
- `results/inventory.json`, `results/inventory_products.md`: dataset, file, process history with releases and
  global tags, and the table of muon, track, track-extra, hit, segment, beam-spot and vertex products.
- `results/<sample>.json`: probe counters; `results/<sample>_examples.txt`: recHits of standalone-only displaced
  muons (subdetector, chamber, local x, y) next to the chamber and segment matches of the nearest `slimmedMuons`
  entry, with the shared-segment count.
- `results/probe_summary.md`: the B tables. `results/zero_hit_pattern_2024_mc.txt`: hit-pattern entries of DSA tracks
  without valid muon hits. `dsamuon_columns.md`: column-by-column availability of `DSAMuon`.
