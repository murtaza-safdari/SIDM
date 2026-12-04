# The DSAMuon nSegments error of EXONanoAOD

On this branch only the Markdown files of this measurement are kept. The scripts and output files named below
are on the author's development branch of the study ([`../README.md`](../README.md)).

Question: in EXONanoAOD, does the `DSAMuon` table count the segments of a displaced standalone (DSA) muon
correctly? It does not: it counts the DT segments twice and the CSC segments not at all. Three parts:

- (A) the CMSSW releases that carry the producer: all have the error;
- (B) the error in every central EXONanoAOD dataset in DAS;
- (C) the one-line fix, shown by rerunning the 2024 EXONanoAOD recipe with and without it on the AOD events of
  four lumi sections of one central file.

## The error

`PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc`, `DSAMuonTableProducer::getSegments`, loops over the
valid muon hits of the DSA track (its DT and CSC segments, its RPC hits, and in Run 3 its GEM hits) and tests the
subdetector twice, both times against DT:

```cpp
      if (id.subdetId() == MuonSubdetId::DT)
        nHitsDT++;
      if (id.subdetId() == MuonSubdetId::DT)
        nHitsCSC++;
```

So `nCSCSegments` = `nDTSegments`, and `nSegments` = `nDTSegments + nCSCSegments` = 2 × `nDTSegments`: twice the
DT count, and 0 for a DSA muon whose segments are all in the CSCs. The fix makes the second test against
`MuonSubdetId::CSC` (`fix/DSAMuonTableProducer_nCSCSegments.patch`; the change in CMSSW_16_0_10):

```diff
310c310
<       if (id.subdetId() == MuonSubdetId::DT)
---
>       if (id.subdetId() == MuonSubdetId::CSC)
```

Two consequences are visible in any file. A DSA muon with CSC hits and no DT hits (`trkNumCSCHits > 0`,
`trkNumDTHits = 0`) has `nSegments = 0`. And `getMatches` in the same file counts, for each of the first five
muons of the NanoAOD `Muon` table, the DSA track's DT and CSC segments that coincide with one of that muon's
segments in the same chamber; `muonMatch1` is the largest of these five counts, and `muonDTMatch1` and
`muonCSCMatch1` the largest DT and CSC counts. A DSA muon cannot share more segments than it has, so with correct
counts `muonMatch1 <= nSegments`, `muonDTMatch1 <= nDTSegments` and `muonCSCMatch1 <= nCSCSegments` hold; with
the error the first and the last fail for many DSA muons with CSC segments. `trkNumDTHits` and `trkNumCSCHits`
come from the track's hit pattern and are not affected.

## (A) Releases

`release_scan.sh` walks every release and patch-release directory of series 15 and later on cvmfs
(`cms/cmssw/` and `cms/cmssw-patch/`), in every architecture, and reads cms-sw/cmssw master from
raw.githubusercontent.com. For each release that has `PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc` it
records the md5 of the file and what the two counters of `getSegments` count, parsed across line breaks. Output
`results/release_scan.txt`, scanned 2026-12-04 00:07 UTC: of 439 release directories, 27 releases (85 architecture
directories) have the file. All 27 and master have the same file (md5 322850c65767), with the error:

| releases | `nHitsCSC` counts |
|---|---|
| CMSSW_16_0_9 (the first 2024 pilot), 16_0_10 (39 of the 41 datasets below), 16_0_11 (the UL18 pilot) | DT |
| CMSSW_16_1_3, 16_1_4 | DT |
| CMSSW_17_0_0_pre1 to pre7, 17_0_0, 17_1_0_pre1 | DT |
| CMSSW_20_0_0_pre1, 20_0_0, 20_0_0_patch1, 20_0_0_patch2, 20_1_0_pre1 to pre6 (with the `_ROOT640` and `_PY314` variants) | DT |
| cms-sw/cmssw master, commit 8e8909bf8921, read 2026-12-04 00:08 UTC | DT |
| control: CMSSW_16_0_10 with the patch | CSC |

The producer entered CMSSW with cms-sw/cmssw#48502 ("EXOnanoAODv1 producers and setup", merged into master on
2026-04-30), whose merged version already tests DT twice, and was backported to CMSSW_16_0_X (#51472, merged
2026-08-10) and CMSSW_16_1_X (#51695, merged 2026-09-01). A GitHub search of the cms-sw/cmssw issues and pull
requests on 2026-12-03 for `DSAMuonTableProducer`, `nCSCSegments` and "DSAMuon nSegments" finds no issue and four
pull requests (#48502, #50838, #51472, #51695), none of which reports the error.

## (B) Every central EXONanoAOD dataset

### Inventory

`das_inventory.sh`, run 2026-12-03 14:00 UTC, prod/global, any dataset status. Queries (`dasgoclient` answers
"no APIs found" to `dataset=<pattern> status=*`; the explicit selector `dataset dataset=<pattern> status=*` makes
the same DBS call):

| query | datasets |
|---|---|
| `dataset dataset=/*/*EXONano*/NANOAODSIM status=*` | 40 |
| `dataset dataset=/*/*EXONano*/NANOAOD status=*` | 0 |
| `dataset dataset=/TTALPto2Mu*/RunIII2024Summer24NanoAODv15-pilot*/NANOAODSIM status=*` (the first 2024 pilot, without "EXONano" in its name) | 1 |

41 datasets, all `TTALPto2Mu` simulation, all VALID; no data. The first query finds the 40 counted on 2026-11-24
([`../datasets_and_triggers/results/summary.md`](../datasets_and_triggers/results/summary.md): 1 UL18, 2 for
2022, 2 for 2023, 35 for 2024); the third finds the first 2024 pilot (created 2026-09-22), which that count
missed. The newest dataset was created on 2026-11-14, so none is new since 2026-11-24. Releases
(`release dataset=`): CMSSW_16_0_10 for 39, CMSSW_16_0_11 for the UL18 pilot, CMSSW_16_0_9 for the first 2024
pilot. Per dataset: status, release, files, events, creation date and the first two LFNs in `file dataset=`
order, in `das/inventory.csv`; raw query output in `das/queries.txt`.

### Symptom

`read_central.py` reads the first LFN of each dataset over `root://cms-xrd-global.cern.ch/`: the first 5,000
events, or all if the file has fewer. It writes one parquet file per dataset, one row per DSA muon (event keys,
`idx` = position in the event, pt, eta, phi, the three segment counts, `trkNumDTHits`, `trkNumCSCHits`,
`muonMatch1`, `muonDTMatch1`, `muonCSCMatch1`, `displacedID`; counts as integers), and
`results/central_summary.csv`. In the first pass two datasets (2024 ctau-1e-2mm MALP-7 and ctau-1e5mm MALP-12)
could not be read: the redirector answered "[3030] Unable to locate" for both of their first two files
(`results/central_summary_pass1.csv`, written by an earlier version of `read_central.py`: no `pass` column,
counts as floats). `xrdfs stat` found the first of them at both redirectors a few minutes later; a second pass
(`--retry-errors`, same files, same rule) read both from their first file (`pass` = 2 in the summary).

Tags are `<campaign>_<production>_ctau-<c tau>_MALP-<m(ALP) in GeV>`; production `exo` = EXONanoV15,
`exopilot` = an EXONano pilot, `pilot` = the first 2024 pilot. Rows are sorted by campaign, production, c tau and m(ALP).

| tag | release | events | DSA muons | nCSC = nDT | nSeg = 2 nDT | trkNumCSCHits > 0 | ... and nCSC = 0 | CSCMatch1 > nCSC | Match1 > nSeg | DTMatch1 > nDT |
|---|---|---|---|---|---|---|---|---|---|---|
| `UL18_exopilot_ctau-1e-2mm_MALP-7` | CMSSW_16_0_11 | 5,000 | 17,917 | 17,917 | 17,917 | 8,806 | 7,500 | 4,666 | 4,656 | 0 |
| `2022_exopilot_ctau-1e-5mm_MALP-0p35` | CMSSW_16_0_10 | 1,974 | 6,605 | 6,605 | 6,605 | 3,162 | 2,600 | 1,787 | 1,783 | 0 |
| `2022EE_exopilot_ctau-1e-5mm_MALP-0p35` | CMSSW_16_0_10 | 2,963 | 9,955 | 9,955 | 9,955 | 4,722 | 3,910 | 2,652 | 2,645 | 0 |
| `2023_exopilot_ctau-1e0mm_MALP-2` | CMSSW_16_0_10 | 1,998 | 7,063 | 7,063 | 7,063 | 3,504 | 3,032 | 1,800 | 1,797 | 0 |
| `2023BPix_exopilot_ctau-1e0mm_MALP-2` | CMSSW_16_0_10 | 998 | 3,509 | 3,509 | 3,509 | 1,698 | 1,453 | 839 | 838 | 0 |
| `2024_pilot_ctau-1e0mm_MALP-2` | CMSSW_16_0_9 | 994 | 3,447 | 3,447 | 3,447 | 1,690 | 1,431 | 844 | 843 | 0 |
| `2024_exopilot_ctau-1e0mm_MALP-2` | CMSSW_16_0_10 | 1,005 | 3,446 | 3,446 | 3,446 | 1,708 | 1,435 | 891 | 889 | 0 |
| `2024_exo_ctau-1e-2mm_MALP-0p35` | CMSSW_16_0_10 | 5,000 | 17,704 | 17,704 | 17,704 | 8,744 | 7,414 | 4,561 | 4,557 | 0 |
| `2024_exo_ctau-1e-2mm_MALP-2` | CMSSW_16_0_10 | 5,000 | 17,403 | 17,403 | 17,403 | 8,654 | 7,378 | 4,542 | 4,533 | 0 |
| `2024_exo_ctau-1e-2mm_MALP-7` | CMSSW_16_0_10 | 5,000 | 17,009 | 17,009 | 17,009 | 8,558 | 7,319 | 4,616 | 4,605 | 0 |
| `2024_exo_ctau-1e-2mm_MALP-12` | CMSSW_16_0_10 | 5,000 | 17,507 | 17,507 | 17,507 | 8,870 | 7,540 | 4,776 | 4,765 | 0 |
| `2024_exo_ctau-1e-2mm_MALP-30` | CMSSW_16_0_10 | 5,000 | 18,042 | 18,042 | 18,042 | 8,797 | 7,502 | 4,790 | 4,782 | 0 |
| `2024_exo_ctau-1e-2mm_MALP-60` | CMSSW_16_0_10 | 5,000 | 17,915 | 17,915 | 17,915 | 8,858 | 7,426 | 4,865 | 4,862 | 0 |
| `2024_exo_ctau-1e-1mm_MALP-0p35` | CMSSW_16_0_10 | 5,000 | 17,697 | 17,697 | 17,697 | 8,699 | 7,344 | 4,484 | 4,477 | 0 |
| `2024_exo_ctau-1e-1mm_MALP-2` | CMSSW_16_0_10 | 5,000 | 17,230 | 17,230 | 17,230 | 8,539 | 7,243 | 4,545 | 4,536 | 0 |
| `2024_exo_ctau-1e-1mm_MALP-7` | CMSSW_16_0_10 | 5,000 | 17,136 | 17,136 | 17,136 | 8,662 | 7,437 | 4,626 | 4,617 | 0 |
| `2024_exo_ctau-1e-1mm_MALP-12` | CMSSW_16_0_10 | 5,000 | 17,504 | 17,504 | 17,504 | 8,833 | 7,540 | 4,756 | 4,749 | 0 |
| `2024_exo_ctau-1e-1mm_MALP-30` | CMSSW_16_0_10 | 2,000 | 7,092 | 7,092 | 7,092 | 3,555 | 3,005 | 1,939 | 1,935 | 0 |
| `2024_exo_ctau-1e-1mm_MALP-60` | CMSSW_16_0_10 | 5,000 | 18,068 | 18,068 | 18,068 | 8,877 | 7,461 | 4,761 | 4,757 | 0 |
| `2024_exo_ctau-1e0mm_MALP-2` | CMSSW_16_0_10 | 5,000 | 17,404 | 17,404 | 17,404 | 8,580 | 7,301 | 4,441 | 4,432 | 0 |
| `2024_exo_ctau-1e0mm_MALP-7` | CMSSW_16_0_10 | 5,000 | 17,397 | 17,397 | 17,397 | 8,820 | 7,510 | 4,696 | 4,688 | 0 |
| `2024_exo_ctau-1e0mm_MALP-12` | CMSSW_16_0_10 | 5,000 | 17,788 | 17,788 | 17,788 | 9,024 | 7,615 | 4,782 | 4,774 | 0 |
| `2024_exo_ctau-1e0mm_MALP-30` | CMSSW_16_0_10 | 1,992 | 7,206 | 7,206 | 7,206 | 3,623 | 3,081 | 1,958 | 1,955 | 0 |
| `2024_exo_ctau-1e0mm_MALP-60` | CMSSW_16_0_10 | 5,000 | 17,998 | 17,998 | 17,998 | 8,748 | 7,301 | 4,767 | 4,764 | 0 |
| `2024_exo_ctau-1e1mm_MALP-7` | CMSSW_16_0_10 | 5,000 | 17,194 | 17,194 | 17,194 | 8,673 | 7,348 | 4,406 | 4,390 | 0 |
| `2024_exo_ctau-1e1mm_MALP-30` | CMSSW_16_0_10 | 5,000 | 18,044 | 18,044 | 18,044 | 9,003 | 7,609 | 4,637 | 4,629 | 0 |
| `2024_exo_ctau-1e1mm_MALP-60` | CMSSW_16_0_10 | 5,000 | 17,932 | 17,932 | 17,932 | 8,769 | 7,399 | 4,612 | 4,606 | 0 |
| `2024_exo_ctau-1e2mm_MALP-7` | CMSSW_16_0_10 | 5,000 | 16,718 | 16,718 | 16,718 | 8,535 | 7,364 | 3,368 | 3,357 | 0 |
| `2024_exo_ctau-1e3mm_MALP-7` | CMSSW_16_0_10 | 5,000 | 13,523 | 13,523 | 13,523 | 7,223 | 6,324 | 2,618 | 2,605 | 0 |
| `2024_exo_ctau-1e4mm_MALP-0p35` | CMSSW_16_0_10 | 5,000 | 10,963 | 10,963 | 10,963 | 6,071 | 5,450 | 2,504 | 2,498 | 0 |
| `2024_exo_ctau-1e4mm_MALP-2` | CMSSW_16_0_10 | 5,000 | 10,996 | 10,996 | 10,996 | 6,079 | 5,428 | 2,445 | 2,443 | 0 |
| `2024_exo_ctau-1e4mm_MALP-7` | CMSSW_16_0_10 | 5,000 | 11,478 | 11,478 | 11,478 | 6,377 | 5,704 | 2,552 | 2,548 | 0 |
| `2024_exo_ctau-1e4mm_MALP-12` | CMSSW_16_0_10 | 5,000 | 11,710 | 11,710 | 11,710 | 6,394 | 5,723 | 2,532 | 2,527 | 0 |
| `2024_exo_ctau-1e4mm_MALP-30` | CMSSW_16_0_10 | 1,006 | 2,524 | 2,524 | 2,524 | 1,317 | 1,153 | 495 | 495 | 0 |
| `2024_exo_ctau-1e4mm_MALP-60` | CMSSW_16_0_10 | 5,000 | 13,494 | 13,494 | 13,494 | 7,112 | 6,269 | 2,438 | 2,433 | 0 |
| `2024_exo_ctau-1e5mm_MALP-0p35` | CMSSW_16_0_10 | 5,000 | 10,873 | 10,873 | 10,873 | 6,042 | 5,443 | 2,478 | 2,472 | 0 |
| `2024_exo_ctau-1e5mm_MALP-2` | CMSSW_16_0_10 | 4,032 | 8,794 | 8,794 | 8,794 | 4,896 | 4,375 | 2,069 | 2,067 | 0 |
| `2024_exo_ctau-1e5mm_MALP-7` | CMSSW_16_0_10 | 5,000 | 10,962 | 10,962 | 10,962 | 6,072 | 5,444 | 2,500 | 2,497 | 0 |
| `2024_exo_ctau-1e5mm_MALP-12` | CMSSW_16_0_10 | 5,000 | 11,054 | 11,054 | 11,054 | 6,122 | 5,478 | 2,517 | 2,515 | 0 |
| `2024_exo_ctau-1e5mm_MALP-30` | CMSSW_16_0_10 | 5,000 | 11,211 | 11,211 | 11,211 | 6,258 | 5,594 | 2,551 | 2,548 | 0 |
| `2024_exo_ctau-1e5mm_MALP-60` | CMSSW_16_0_10 | 5,000 | 11,343 | 11,343 | 11,343 | 6,134 | 5,457 | 2,462 | 2,455 | 0 |
| **total (41 datasets)** |  | **173,962** | **538,855** | **538,855** | **538,855** | **274,808** | **236,340** | **134,568** | **134,324** | **0** |

Every DSA muon read (538,855, in all 41 datasets) has `nCSCSegments = nDTSegments` and
`nSegments = 2 × nDTSegments`. Of the 274,808 DSA muons with CSC hits, 236,340 are stored with
`nCSCSegments = 0`: these are exactly the DSA muons with CSC hits and no DT hits, and all of them have
`nSegments = 0`. In the endcaps (1.2 <= |eta| < 2.4) they are 208,424 of the 225,124 DSA muons read (92.6%).
26,435 DSA muons (4.9%) have neither DT nor CSC hits; for them `nSegments = 0` is right. 134,568 share more CSC
segments with one of the first five muons (`muonCSCMatch1`) than their stored `nCSCSegments`, and 134,324 have
`muonMatch1 > nSegments`; no DSA muon has `muonDTMatch1 > nDTSegments`.

## (C) The fix on the same events

### Builds

Both in CMSSW_16_0_10, el8_amd64_gcc13 (in the el8 container, `cmssw-el8`):

- **as is**: the plain release, no package checked out;
- **fixed** (`fix/build_fixed.sh`): `PhysicsTools/NanoAOD` copied from `$CMSSW_RELEASE_BASE/src` (no git), the
  patch applied, built with `nice -n 19 scram b -j 4`. `diff -r` against the release shows the one line above
  (`fix/diff_vs_release.txt`). The area is shipped to the jobs as a tarball.

### Inputs

- AODSIM: `/store/mc/RunIII2024Summer24DRPremix/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e2mm-MALP-7_TuneCP5_13p6TeV_madgraph-pythia8/AODSIM/140X_mcRun3_2024_realistic_v26-v2/2520000/e0da859e-9580-4ee4-adf4-5908077daab6.root`.
  The file holds 7,950 events in eight lumi sections of run 1 (DAS); the rerun processes four of them, 838, 843,
  844 and 846 (3,973 events), the four compared with MiniAOD in [`../dsa_identity_central/`](../dsa_identity_central/).
- Central EXONanoAOD of the same events: the whole-file copy of
  `/store/mc/RunIII2024Summer24NanoAODv15/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e2mm-MALP-7_TuneCP5_13p6TeV_madgraph-pythia8/NANOAODSIM/EXONanoV15_150X_mcRun3_2024_realistic_v2-v1/2520000/91a2867c-6ff0-465a-8ace-dc0f27a77414.root`
  made for `../dsa_identity_central/`; it holds all eight lumi sections of the AOD file.

### Recipe

The 2024 EXONano step of `../../s4/chain_job_keep_tiers.sh`, one condor job per lumi section and build
(`fix/run_rerun.sh`, `fix/rerun.sub`, 8 jobs, el8 image). Each job copies the AOD file to the worker from the FNAL
disk door (`root://cmsdcadisk.fnal.gov//dcache/uscmsdisk/store/...`, with the global and FNAL redirectors as
fallbacks; on 2026-12-03 `cmsxrootd.fnal.gov` timed out on this file) and runs

```
cmsDriver.py step3 --scenario pp --mc --step PAT,NANO:@EXO --datatier NANOAODSIM --eventcontent NANOEDMAODSIM1 \
  --era Run3_2024 --conditions 150X_mcRun3_2024_realistic_v2 \
  --customise Configuration/DataProcessing/Utils.addMonitoring --nThreads 4 \
  --filein file:<local copy of the AODSIM file> --fileout file:step4_nanoedm.root -n -1 \
  --customise_commands "process.source.lumisToProcess = cms.untracked.VLuminosityBlockRange('1:<lumi>-1:<lumi>')"
```

then the central flatten, `Configuration.DataProcessing.Merge.mergeProcess(..., mergeNANO=True)`. The jobs ran on
2026-12-03 in one-core slots with 3.5 GB of memory (peak RSS 3.0 to 3.3 GB), with `--nThreads 4` unchanged; the
time per event of each job is in `results/rerun_checks.json`.

### Checks

`compare_rerun.py` matches the DSA muons of central, as is and fixed by (run, luminosityBlock, event, idx) and
compares every `DSAMuon` column (56, the table's own `idx` column included). It also compares every other branch
that both files have, value by value on the events matched by (run, luminosityBlock, event): as is against central,
fixed against as is and fixed against central. It writes `results/rerun_checks.json`, `results/rerun_checks.md` and one parquet file
with the three versions of the segment counts and the shared columns once.

| check | expected | result |
|---|---|---|
| 1. as is vs central: every `DSAMuon` column (56) for every matched DSA muon, and the DSA muon count per event | all equal | 3,973 events in both, 0 with a different DSA muon count; 13,240 of 13,240 DSA muons matched; 0 differences in all 56 columns |
| 2. fixed vs as is: `DSAMuon` columns with any difference | `nCSCSegments`, `nSegments` | `nCSCSegments` and `nSegments` only, each on 12,357 of 13,240 DSA muons; `nDTSegments` and the other 53 columns equal |
| 3. fixed: `muonMatch1 > nSegments`, `muonDTMatch1 > nDTSegments`, `muonCSCMatch1 > nCSCSegments` | 0, 0, 0 | 0, 0, 0 (as is: 2,625, 0, 2,630) |
| 4. fixed `nCSCSegments` vs `ceil(trkNumCSCHits / 6)` | | equal 13,127; fixed larger 113; fixed smaller 0 |
| 5. `nDTSegments + ceil(trkNumCSCHits / 6)` vs fixed `nSegments` | | equal 13,127, different 113; workaround minus fixed: −1 for 112, −2 for 1 |

The as-is rerun reproduces every `DSAMuon` column of the central file for every DSA muon, so the central
`DSAMuon` table is what the release produces from this AOD; the fix changes the CSC count, and with it
`nSegments`, and no other `DSAMuon` column. Of the 2,529 other branches, 22 differ between the as-is rerun and
the central file: `DeepMETResolutionTune_pt` and `DeepMETResponseTune_pt` in 38 and 33 events (by at most 0.054
and 0.016 GeV) and their `phi` in 2 and 1 events, the two `JetCHS_disTauTag` scores in nearly every event (by at
most 1.3 × 10⁻⁶), `Tau_rawDeepTau2018v2p5VSe` and `VSmu` in 3 values each, and 14 `boostedTau` columns in one
event, run 1, lumi section 838, event 868903 (`decayMode` differs by 5, `pt` by 2.27 GeV; one of the 14,
`rawBoostedDeepTauRunIIv2p0VSmu`, also in one other event, by 2.4 × 10⁻⁷). The fixed rerun differs from the
central file in the same 8 `DeepMET`, `disTauTag` and `DeepTau` branches, with the same counts, and in
`boostedTau_rawBoostedDeepTauRunIIv2p0VSmu` of that other event, but not in event 868903: there it agrees with
the central file, and the two reruns, compared with each other, differ only in those 14 `boostedTau` columns. In
that event the as-is rerun is the one that departs: the central production and the as-is rerun, both CMSSW_16_0_10
without the fix, reconstruct that boosted tau differently. So the difference between the two reruns is not an
effect of the fix, which could not reach it anyway: the `DSAMuon` producer writes only its own table, and no other
producer reads it (`DSAMuonTableProducer.cc` and `custom_exo_cff.py` of CMSSW_16_0_10). Per branch, with the
first events that differ: `results/rerun_checks.md`.

For files already produced, `nDTSegments + ceil(trkNumCSCHits / 6)` gives the fixed `nSegments` for 13,127 of the
13,240 DSA muons here. For the 6,456 DSA muons without CSC hits it is exact (their fixed `nCSCSegments` is 0); of
the 6,784 with CSC hits, the fixed `nCSCSegments` equals `ceil(trkNumCSCHits / 6)` for 6,671 (98.3%) and is
larger for 113. A CSC chamber has six layers, so `ceil(trkNumCSCHits / 6)` is the fewest CSC segments the hits
can come from, and the fixed count is never below it. Where the two differ the workaround is lower, by one for
112 DSA muons and by two for one: their CSC segments hold so few hits that the hits would fit in fewer chambers
(for example two CSC segments with six hits between them). The workaround is therefore a lower bound:
`muonMatch1` exceeds it for 5 of the 13,240 DSA muons here (2,625 with the stored `nSegments`, 0 with the fix)
and for 498 of the 538,855 in the central files of part (B) (134,324 with the stored value). The fix leaves
`nSegments` unchanged for 883 DSA muons: 296 with as many CSC as DT segments and 587 with no segment at all.

## Commands

```bash
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate   # uproot, awkward, pandas, pyarrow, fsspec-xrootd
export OUT=/uscms_data/d3/murtazas/miniaod_probe/probe_outputs/exonano_nsegments   # the default
bash release_scan.sh                     # -> $OUT/results/release_scan.txt
bash das_inventory.sh                    # -> $OUT/das/ (needs the VOMS proxy)
python read_central.py --inventory $OUT/das/inventory.csv                  # -> $OUT/central/, $OUT/results/
cp $OUT/results/central_summary.csv $OUT/results/central_summary_pass1.csv   # pass 1, kept
python read_central.py --inventory $OUT/das/inventory.csv --retry-errors   # second pass over error rows only
/cvmfs/cms.cern.ch/common/cmssw-el8 -B /uscms_data -- bash fix/build_fixed.sh   # -> $OUT/build/
# condor: a directory with fix/run_rerun.sh, fix/rerun.sub, $OUT/build/CMSSW_16_0_10_fixed.tgz and logs/
condor_submit rerun.sub                  # -> nano_{asis,fixed}_<lumi>.root, stat_*.txt
python compare_rerun.py --central <central EXONanoAOD file> --rerun-dir $OUT/rerun/nano   # -> $OUT/results/, $OUT/rerun/
```

Output files in `$OUT`: `central/<tag>.parquet` (41); `rerun/dsamuon_central_asis_fixed.parquet`; `rerun/nano/`,
the flat nano of the reruns with their `stat_*.txt`, copied from the condor directory (the input of
`compare_rerun.py`); `rerun/logs/`, the condor logs; and copies of committed files under `results/`, `das/` and
`fix/`.
