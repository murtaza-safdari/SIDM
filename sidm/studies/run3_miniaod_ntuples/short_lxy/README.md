# Cross-cleaning at short decay lengths: our ntuple against the AOD-level reference, signal grid

Scope: 2024 simulation only (the 48 points at 0.3 and 3 cm of the 2024 grid, 96,000 events). The other eras of the
grid (2022, 2022EE, 2023, 2023BPix; Summer22EE and Summer23BPix among them) are still open; the same scripts run on
them with the era as argument. Signal only; no data.

Outcome: requirements A, B, C and D are met in all four groups (decay length x channel). Ours keeps fewer of the
distinct muons than the reference everywhere, by 0.6 to 0.8 point per group and by up to 0.96 point in one Lxy bin,
close to the 1.0-point limit of C (section Results).

## What is compared

For every selected DSA muon (pT > 10 GeV, abs(eta) < 2.4, displaced ID), the decision of the DSA cross-cleaning cut
`all` of `sidm/definitions/cuts.py` (as re-implemented, unchanged, in `../frozen_test/tools/g_vs_ref.py::decide`;
no eta-phi veto) is taken twice on the same events:

- **ours**: the rebuilt columns of our ntuple, `<NAME>_<ERA>_<j>_SIDMNANO.root` (production layout, window scale 20),
  under the standard names (`DSAMuon_nSegments`, `muonMatch1..5`, `muonMatch1..5idx`, `outerEta/Phi`,
  `Muon_outerEta/Phi`);
- **reference**: the AOD-level columns of the EXONanoAOD the same chain job wrote, `<NAME>_<ERA>_<j>.root`
  (CMSSW_16_0_10, from the job's AOD), with `nSegments` replaced by `nDTSegments + ceil(trkNumCSCHits / 6)`
  (`--ref-nseg-ceil6`), because the central producer stores twice the DT count and no CSC count.

The readers of the frozen test already read the standard names, so `g_vs_ref.py` and `truth_g3d.py` are used as
committed in `../frozen_test/tools/` (byte for byte; the condor tarball records their sha256). Requirement and bin
definitions are those of the frozen test (`../frozen_test/README.md`).

Requirements, fixed before any file was read (per group = decay length x channel, all masses summed; points
listed for information only; 95% Clopper-Pearson intervals):

| | requirement |
|---|---|
| A | same decision for >= 99% of the selected DSA muons of a group, and >= 98% in every generated-Lxy bin holding more than 500 muons (frozen test G3a, same bins) |
| B | >= 99% of the muons the reference removes are also removed (G3b) |
| C | P(removed given duplicate) and P(kept given distinct) not more than 1.0 point below the reference, per group and per Lxy bin where the class holds more than 500 muons (G3d, same duplicate definition) |
| D | processor yields of the 4mu and 2mu2e channels within 2% of the reference, per group (G4) |

## Points: decay lengths read from the files

`lxy_map.py` computes, from the EXONanoAOD of the four jobs of every point (2,000 events), the mean transverse
distance between the production vertex of each dark photon (pdgId 32, last copy) and that of its lepton daughter.
In every one of the 24 cells the smallest ctau gives 0.31 to 0.33 cm and the second 3.07 to 3.27 cm (then about
31 cm, 150-166 cm, 310-330 cm), so the belief "smallest = 0.3 cm, next = 3 cm" holds on 2024. Full printout:
`lxy_map_2024.log`; selected points: `points_2024.txt`.

| channel | m(Bs) [GeV] | m(Zd) [GeV] | ctau label of the 0.3 cm point | mean Lxy [cm] | ctau label of the 3 cm point | mean Lxy [cm] |
|---|---|---|---|---|---|---|
| 2mu2e | 200 | 0.25 | 0.01 | 0.320 | 0.1 | 3.24 |
| 2mu2e | 200 | 1.2 | 0.048 | 0.321 | 0.48 | 3.19 |
| 2mu2e | 200 | 5 | 0.2 | 0.326 | 2 | 3.27 |
| 2mu2e | 500 | 0.25 | 0.004 | 0.313 | 0.04 | 3.24 |
| 2mu2e | 500 | 1.2 | 0.019 | 0.324 | 0.19 | 3.07 |
| 2mu2e | 500 | 5 | 0.08 | 0.318 | 0.8 | 3.12 |
| 2mu2e | 800 | 0.25 | 0.0025 | 0.318 | 0.025 | 3.12 |
| 2mu2e | 800 | 1.2 | 0.012 | 0.321 | 0.12 | 3.21 |
| 2mu2e | 800 | 5 | 0.05 | 0.320 | 0.5 | 3.13 |
| 2mu2e | 1000 | 0.25 | 0.002 | 0.307 | 0.02 | 3.16 |
| 2mu2e | 1000 | 1.2 | 0.0096 | 0.320 | 0.096 | 3.12 |
| 2mu2e | 1000 | 5 | 0.04 | 0.320 | 0.4 | 3.25 |
| 4mu | 200 | 0.25 | 0.01 | 0.309 | 0.1 | 3.12 |
| 4mu | 200 | 1.2 | 0.048 | 0.312 | 0.48 | 3.20 |
| 4mu | 200 | 5 | 0.2 | 0.322 | 2 | 3.23 |
| 4mu | 500 | 0.25 | 0.004 | 0.315 | 0.04 | 3.07 |
| 4mu | 500 | 1.2 | 0.019 | 0.316 | 0.19 | 3.09 |
| 4mu | 500 | 5 | 0.08 | 0.323 | 0.8 | 3.17 |
| 4mu | 800 | 0.25 | 0.0025 | 0.312 | 0.025 | 3.08 |
| 4mu | 800 | 1.2 | 0.012 | 0.317 | 0.12 | 3.17 |
| 4mu | 800 | 5 | 0.05 | 0.312 | 0.5 | 3.24 |
| 4mu | 1000 | 0.25 | 0.002 | 0.306 | 0.02 | 3.08 |
| 4mu | 1000 | 1.2 | 0.0096 | 0.329 | 0.096 | 3.24 |
| 4mu | 1000 | 5 | 0.04 | 0.316 | 0.4 | 3.19 |

Statistical uncertainty of each mean: about 1.7% (4,000 dark photons per point).

## Bookkeeping

`pair_check.py`: the 48 points have 4 jobs each, 192 jobs, each with both files, equal event counts (500), no key
repeated within a file and none on one side only: all 192 paired, 96,000 events, none dropped
(`pair_check_2024.log`, `jobs_2024.txt`, `dropped_2024.txt` empty).

**Every job of the grid numbers its events run 1, lumi 1, event 1 to 500**, so the four jobs of a point share their
keys although their events differ. A join on (run, lumi, event) over several jobs at once silently keeps 500 of
2,000 events (seen in the first trial: `dup_keys_ref 1500`, `events_common 500`). The comparison therefore runs job
by job (`run_point.sh`) and sums afterwards; the processor, which does not join, reads the four files together.
For the same reason a key check cannot detect two files of different jobs paired by mistake; the content check of
`g_vs_ref.py` can, and `report.py` requires it on every job (equal DSA row count per event, every DSA row within
1e-3 in pT, eta, phi, same selection). Control: the reference of job j000 against our file of job j001 (4mu, 1000
GeV, 1.2 GeV, 0.3 cm) gives 500 common keys, 390 events with a different DSA count and 0 of 474 rows matching.

## Processor settings

`run_proc.py`, adapted from `../frozen_test/tools/run_proc_alias.py`: channels base, 4mu, 2mu2e; histogram
collection `muon_base`; no corrections; skim factor 1; the `sidm` package copy the frozen test used (commit 27598a2d
plus the two patches of `../frozen_test/build/pkg_provenance.txt`). Reference: EXONanoAOD with the corrected
`nSegments`. Ours: the SIDMNANO file as written, except that `Electron_mvaFall17V2noIso_WPL` is removed from the
input form. Our production ntuple carries that column since 2026-12-07 and EXONanoAOD does not; removing it keeps
the cut `MVANonIsoWPL` skipped on both sides, as in every run of the frozen test. On all 48 points both sides
print the same skip warnings: `MVANonIsoWPL`, `bs`, `met`, `rho_PFIso` not built, `Muon_dsaMatch*` absent.
The yields are therefore not those of the search selection on Run 3; they compare the two sets of columns.

## Running it (any era)

```
python lxy_map.py ERA                 # points_ERA.txt
python pair_check.py ERA              # jobs_ERA.txt, dropped_ERA.txt
MEM=1500MB ./submit_points.sh ERA jobs_ERA.txt OUTDIR [N]    # one condor job per point; N for a test
for f in OUTDIR/results/*.tgz; do tar -C OUTDIR/results -xzf $f; done
python report.py ERA jobs_ERA.txt OUTDIR/results
```

The condor job uses the analysis worker environment (`condor/run_job.sh`: CMSSW_14_1_0_pre4 and a venv from
`condor/requirements.txt`). Per point and job, `run_point.sh` writes the comparison (`g_vs_ref_*_corr`), the
negative control (`_uncorr`), the reference against itself (`_self`), the self-test of the counting (`_selftest`),
the truth tables (`truth_g3d_*_corr`) and the processor outputs of both sides.

## Results

The 48 condor jobs (one per point) ran on the lxplus HTCondor pool with the scripts, code tarball, requirements and
constraints of this directory unchanged; the LPC pool started none of them. 1,056 steps, all exit 0. The full
printout of `report.py 2024 jobs_2024.txt <results>` is `report_2024.txt`. Point 4mu, 1000 GeV, 1.2 GeV, 0.3 cm was
also run on cmslpc in the notebook environment; every json and text output of it is byte-identical to the lxplus one.

**Controls** and bookkeeping:

- Joins: on all 192 jobs the content check holds (equal events, DSA rows and selection on both sides, no key
  repeated); processor entries equal the events of the jobs; the truth tables add up to the comparison tables.
- Reference against itself: 156,632 of 156,632 selected DSA muons, 100%. Self-test of the counting (every 50th
  selected muon flipped): 3,221 flipped, 3,221 reported.
- Negative control, reference with its stored `nSegments` (2 x nDTSegments, no CSC count): the agreement drops to
  98.32 to 98.54% per group (154,121 of 156,632 = 98.40% [98.33, 98.46] over all), below the 99% of A in every group,
  and the reference keeps 18,213 muons next to a PF muon against 16,854 with the corrected count.

**Decisions of cut `all`**, selected DSA muons, reference with the corrected segment count:

| group | selected DSA muons | same decision | reference removes, ours keeps | reference keeps, ours removes | kept next to a PF muon: ours / reference |
|---|---|---|---|---|---|
| 0.3 cm, 2mu2e | 26,225 | 26,177 = 99.82% [99.76, 99.87] | 20 | 28 | 2,605 / 2,614 |
| 0.3 cm, 4mu | 52,110 | 51,993 = 99.78% [99.73, 99.81] | 42 | 75 | 5,230 / 5,267 |
| 3 cm, 2mu2e | 26,377 | 26,313 = 99.76% [99.69, 99.81] | 28 | 36 | 2,945 / 2,959 |
| 3 cm, 4mu | 51,920 | 51,783 = 99.74% [99.69, 99.78] | 55 | 82 | 5,983 / 6,014 |
| all | 156,632 | 156,266 = 99.77% [99.74, 99.79] | 145 | 221 | 16,763 / 16,854 |

Per point (`report_2024.txt`, last table) the agreement is 99.31% (3 cm, 2mu2e, 1000 GeV, 0.25 GeV) to 100%.

**Verdicts** (Lxy: generated transverse decay length of the matched muon; "> 500" bins only count for A and C):

| group | A: same decision; Lxy bins > 500 | B: reference-removed also removed | C: P(removed given duplicate), P(kept given distinct): reference / ours | D: yields ours / reference | verdict |
|---|---|---|---|---|---|
| 0.3 cm, 2mu2e | 99.82%; 0-0.1 cm 99.82%, 0.1-1 cm 99.84%, 1-10 cm 99.87% | 23,403 / 23,423 = 99.91% [99.87, 99.95] | 99.03 / 99.01%, 90.92 / 90.33% | 2mu2e 6,296 / 6,298 (-0.03%); 4mu 0 / 0 | A, B, C, D met |
| 0.3 cm, 4mu | 99.78%; 0-0.1 cm 99.85%, 0.1-1 cm 99.78%, 1-10 cm 99.81% | 46,460 / 46,502 = 99.91% [99.88, 99.93] | 98.66 / 98.66%, 91.09 / 90.32% | 4mu 8,975 / 8,996 (-0.23%); 2mu2e 83 / 84 (-1.19%) | A, B, C, D met |
| 3 cm, 2mu2e | 99.76%; 0-0.1 cm 99.89%, 0.1-1 cm 99.88%, 1-10 cm 99.79%, 10-30 cm 99.85% | 23,139 / 23,167 = 99.88% [99.83, 99.92] | 98.64 / 98.62%, 90.11 / 89.36% | 2mu2e 6,188 / 6,191 (-0.05%); 4mu 0 / 0 | A, B, C, D met |
| 3 cm, 4mu | 99.74%; 0-0.1 cm 99.88%, 0.1-1 cm 99.75%, 1-10 cm 99.76%, 10-30 cm 99.77% | 45,373 / 45,428 = 99.88% [99.84, 99.91] | 98.44 / 98.44%, 90.86 / 90.24% | 4mu 8,526 / 8,548 (-0.26%); 2mu2e 84 / 84 | A, B, C, D met |

Requirement C per Lxy bin (classes with more than 500 muons), points of P difference ours minus reference:

| group | P(removed given duplicate) | P(kept given distinct) |
|---|---|---|
| 0.3 cm, 2mu2e | 0-0.1: -0.06; 0.1-1: -0.01; 1-10: +0.08 | 0-0.1: -0.71 (639 / 644 of 700); 0.1-1: -0.66 (1,627 / 1,639 of 1,809) |
| 0.3 cm, 4mu | 0-0.1: -0.02; 0.1-1: +0.02; 1-10: -0.04 | 0-0.1: **-0.96** (1,220 / 1,233 of 1,354); 0.1-1: -0.70 (3,255 / 3,280 of 3,595) |
| 3 cm, 2mu2e | 0-0.1: -0.12; 0.1-1: -0.05; 1-10: 0.00; 10-30: +0.09 | 0.1-1: -0.44 (611 / 614 of 680); 1-10: -0.91 (1,852 / 1,871 of 2,077) |
| 3 cm, 4mu | 0-0.1: +0.06; 0.1-1: +0.03; 1-10: 0.00; 10-30: -0.14 | 0.1-1: -0.60 (1,207 / 1,215 of 1,325); 1-10: -0.67 (3,763 / 3,791 of 4,177) |

The intervals, the bins below 500 muons and the muons without a generated match (272, 471, 279, 474 per group; 5, 13,
16, 15 of them with different decisions) are in `report_2024.txt`.

**What the numbers show beyond the verdicts.**

- The difference is one-sided on distinct muons. Ours keeps fewer distinct muons than the reference in every group
  and in every Lxy bin of C: by 0.59, 0.76, 0.75 and 0.62 point per group, and by 0.44 to 0.96 point per bin. The
  largest, 0.96 +- 0.27 point (0.3 cm, 4mu, Lxy 0-0.1 cm) and 0.91 +- 0.24 point (3 cm, 2mu2e, 1-10 cm), meet the
  1.0-point limit as measured, but a true difference slightly above it is not excluded in these two bins (errors from
  the paired counts). Over the four groups the difference is 0.68 +- 0.08 point. Over the four groups, of 17,152 distinct muons, 144 are kept by the reference and removed by ours and 27 the
  other way; of the duplicates, 76 and 70, no preference. The same direction shows in the decision table (more
  "reference keeps, ours removes" than the reverse in every group) and in the kept muons next to a PF muon (fewer for
  ours in every group). Why ours removes these distinct muons was not studied here.
- The 4mu yield of ours is 0.23% (0.3 cm, 21 of 8,996 events) and 0.26% (3 cm, 22 of 8,548) lower than the
  reference's; the 2mu2e yields differ by at most 3 events per group.
- Every job of the grid numbers its events run 1, lumi 1, event 1 to N. The files of one point, or of one sample made
  of several jobs, must never be joined on (run, luminosityBlock, event): such a join silently drops all but N
  events (section Bookkeeping).
