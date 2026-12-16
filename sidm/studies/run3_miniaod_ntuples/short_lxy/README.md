# Cross-cleaning at short decay lengths: our ntuple against the AOD-level reference, signal grid

Scope: simulated signal of 2024 and 2022EE, the 48 points at 0.3 and 3 cm of each grid, 96,000 events per era. The
other eras of the grid (2022, 2023, 2023BPix) are still open; the same scripts run on them with the era as argument.
No data.

Outcome: requirements A, B, C and D are met in all four groups (decay length x channel) of both eras. Ours keeps
fewer of the distinct muons than the reference everywhere, by 0.5 to 0.8 point per group and by up to 0.92 point in
one Lxy bin, close to the 1.0-point limit of C (section Results).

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

The readers of the frozen test already read the standard names, so `g_vs_ref.py` is used as committed in
`../frozen_test/tools/` (byte for byte; the condor tarball records its sha256). `truth_g3d_genvtx.py` is
`../frozen_test/tools/truth_g3d.py` with one change, the point the generated Lxy is measured from (next paragraph).
Requirement and bin definitions are those of the frozen test (`../frozen_test/README.md`).

**Generated Lxy.** `truth_g3d.py` takes the transverse distance of the muon's production vertex from the detector
origin, not from the generated primary vertex. For the point 4mu, 500 GeV, 1.2 GeV, 0.3 cm the dark photons are
produced on average at (x, y) = (0.101, -0.015) cm in 2022EE and (0.028, -0.017) cm in 2024, and the share of muons
below 0.1 cm is 15.7% from the origin against 29.4% from the production point in 2022EE (2024: 29.6% against 30.4%).
`truth_g3d_genvtx.py` subtracts `GenVtx_x`, `GenVtx_y`. Only the Lxy bins of A and C depend on it; every total is the
same. The condor jobs of both eras ran with `truth_g3d.py`; the truth tables were then made again for all 384 jobs
with the corrected Lxy, and the reports here use those. The first version of this README and of `report_2024.txt` had
the 2024 bins measured from the origin. Every requirement is met with either definition.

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
31 cm, 150-166 cm, 310-330 cm), so the belief "smallest = 0.3 cm, next = 3 cm" holds on 2024. In 2022EE the same 48
points are selected, with 0.31 to 0.33 cm and 3.10 to 3.28 cm. Full printouts: `lxy_map_<ERA>.log`; selected points:
`points_<ERA>.txt`. The table is for 2024.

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
repeated within a file and none on one side only: all 192 paired, 96,000 events, none dropped, in 2024 and in 2022EE
(`pair_check_<ERA>.log`, `jobs_<ERA>.txt`, `dropped_<ERA>.txt` empty).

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

Per era, 48 condor jobs (one per point) on the lxplus HTCondor pool with the scripts, code tarball, requirements and
constraints of this directory, except for the truth script (section "What is compared"): 1,056 steps, all exit 0. The
LPC pool started none of the 2024 jobs. The full printout of `report.py <ERA> jobs_<ERA>.txt <results>` is
`report_<ERA>.txt`. The 2024 point 4mu, 1000 GeV, 1.2 GeV, 0.3 cm was also run on cmslpc in the notebook environment,
with every json and text output byte-identical to the lxplus one; so was one truth table of 2022EE.

**Controls** and bookkeeping:

- Joins: on all 192 jobs of each era the content check holds (equal events, DSA rows and selection on both sides, no
  key repeated); processor entries equal the events of the jobs; the truth tables add up to the comparison tables.
- Reference against itself: 100% (156,632 selected DSA muons in 2024, 158,298 in 2022EE). Self-test of the counting
  (every 50th selected muon flipped): 3,221 of 3,221 and 3,260 of 3,260 reported.
- Negative control, reference with its stored `nSegments` (2 x nDTSegments, no CSC count): the agreement drops to
  98.40% [98.33, 98.46] in 2024 and 98.33% [98.26, 98.39] in 2022EE (98.21 to 98.54% per group), below the 99% of A in
  every group.

Lxy is the generated transverse decay length of the matched muon; only bins with more than 500 muons count for A and C.

### 2024

**Decisions of cut `all`**, selected DSA muons, reference with the corrected segment count:

| group | selected DSA muons | same decision | reference removes, ours keeps | reference keeps, ours removes | kept next to a PF muon: ours / reference |
|---|---|---|---|---|---|
| 0.3 cm, 2mu2e | 26,225 | 26,177 = 99.82% [99.76, 99.87] | 20 | 28 | 2,605 / 2,614 |
| 0.3 cm, 4mu | 52,110 | 51,993 = 99.78% [99.73, 99.81] | 42 | 75 | 5,230 / 5,267 |
| 3 cm, 2mu2e | 26,377 | 26,313 = 99.76% [99.69, 99.81] | 28 | 36 | 2,945 / 2,959 |
| 3 cm, 4mu | 51,920 | 51,783 = 99.74% [99.69, 99.78] | 55 | 82 | 5,983 / 6,014 |
| all | 156,632 | 156,266 = 99.77% [99.74, 99.79] | 145 | 221 | 16,763 / 16,854 |

Per point (`report_2024.txt`, last table) the agreement is 99.31% (3 cm, 2mu2e, 1000 GeV, 0.25 GeV) to 100%.

**Verdicts:**

| group | A: same decision; Lxy bins > 500 | B: reference-removed also removed | C: P(removed given duplicate), P(kept given distinct): reference / ours | D: yields ours / reference | verdict |
|---|---|---|---|---|---|
| 0.3 cm, 2mu2e | 99.82%; 0-0.1 cm 99.80%, 0.1-1 cm 99.85%, 1-10 cm 99.87% | 23,403 / 23,423 = 99.91% [99.87, 99.95] | 99.03 / 99.01%, 90.92 / 90.33% | 4mu 0 / 0; 2mu2e 6,296 / 6,298 (-0.03%) | A, B, C, D met |
| 0.3 cm, 4mu | 99.78%; 0-0.1 cm 99.86%, 0.1-1 cm 99.77%, 1-10 cm 99.81% | 46,460 / 46,502 = 99.91% [99.88, 99.93] | 98.66 / 98.66%, 91.09 / 90.32% | 4mu 8,975 / 8,996 (-0.23%); 2mu2e 83 / 84 (-1.19%) | A, B, C, D met |
| 3 cm, 2mu2e | 99.76%; 0-0.1 cm 99.89%, 0.1-1 cm 99.88%, 1-10 cm 99.79%, 10-30 cm 99.85% | 23,139 / 23,167 = 99.88% [99.83, 99.92] | 98.64 / 98.62%, 90.11 / 89.36% | 4mu 0 / 0; 2mu2e 6,188 / 6,191 (-0.05%) | A, B, C, D met |
| 3 cm, 4mu | 99.74%; 0-0.1 cm 99.89%, 0.1-1 cm 99.75%, 1-10 cm 99.76%, 10-30 cm 99.77% | 45,373 / 45,428 = 99.88% [99.84, 99.91] | 98.44 / 98.44%, 90.86 / 90.24% | 4mu 8,526 / 8,548 (-0.26%); 2mu2e 84 / 84 | A, B, C, D met |

Requirement C per Lxy bin in cm (classes with more than 500 muons), points of P difference ours minus reference:

| group | P(removed given duplicate) | P(kept given distinct) |
|---|---|---|
| 0.3 cm, 2mu2e | 0-0.1: -0.08; 0.1-1: -0.01; 1-10: +0.08 | 0-0.1: -0.82 (665 / 671 of 728); 0.1-1: -0.62 (1,602 / 1,613 of 1,783) |
| 0.3 cm, 4mu | 0-0.1: -0.02; 0.1-1: +0.02; 1-10: 0.00 | 0-0.1: -0.86 (1,263 / 1,275 of 1,401); 0.1-1: -0.70 (3,222 / 3,247 of 3,559) |
| 3 cm, 2mu2e | 0-0.1: -0.12; 0.1-1: -0.05; 1-10: 0.00; 10-30: +0.09 | 0.1-1: -0.44 (608 / 611 of 675); 1-10: -0.92 (1,850 / 1,869 of 2,076) |
| 3 cm, 4mu | 0-0.1: +0.06; 0.1-1: +0.03; 1-10: 0.00; 10-30: -0.14 | 0.1-1: -0.61 (1,204 / 1,212 of 1,322); 1-10: -0.67 (3,758 / 3,786 of 4,174) |

The intervals, the smaller bins and the muons without a generated match (272, 471, 279, 474 per group; 5, 13, 16, 15 of
them with different decisions) are in `report_2024.txt`.

### 2022EE

**Decisions of cut `all`**, selected DSA muons, reference with the corrected segment count:

| group | selected DSA muons | same decision | reference removes, ours keeps | reference keeps, ours removes | kept next to a PF muon: ours / reference |
|---|---|---|---|---|---|
| 0.3 cm, 2mu2e | 26,635 | 26,576 = 99.78% [99.71, 99.83] | 18 | 41 | 2,602 / 2,626 |
| 0.3 cm, 4mu | 52,661 | 52,541 = 99.77% [99.73, 99.81] | 47 | 73 | 5,218 / 5,253 |
| 3 cm, 2mu2e | 26,323 | 26,269 = 99.79% [99.73, 99.85] | 24 | 30 | 2,935 / 2,942 |
| 3 cm, 4mu | 52,679 | 52,583 = 99.82% [99.78, 99.85] | 33 | 63 | 6,153 / 6,185 |
| all | 158,298 | 157,969 = 99.79% [99.77, 99.81] | 122 | 207 | 16,908 / 17,006 |

Per point (`report_2022EE.txt`, last table) the agreement is 99.46% (0.3 cm, 4mu, 1000 GeV, 5 GeV) to 100%.

**Verdicts:**

| group | A: same decision; Lxy bins > 500 | B: reference-removed also removed | C: P(removed given duplicate), P(kept given distinct): reference / ours | D: yields ours / reference | verdict |
|---|---|---|---|---|---|
| 0.3 cm, 2mu2e | 99.78%; 0-0.1 cm 99.81%, 0.1-1 cm 99.81%, 1-10 cm 99.78% | 23,799 / 23,817 = 99.92% [99.88, 99.96] | 99.02 / 99.05%, 91.49 / 90.71% | 4mu 3 / 3; 2mu2e 5,809 / 5,811 (-0.03%) | A, B, C, D met |
| 0.3 cm, 4mu | 99.77%; 0-0.1 cm 99.81%, 0.1-1 cm 99.81%, 1-10 cm 99.85% | 47,035 / 47,082 = 99.90% [99.87, 99.93] | 98.71 / 98.71%, 90.33 / 89.52% | 4mu 8,928 / 8,951 (-0.26%); 2mu2e 76 / 76 | A, B, C, D met |
| 3 cm, 2mu2e | 99.79%; 0-0.1 cm 99.90%, 0.1-1 cm 99.79%, 1-10 cm 99.82%, 10-30 cm 99.93% | 23,148 / 23,172 = 99.90% [99.85, 99.93] | 98.58 / 98.58%, 89.50 / 89.04% | 4mu 0 / 0; 2mu2e 5,635 / 5,636 (-0.02%) | A, B, C, D met |
| 3 cm, 4mu | 99.82%; 0-0.1 cm 99.72%, 0.1-1 cm 99.84%, 1-10 cm 99.85%, 10-30 cm 99.71% | 46,084 / 46,117 = 99.93% [99.90, 99.95] | 98.49 / 98.50%, 90.92 / 90.41% | 4mu 8,619 / 8,648 (-0.34%); 2mu2e 70 / 70 | A, B, C, D met |

Requirement C per Lxy bin in cm (classes with more than 500 muons), points of P difference ours minus reference:

| group | P(removed given duplicate) | P(kept given distinct) |
|---|---|---|
| 0.3 cm, 2mu2e | 0-0.1: +0.04; 0.1-1: +0.05; 1-10: -0.17 | 0-0.1: -0.69 (651 / 656 of 723); 0.1-1: -0.82 (1,659 / 1,674 of 1,824) |
| 0.3 cm, 4mu | 0-0.1: +0.01; 0.1-1: 0.00; 1-10: 0.00 | 0-0.1: -0.74 (1,332 / 1,343 of 1,481); 0.1-1: -0.92 (3,115 / 3,147 of 3,490) |
| 3 cm, 2mu2e | 0-0.1: 0.00; 0.1-1: -0.03; 1-10: +0.01; 10-30: 0.00 | 0.1-1: -0.31 (577 / 579 of 653); 1-10: -0.48 (1,858 / 1,868 of 2,082) |
| 3 cm, 4mu | 0-0.1: +0.06; 0.1-1: +0.02; 1-10: +0.01; 10-30: -0.13 | 0.1-1: -0.50 (1,256 / 1,263 of 1,391); 1-10: -0.48 (3,802 / 3,822 of 4,202) |

The intervals, the smaller bins and the muons without a generated match (258, 472, 245, 407 per group; 9, 23, 7, 10 of
them with different decisions) are in `report_2022EE.txt`.

### What the numbers show beyond the verdicts

- The difference is one-sided on distinct muons. Ours keeps fewer distinct muons than the reference in every group
  and in every Lxy bin of C, in both eras: 0.59, 0.76, 0.75 and 0.62 point per group in 2024, 0.77, 0.81, 0.46 and
  0.51 in 2022EE, and 0.31 to 0.92 point per bin. Summed over the groups it is 0.68 +- 0.08 point in 2024 (of 17,152
  distinct muons 144 are kept only by the reference and 27 only by ours) and 0.64 +- 0.07 in 2022EE (17,312; 130 and
  20), together 0.66 +- 0.05 (errors from the paired counts). The largest bins, 0.92 +- 0.24 point (2024, 3 cm, 2mu2e,
  1-10 cm) and 0.92 +- 0.17 point (2022EE, 0.3 cm, 4mu, 0.1-1 cm), meet the 1.0-point limit as measured, but a true
  difference slightly above it is not excluded in them.
- Duplicates show no preference: removed only by the reference and only by ours are 76 and 70 in 2024, 58 and 72 in
  2022EE.
- The kept muons next to a PF muon are also fewer for ours in every group. Why ours removes these distinct muons was
  not studied here.
- The 4mu yield of the 4mu groups is 0.23 to 0.34% lower for ours (21 to 29 events of 8,548 to 8,996); the 2mu2e
  yields differ by at most 3 events per group.
- Every job of the grid numbers its events run 1, lumi 1, event 1 to N. The files of one point, or of one sample made
  of several jobs, must never be joined on (run, luminosityBlock, event): such a join silently drops all but N
  events (section Bookkeeping).
