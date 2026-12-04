# Test of the rebuilt cross-cleaning columns, with the definition committed in advance

This directory holds the test whose results are summarised in section 3 of the [study README](../README.md):
the evaluation code exactly as it was run, the sample lists, the jobs that made the references, and every result
file. Nothing here is needed to make ntuples; our producer is in [`../cmssw/`](../cmssw/README.md).

## Names used by the tools and in the result files

| name | meaning |
|---|---|
| reference, `ref` | the cross-cleaning columns of an AOD-level producer: stored EXONanoAOD or LLPNanoAOD columns, or the same algorithm run on the AOD of the events (`DSAMuonMA_ref_*`, `MuonMA_*` tables). On our 2024 signal the stored `nSegments` is replaced by `nDTSegments + ceil(trkNumCSCHits / 6)` (`--ref-nseg-ceil6`), because the central producer stores twice the DT count |
| `frozen G`, `G` | the fixed-window definition: a PF muon's segment match is shared when the propagated DSA track passes within abs(dx) < 3 cm and abs(dy) < 5 cm; producer commit 2da1fcd0 |
| `successor`, `G2` | the pT-scaled-window definition (scaled windows below): the same with both windows multiplied by max(1, 20 GeV / pT of the DSA muon) |
| cut `all` | the DSA cross-cleaning cut of `sidm/definitions/cuts.py`, re-implemented in `g_vs_ref.py::decide` (phi difference wrapped; the pair (-5, -5) read as no direction) |
| selected | DSA muon with pT > 10 GeV, abs(eta) < 2.4, displaced ID |
| good PF muon | loose ID, pT > 5 GeV, abs(eta) < 2.4, more than three DT plus CSC hits |
| near | a good PF muon within dR < 0.4 of the DSA muon |

Sample tags:

| tag | sample | reference |
|---|---|---|
| `TP1`, `TP2` | 2024 signal, 4mu, m(Bs) 1000 GeV, m(Zd) 1.2 GeV, ctau 0.96 mm, files L001 and L002, 200 events each | EXONanoAOD of the same production job |
| `TA1`, `TA2` | 2024 signal, 4mu, 1000 GeV, 0.25 GeV, 0.2 mm, files L001 and L002 | same |
| `TB1` | 2024 signal, 2mu2e, 1000 GeV, 0.25 GeV, 0.2 mm, file L001 | same |
| `T1000` | central TTALPto2Mu, ctau 1000 mm, m(ALP) 7 GeV, run 1, lumi sections 746, 752, 753, 775 | the AOD-based producer run on the AODSIM, four jobs |
| `T24I` | data, Muon0 Run2024I, run 386604, lumi section 223 | the AOD-based producer run on the AOD, four jobs split by event offset |
| `T22F` | data, Muon Run2022F, one file of the private LLPNanoAOD and the central MiniAOD of the same events | stored LLPNanoAOD columns |
| `T23D` | data, Muon0 Run2023D, three files | stored LLPNanoAOD columns |

One of the three reference files of `T23D` (`output_347.root`) was written again at its site after its DBS record
was made: size and checksum differ from DBS, and its modification time is 23 days after that of the two other
files (`../probes/llpnano_2022_2023/README.md`, Caveats). It holds the 9,917 events DBS lists, and the pair has
29,836 events on each side, none on one side only. What changed in the file is not known.

Tags without a leading `T` are development samples: they were used to choose the definition and are quoted as
such. Their job lines are in `samples/jobs_dev.txt` and `samples/jobs_dev2.txt` (those of `PB`, `PC` and `PD`
were not kept as a list), and the signal points in `samples/follow_dev.txt`.

| tag | sample |
|---|---|
| `S1` | 2024 signal, 4mu, m(Bs) 200 GeV, m(Zd) 1.2 GeV, ctau 4.8 mm, 300 events (the sample of `../probes/dsa_identity_signal/`) |
| `P1`, `P2`, `PA`, `PD` | 2024 signal, 4mu, file L000 of the points 1000 GeV / 0.25 GeV / 2.0 mm, 1000 / 1.2 / 0.96 mm, 1000 / 0.25 / 0.2 mm and 500 / 0.25 / 4.0 mm |
| `PB`, `PC` | 2024 signal, 2mu2e, file L000 of the points 1000 GeV / 0.25 GeV / 0.2 mm and 1000 / 0.25 / 2.0 mm |
| `era_2022`, `era_2022EE`, `era_2023`, `era_2023BPix`, `era_2024` | one 200-event test file per era of the signal production, 4mu, 200 GeV, 1.2 GeV, 4.8 mm |
| `s2a`, `s2b` | central TTALPto2Mu, m(ALP) 7 GeV, ctau 100 mm (3,973 events) and 1000 mm (4,178 events, other lumi sections than `T1000`) |
| `Muon_2022D`, `Muon0_2023C` | data, one pair each of private LLPNanoAOD and central MiniAOD of the same events |
| `Muon0_2024D` | data, Muon0 Run2024D, run 380624, lumi sections 616 and 617; the AOD-based producer run on the AOD |

## Requirements, fixed before the test

| name in the reports | requirement | not met without failing | fail |
|---|---|---|---|
| `G3a` | the decision of cut `all` agrees with the reference for at least 99% of the selected DSA muons of a signal sample, and for at least 98% in every Lxy bin holding more than 500 muons | 95 to 99% | below 95% |
| `G3b` | at least 99% of the muons the reference removes are also removed (prompt-muon samples) | 95 to 99% | below 95% |
| `G3d` | generator truth: P(removed, given duplicate) and P(kept, given distinct) are not more than 1.0 point below the reference, per sample and per generated-Lxy bin with more than 500 muons. A duplicate is a selected DSA muon matched to the generated muon of a good PF muon | not met | |
| `G3e` | `G3a` and `G3b` read on central TTALPto2Mu ctau 1000 mm and on the 2024 data pair, with the definition fixed | as above | as above |
| `G3f` | N = selected DSA muons kept by the cut and near a good PF muon; N(definition) / N(reference) at most 1.10. Not evaluated when N(reference) is below 100 | 1.10 to 1.5 ("band") | above 1.5 |
| `G4` | processor yields of the 4mu and 2mu2e channels within 2% of the reference, per signal sample | outside 2% | |

On the collimated signal files `G3b` and `G3f` are printed as information (a prompt-muon requirement, and fewer than
100 muons per file). On `T22F` and `T23D` the requirements are `G3b` and `G3f`; the agreement was registered as
information. On `T24I` the agreement is read against 99%, like `G3a`.

Rule for choosing between the two definitions, also fixed beforehand. The scaled windows are proposed if (a) on no
requirement and no test sample (for the collimated files: on no file and not on the pooled reading) their verdict
is worse than that of the fixed windows read on the same muons, with the order met, then not met without
failing, then fail ("not evaluated" and "no events" are not verdicts); and (b) summed over the three test data
pairs, N(fixed) - N(scaled) of `G3f` is larger than twice its uncertainty, the uncertainty being the square root
of the number of muons counted in one of the two and not in the other. Otherwise the fixed windows stay.

## Order of events (2026-11-24; times are US Central, as in the cluster logs)

1. Fixed windows committed (2da1fcd0) after tuning on `S1` and on one job of TTALPto2Mu ctau 100 mm.
2. First pass of the fixed windows, definition unchanged: the samples used for tuning, one signal file of each
   of the other four eras (`era_*`), and two of the four 2022-23 data pairs. `Muon_2022D`: 210 kept muons near a
   good PF muon against 180 in the reference, ratio 1.167. `Muon0_2023C`: 262 against 236, ratio 1.110. `G3b` is
   met on both and `G3f` is in the band on both. The other two pairs (`Muon_2022F`, `Muon0_2023D`) were then held
   back unread for the next definition, which is a registered deviation from the plan to read all four with the
   fixed windows. The long-lifetime simulation (`s2b`), the 2024 data pair `Muon0_2024D` and the first file of
   each of six collimated signal points (`P1`, `P2`, `PA` to `PD`) were read with the fixed windows after that and
   then served as development samples.
3. Window rule studied on the development samples (`window_rule/`), with the candidates and the order of the
   criteria written down before the collimated points were read. The rule was amended once while those points
   were being read (16:15, before three of the six had been opened): at most max(1, 0.25% of the selected muons)
   more disagreements than the fixed windows per sample; the chosen combination of window and PF direction has to
   meet the signal condition itself; and the signal, TTALPto2Mu and 2024I test files of step 5 were named. At
   16:35 an arithmetic error in a written expectation was corrected, and how a direction estimator is confirmed
   was written down before it was applied to the third data pair. Two candidates kept the agreement on every
   signal sample: (3 cm x 5 cm) x max(1, 20 GeV / pT), and a form widened in y only. On the three development
   data pairs the scaled form left the fewest kept muons near a good PF muon: 551 against 512 in the reference,
   570 for the y-only form, 579 for the fixed windows.
4. 17:32: scaled windows fixed, with the 13 tools of `tools/` (sha256 in `tools.sha256`), the thresholds above, the
   sample list and the rule. Before this, the two 2022-23 test pairs had been processed by fixed-window jobs
   whose output was never read, and they had been read at 12:43 and 12:52 by the column comparison of
   `../probes/llpnano_2022_2023/README.md`, part `same_event/` (DSA columns, tables of the reference's own
   decision, availability of the PF muons' segments). No count of either definition on a test sample existed.
5. Test samples read with the committed tools, in this order (`results/done.txt`): `TP1` and `TA1` (17:40), `TB1`
   (18:01), `T23D` (18:11), `T22F` (18:16), `TP2` (18:17), `TA2` (18:35), `T1000` (19:04), `T24I` (19:46). The
   results come from these readings. The 13 checksums were verified after the last one. The files were read
   again later, to verify the numbers and for the studies made after the test (differing muons, Lxy bins,
   comparison of our producer with the evaluator).
6. Final report: `results/report_test_final.txt`.

The reference jobs of `T1000` and `T24I` were submitted to condor and, because the queue did not move, also run
on the interactive nodes with the same sandbox, job script and configurations (`reference_jobs/`). The rule,
written down while no reference file existed: per job the condor output is used if it exists when the sample is
read, otherwise the local one. Used: `T1000` jobs 746, 753, 775 local and 752 condor; `T24I` jobs 0 and 2 local,
1 and 3 condor (`samples/refs_used.txt`). Six of the eight jobs have both outputs in the end (`T24I` jobs 1 and 3
never ran locally), and each pair was compared (`results/reference_condor_vs_local/`): the same events in the same
order, and no difference in any cross-cleaning decision. The seven to nine branches that differ per job are
machine-learning outputs (DeepMET, tau and jet taggers) at the level of 1e-3 relative or below.

## How the test is run

All steps ran on cmslpc in CMSSW_16_0_10 and the analysis python environment. The diagnostic build of our producer
was made on el9_amd64_gcc13 (`build/build_snapshot_diag.txt`); the AOD reference jobs ran in an el8 image
(`reference_jobs/run_job.sh`).

1. `ALLOW_RESERVED=1 tools/run_diag2.sh < samples/jobs_test*.txt` runs the diagnostic build of our producer (commit
   d8734740: fixed windows plus an auxiliary table with one row per DSA muon, PF muon and segment match, holding
   the chamber and the distances dx, dy of the propagated track) on the MiniAOD of each sample and writes
   `out/<TAG>_diag.root`. A job line gives the tag, simulation or data, the era, the global tag, the threads, the
   input file and, where needed, the process name and the lumi sections. Without `ALLOW_RESERVED` the script
   refuses the test samples. The configuration is assembled by `tools/mk_lean_cfg.sh`, and the build is described
   in `build/`. The tools need the producer as built at that commit: `mk_lean_cfg.sh` calls `add_lean_tables`, which
   later commits of the producer replace by `add_production_tables`.
2. `tools/run_g2.sh TAG [TAG ...]` runs `g2_make.py` (rebuilds the shared counts from the auxiliary table with the
   window as a parameter, refuses a file whose stored fixed-window columns it cannot reproduce exactly, and writes
   both definitions to `<TAG>_g2.root`), then `g_vs_ref.py` for each definition against the reference line of the
   sample in `samples/refs.txt`. The last line of a tag counts: for `T1000` and `T24I` the first line, written when
   the test started, names the condor outputs, and the second, appended when the sample was read by `mk_refs_line.sh`, names
   the files that were used (`samples/refs_used.txt`).
3. `tools/run_g2_follow.sh LIST` (one line per sample: tag, processor sample name, year, reference file) runs
   `truth_g3d.py` for both definitions and the processor: the reference through `run_proc_alias.py`, the two
   definitions through `run_proc_g2.py`, compared by `cmp_coffea.py`. Simulation only: the lists of this test hold
   no data sample, and no event selection was run on data. The guards in the two wrappers are narrower than that
   (`run_proc_alias.py` refuses remote data paths, `run_proc_g2.py` the data tags of this test by name).
4. `tools/g2_report.py --group NAME KIND TAG ...` prints the tables. The final report was made with
   `--group test_coll sim TP1 TA1 TB1 TP2 TA2 --group test_ttalp sim T1000 --group test_data data T22F T23D T24I
   --group test_data24 data99 T24I`.

`tools/g2_check.py` is the check of the evaluator made before the test: on the 17 development samples the decisions
read from its output files equal those of the study script that chose the window (`results/g2_check_dev17.txt`).

The tools are the files that were run, byte for byte, so they hold the absolute paths of the area they ran in
(`/uscms_data/d3/murtazas/miniaod_probe/verify/`). To run them elsewhere they have to be copied and the paths
changed, which changes their checksum. In the other scripts of this directory three paths of the producer's
development area are replaced by `<PROTO_WORK>`, `<PROTO_AREA>` and `<MAKER_WORKTREE>`; paths into the area above
are left as they were.

One of the tools (`tools/g2_report.py`) and three scripts (`signal_chain/run_s4_local3.sh`,
`window_rule/win_rule.py`, `window_rule/succ_sum.py`) cite `D1_design.md`. That is the dated note in which the
requirements and the rule of the section "Requirements, fixed before the test" were written down before the test
files were opened. It is not part of the repository; that section gives what it fixed. Its times are Pacific,
two hours behind the Central times used here.

Inputs that are not in this directory and stay on cmslpc: the CMSSW_16_0_10 areas (the diagnostic build of
our producer, and the area of the reference jobs with its sandbox and base configurations), the analysis python
environment, the `sidm` package with the patch listed in `build/pkg_provenance.txt`, the local copies of the
MiniAOD and LLPNanoAOD files named in `samples/`, and the signal files made by `signal_chain/`.

## Contents

| path | content |
|---|---|
| `tools/`, `tools.sha256` | the 13 tools as committed before the test, and their checksums |
| `samples/` | job lines of the diagnostic build per sample, reference lines, the references actually used |
| `build/` | build of the diagnostic version of our producer, checksums of the built area, the scripts that ran it |
| `reference_jobs/` | the AOD-based reference jobs of `T1000` and `T24I`: submit file, job script, configuration differences, local runner, waiters |
| `signal_chain/` | the chain that made the collimated signal files with AODSIM, MINIAODSIM and EXONanoAOD of the same events: job script, the three local runners (job indices L000 to L002; the condor jobs of `../s4/` had not started), and `done.txt` with exit code, checksum and size of the 11 runs. The job script is the same file as `../s4/chain_job_keep_tiers.sh`. The MINIAODSIM of this chain carries the process name `NANO` |
| `window_rule/` | the study on development samples that selected the scaled windows |
| `results/report_test_final.txt` | the final report over all test samples |
| `results/report_dev_*.txt`, `g2_check_dev17.txt` | the same reports on the development samples |
| `results/per_sample/` | per sample and definition: the comparison with the reference (`g_vs_ref_*.json`), the muons that differ (`*_discordant.txt`), the truth tables (`truth_g3d_*.json`), the evaluator log (`g2_make_*.txt`) |
| `results/discordant_muons/` | every differing muon of `T1000` and `T24I` with the shared counts and directions of both sides, and the cause. Added after the test: the same tables for `T22F` and `T23D`, the split of their differing muons by cause (`cause_split.py`, `cause_split.txt`), and the difference between the PF outer directions of the AOD-based and the rebuilt columns (`pf_outer_medians.py`, `pf_outer_medians.txt`) |
| `maker_closure/` | made after the test: our producer's production layout (window scale 20) compared with the evaluator of `tools/` (script, runners, logs; see below) |
| `out_of_sample/` | read after the test, for information only: the 52 condor jobs of the signal production through the same tools (lists, driver, pooled report, Lxy bins; last section) |
| `results/reference_condor_vs_local/` | comparison of the two copies of a reference job |
| `results/g3a_lxy_bins.py`, `g3a_lxy_bins.txt` | the Lxy-bin clause of `G3a`, read after the test from the truth tables |
| `results/done.txt`, `follow_done.txt`, `wait_*.log` | exit codes and times of the runs |

## Reading the outcome

For the scaled windows nothing fails, and four results fall between pass and fail ("not met without failing" in
the table of requirements): `TA1` `G3d` (92 of 101
distinct muons kept, reference 94), `TA1` and `TP2` `G4` in the 4mu channel (22 against 23 and 33 against 32
events), and `T22F` `G3f` (386 / 345 = 1.119 +- 0.024). For the fixed windows the same four, and `TB1` `G3a`
(162 of 164, 98.78%).

`G4` compares the two sets of columns and nothing more. In every processor run of the test the electron
identification `MVANonIsoWPL` of the lepton-jet sources was skipped with a warning (Run 3 NanoAOD has no
`Electron_mvaFall17V2noIso_WPL`), and the objects `bs`, `met` and `rho_PFIso` were not built (`BS`, `MET` and
`fixedGridRhoFastjetAll` are absent or named otherwise). No other cut was skipped. The reference and the rebuilt
columns were treated alike, so the comparison stands, but the yields are not those of the search selection on
Run 3. The processor logs are not kept here.

The report does not print the Lxy-bin clause of `G3a`. `results/g3a_lxy_bins.py`, written after the test, reads it
from the truth tables (truth-matched muons, generated Lxy): it applies to three bins of `T1000` (0 to 0.1 cm: 1028
of 1028; 0.1 to 1 cm: 541 of 541; 110 to 300 cm: 861 of 864 = 99.65%) and to no single collimated file, and the
numbers are the same for the two definitions. With the five collimated files added together one bin exceeds 500
muons (10 to 30 cm: 522 of 525 = 99.43%); the lowest bin of that sum is 30 to 60 cm with 288 of 293 = 98.29%.

Rule: (a) holds on all 33 results that have a pass or fail (35 were registered; `TB1` has no 4mu events and
`G3f` is not evaluated on `T24I`), and the scaled windows are better on one (`TB1` `G3a`). (b) holds: N of `G3f`
falls from 796 to 759, with 37 muons in the fixed-window count only (23 on `T22F`, 12 on `T23D`, 2 on `T24I`) and
none in the scaled-window count only, against twice the uncertainty of 12.2. The rule has two limits. Condition (b) is met by any wider window that removes five more muons, so it does not show that
the extra removals are right; that they are is suggested by the reference, which removes 35 of the 37.
Condition (a) mostly tests that the wider windows lose no agreement. On data a wider window cannot do worse on
`G3b` or `G3f`. On simulation it could also have lost on `G3d` (fewer distinct muons kept) or on `G4`, but there the
two definitions differ on one muon of 5,447 (`TB1` event 36, which the reference removes as well), so neither was
in play.

The expectations written down before the files were read were not all met. The collimated files show 1 to 3
disagreements per file where at most one was expected. Of the four data ratios (two definitions, two samples)
three fall outside the interval written down beforehand, on both sides. For the scaled windows that interval was
1.05 to 1.11, which contains 1.055 (2023D) and not 1.119 (2022F); by the counts written next to it (366 to 383
on 2022F, 310 to 324 on 2023D) both counts, 386 and 308, are outside. The two forms of that expectation did
not agree with each other. Expectations are not requirements.

## Our producer's production layout against the evaluator (after the test)

The decisions of the test come from `tools/g2_make.py`, which applies the window to the distances stored in the
diagnostic table. Our producer writes the same definition directly, in its production layout (`windowScalePt = 20`,
standard column names). `maker_closure/own_closure2.py` compares the two on the same events: the event lists,
the DSA and PF muon kinematics, the five slots with their indices, `nSegments`, the outer directions and the
side of `dR_outer` relative to 0.1. It exits with status 1 on any difference, events present on one side only
included.

Of these columns the evaluator recomputes the slots offline. Its `nSegments` and its outer directions are the
columns of the diagnostic build of our producer (commit d8734740), copied; for them the comparison is between two
builds of the producer's code, the diagnostic one used in the test and the production one.

On six development samples (`maker_closure/own_closure2_dev.log`) every event is joined and none of 182,643 DSA
muons differs. Two control runs, which check that the comparison does find differences, end with status 1:
`Muon_2022D` made with a window scale of 30 (1,257 muons differ, 207 of them selected), and the same sample with
one of its two output files left out (11,032 events
missing).

On the nine test samples, run through the production layout after the test (`maker_closure/own_closure2_test.log`;
the two data inputs in four and three parts): 88,120 events, all joined, 269,422 DSA muons, none differing in a
slot or in `nSegments`, and none of 555,858 (DSA muon, slot) pairs on the other side of 0.1 in `dR_outer`. This
comparison is not one of the registered requirements.

On the four 200-event signal files of 2022 to 2023BPix (development files; `maker_closure/own_closure2_era.log`),
made through the job script with the `*_sidmchain` settings: 800 events, all joined, 3,326 DSA muons, none differing
in a slot or in `nSegments`, and none of 11,116 pairs on the other side of 0.1.

`maker_closure/own_checks/` holds two further comparisons on our producer's outputs: each `*_central` setting
for 2022-23 simulation against central NanoAODv15 of the same events (`DY*.txt`, differences per branch), and the two
data test samples made with the two global tags (`T22F_tags.txt`, `T23D_tags.txt`, `conddb_diff_v5_v8.txt`).

## The condor jobs of the signal production (read after the test, for information only)

The condor jobs of the signal chain (`../s4/`) had not run when the test was made, and the test plan named their
outputs as extra files to be read afterwards, for information only. They completed later: 52 jobs, 22,400 events over
eight 2024 signal points. None of these events was used to choose or to test the definition; four of the points
have the parameters of files that were (the first, third and seventh of development files, the fourth of two test
files). On 2026-11-27 the job outputs were read with the 13 tools unchanged (`out_of_sample/run_oos.sh` checks their
checksums first), each against the EXONanoAOD of the same job with the corrected segment count, and pooled per
point. How they would be read, and what was expected, was written down before any of them was read. The outcome
does not enter the choice between the two definitions.

| channel, m_XX, m_Zd [GeV], ctau [mm] | events | selected DSA muons | same decision, fixed windows | same decision, scaled windows | 4mu events (reference, fixed, scaled) | 2mu2e events |
|---|---|---|---|---|---|---|
| 2mu2e, 1000, 0.25, 2.0 | 3,100 | 1,417 | 1,413 (99.72%) | 1,413 (99.72%) | 0, 0, 0 | 42, 42, 42 |
| 2mu2e, 500, 1.2, 19 | 2,500 | 1,586 | 1,579 (99.56%) | 1,579 (99.56%) | 0, 0, 0 | 46, 46, 46 |
| 4mu, 1000, 0.25, 2.0 | 3,100 | 2,875 | 2,864 (99.62%) | 2,864 (99.62%) | 22, 22, 22 | 14, 14, 14 |
| 4mu, 1000, 1.2, 0.96 | 2,500 | 4,836 | 4,811 (99.48%) | 4,813 (99.52%) | 501, 498, 496 | 20, 20, 20 |
| 4mu, 1000, 5.0, 40 | 2,500 | 2,896 | 2,889 (99.76%) | 2,888 (99.72%) | 61, 60, 60 | 6, 6, 6 |
| 4mu, 200, 1.2, 48 | 2,500 | 3,271 | 3,266 (99.85%) | 3,265 (99.82%) | 99, 99, 99 | 0, 0, 0 |
| 4mu, 500, 0.25, 4.0 | 3,100 | 3,816 | 3,805 (99.71%) | 3,806 (99.74%) | 80, 79, 79 | 11, 11, 11 |
| 4mu, 500, 5.0, 80 | 3,100 | 4,116 | 4,102 (99.66%) | 4,102 (99.66%) | 102, 102, 102 | 10, 10, 10 |
| all | 22,400 | 24,813 | 24,729 (99.66%) | 24,730 (99.67%) | 865, 860, 858 | 149, 149, 149 |

Against the requirements, per point and for both definitions:

- The agreement requirement (`G3a`) is met on every point. Each of the 52 job outputs is above 99% (the lowest has 231 of 233), and every Lxy bin
  with more than 500 muons agrees at 99.3% or better (`out_of_sample/oos_lxy_bins.txt`; the first point has no
  such bin).
- The generator-truth requirement (`G3d`) is met on every point.
- The yield requirement (`G4`) is within 2% in every channel that has events. The largest relative difference is 60 events against 61 at
  the fifth point. Summed over the points the 4mu yield is 860 (fixed) and 858 (scaled) against 865, and most of
  that difference is at the fourth point.
- For information: the fraction of reference-removed muons that are also removed (`G3b`) is below its 99% line at
  the second point for both definitions (437 of 442, 98.87%) and above it elsewhere; the ratio of kept muons near
  a good PF muon (`G3f`) lies between 0.979 and 1.000.
- The two definitions differ on 13 of the 24,813 muons, all kept by the fixed windows and removed by the scaled
  ones (4, 3, 1, 1 and 4 at the last five points).

Of the expectations written down beforehand, two held: agreement above 99% on every point, and yields within 2%
wherever a channel has more than 50 events. Three did not. The agreement was expected near 99.4% at the three
points with m_Zd 0.25 GeV and at 99.7% or more elsewhere; it is 99.6 to 99.7% at the former and 99.5 to 99.9% at
the latter. The muons on which the definitions differ were expected mostly at the 200 GeV point; they are mostly
at the fourth and the last. And four points have fewer selected muons than the 3,000 expected.

The report per job (330 kB) stays on the cluster; `out_of_sample/report_oos_pooled.txt` holds its pooled lines
as printed, extracted by `oos_pooled.py`. `oos_chunks.txt` names the job outputs, `oos_jobs_*.txt`, `oos_refs.txt` and
`oos_follow_*.txt` are the input lines given to the tools, and `oos_run.log` has the times and exit counts.
