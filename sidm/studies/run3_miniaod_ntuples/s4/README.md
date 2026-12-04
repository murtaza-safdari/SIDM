# miniaod_s4: 2024 signal points with AODSIM, MINIAODSIM and EXONanoAOD kept

Same events in three tiers, for the MiniAOD-to-ntuple study. Eight 2024 points, 5 chunks of 500 events each
(JOBIDX s000..s004), 40 jobs. The files of `run3_signal_validation/` named below belong to the signal-production
study on the branch `run3-signal-validation`, which is not in main yet.

- `chain_job_keep_tiers.sh`: copy of `run3_signal_validation/v2_census/production/chain_job_v2.sh`. The only change
  is a mode `TEST=2` (8th argument): as `TEST=1` (step 4 writes MINIAODSIM next to the EXONano EDM file), and the
  AODSIM is uploaded (`up`, xrdcp `--posc` plus size check) before it is deleted. All three go to
  `miniaod_study/<era>/<NAME>/`, never under `outputs_v2/`. Generator, releases, global tags, premix library
  and step options are those of the production copy.
- `s4.sub`: plain submit file derived from `production/prod_v2_2024.sub` (same resources and container), with
  `max_retries = 2`, `priority = 15`, `+SIDMCampaign = "miniaod_s4"`. Its queue rows list the points and chunks.
- `check_s4.sh [CLUSTER] [SCHEDD]`: read-only. Per point and chunk, the sizes of the three files on EOS
  (`-` = absent) and the condor state (condor_q, then condor_history). Defaults to the submitted cluster.

Points (names as in `production/points_all.txt`): `4Mu_200GeV_1p2GeV_48p0mm`, `4Mu_500GeV_0p25GeV_4p0mm`,
`4Mu_500GeV_5p0GeV_80p0mm`, `4Mu_1000GeV_0p25GeV_2p0mm`, `4Mu_1000GeV_1p2GeV_0p96mm`,
`4Mu_1000GeV_5p0GeV_40p0mm`, `2Mu2E_500GeV_1p2GeV_19p0mm`, `2Mu2E_1000GeV_0p25GeV_2p0mm`: the extremes of
collimation (MDp 0.25 against 5 GeV at MBs 500 and 1000 GeV) and long lifetimes, so that muons beyond the
tracker are well populated.

Output layout, under `root://cmseos.fnal.gov//store/group/lpcmetx/SIDM/run3_samplegen/miniaod_study/2024/<NAME>/`:

    <NAME>_2024_<JOBIDX>_AODSIM.root
    <NAME>_2024_<JOBIDX>_MINIAODSIM.root
    <NAME>_2024_<JOBIDX>.root            (flat EXONanoAOD)

A chunk is complete when the nano file is there: it is uploaded last, after the sanity check (event count equal
to GEN-SIM, required branches). An AODSIM without its nano means the job failed after step 4.

Submitted 2026-11-24 as cluster 5084431 on lpcschedd4.fnal.gov, from a directory holding `s4.sub` and
`chain_job_keep_tiers.sh` plus empty `logs/`, `cksum/`, `faillog/` (`condor_submit s4.sub`).

Check: `bash check_s4.sh` (exit 0 when all 40 jobs are found in condor_q or condor_history).

## State when the study was written up (2026-11-24 to 27)

- The 40 jobs were still idle in the queue, so no output of this submission enters the test of
  `../frozen_test/`. The six collimated development files and the five test files of that test were made with
  the same job script run on an interactive node (`../frozen_test/signal_chain/`, 200 events per file, file
  indices L000 to L002).
- The 40 jobs and the 12 of a second submission (one thread, chunks h000 to h002 of 200 events at four of the
  points) completed afterwards with exit code 0 (read on 2026-11-27): 40 chunks of 500 events and 12 of 200,
  22,400 events over eight points, each with AODSIM, MINIAODSIM and EXONanoAOD, in the output directory named
  above, next to the 11 interactive files.
- The MINIAODSIM this chain writes comes from a CMSSW_16_0_10 job whose process is already called `NANO`. A
  second job that reads it, such as our producer in `../cmssw/`, needs another process name
  (`make_nano_job.py --process-name SIDMNANO`).
- Comments at the top of `chain_job_keep_tiers.sh` are those of the production script it was copied from: they
  name `chain_job_v2.sh` and say that only the EXONanoAOD file is kept. In mode `TEST=2` all three tiers are
  kept, as described above. The script itself is unchanged so that it stays the file the jobs ran.
- `s4.sub` takes the proxy from the environment variable `X509_USER_PROXY`; the submission named a file.
