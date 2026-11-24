# miniaod_s4: 2024 signal points with AODSIM, MINIAODSIM and EXONanoAOD kept

Same events in three tiers, for the MiniAOD-to-ntuple study. Eight 2024 points, 5 chunks of 500 events each
(JOBIDX s000..s004), 40 jobs.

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
