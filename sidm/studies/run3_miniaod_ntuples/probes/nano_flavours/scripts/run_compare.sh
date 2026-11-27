#!/bin/bash
# Branch lists and set comparisons against one v2 EXONanoAOD 2024 file (rerun after timing_runs.sh 1).
source /cvmfs/cms.cern.ch/cmsset_default.sh
W=/uscms_data/d3/murtazas/miniaod_probe/E
cd $W/CMSSW_16_0_10/src && eval `scramv1 runtime -sh` && cd $W
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
V2=/store/group/lpcmetx/SIDM/run3_samplegen/outputs_v2/2024/SIDM_BsTo2DpTo4Mu_MBs-100_MDp-0p25_ctau-2p0/SIDM_BsTo2DpTo4Mu_MBs-100_MDp-0p25_ctau-2p0_2024_j000.root
[ -f inputs/v2_4Mu_100_0p25_2p0_j000.root ] || xrdcp -s root://cmseos.fnal.gov/$V2 inputs/v2_4Mu_100_0p25_2p0_j000.root
mkdir -p branches results
python3 scripts/dump_branches.py inputs/v2_4Mu_100_0p25_2p0_j000.root branches/v2_exonano_2024_4Mu_100_0p25_2p0_j000.csv
for n in std_data std_mc exo_data_stripped exo_mc_stripped; do python3 scripts/dump_branches.py out/${n}_r1.root branches/${n}.csv; done
V=branches/v2_exonano_2024_4Mu_100_0p25_2p0_j000.csv
python3 scripts/compare_branches.py --ref $V --test branches/exo_mc_stripped.csv --std branches/std_mc.csv --label "EXO nano on central MiniAOD (MC, DY) vs v2 EXONanoAOD 2024 (MC, signal)" --out results/cmp_exo_mc_vs_v2
python3 scripts/compare_branches.py --ref $V --test branches/exo_data_stripped.csv --std branches/std_data.csv --label "EXO nano on central MiniAOD (data) vs v2 EXONanoAOD 2024 (MC, signal)" --out results/cmp_exo_data_vs_v2
python3 scripts/compare_branches.py --ref $V --test branches/std_mc.csv --label "standard nano on central MiniAOD (MC) vs v2 EXONanoAOD 2024" --out results/cmp_std_mc_vs_v2
for x in data mc; do python3 scripts/content_summary.py out/exo_${x}_stripped_r1.root results/content_exo_${x}_stripped.csv DSAMuon; done
python3 scripts/content_summary.py inputs/v2_4Mu_100_0p25_2p0_j000.root results/content_v2_exonano_4Mu_100_0p25_2p0_j000.csv DSAMuon
python3 scripts/dsa_defaults.py results/cmp_exo_mc_vs_v2.json results/cmp_exo_data_vs_v2.json results/content_exo_added_columns.csv data=out/exo_data_stripped_r2.root mc=out/exo_mc_stripped_r2.root v2=inputs/v2_4Mu_100_0p25_2p0_j000.root | tee results/dsa_defaults.txt
