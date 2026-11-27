#!/bin/bash
# Information only, after the test: tables of the differing muons of the two 2022-23 test samples, the split by
# cause, and the PF outer-direction comparison. Object level on data.
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
cd /uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen/g2/tmp
for t in T22F T23D; do for d in G2 G; do
  nice -n 19 python -I slots_files.py $t $d > slots_${t}_${d}.txt 2> slots_${t}_${d}.err; echo "$t $d rc=$? $(date +%H:%M:%S)"
done; done
nice -n 19 python3 -I cause_split.py slots_T22F_G2.txt slots_T22F_G.txt slots_T23D_G2.txt slots_T23D_G.txt slots_T24I_G2.txt slots_T24I_G.txt slots_T1000_G.txt > cause_split.txt 2>&1; echo "split rc=$?"
nice -n 19 python -I pf_outer_medians.py Muon_2022D T22F Muon0_2023C T23D > pf_outer_medians.txt 2>&1; echo "medians rc=$?"
echo "CAUSES END $(date +%H:%M:%S)"
