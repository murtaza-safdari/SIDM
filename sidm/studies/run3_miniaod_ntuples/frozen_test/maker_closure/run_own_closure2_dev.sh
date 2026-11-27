#!/bin/bash
# own_closure2.py on the six development samples (maker production layout, window scale 20), then two controls that
# must fail: the same maker at window scale 30, and one of the two maker files of a sample left out.
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
T=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen/g2
A=<PROTO_WORK>
cd $T/tmp || exit 2
run() { nice -n 19 python -I own_closure2.py "$1" $T/$2_g2.root "$3"; echo "rc=$?"; }
run S1 S1 $A/r4s1f/S1_production_ws20.root
run s2a s2a $A/condor_r4/out/s2a_production_ws20.root
run s2b s2b $A/condor_r4/out/s2b_production_ws20.root
run Muon0_2024D Muon0_2024D $A/condor_r4/out/Muon0_2024D_production_ws20.root
run Muon_2022D Muon_2022D $A/condor_r4/out/Muon_2022D_h1_production_ws20.root,$A/condor_r4/out/Muon_2022D_h2_production_ws20.root
run Muon0_2023C Muon0_2023C $A/condor_r4/out/Muon0_2023C_h1_production_ws20.root,$A/condor_r4/out/Muon0_2023C_h2_production_ws20.root
echo "== controls (each must end NOT equal, rc=1)"
WS30=$(ls $A/condor_r4/out/Muon_2022D_h1_production_ws30.root $A/condor_r4/out/Muon_2022D_h2_production_ws30.root 2>/dev/null | paste -sd, -)
[ -n "$WS30" ] && run Muon_2022D_control_window_scale_30 Muon_2022D "$WS30"
run Muon_2022D_control_one_file_left_out Muon_2022D $A/condor_r4/out/Muon_2022D_h1_production_ws20.root
echo "OWN CLOSURE 2 DEV END $(date +%H:%M:%S)"
