#!/bin/bash
# The window rule's signal condition on every development signal sample read so far: the command line is the record.
# usage: run_win_rule.sh OUT.txt [extra LABEL=file ...]
F=/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen
source /uscms_data/d3/murtazas/SIDM/sidm_venv/bin/activate
cd $F || exit 1
OUT=$1; shift
S=s4l/win_s4l_SIDM_BsTo2DpTo
python -I win_rule.py S1=win/win_S1.txt P1=${S}4Mu_MBs-1000_MDp-0p25_ctau-2p0.txt P2=${S}4Mu_MBs-1000_MDp-1p2_ctau-0p96.txt \
  A=${S}4Mu_MBs-1000_MDp-0p25_ctau-0p2.txt 22=sigaux/win_era_2022.txt 22EE=sigaux/win_era_2022EE.txt 23=sigaux/win_era_2023.txt \
  23BPix=sigaux/win_era_2023BPix.txt 24=sigaux/win_era_2024.txt "$@" > win/$OUT 2> win/${OUT%.txt}.err
echo "exit $? $(date +%H:%M:%S) args: $*" >> win/${OUT%.txt}.err
cat win/$OUT
