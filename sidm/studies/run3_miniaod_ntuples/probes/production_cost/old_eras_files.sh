#!/bin/bash
# Task 4: one FNAL-disk file each of 2022 and 2023 22Sep2023 MiniAOD, their event content (muon and track
# collections). Run in the G5 environment (g5env.sh). Output: G5/inputs/old_eras.txt, G5/das/content_*.txt
G5=/uscms_data/d3/murtazas/miniaod_probe/G5; cd $G5
: > inputs/old_eras.txt; : > das/old_eras_files.txt
for spec in "data22 /Muon/Run2022D-22Sep2023-v1/MINIAOD" "data23 /Muon0/Run2023C-22Sep2023_v4-v1/MINIAOD"; do
  set -- $spec
  lfn=$(dasgoclient -query="file dataset=$2 site=T1_US_FNAL_Disk" | head -1); rd=root://cmsxrootd-site.fnal.gov/
  # 2022D 22Sep2023 has no file on T1_US_FNAL_Disk: take a file at T2_US_MIT and the US regional redirector
  # (a first try with an arbitrary file, held at CCIN2P3/DESY only, hung in edmDumpEventContent for 8 minutes)
  [ -z "$lfn" ] && { lfn=$(dasgoclient -query="file dataset=$2 site=T2_US_MIT" | head -1); rd=root://cmsxrootd.fnal.gov/; }
  echo "$1 $rd$lfn" >> inputs/old_eras.txt
  echo "$1 $2 $lfn sites=$(dasgoclient -query="site file=$lfn" | tr '\n' ',') nevents=$(dasgoclient -query="file file=$lfn | grep file.nevents")" >> das/old_eras_files.txt
  edmDumpEventContent $rd$lfn > das/content_$1.txt 2>&1
done
# the 2024 data file for comparison
edmDumpEventContent file:$G5/inputs/data_Muon0_2024F_202d742f.root > das/content_data24.txt 2>&1
for f in das/content_data22.txt das/content_data23.txt das/content_data24.txt; do
  echo "== $f"; grep -i "muon\|standalone\|TrackExtra\|recoTracks\|displaced" $f
done > das/content_muon_track_collections.txt
