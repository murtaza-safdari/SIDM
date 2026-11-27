#!/bin/bash
# Re-check from DAS the event counts and sizes used in the sizing (2024 and Run 3 muon data, background MINIAODSIM
# lists of the dataset inventory, ../datasets_and_triggers/), and the T1_US_FNAL_Disk placement of the 2024 muon data at file level.
# Inputs: G5/inputs_from_L/{data,mc}_miniaod.csv (copies of the dataset inventory's results). Output: G5/das/sizing_*.txt
export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
source /cvmfs/cms.cern.ch/cmsset_default.sh > /dev/null
G5=/uscms_data/d3/murtazas/miniaod_probe/G5; cd $G5/das
date > sizing_date.txt
python3 - <<'PY' > sizing_dataset_list.txt
import csv
G="/uscms_data/d3/murtazas/miniaod_probe/G5/inputs_from_L/"
for r in csv.DictReader(open(G+"data_miniaod.csv")):
    if r["pd"] in ("DoubleMuon", "Muon", "Muon0", "Muon1") and r["role"] in ("nominal", "prompt-only"):
        print("data", r["era"], r["dataset"])
for r in csv.DictReader(open(G+"mc_miniaod.csv")):
    if r["role"] == "nominal":
        print("mc", r["era"], "/%s/%s/MINIAODSIM" % (r["pd"], r["processing"]))
PY
: > sizing_das_counts.txt
while read kind era ds; do
  echo "$kind $era $ds $(dasgoclient -query="dataset dataset=$ds | grep dataset.nevents, dataset.size, dataset.nfiles" | tr '\n' ' ')" >> sizing_das_counts.txt
done < sizing_dataset_list.txt
# file-level placement: one file on T1_US_FNAL_Disk per 2024 muon dataset (empty = none found)
: > sizing_fnal_filecheck.txt
for ds in $(grep "^data 2024 " sizing_dataset_list.txt | awk '{print $3}'); do
  f=$(dasgoclient -query="file dataset=$ds site=T1_US_FNAL_Disk" | head -1)
  n=$(dasgoclient -query="file dataset=$ds site=T1_US_FNAL_Disk" | wc -l)
  echo "$ds fnal_disk_files=$n first=$f" >> sizing_fnal_filecheck.txt
done
