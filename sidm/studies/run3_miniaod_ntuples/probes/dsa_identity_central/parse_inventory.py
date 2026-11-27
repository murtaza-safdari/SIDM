"""Summarise das_inventory.txt into one CSV row per central 2024 EXONanoAOD TTALPto2Mu dataset.
Usage: python3 parse_inventory.py das_inventory.txt > inventory_2024.csv"""
import sys, re, json
txt = open(sys.argv[1]).read()
blocks = txt.split("\n== ")[1:]
print("sample,parent_aod,aod_nevents,aod_nfiles,aod_on_FNAL_disk,aod_disk_sites,miniaodv6_child,nano_nevents,nano_on_FNAL_disk")
for b in blocks:
    lines = b.splitlines()
    nano = lines[0].strip()
    samp = nano.split("/")[1].replace("TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-","").replace("_TuneCP5_13p6TeV_madgraph-pythia8","")
    par = re.search(r"parent: (\S+)", b).group(1)
    sec = {}
    cur = None
    for l in lines[1:]:
        m = re.match(r"   (children of parent|parent site\(s\)|parent summary|nano site\(s\)|nano summary):", l)
        if m: cur = m.group(1); sec[cur] = []; continue
        if cur and l.startswith("      "): sec[cur].append(l.strip())
    kids = sec.get("children of parent", [])
    mini = [k for k in kids if k.endswith("/MINIAODSIM")]
    psites = sec.get("parent site(s)", [])
    disk = [s for s in psites if not s.endswith("_Tape")]
    ps = json.loads(sec["parent summary"][0])[0]
    ns = json.loads(sec["nano summary"][0])[0]
    print(",".join(map(str, [samp, par.split("/")[2], ps["nevents"], ps["nfiles"], "T1_US_FNAL_Disk" in psites,
        len(disk), ";".join(m.split("/")[2] for m in mini) or "NONE", ns["nevents"], "T1_US_FNAL_Disk" in sec.get("nano site(s)", [])])))
