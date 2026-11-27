#!/usr/bin/env python3
"""Write samples.json: per pair the private and central LFNs, runs and lumi sections, common events, local copies.

Usage (cmslpc, after cmsset_default.sh, X509_USER_PROXY set; python3 of the system):
  assemble_samples.py OUT.json
Reads das/pick_<pair>.json (pick_pairs.py), results/compare_<pair>.json (compare_rc.py), and queries DAS for the
size, event count and adler32 of every private file; computes adler32 of the local copies in nano/ (xrdadler32).
"""
import json
import os
import subprocess
import sys

PAIRS = ["Muon_2022D", "Muon_2022F", "Muon0_2023C", "Muon0_2023D"]
PRIVATE_PARENT = {  # DAS `parent dataset=... instance=prod/phys03`, das/private_provenance.txt (2026-11-24)
    "Muon_2022D": "/Muon/lrygaard-LLPminiAODv1_Run2022D-27Jun2023-v2-38ef38690661ea445a2643bbff3790b7/USER",
    "Muon_2022F": "/Muon/lrygaard-LLPminiAODv1-1_Run2022F-PromptReco-v1-d28583fd5c19cd9d96cc0a9145178f7d/USER",
    "Muon0_2023C": "/Muon0/lrygaard-LLPminiAODv1-1_Run2023C-PromptReco-v4-905bc08224124a8af93cb10065c39aca/USER",
    "Muon0_2023D": "/Muon0/Run2023D-PromptReco-v1/AOD",
}
REDIRECTOR = {"Muon_2022D": "root://cmsxrootd.fnal.gov/", "Muon_2022F": "root://xrootd-cms.infn.it/",
              "Muon0_2023C": "LFN through the FNAL site-local catalog, which fell back to root://cmsxrootd.fnal.gov/ "
                             "(second run of run_pick.sh with an empty redirector; logs/pick_Muon0_2023C.log)",
              "Muon0_2023D": "root://xrootd-cms.infn.it/"}


def das_file(lfn, phys03):
    q = f"file={lfn}" + (" instance=prod/phys03" if phys03 else "")
    out = json.loads(subprocess.run(["dasgoclient", f"-query={q}", "-json"], capture_output=True, text=True,
                                    check=True).stdout)
    f = [f for x in out for f in x.get("file", []) if f.get("size")][0]
    return {"size": f["size"], "nevents": f["nevents"], "adler32": f.get("adler32")}


def main():
    out = {}
    for p in PAIRS:
        pick = json.load(open(f"das/pick_{p}.json"))
        cmp_path = f"results/compare_{p}.json"
        cmpr = json.load(open(cmp_path)) if os.path.exists(cmp_path) else {}
        priv = []
        for lfn in pick["pick_private"]:
            t = lfn.split("/")
            local = f"nano/{p}__{t[-3]}_{t[-1]}"
            d = das_file(lfn, True)
            ad = subprocess.run(["xrdadler32", local], capture_output=True, text=True).stdout.split()[0]
            priv.append({"lfn": lfn, "local_copy": local, "das": d, "local_adler32": ad,
                         "local_size": os.path.getsize(local), "checksum_matches_das": ad == d["adler32"],
                         "lumis": pick["candidates"][lfn]["lumis"]})
        mini = [{"lfn": lfn, "das": das_file(lfn, False)} for lfn in pick["pick_mini"]]
        lumis = pick["pick_lumis"]
        out[p] = {
            "private_dataset": pick["private_dataset"], "private_dbs_parent": PRIVATE_PARENT[p],
            "mini_dataset": pick["mini_dataset"], "mini_dbs_parent": pick["aod_dataset"],
            "private_files": priv, "mini_files": mini,
            "runs": sorted({r for r, _ in lumis}), "lumis": lumis,
            "events_in_lumis_mini_das": pick["pick_mini_events_in_lumis"],
            "common_events": cmpr.get("common"), "only_private": cmpr.get("only_stored"),
            "only_mini": cmpr.get("only_mini"),
            "local_mini_pick": f"mini/{p}.root", "mini_pick_redirector": REDIRECTOR[p],
            "mini_dump": f"dumps/{p}.npz", "reference": f"ref/ref_{p}.parquet",
        }
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    for p, v in out.items():
        print(f"{p}: {len(v['private_files'])} private, {len(v['mini_files'])} MINIAOD files, runs {v['runs']}, "
              f"{len(v['lumis'])} lumis, common events {v['common_events']}; private checksums match DAS: "
              f"{[f['checksum_matches_das'] for f in v['private_files']]}")


if __name__ == "__main__":
    main()
