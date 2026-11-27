#!/usr/bin/env python3
"""Event coverage of the 2022-2023 LLPNanoAOD data datasets in phys03 against their AOD input.

The input AOD is not recorded as a DBS parent of these USER datasets; it is read from the
publication name (/<PD>/<owner>-LLPnanoAODv1[_LLPminiAODv1]_<RunEra>-<processing>-<hash>/USER
-> /<PD>/<RunEra>-<processing>/AOD). Also lists which phys03 EXONano datasets carry the
primary-dataset names of the 2018 background processes, and writes the 13.6 TeV LLPNanoAOD
simulation datasets of those processes with their event counts (llpnano_mc_background_run3.csv).

    python3 llpnano_coverage.py --out OUTDIR
"""
import argparse
import csv
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import das  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = list(csv.DictReader(open(os.path.join(a.out, "llpnano_datasets.csv"))))
    out = []
    for r in rows:
        if r["datatype"] != "data" or r["run_year"] not in ("2022", "2023"):
            continue
        m = re.search(r"(Run20\d\d[A-J])-(.+?)-0{32}$", r["processing"])
        aod = f"/{r['pd']}/{m.group(1)}-{m.group(2)}/AOD" if m else ""
        s = das.summary(aod) if aod else {"nevents": None}
        n_llp = int(r["nevents"] or 0)
        n_aod = int(s["nevents"] or 0)
        out.append({"dataset": r["dataset"], "owner": r["owner"], "pd": r["pd"], "run_era": r["run_era"],
                    "nevents": n_llp, "input_aod_from_name": aod, "aod_nevents": n_aod,
                    "coverage": f"{n_llp / n_aod:.4f}" if n_aod else ""})
    with open(os.path.join(a.out, "llpnano_data_2022_2023_coverage.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    for o in out:
        print(o["pd"], o["run_era"], o["nevents"], o["aod_nevents"], o["coverage"], o["input_aod_from_name"])
    # EXONano phys03: any dataset named like one of the 2018 background processes?
    exo = list(csv.DictReader(open(os.path.join(a.out, "exonano_datasets.csv"))))
    pat = re.compile(r"^(DY|TTto|TTJets|WW|WZ|ZZ)")
    hits = [e for e in exo if pat.match(e["pd"]) or "MuEnriched" in e["pd"]]
    print(f"EXONano datasets whose PD starts with DY/TTto/TTJets/WW/WZ/ZZ or contains MuEnriched: {len(hits)}"
          f" (of {len(exo)})")
    for h in hits:
        print("  ", h["instance"], h["dataset"], h["nevents"])

    # LLPNanoAOD simulation in phys03 of the 2018 background processes at 13.6 TeV
    llp_bkg = re.compile(r"^(DYJetsToLL|DYJetsToMuMu|DYto|QCD_PT-.*MuEnriched|QCD_Bin-PT-.*MuEnriched|TTto|TTJets|WW_|WZ_|ZZ_)")
    mc = []
    for r in rows:
        pdname = r["dataset"].split("/")[1]
        if r["datatype"] != "mc" or not llp_bkg.match(pdname) or "13p6TeV" not in pdname:
            continue
        s = das.summary(r["dataset"], "prod/phys03")
        mc.append({"owner": r["owner"], "acquisition_era": r["acquisition_era"], "pd": pdname,
                   "dataset": r["dataset"], "nevents": s["nevents"], "nfiles": s["nfiles"],
                   "size_bytes": s["size_bytes"]})
    mc.sort(key=lambda x: (x["acquisition_era"], x["pd"], x["owner"]))
    with open(os.path.join(a.out, "llpnano_mc_background_run3.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["owner", "acquisition_era", "pd", "dataset", "nevents", "nfiles",
                                          "size_bytes"])
        w.writeheader()
        w.writerows(mc)
    print(f"LLPNanoAOD 13.6 TeV simulation of the 2018 background processes: {len(mc)} datasets")
    with open(os.path.join(a.out, "das_query_log_llpnano_coverage.json"), "w") as f:
        json.dump(das.QUERY_LOG, f, indent=0)


if __name__ == "__main__":
    main()
