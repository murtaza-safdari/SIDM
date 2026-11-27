#!/usr/bin/env python3
"""Run 3 dataset inventory for the SIDM MiniAOD probe (part L, dataset logistics).

Read-only DAS queries (dasgoclient, instances prod/global and prod/phys03). Writes CSV and
JSON tables into the output directory. Usage:

    python3 inventory.py --out OUTDIR [--sections data,mc,exonano,llpnano,prov] [--workers 8]
"""
import argparse
import csv
import json
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import das  # noqa: E402

# ---------------------------------------------------------------- data selection
# (era, primary dataset, regex on the processed name of /PD/<processed>/MINIAOD, role, note)
# role: "nominal" = the MINIAOD of the processing that the NanoAODv12 (2022, 2023) or
# NanoAODv15 (2024) of that PD was produced in; "alternate" = another MINIAOD of the same
# runs; "prompt-only" = runs that have only PromptReco MINIAOD.
DATA_SEL = [
    ("2022",     "DoubleMuon", r"Run2022[ABC]-22Sep2023-v\d+$", "nominal", "2018-analysis PD name; recorded until early 2022C"),
    ("2022",     "Muon",       r"Run2022[CD]-22Sep2023-v\d+$",  "nominal", "single+double muon PD from 2022C"),
    ("2022",     "EGamma",     r"Run2022[ABCD]-22Sep2023-v\d+$", "nominal", "control samples"),
    ("2022EE",   "Muon",       r"Run2022[EFG]-22Sep2023-v\d+$", "nominal", ""),
    ("2022EE",   "Muon",       r"Run2022[FG]-19Dec2023-v\d+$",  "alternate", "separate re-RECO from RAW of 2022F,G"),
    ("2022EE",   "EGamma",     r"Run2022[EFG]-22Sep2023-v\d+$", "nominal", "control samples"),
    ("2022EE",   "EGamma",     r"Run2022[FG]-19Dec2023-v\d+$",  "alternate", "separate re-RECO from RAW of 2022F,G"),
    ("2023",     "Muon0",      r"Run2023[BC]-22Sep2023(_v\d)?-v\d+$", "nominal", ""),
    ("2023",     "Muon1",      r"Run2023[BC]-22Sep2023(_v\d)?-v\d+$", "nominal", ""),
    ("2023",     "EGamma0",    r"Run2023[BC]-22Sep2023(_v\d)?-v\d+$", "nominal", "control samples"),
    ("2023",     "EGamma1",    r"Run2023[BC]-22Sep2023(_v\d)?-v\d+$", "nominal", "control samples"),
    ("2023BPix", "Muon0",      r"Run2023D-22Sep2023_v\d-v\d+$", "nominal", ""),
    ("2023BPix", "Muon1",      r"Run2023D-22Sep2023_v\d-v\d+$", "nominal", ""),
    ("2023BPix", "EGamma0",    r"Run2023D-22Sep2023_v\d-v\d+$", "nominal", "control samples"),
    ("2023BPix", "EGamma1",    r"Run2023D-22Sep2023_v\d-v\d+$", "nominal", "control samples"),
    ("2024",     "Muon0",      r"Run2024[C-I]-MINIv6NANOv15(_v2)?-v\d+$", "nominal", ""),
    ("2024",     "Muon1",      r"Run2024[C-I]-MINIv6NANOv15(_v2)?-v\d+$", "nominal", ""),
    ("2024",     "EGamma0",    r"Run2024[C-I]-MINIv6NANOv15(_v2)?-v\d+$", "nominal", "control samples"),
    ("2024",     "EGamma1",    r"Run2024[C-I]-MINIv6NANOv15(_v2)?-v\d+$", "nominal", "control samples"),
    ("2024",     "Muon0",      r"Run2024[ABJ]-PromptReco-v\d+$", "prompt-only", "no MINIv6NANOv15 for these runs"),
    ("2024",     "Muon1",      r"Run2024[ABJ]-PromptReco-v\d+$", "prompt-only", "no MINIv6NANOv15 for these runs"),
]
DATA_YEAR_GLOB = {"2022": "Run2022*", "2022EE": "Run2022*", "2023": "Run2023*", "2023BPix": "Run2023*", "2024": "Run2024*"}

# ---------------------------------------------------------------- MC selection
CAMPAIGNS = {
    "2022": "Run3Summer22MiniAODv4",
    "2022EE": "Run3Summer22EEMiniAODv4",
    "2023": "Run3Summer23MiniAODv4",
    "2023BPix": "Run3Summer23BPixMiniAODv4",
    "2024": "RunIII2024Summer24MiniAODv6",
}
# broad listing patterns per campaign (primary dataset part)
MC_LIST_PATTERNS = ["DY*", "QCD*Mu*", "TTto*", "WW_*", "WZ_*", "ZZ_*"]

# 2018 process (backgrounds.yaml key, 2018 generator) -> Run 3 primary-dataset regexes
# role nominal = counted in totals; alternate = listed only.
MC_MAP = [
    ("DYJetsToLL_M10to50", "madgraphMLM", "nominal", "same generator (madgraphMLM); 2024 is split by lepton flavour",
     [r"DYto2L-4Jets_MLL-10to50_TuneCP5_13p6TeV_madgraphMLM-pythia8",
      r"DYto2(E|Mu|Tau)-4Jets_Bin-MLL-10to50_TuneCP5_13p6TeV_madgraphMLM-pythia8"]),
    ("DYJetsToLL_M50", "madgraphMLM", "nominal", "same generator (madgraphMLM); 2024 is split by lepton flavour",
     [r"DYto2L-4Jets_MLL-50_TuneCP5_13p6TeV_madgraphMLM-pythia8",
      r"DYto2(E|Mu|Tau)-4Jets_Bin-MLL-50_TuneCP5_13p6TeV_madgraphMLM-pythia8"]),
    ("DYJetsToLL_M50", "madgraphMLM", "alternate", "older name of the madgraphMLM sample",
     [r"DYJetsToLL_M-50_TuneCP5_13p6TeV-madgraphMLM-pythia8"]),
    ("DYJetsToLL_M10to50", "madgraphMLM", "alternate", "NLO (amcatnloFXFX) alternative",
     [r"DYto2L-2Jets_MLL-10to50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8",
      r"DYto2(E|Mu|Tau)-2Jets_Bin-MLL-10to50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"]),
    ("DYJetsToLL_M50", "madgraphMLM", "alternate", "NLO (amcatnloFXFX) alternative",
     [r"DYto2L-2Jets_MLL-50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8",
      r"DYto2(E|Mu|Tau)-2Jets_Bin-MLL-50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"]),
    ("DYJetsToMuMu_M10to50", "powhegMiNNLO", "nominal", "same generator",
     [r"DYto2Mu_(Bin-)?MLL-10to50_TuneCP5_13p6TeV_powhegMINNLO-pythia8-photos"]),
    ("DYJetsToMuMu_M50", "powhegMiNNLO", "nominal", "same generator; Run 3 is mass-binned (all bins >= 50 GeV listed)",
     [r"DYto2Mu_(Bin-)?MLL-(50to130|130to200|200to400|400to600|600to800|800to1000|1000to1500|1500to2000|2000to4000|4000to6000|6000to13600)_TuneCP5_13p6TeV_powhegMINNLO-pythia8-photos"]),
    ("QCD_Pt*_MuEnrichedPt5", "pythia8", "nominal", "same generator and pT bins",
     [r"QCD_PT-(15to20|20to30|30to50|50to80|80to120|120to170|170to300|300to470|470to600|600to800|800to1000|1000)_MuEnrichedPt5_TuneCP5_13p6TeV_pythia8",
      r"QCD_Bin-PT-(15to20|20to30|30to50|50to80|80to120|120to170|170to300|300to470|470to600|600to800|800to1000|1000)_Fil-MuEnriched_TuneCP5_13p6TeV_pythia8"]),
    ("TTJets", "madgraphMLM", "nominal", "replacement: no inclusive TTJets at 13.6 TeV; powheg split by decay",
     [r"TTto(2L2Nu|LNu2Q|4Q)_TuneCP5_13p6TeV_powheg-pythia8"]),
    ("WW", "pythia8", "nominal", "same generator", [r"WW_TuneCP5_13p6TeV_pythia8"]),
    ("WZ", "pythia8", "nominal", "same generator", [r"WZ_TuneCP5_13p6TeV_pythia8"]),
    ("ZZ", "pythia8", "nominal", "same generator", [r"ZZ_TuneCP5_13p6TeV_pythia8"]),
]
# standard processed names only: <campaign>-<GT>[_extN]-vN (excludes FS, Pilot, forPOG, NoPU, ...)
def std_processed(campaign):
    return re.compile(rf"^{campaign}-\d{{3}}X_mcRun3_\d{{4}}_realistic(_postEE|_postBPix)?_v\d+(_ext\d+)?-v\d+$")


def run_pool(fn, items, workers):
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(fn, items))


def write_csv(path, rows, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def enrich(ds, with_sites=True, instance=None):
    row = {"dataset": ds}
    row.update(das.summary(ds, instance))
    if with_sites:
        row.update(das.sites(ds))
    return row


# ---------------------------------------------------------------- sections
def section_data(out, workers):
    listing = {}
    for era, pd, rx, role, note in DATA_SEL:
        key = (pd, DATA_YEAR_GLOB[era])
        if key not in listing:
            listing[key] = das.das(f"dataset=/{pd}/{DATA_YEAR_GLOB[era]}/MINIAOD")
    sel = []
    for era, pd, rx, role, note in DATA_SEL:
        for ds in listing[(pd, DATA_YEAR_GLOB[era])]:
            proc = ds.split("/")[2]
            if re.match(rx, proc):
                sel.append({"era": era, "pd": pd, "run_era": proc.split("-")[0], "processing": proc,
                            "role": role, "note": note, "dataset": ds})

    def work(r):
        r = dict(r)
        r.update(enrich(r["dataset"]))
        par = das.das(f"parent dataset={r['dataset']}")
        r["parent"] = ";".join(par)
        r["release"] = ";".join(das.das(f"release dataset={r['dataset']}"))
        nano = r["dataset"].rsplit("/", 1)[0] + "/NANOAOD"
        exists = das.das(f"dataset={nano}")
        r["sibling_nanoaod"] = nano if exists else ""
        r["sibling_nanoaod_release"] = ";".join(das.das(f"release dataset={nano}")) if exists else ""
        runs = [int(x) for x in das.das(f"run dataset={r['dataset']}") if x.isdigit()]
        r["run_min"] = min(runs) if runs else ""
        r["run_max"] = max(runs) if runs else ""
        r["n_runs"] = len(runs)
        return r

    rows = run_pool(work, sel, workers)
    fields = ["era", "pd", "run_era", "processing", "role", "dataset", "nevents", "nfiles", "size_bytes",
              "location", "disk_sites", "tape_sites", "run_min", "run_max", "n_runs", "parent", "release",
              "sibling_nanoaod", "sibling_nanoaod_release", "note"]
    write_csv(os.path.join(out, "data_miniaod.csv"), rows, fields)
    return rows


def section_mc(out, workers):
    sel = []
    for era, camp in CAMPAIGNS.items():
        names = []
        for pat in MC_LIST_PATTERNS:
            names += das.das(f"dataset=/{pat}/{camp}*/MINIAODSIM")
        names = sorted(set(names))
        stdre = std_processed(camp)
        for proc2018, gen2018, role, note, rxs in MC_MAP:
            for ds in names:
                pd, proc = ds.split("/")[1], ds.split("/")[2]
                if not stdre.match(proc):
                    continue
                if any(re.fullmatch(rx, pd) for rx in rxs):
                    sel.append({"era": era, "campaign": camp, "process_2018": proc2018,
                                "generator_2018": gen2018, "role": role, "relation": note,
                                "pd": pd, "processing": proc, "dataset": ds})
    # flag the same PD+ext appearing with two processed strings (possible double counting)
    seen = {}
    for r in sel:
        ext = re.search(r"_ext\d+", r["processing"])
        k = (r["era"], r["pd"], ext.group(0) if ext else "")
        seen.setdefault(k, []).append(r)
    for k, rs in seen.items():
        for r in rs:
            r["same_pd_ext_count"] = len(rs)

    def work(r):
        r = dict(r)
        r.update(enrich(r["dataset"]))
        return r

    rows = run_pool(work, sel, workers)
    fields = ["era", "campaign", "process_2018", "generator_2018", "role", "relation", "pd", "processing",
              "dataset", "nevents", "nfiles", "size_bytes", "location", "disk_sites", "tape_sites",
              "same_pd_ext_count"]
    write_csv(os.path.join(out, "mc_miniaod.csv"), rows, fields)
    return rows


EXO_SPELLINGS = ["EXONano", "ExoNano", "EXONANO", "exonano", "ExoNANO"]
EXO_TIERS = {"prod/global": ["NANOAOD", "NANOAODSIM", "USER"], "prod/phys03": ["USER", "NANOAOD", "NANOAODSIM"]}


def section_exonano(out, workers):
    found = {}
    qlog = []
    for inst, tiers in EXO_TIERS.items():
        for tier in tiers:
            for s in EXO_SPELLINGS:
                q = f"dataset=/*/*{s}*/{tier}"
                res = das.das(q, inst)
                qlog.append({"instance": inst, "query": q, "n": len(res)})
                for ds in res:
                    found[(inst, ds)] = True
    items = sorted(found)

    def work(item):
        inst, ds = item
        info = das.dataset_info(ds, inst)
        r = {"instance": inst, "dataset": ds, "datatype": info.get("datatype"),
             "acquisition_era": info.get("acquisition_era_name"),
             "owner": das.owner_from_processed(ds) if inst == "prod/phys03" else "central",
             "pd": ds.split("/")[1], "processing": ds.split("/")[2]}
        r.update(das.summary(ds, inst))
        return r

    rows = run_pool(work, items, workers)
    fields = ["instance", "datatype", "acquisition_era", "owner", "pd", "processing", "dataset",
              "nevents", "nfiles", "size_bytes"]
    write_csv(os.path.join(out, "exonano_datasets.csv"), rows, fields)
    with open(os.path.join(out, "exonano_queries.json"), "w") as f:
        json.dump(qlog, f, indent=1)
    return rows


LLP_SPELLINGS = ["LLPnano", "LLPNano", "llpnano", "llpNano", "LLPNANO", "LLPnanoAOD", "LLPNanoAOD",
                 "llpNanoAOD", "LLP_Nano", "LLP-Nano"]
DATA_PDS = {"Muon", "Muon0", "Muon1", "DoubleMuon", "SingleMuon", "EGamma", "EGamma0", "EGamma1",
            "MuonEG", "JetMET", "JetMET0", "JetMET1", "DisplacedJet", "ParkingLLP"}


def section_llpnano(out, workers):
    found = set()
    qlog = []
    for s in LLP_SPELLINGS:
        q = f"dataset=/*/*{s}*/*"
        res = das.das(q, "prod/phys03")
        qlog.append({"instance": "prod/phys03", "query": q, "n": len(res)})
        found.update(res)
    # global positive check: is anything with LLPnano in DBS global?
    for s in ["LLPnano", "LLPNano"]:
        q = f"dataset=/*/*{s}*/*"
        res = das.das(q)
        qlog.append({"instance": "prod/global", "query": q, "n": len(res)})
    items = sorted(found)

    def work(ds):
        info = das.dataset_info(ds, "prod/phys03")
        r = {"dataset": ds, "datatype": info.get("datatype"), "acquisition_era": info.get("acquisition_era_name"),
             "owner": das.owner_from_processed(ds), "pd": ds.split("/")[1], "processing": ds.split("/")[2]}
        m = re.search(r"Run(20\d\d)([A-J])", ds)
        r["run_year"] = m.group(1) if m else ""
        r["run_era"] = (m.group(1) + m.group(2)) if m else ""
        if r["datatype"] == "data" or r["pd"] in DATA_PDS:
            r.update(das.summary(ds, "prod/phys03"))
        return r

    rows = run_pool(work, items, workers)
    fields = ["datatype", "pd", "run_year", "run_era", "owner", "acquisition_era", "processing", "dataset",
              "nevents", "nfiles", "size_bytes"]
    write_csv(os.path.join(out, "llpnano_datasets.csv"), rows, fields)
    with open(os.path.join(out, "llpnano_queries.json"), "w") as f:
        json.dump(qlog, f, indent=1)
    return rows


PROV_CHECKS = [
    # NANOAOD datasets whose DBS parent we read, to tie each NanoAOD version to a MINIAOD processing
    "/Muon/Run2022C-22Sep2023-v1/NANOAOD",
    "/Muon/Run2022F-22Sep2023-v2/NANOAOD",
    "/Muon/Run2022F-19Dec2023-v1/NANOAOD",
    "/Muon/Run2022C-16Dec2023-v1/NANOAOD",
    "/Muon/Run2022C-NanoAODv15-v1/NANOAOD",
    "/Muon0/Run2023C-22Sep2023_v1-v1/NANOAOD",
    "/Muon0/Run2023C-24Jan2024_v1-v1/NANOAOD",
    "/Muon0/Run2023D-NanoAODv15-v1/NANOAOD",
    "/Muon0/Run2024C-MINIv6NANOv15-v1/NANOAOD",
    "/Muon0/Run2024F-MINIv6NANOv15-v1/NANOAOD",
    "/Muon0/Run2024C-2024CDEReprocessing-v1/NANOAOD",
    "/Muon/Run2022C-22Sep2023-v1/MINIAOD",
    "/Muon0/Run2024F-MINIv6NANOv15-v1/MINIAOD",
]
PROV_MC_NANO = {
    "2022": "/WZ_TuneCP5_13p6TeV_pythia8/Run3Summer22NanoAODv12*/NANOAODSIM",
    "2022EE": "/WZ_TuneCP5_13p6TeV_pythia8/Run3Summer22EENanoAODv12*/NANOAODSIM",
    "2023": "/WZ_TuneCP5_13p6TeV_pythia8/Run3Summer23NanoAODv12*/NANOAODSIM",
    "2023BPix": "/WZ_TuneCP5_13p6TeV_pythia8/Run3Summer23BPixNanoAODv12*/NANOAODSIM",
    "2024": "/WZ_TuneCP5_13p6TeV_pythia8/RunIII2024Summer24NanoAODv15*/NANOAODSIM",
}


def section_prov(out, workers):
    items = list(PROV_CHECKS)
    for era, pat in PROV_MC_NANO.items():
        items += das.das(f"dataset={pat}")

    def work(ds):
        return {"dataset": ds, "parent": ";".join(das.das(f"parent dataset={ds}")),
                "release": ";".join(das.das(f"release dataset={ds}"))}

    rows = run_pool(work, items, workers)
    write_csv(os.path.join(out, "provenance_checks.csv"), rows, ["dataset", "parent", "release"])
    return rows


SITE_CONTROL = [
    # superseded or old processings, expected to include tape-only cases: a check that the
    # location classifier can return something other than "disk"
    "/Muon/Run2022C-PromptReco-v1/MINIAOD",
    "/Muon/Run2022C-10Dec2022-v1/MINIAOD",
    "/DoubleMuon/Run2022B-02Nov22_pilot-v1/MINIAOD",
    "/Muon0/Run2023C-PromptReco-v1/MINIAOD",
    "/Muon0/Run2024C-PromptReco-v1/MINIAOD",
    "/DoubleMuon/Run2018D-UL2018_MiniAODv2-v1/MINIAOD",
    "/DoubleMuon/Run2016C-17Jul2018-v1/MINIAOD",
    "/DoubleMuon/Run2017B-31Mar2018-v1/MINIAOD",
    "/SingleMuon/Run2016B-07Aug17_ver2-v1/MINIAOD",
    "/DoubleMuon/Run2018A-17Sep2018-v2/MINIAOD",
]


def section_sitectl(out, workers):
    rows = run_pool(lambda ds: enrich(ds), SITE_CONTROL, workers)
    write_csv(os.path.join(out, "site_classifier_control.csv"), rows,
              ["dataset", "nevents", "size_bytes", "location", "disk_sites", "tape_sites"])
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--sections", default="data,mc,exonano,llpnano,prov,sitectl")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for s in a.sections.split(","):
        rows = {"data": section_data, "mc": section_mc, "exonano": section_exonano,
                "llpnano": section_llpnano, "prov": section_prov, "sitectl": section_sitectl}[s](a.out, a.workers)
        print(f"[{s}] {len(rows)} rows", flush=True)
    with open(os.path.join(a.out, f"das_query_log_{a.sections.replace(',', '_')}.json"), "w") as f:
        json.dump(das.QUERY_LOG, f, indent=0)


if __name__ == "__main__":
    main()
