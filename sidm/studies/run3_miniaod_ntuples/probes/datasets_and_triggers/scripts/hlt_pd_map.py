#!/usr/bin/env python3
"""Which primary datasets record the DoubleL2Mu* HLT paths, per year.

For one MINIAOD file per dataset given below:
 1. edmProvDump the file and take the parameter-set ID of every HLT process in its history;
 2. dump that HLT process parameter set (edmProvDump -i) and read the menu name, the paths
    (@paths) and the PD -> path map (the top-level 'datasets' PSet of the menu);
 3. FWLite: read TriggerResults::HLT of the first N events and check that the DoubleL2Mu* names
    seen in step 2 are the ones in the event, and count how often each fired.

Run inside a CMSSW environment (cmsenv):  python3 hlt_pd_map.py --out OUTDIR [--nevents 20]
"""
import argparse
import csv
import json
import os
import re
import subprocess
import sys

DATASETS = [
    # one file per dataset; datasets with a complete copy at a US site where one exists
    ("2018 (reference)", "/DoubleMuon/Run2018D-UL2018_MiniAODv2-v1/MINIAOD"),
    ("2022", "/DoubleMuon/Run2022C-22Sep2023-v1/MINIAOD"),
    ("2022", "/Muon/Run2022D-22Sep2023-v1/MINIAOD"),
    ("2022EE", "/Muon/Run2022G-22Sep2023-v1/MINIAOD"),
    ("2023", "/Muon0/Run2023C-22Sep2023_v4-v1/MINIAOD"),
    ("2023BPix", "/Muon0/Run2023D-22Sep2023_v2-v1/MINIAOD"),
    ("2024", "/Muon0/Run2024C-MINIv6NANOv15-v1/MINIAOD"),
    ("2024", "/Muon0/Run2024I-MINIv6NANOv15_v2-v1/MINIAOD"),
]
REDIRECTOR = "root://cmsxrootd.fnal.gov/"
# the four paths of the 2018 selection ('pass triggers' in sidm/definitions/cuts.py)
ANALYSIS_2018 = ["HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed",
                 "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4", "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4"]


def sh(cmd, timeout=600):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return -1, "", f"timeout after {timeout} s"
    return p.returncode, p.stdout, p.stderr


SITE_PREFERENCE = ["T1_US_FNAL_Disk", "T3_US_FNALLPC", "T2_US_"]


def candidate_files(ds, nmax):
    """Files of the dataset, taken first from US disk sites (faster through the FNAL redirector)."""
    rc, out, err = sh(["dasgoclient", "-query", f"site dataset={ds}"], 300)
    sites = [l.strip() for l in out.splitlines() if l.strip() and not l.strip().endswith("_Tape")]
    order = sorted(sites, key=lambda s: next((i for i, p in enumerate(SITE_PREFERENCE) if s.startswith(p)), 99))
    files = []
    for s in order:
        rc, out, err = sh(["dasgoclient", "-query", f"file dataset={ds} site={s}"], 300)
        for l in out.splitlines()[:nmax]:
            if l.strip() and l.strip() not in files:
                files.append(l.strip())
        if len(files) >= nmax:
            break
    return files[:nmax]


def strip_version(p):
    return re.sub(r"_v\d+$", "", p)


def parse_vstring(line):
    m = re.search(r"=\s*\{(.*)\}\s*$", line)
    if not m:
        return []
    return re.findall(r"'([^']*)'", m.group(1))


def parse_hlt_pset(text):
    # older dumps label these types "deprecated_string" / "vstring_deprecated"
    menu = re.search(r"tableName: (?:deprecated_)?string tracked\s+=\s+'([^']*)'", text)
    paths = []
    datasets = {}
    lines = text.splitlines()
    in_ds = False
    for line in lines:
        if line.startswith("  @paths: vstring"):
            paths = parse_vstring(line)
        if line.startswith("  datasets: PSet tracked"):
            in_ds = True
            continue
        if in_ds:
            m = re.match(r"^   ([A-Za-z0-9_]+): vstring(?:_deprecated)? tracked\s+=", line)
            if m:
                datasets[m.group(1)] = parse_vstring(line)
            elif re.match(r"^  \S", line) or line.startswith("  })"):
                in_ds = False
    return (menu.group(1) if menu else ""), paths, datasets


def fwlite_check(url, nevents, names_of_interest):
    from DataFormats.FWLite import Events, Handle  # noqa: E402
    import ROOT  # noqa: F401,E402
    ev = Events(url)
    h = Handle("edm::TriggerResults")
    fired = {}
    runs = set()
    present = set()
    n = 0
    any_analysis = 0
    for e in ev:
        if n >= nevents:
            break
        e.getByLabel(("TriggerResults", "", "HLT"), h)
        tr = h.product()
        tn = e.object().triggerNames(tr)
        runs.add(e.eventAuxiliary().run())
        hit = False
        for i in range(tn.size()):
            name = tn.triggerName(i)
            base = strip_version(name)
            if "DoubleL2Mu" in name:
                present.add(name)
                fired[name] = fired.get(name, 0) + (1 if tr.accept(i) else 0)
                if base in ANALYSIS_2018 and tr.accept(i):
                    hit = True
        any_analysis += hit
        n += 1
    return {"n_events": n, "runs": sorted(runs), "doublel2mu_in_event": sorted(present),
            "fired": fired, "n_any_2018_analysis_path": any_analysis}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--nevents", type=int, default=20)
    ap.add_argument("--nfiles-try", type=int, default=3)
    ap.add_argument("--fwlite-one", default=None, help=argparse.SUPPRESS)
    ap.add_argument("--only", type=int, default=None, help="index in DATASETS (parallel use)")
    ap.add_argument("--merge", action="store_true", help="merge the per-dataset parts")
    a = ap.parse_args()
    if a.fwlite_one:
        print(json.dumps(fwlite_check(a.fwlite_one, a.nevents, None)))
        return
    fields = ["era", "dataset", "file", "hlt_release", "hlt_pset_id", "menu", "path", "path_base",
              "is_2018_analysis_path", "primary_datasets", "in_event_triggerresults", "fired_in_first_events"]
    if a.merge:
        rows, summary = [], []
        for i in range(len(DATASETS)):
            pr = os.path.join(a.out, "hlt_parts", f"paths_{i}.csv")
            ps = os.path.join(a.out, "hlt_parts", f"summary_{i}.json")
            if os.path.exists(pr):
                rows += list(csv.DictReader(open(pr)))
            summary += json.load(open(ps)) if os.path.exists(ps) else [
                {"era": DATASETS[i][0], "dataset": DATASETS[i][1], "error": "not run"}]
        with open(os.path.join(a.out, "hlt_doublel2mu_paths.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
        with open(os.path.join(a.out, "hlt_summary.json"), "w") as f:
            json.dump(summary, f, indent=1)
        return
    todo = list(enumerate(DATASETS)) if a.only is None else [(a.only, DATASETS[a.only])]
    os.makedirs(os.path.join(a.out, "hlt_dumps"), exist_ok=True)
    os.makedirs(os.path.join(a.out, "hlt_parts"), exist_ok=True)
    for idx, (era, ds) in todo:
        rows, summary = [], []
        files = candidate_files(ds, a.nfiles_try)
        done = False
        for lfn in files:
            url = REDIRECTOR + lfn
            rc, prov, err = sh(["edmProvDump", url], 240)
            if rc != 0:
                print(f"edmProvDump failed {url}: {err[:200]}", flush=True)
                continue
            ids = re.findall(r"^\s*HLT\s+'\"?([^'\"]*)\"?'\s+\[\d+\]\s+\(([0-9a-f]{32})\)", prov, re.M)
            if not ids:
                print(f"no HLT process in history of {url}", flush=True)
                continue
            # the event read runs in a child process with a time limit (an xrootd open can stall)
            rc, fwout, err = sh([sys.executable, os.path.abspath(__file__), "--fwlite-one", url,
                                 "--nevents", str(a.nevents), "--out", a.out], 300)
            try:
                fw = json.loads(fwout.strip().splitlines()[-1])
            except (ValueError, IndexError):
                fw = {"n_events": 0, "runs": [], "doublel2mu_in_event": [], "fired": {},
                      "n_any_2018_analysis_path": 0, "error": (err or "no output")[-300:]}
            for rel, psid in sorted(set(ids)):
                dump = os.path.join(a.out, "hlt_dumps", f"{psid}.txt")
                if not os.path.exists(dump) or os.path.getsize(dump) == 0:
                    rc, txt, err = sh(["edmProvDump", "-i", psid, url], 600)
                    with open(dump, "w") as f:
                        f.write(txt)
                txt = open(dump).read()
                menu, paths, pds = parse_hlt_pset(txt)
                dl2 = [p for p in paths if "DoubleL2Mu" in p]
                for p in dl2:
                    in_pds = sorted(k for k, v in pds.items() if p in v)
                    rows.append({"era": era, "dataset": ds, "file": lfn, "hlt_release": rel, "hlt_pset_id": psid,
                                 "menu": menu, "path": p, "path_base": strip_version(p),
                                 "is_2018_analysis_path": strip_version(p) in ANALYSIS_2018,
                                 "primary_datasets": ";".join(in_pds),
                                 "in_event_triggerresults": p in fw["doublel2mu_in_event"],
                                 "fired_in_first_events": fw["fired"].get(p, "")})
                summary.append({"era": era, "dataset": ds, "file": lfn, "hlt_release": rel, "hlt_pset_id": psid,
                                "menu": menu, "n_paths": len(paths), "n_datasets_in_menu": len(pds),
                                "n_doublel2mu_paths": len(dl2),
                                "pds_with_any_doublel2mu": sorted({k for k, v in pds.items() for p in dl2 if p in v}),
                                "pds_with_2018_analysis_paths": sorted({k for k, v in pds.items() for p in dl2
                                                                        if p in v and strip_version(p) in ANALYSIS_2018}),
                                "fwlite": fw})
            done = True
            break
        if not done:
            summary.append({"era": era, "dataset": ds, "error": "no readable file among the first files"})
        print(f"{era} {ds}: done={done} files_tried={len(files)}", flush=True)
        with open(os.path.join(a.out, "hlt_parts", f"paths_{idx}.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
        with open(os.path.join(a.out, "hlt_parts", f"summary_{idx}.json"), "w") as f:
            json.dump(summary, f, indent=1)


if __name__ == "__main__":
    main()
