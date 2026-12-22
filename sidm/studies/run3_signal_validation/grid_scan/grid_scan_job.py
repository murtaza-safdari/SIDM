#!/usr/bin/env python3
"""One condor job of the scan over all 120 points: trigger pass counts from every file of a point, and
lepton-jet efficiencies (run3_lj_eff.lj_counts) from its first LJ_FILES files.
usage: grid_scan_job.py PRODUCTION(v2|miniaod|2018) ERA NAME[,NAME...] OUT.json COMMIT
Every file is copied to scratch first (three attempts); a file that cannot be read stops the job, so a record always
covers all its files. One record per point:
  trigger  files, n, n_acc (events passing the 2018 generator filter), or / or_acc (the four analysis paths),
           paths {HLT path: events passing}, for every HLT path of the files
  lj       geom, real_v2def (segment count DSA_NSEG_V2), and for miniaod and 2018 real_stored (the stored count; v2
           stores it wrongly): files, n, n_acc, incl, excl (events in acceptance that pass)
  paired   miniaod and 2018: events in acceptance passing with one of the two segment counts only
2018 (v10): the first V10_FILES files of the point, for both parts; ERA is ignored.
"""
import json, os, re, subprocess, sys, tempfile, time
import numpy as np, uproot

production, era, names, out, commit = sys.argv[1:6]
sys.argv = ["run3_lj_eff.py"]                       # its mode is read from the arguments at import: real
_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_DIR, ".."))
import gen_requirement, run3_lj_eff as L  # pylint: disable=wrong-import-position

LJ_FILES, V10_FILES = 4, 5
ANALYSIS = ["HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed",
            "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4", "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4"]
stamp = open(os.path.join(_DIR, "TARBALL_COMMIT")).read().strip()
if stamp != commit:
    raise SystemExit(f"tarball built from {stamp}, submitted as {commit}")
if production != "2018":
    L.PRODUCTION, L.ERA = production, era


def fetch(url, tmp):
    for i in range(3):
        local = os.path.join(tmp, os.path.basename(url))
        r = subprocess.run(["xrdcp", "-f", "-s", url, local], capture_output=True, text=True, timeout=900)
        if r.returncode == 0:
            return local
        time.sleep(20 * (i + 1))
    raise RuntimeError(f"xrdcp {url}: {r.stderr.strip()[-200:]}")


def add_trigger(t, path):
    ev = uproot.open(path)["Events"]
    hlt = [b for b in ev.keys() if b.startswith("HLT_")]
    acc = gen_requirement.passes(ev.arrays(gen_requirement.BRANCHES))
    a = ev.arrays(hlt, library="np")
    fired = np.zeros(len(acc), dtype=bool)
    for p in ANALYSIS:
        fired |= a[p].astype(bool)
    t["files"] += 1; t["n"] += len(acc); t["n_acc"] += int(acc.sum())
    t["or"] += int(fired.sum()); t["or_acc"] += int((fired & acc).sum())
    for p in hlt:
        t["paths"][p] = t["paths"].get(p, 0) + int(a[p].astype(bool).sum())
    t["analysis_acc"] = [x + int((a[p].astype(bool) & acc).sum()) for x, p in zip(t["analysis_acc"], ANALYSIS)]


def lj(files, is2e, loose, nseg):
    m = {}
    L.LOOSE = loose
    d = L.lj_counts(files, is2e, nseg=nseg, masks=m)
    if d["n_files_read"] != len(files):
        raise RuntimeError(f"{d['n_files_read']} of {len(files)} files read")
    return dict(files=len(files), n=d["n"], n_acc=d["n_acc"], incl=d["incl_acc"]["k"], excl=d["excl_acc"]["k"]), m


rows = []
for name in names.split(","):
    t0 = time.time()
    key, chan = L.r3_to_key(name); is2e = chan == "2Mu2E"
    m_ = re.match(r"SIDM_BsTo2DpTo(\w+?)_MBs-(\d+)_MDp-([\dp]+)_ctau-([\dp]+)", name)
    urls = L.v10_files(key, chan.lower(), V10_FILES) if production == "2018" else L.run3_files(name, 0)
    trig = dict(files=0, n=0, n_acc=0, paths={}, analysis_acc=[0] * len(ANALYSIS)); trig.update({"or": 0, "or_acc": 0})
    with tempfile.TemporaryDirectory(dir=os.environ.get("_CONDOR_SCRATCH_DIR")) as tmp:
        keep = []
        for i, u in enumerate(urls):
            f = fetch(u, tmp)
            add_trigger(trig, f)
            if production == "2018" or i < LJ_FILES:
                keep.append(f)
            else:
                os.remove(f)
        res, paired = {}, None
        res["geom"], _ = lj(keep, is2e, True, "stored")          # the geometry mode does not use the count
        res["real_v2def"], a = lj(keep, is2e, False, "v2")
        if production != "v2":
            res["real_stored"], b = lj(keep, is2e, False, "stored")
            paired = {f"{e}_{lab}": int((b["acc"] & x & ~y).sum()) for e in ("incl", "excl") for lab, x, y in
                      (("stored_only", b[e], a[e]), ("v2def_only", a[e], b[e]))}
    rows.append(dict(production=production, era="2018" if production == "2018" else era, key=key, chan=chan,
                     mbs=int(m_.group(2)), mdp=float(m_.group(3).replace("p", ".")),
                     ctau=float(m_.group(4).replace("p", ".")), files_expected=len(urls), trigger=trig, lj=res,
                     paired=paired, code_commit=commit))
    print(f"{key:28s} files {trig['files']} n {trig['n']} OR in acceptance {trig['or_acc'] / max(trig['n_acc'], 1):.4f} "
          f"incl {res['real_v2def']['incl'] / max(res['real_v2def']['n_acc'], 1):.4f}  {time.time() - t0:.0f} s", flush=True)
json.dump(rows, open(out, "w"))
