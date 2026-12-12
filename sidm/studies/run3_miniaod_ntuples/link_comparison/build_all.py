#!/usr/bin/env python
"""The single driver of the link comparison: every table, from the stored ntuples, into a fresh output directory.

Environment (required; the driver stops with a message naming any that is unset):
  STUDY_DIR          this study (sidm/studies/run3_miniaod_ntuples of a checkout)
  PYTHON             the analysis interpreter (uproot, awkward, pandas, scipy)
  OUT_DIR            output directory (created)
  FROZEN_DIAG_DIR    the frozen test's diagnostic files <TAG>_diag.root
  FROZEN_G2_DIR      the frozen test's scaled-window files <TAG>_g2.root
  FROZEN_JOBS_DIR    the frozen-test jobs rerun with the window sets: TP1 TA1 TB1 TP2 TA2 T1000 T22F T23D T24I .root
  BG_JOBS_DIR        the background jobs <PAIR>.root (DY22_0 ... QCD22_5)
  BG_PAIRS_JSON      pairs.json of pick_bg_pairs.py (its "local" LLPNanoAOD paths are relative to the directory above it)
  CONTROL_JOBS_DIRS  colon-separated directories of the Z and J/psi control-sample jobs (Data_*, DY_*, Jpsi_*.root)
  OOS_EVENTS_DIR     the event lists of jobs/oos_events/run_oos_events.sh (<package>/<TAG>_{ref,G2}_events.parquet)
Steps, in order (each a chain per file, two chains at a time, nice 19):
  g2        frozen_test/tools/g2_make.py (unchanged) on the background and control-sample jobs -> OUT_DIR/g2
  methods   methods_eval.py on the frozen-test and background files -> OUT_DIR/methods
  export    export_segments.py -> OUT_DIR/export (per-muon tables with the truth class, per-segment tables)
  control   control_samples.py on the control-sample jobs -> OUT_DIR/control (Z, Z segments, J/psi)
  entries   entry_tables.py zj on the control-sample jobs and the three frozen-test data files -> OUT_DIR/entries
  calib     pull_calib.py on the Z segment tables -> OUT_DIR/cal.json, OUT_DIR/pull_widths.md
  vscan     variant_scan.py with that calibration on every file -> OUT_DIR/vrows
  sib, d1   entry_tables.py sib and truthd1 on the frozen-test simulation and the background pairs -> OUT_DIR/entries
  wscan     window_scan.py on every file (J/psi rows of the control samples where present) -> OUT_DIR/scan
  refprobe  entry_tables.py refprobe for T22F -> OUT_DIR/entries
  tables    results_tables.py -> OUT_DIR/results (results_tables.md, results_final.csv, provenance.json), OUT_DIR/muons
  census    pair_census.py on the five collimated files and the 52 chunks of frozen_test/out_of_sample, census_events.py on
            the event lists of those chunks, then pair_census_table.py -> OUT_DIR/census, OUT_DIR/results (pair_census.md,
            pair_census.csv)
Provenance: each chain's marker OUT_DIR/logs/<chain>.ok holds the commit of STUDY_DIR, the sha256 of every script the chain
runs (the frozen tools included), the sha256 of the calibration it used and the sha256 of every input file it reads (the
ntuples, reference files and pairing file it is given, and the outputs of earlier steps it reads, as listed by inputs_of); a
marker is honoured only when the script, calibration and input hashes all match the current ones (the commit is recorded,
not compared). An input that changed, or the output of an earlier step that was remade, makes the chain run again.

usage: python build_all.py [--steps g2,methods,...]
"""
import argparse, glob, hashlib, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

NEED = ["STUDY_DIR", "PYTHON", "OUT_DIR", "FROZEN_DIAG_DIR", "FROZEN_G2_DIR", "FROZEN_JOBS_DIR", "BG_JOBS_DIR", "BG_PAIRS_JSON",
        "CONTROL_JOBS_DIRS", "OOS_EVENTS_DIR"]
missing = [v for v in NEED if not os.environ.get(v)]
if missing:
    sys.exit("set the environment variables " + ", ".join(missing) + " (see the header of build_all.py)")
E = {v: os.environ[v] for v in NEED}
S, PY, O = E["STUDY_DIR"], E["PYTHON"], E["OUT_DIR"]
L = os.path.join(S, "link_comparison")
TOOLS = os.path.join(S, "frozen_test", "tools")
sys.path.insert(0, L)
from frozen_test_eval import ref_args  # noqa: E402

SIM = ["TP1", "TA1", "TB1", "TP2", "TA2", "T1000"]
FROZEN = SIM + ["T22F", "T23D", "T24I"]
STEPS = ["g2", "methods", "export", "control", "entries", "calib", "vscan", "sib", "d1", "wscan", "refprobe", "tables", "census"]
# scripts each step runs, directly or by import (for the provenance hash)
SCRIPTS = {
    "g2": [f"{TOOLS}/g2_make.py", f"{TOOLS}/g2lib.py", f"{TOOLS}/g_vs_ref.py"],
    "methods": [f"{L}/methods_eval.py", f"{L}/frozen_test_eval.py", f"{TOOLS}/g_vs_ref.py", f"{TOOLS}/truth_g3d.py"],
    "export": [f"{L}/export_segments.py", f"{L}/frozen_test_eval.py", f"{TOOLS}/g_vs_ref.py", f"{TOOLS}/truth_g3d.py"],
    "control": [f"{L}/control_samples.py", f"{TOOLS}/g_vs_ref.py"],
    "entries": [f"{L}/entry_tables.py", f"{L}/control_samples.py", f"{TOOLS}/g_vs_ref.py"],
    "calib": [f"{L}/pull_calib.py"],
    "vscan": [f"{L}/variant_scan.py", f"{L}/control_samples.py", f"{L}/window_scan.py", f"{TOOLS}/g_vs_ref.py"],
    "sib": [f"{L}/entry_tables.py", f"{L}/control_samples.py", f"{TOOLS}/g_vs_ref.py"],
    "d1": [f"{L}/entry_tables.py", f"{L}/control_samples.py", f"{TOOLS}/g_vs_ref.py"],
    "wscan": [f"{L}/window_scan.py", f"{L}/control_samples.py", f"{TOOLS}/g_vs_ref.py"],
    "refprobe": [f"{L}/entry_tables.py", f"{L}/control_samples.py", f"{TOOLS}/g_vs_ref.py"],
    "tables": [f"{L}/results_tables.py", f"{L}/control_samples_table.py", f"{L}/frozen_test_eval.py", f"{L}/window_scan.py",
               f"{TOOLS}/g_vs_ref.py"],
    "census": [f"{L}/pair_census.py", f"{L}/census_events.py", f"{L}/pair_census_table.py", f"{L}/frozen_test_eval.py", f"{L}/export_segments.py", f"{TOOLS}/g_vs_ref.py",
               f"{TOOLS}/truth_g3d.py"],
}


_SHA = {}


def sha(path):
    """sha256 of a file ('absent' if missing), cached per path, size and modification time within one run"""
    if not os.path.exists(path):
        return "absent"
    st = os.stat(path)
    k = (os.path.abspath(path), st.st_size, st.st_mtime_ns)
    if k not in _SHA:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for b in iter(lambda: f.read(1 << 22), b""):
                h.update(b)
        _SHA[k] = h.hexdigest()
    return _SHA[k]


def files_in(d):
    return sorted(os.path.join(d, f) for f in os.listdir(d) if os.path.isfile(os.path.join(d, f))) if os.path.isdir(d) else []


def commit():
    c = subprocess.run(["git", "-C", S, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", S, "status", "--porcelain", "--", "link_comparison", "frozen_test"], capture_output=True, text=True).stdout.strip()
    return c + ("-dirty" if dirty else "")


def control_files():
    out = []
    for d in E["CONTROL_JOBS_DIRS"].split(":"):
        for f in sorted(glob.glob(os.path.join(d, "*.root"))):
            n = os.path.basename(f)[:-5]
            if n.split("_")[0] in ("Data", "DY", "Jpsi") and n.split("_")[-1].isdigit():
                out.append((n, f))
    return out


def bg_tags():
    pairs = json.load(open(E["BG_PAIRS_JSON"]))
    return [f"{s}_{i}" for s in pairs for i in range(len(pairs[s]["files"]))], pairs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", default=",".join(STEPS))
    args = ap.parse_args()
    steps = args.steps.split(",")
    for s in steps:
        if s not in STEPS:
            sys.exit(f"unknown step {s}")
    D = {k: os.path.join(O, k) for k in ("g2", "methods", "export", "control", "entries", "vrows", "scan", "logs", "results", "muons", "census")}
    for d in D.values():
        os.makedirs(d, exist_ok=True)
    cal = os.path.join(O, "cal.json")
    run_commit = commit()
    bgt, pairs = bg_tags()
    ctl = control_files()
    pyc = lambda script, *a: [PY, "-I", os.path.join(L, script)] + [str(x) for x in a]
    g2_of = lambda n: os.path.join(E["FROZEN_G2_DIR"], f"{n}_g2.root") if n in FROZEN else os.path.join(D["g2"], f"{n}_g2.root")
    job_of = dict([(t, os.path.join(E["FROZEN_JOBS_DIR"], f"{t}.root")) for t in FROZEN] + [(t, os.path.join(E["BG_JOBS_DIR"], f"{t}.root")) for t in bgt] + ctl)

    def refs_of(t):
        s, _, i = t.rpartition("_")
        if s in pairs:
            return [os.path.normpath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(E["BG_PAIRS_JSON"]))), pairs[s]["files"][int(i)]["local"]))]
        return ref_args(t)["ref"]

    def chains(step):
        if step == "g2":
            return [(f"g2.{n}", [[PY, "-I", f"{TOOLS}/g2_make.py", g2_of(n), job_of[n]]]) for n in bgt + [c[0] for c in ctl]]
        if step == "methods":
            out = [("methods.frozen", [pyc("methods_eval.py", "--job-dir", E["FROZEN_JOBS_DIR"], "--g2-dir", D["g2"], "--pairs", E["BG_PAIRS_JSON"], "--out", D["methods"], *FROZEN)])]
            return out + [(f"methods.{t}", [pyc("methods_eval.py", "--job-dir", E["BG_JOBS_DIR"], "--g2-dir", D["g2"], "--pairs", E["BG_PAIRS_JSON"], "--out", D["methods"], t)]) for t in bgt]
        if step == "export":
            out = [("export.frozen", [pyc("export_segments.py", "--job-dir", E["FROZEN_JOBS_DIR"], "--g2-dir", D["g2"], "--pairs", E["BG_PAIRS_JSON"], "--eval-dir", D["methods"], "--out", D["export"], *FROZEN)])]
            return out + [(f"export.{t}", [pyc("export_segments.py", "--job-dir", E["BG_JOBS_DIR"], "--g2-dir", D["g2"], "--pairs", E["BG_PAIRS_JSON"], "--eval-dir", D["methods"], "--out", D["export"], t)]) for t in bgt]
        if step == "control":
            return [(f"control.{n}", [pyc("control_samples.py", "--sample", n, "--job", f, "--g2", g2_of(n), "--out", D["control"])]) for n, f in ctl]
        if step == "entries":
            return [(f"entries.{n}", [pyc("entry_tables.py", "zj", "--sample", n, "--job", job_of[n], "--out", D["entries"])]) for n in [c[0] for c in ctl] + ["T22F", "T23D", "T24I"]]
        if step == "calib":
            return [("calib", [pyc("pull_calib.py", cal, D["control"])])]
        if step == "vscan":
            out = []
            for n in FROZEN + bgt + [c[0] for c in ctl]:
                sl = ["--slots"] if (n in SIM or n.split("_")[0] in ("Data", "DY", "Jpsi")) else []
                out.append((f"vscan.{n}", [pyc("variant_scan.py", "--name", n, "--job", job_of[n], "--g2", g2_of(n), "--out", D["vrows"], "--cal", cal, *sl)]))
            return out
        if step in ("sib", "d1"):
            mode = "sib" if step == "sib" else "truthd1"
            return [(f"{step}.{t}", [pyc("entry_tables.py", mode, "--sample", t, "--job", job_of[t], "--ref", *refs_of(t), "--muons", os.path.join(D["export"], f"{t}_muons.parquet"), "--out", D["entries"])]) for t in SIM + bgt]
        if step == "wscan":
            out = []
            for n in FROZEN + bgt + [c[0] for c in ctl]:
                jp = os.path.join(D["control"], f"{n}_jpsi.parquet")
                extra = ["--jpsi", jp] if n.split("_")[0] in ("Data", "Jpsi") else []
                out.append((f"wscan.{n}", [pyc("window_scan.py", "--name", n, "--job", job_of[n], "--g2", g2_of(n), "--out", D["scan"], *extra)]))
            return out
        if step == "refprobe":
            return [("refprobe.T22F", [pyc("entry_tables.py", "refprobe", "--sample", "T22F", "--job", job_of["T22F"], "--ref", *ref_args("T22F")["ref"], "--muons", os.path.join(D["entries"], "T22F_z5.parquet"), "--out", D["entries"])])]
        if step == "tables":
            return [("tables", [pyc("results_tables.py", "--ana", D["entries"], "--export", D["export"], "--vrows", D["vrows"], "--pull", os.path.join(O, "pull_widths.md"),
                                    "--scan", D["scan"], "--muons-out", D["muons"], "--csv", os.path.join(D["results"], "results_final.csv"),
                                    "--md", os.path.join(D["results"], "results_tables.md"), "--cal", cal, "--provenance", os.path.join(D["results"], "provenance.json"))])]
        if step == "census":
            ce = os.path.join(D["census"], "census_events.parquet")
            return [("census", [pyc("pair_census.py", "--methods", D["methods"], "--out", D["census"]),
                                pyc("pair_census_table.py", D["census"], "--csv", os.path.join(D["census"], "pair_census_pass1.csv"),
                                    "--md", os.path.join(D["census"], "pair_census_pass1.md")),
                                pyc("census_events.py", "--runs", E["OOS_EVENTS_DIR"], "--census", D["census"], "--out", ce),
                                pyc("pair_census_table.py", D["census"], "--csv", os.path.join(D["results"], "pair_census.csv"),
                                    "--md", os.path.join(D["results"], "pair_census.md"), "--events", ce)])]

    def inputs_of(step, name):
        """the files a chain reads (outputs of earlier steps included)"""
        n = name.split(".", 1)[1] if "." in name else ""
        if step == "g2":
            return [job_of[n]]
        if step in ("methods", "export"):
            fs = [E["BG_PAIRS_JSON"]]
            for t in (FROZEN if n == "frozen" else [n]):
                fs += [job_of[t], g2_of(t)] + refs_of(t) + ([os.path.join(E["FROZEN_DIAG_DIR"], f"{t}_diag.root")] if t in FROZEN else [])
            return fs + (files_in(D["methods"]) if step == "export" else [])
        if step == "control":
            return [job_of[n], g2_of(n)]
        if step == "entries":
            return [job_of[n]]
        if step == "calib":
            return files_in(D["control"])
        if step == "vscan":
            return [job_of[n], g2_of(n), cal]
        if step in ("sib", "d1"):
            return [job_of[n]] + refs_of(n) + [os.path.join(D["export"], f"{n}_muons.parquet")]
        if step == "wscan":
            jp = os.path.join(D["control"], f"{n}_jpsi.parquet")
            return [job_of[n], g2_of(n)] + ([jp] if n.split("_")[0] in ("Data", "Jpsi") else [])
        if step == "refprobe":
            return [job_of["T22F"]] + ref_args("T22F")["ref"] + [os.path.join(D["entries"], "T22F_z5.parquet")]
        if step == "tables":
            return files_in(D["entries"]) + files_in(D["export"]) + files_in(D["vrows"]) + files_in(D["scan"]) + [os.path.join(O, "pull_widths.md"), cal]
        if step == "census":
            from pair_census import SIGNAL as CS, refs_of as census_refs
            oos = [l.split()[0] for l in open(os.path.join(S, "frozen_test", "out_of_sample", "oos_refs.txt")) if l.strip()]
            fs = files_in(D["methods"]) + sorted(glob.glob(os.path.join(E["OOS_EVENTS_DIR"], "*", "*")))
            for t in CS + oos:
                fs += census_refs(t)[0] + [os.path.join(E["FROZEN_DIAG_DIR"], f"{t}_diag.root"), os.path.join(E["FROZEN_G2_DIR"], f"{t}_g2.root")]
            return fs

    def run_chain(step, name, cmds):
        prov = {"commit": run_commit, "scripts": {os.path.relpath(p, S): sha(p) for p in SCRIPTS[step]},
                "calibration": sha(cal) if step in ("vscan", "tables") else "not used",
                "inputs": {p: sha(p) for p in inputs_of(step, name)}}
        log, ok = os.path.join(D["logs"], name + ".log"), os.path.join(D["logs"], name + ".ok")
        if os.path.exists(ok):
            old = json.load(open(ok))
            if all(old.get(k) == prov[k] for k in ("scripts", "calibration", "inputs")):
                return "ok (marker)"
        with open(log, "w") as f:
            for c in cmds:
                if step == "calib":
                    with open(os.path.join(O, "pull_widths.md"), "w") as md:
                        rc = subprocess.call(["nice", "-n", "19"] + c, stdout=md, stderr=f)
                else:
                    rc = subprocess.call(["nice", "-n", "19"] + c, stdout=f, stderr=subprocess.STDOUT)
                if rc:
                    return f"FAILED {name} rc={rc} (log {log})"
        json.dump(prov, open(ok, "w"), indent=1)
        return "ok"

    for step in steps:
        cs = chains(step)
        with ThreadPoolExecutor(2) as ex:
            res = list(ex.map(lambda c: run_chain(step, *c), cs))
        bad = [r for r in res if not r.startswith("ok")]
        print(f"{step}: {len(cs)} chains, {sum(r == 'ok (marker)' for r in res)} from markers, {len(bad)} failed {bad}", flush=True)
        if bad:
            sys.exit(1)


if __name__ == "__main__":
    main()
