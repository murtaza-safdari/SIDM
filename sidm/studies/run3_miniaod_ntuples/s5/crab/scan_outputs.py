#!/usr/bin/env python3
"""Per-file table of the 2024 ntuple outputs, the input of make_locations.py.

usage: python3 scan_outputs.py OUTPUT_DIRS.txt OUT.tsv [WORKERS]

OUTPUT_DIRS.txt has one line per CRAB task with output: "<dataset key> <task label> <output directory under /store>" (a
task that finished no job stays in it as a comment). The key is the primary dataset, cut short where the task name of
make_crab_tasks.py cuts it, and after the last "_" the first 8 hex digits of the sha1 of the dataset's DAS name (the
hash at the end of the task names), by which make_locations.py finds the dataset; the label tells the tasks of a
dataset apart (orig, rec1, ...). The scan stops before it opens a file if a line is not three fields, if a directory
cannot be listed, holds no .root file (on data no later check would notice a task that is missing from the table) or is
a link to a directory of another name (eos then finds its files under that name), or if a file is listed twice (a
directory given twice, under its other name, or inside another). Every .root file under each directory is opened over
xrootd (cmseos.fnal.gov). One row per file: dataset key, task label, kind (data or mc), path, the path as `eos find`
prints it (the same for every name a file is reached under), entries of Events (-1 if the file has no Events tree),
number of Events branches; on simulation the sums of genWeight and of its square over the written events, the Runs
genEventSumw, genEventSumw2 and genEventCount, which count every event the job read (the filtered jobs keep the
generator-weight table on a path of its own), and the number of Runs entries; on data the run numbers of the written
events.

A run that the job processed in fragments (the framework ended and began it again) has one Runs entry per fragment,
with counts that grow from one entry to the next, and the last entry holds the whole job, so the last entry of each
run is taken, not the sum: in the 2024 production one file has three entries for run 1, 4,160,050, 4,160,775 and
7,001,325 events, and its job read 7,001,325 (the DAS count of its input files). That holds for the output of one job.
In a file merged from several outputs the entries of different outputs add, and neither rule is right if one of them
wrote a run in fragments. Sums are taken in float64. A file that cannot be read after three tries gets ERROR in the
entries column. The files are read by WORKERS processes (4 by default; decoding the tree headers of a file is Python
work that threads do not share out). The table is written as OUT.tsv.part and gets its name when the last row is in,
and the scan does not start if OUT.tsv or OUT.tsv.part exists (the .part of a scan that stopped is to be removed by
hand), so an OUT.tsv is always the output of one complete scan. Needs uproot with xrootd and the eos CLI.
"""
import collections
import concurrent.futures as cf
import multiprocessing
import os
import subprocess
import sys
import time

import numpy as np
import uproot

EOS = "root://cmseos.fnal.gov"
COLUMNS = ("key", "label", "kind", "path", "eos_path", "events", "branches", "sumw_written", "sumw2_written",
           "runs_sumw", "runs_sumw2", "runs_count", "runs_entries", "data_runs")


def list_files(directory):
    """The .root files under directory: each as a path that starts with directory itself, and as eos find prints it
    (the target of a linked area, e.g. /store/user/lpcmetx for /store/group/lpcmetx), which is the same for a file
    reached under two names."""
    res = subprocess.run(["eos", EOS, "find", "-f", "/eos/uscms" + directory], capture_output=True, text=True,
                         check=False)
    if res.returncode:
        said = " ".join((res.stderr + " " + res.stdout).split())[:200]
        raise RuntimeError(f"eos find exit {res.returncode} for {directory}: {said}")
    stamp = "/" + directory.rstrip("/").split("/")[-1] + "/"
    found = [p for p in res.stdout.split() if p.endswith(".root")]
    if any(stamp not in p for p in found):
        raise RuntimeError(f"{directory} is not a directory above the files eos finds for it")
    return sorted((directory.rstrip("/") + "/" + p.split(stamp, 1)[1], p) for p in found)


def runs_sums(runs):
    """genEventSumw, genEventSumw2 and genEventCount of a Runs tree, from the last entry of each run, then its number
    of entries and of runs."""
    r = runs.arrays(["run", "genEventSumw", "genEventSumw2", "genEventCount"], library="np")
    last = {}  # run -> the three counters of its last entry
    for run, rsw, rsw2, rc in zip(r["run"], r["genEventSumw"], r["genEventSumw2"], r["genEventCount"]):
        last[int(run)] = (float(rsw), float(rsw2), int(rc))
    return tuple(sum(v[i] for v in last.values()) for i in range(3)) + (len(r["run"]), len(last))


def scan(row):
    """The row of one file: (key, label, kind, path, eos path) and the columns read from the file."""
    kind, path = row[2], row[3]
    err = ""
    for attempt in range(3):
        try:
            with uproot.open(EOS + "/" + path, timeout=300) as f:
                if "Events" not in f:
                    return row + (-1, 0) + ("",) * 7
                ev = f["Events"]
                n, nb = ev.num_entries, len(ev.keys())
                if kind != "mc":
                    runs = np.unique(ev["run"].array(library="np")) if n else []
                    return row + (n, nb) + ("",) * 6 + (",".join(str(int(r)) for r in runs),)
                w = ev["genWeight"].array(library="np").astype(np.float64) if n else np.zeros(0)
                rsw, rsw2, rc, entries, _ = runs_sums(f["Runs"])
                return row + (n, nb, repr(float(w.sum())), repr(float((w * w).sum())), repr(rsw), repr(rsw2), rc,
                              entries, "")
        except Exception as e:  # retried, then reported in the table
            err = f"{type(e).__name__}: {e}".replace("\t", " ").replace("\n", " ")[:200]
            time.sleep(10 * (attempt + 1))
    return row + ("ERROR", 0, err) + ("",) * 6


def main():
    """List the files of every task, then write one row per file."""
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    dirs_file, out_file = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    part = out_file + ".part"
    for existing in (out_file, part):
        if os.path.exists(existing):
            sys.exit(f"{existing} exists (a table is the output of one complete scan: move it away first; a .part "
                     "is the table of a scan that is running, or of one that stopped: remove it only then)")
    rows, bad, ndirs = [], [], 0
    with open(dirs_file, encoding="utf-8") as lines:
        for line in lines:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            if len(line.split()) != 3:
                bad.append(f"not '<dataset key> <task label> <output directory>': {line.strip()}")
                continue
            key, label, directory = line.split()
            kind = "data" if "/data/" in directory else "mc"
            ndirs += 1
            try:
                files = list_files(directory)
            except RuntimeError as e:
                bad.append(str(e))
                continue
            if not files:
                bad.append(f"no .root file under {directory}")
            rows += [(key, label, kind, p, eos_path) for p, eos_path in files]
    twice = sorted(p for p, n in collections.Counter(r[4] for r in rows).items() if n > 1)
    if twice:
        bad.append(f"{len(twice)} file(s) listed more than once, e.g. {twice[0]}")
    if bad:
        sys.exit("LISTING FAILED, no file read (a task without output goes into the list as a comment):\n"
                 + "\n".join(bad))
    print(f"{len(rows)} files in {ndirs} directories", flush=True)
    done = 0
    spawn = multiprocessing.get_context("spawn")  # a fresh interpreter per worker, no xrootd state inherited
    with cf.ProcessPoolExecutor(workers, mp_context=spawn) as pool, open(part, "x", encoding="utf-8") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for res in pool.map(scan, rows):
            out.write("\t".join(str(x) for x in res) + "\n")
            done += 1
            if done % 250 == 0:
                print(f"{done}/{len(rows)} {time.strftime('%H:%M:%S')}", flush=True)
    os.replace(part, out_file)
    print("SCANDONE", flush=True)


if __name__ == "__main__":
    main()
