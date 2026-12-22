#!/usr/bin/env python3
"""Per-file table of the 2024 ntuple outputs, the input of make_locations.py.

usage: python3 scan_outputs.py OUTPUT_DIRS.txt OUT.tsv [WORKERS]

OUTPUT_DIRS.txt has one line per CRAB task with output: "<dataset key> <task label> <output directory under /store>"
(a task that finished no job stays in it as a comment). The key is the primary dataset, cut short where the task name
of make_crab_tasks.py cuts it, and after the last "_" the first 8 hex digits of the sha1 of the dataset's DAS name
(the hash at the end of the task names), by which make_locations.py finds the dataset; the label tells the tasks of a
dataset apart (orig, rec1, ...). The scan stops before it opens a file if a line is not three fields, if a directory
cannot be listed, holds no .root file (make_locations.py has no count to compare a data task with, so only
check_data_lumis.py would find the lumi sections of a task that is missing from the table), is a link to a directory
of another name (eos then finds its files under that name) or has a .root file under a failed/ directory (CRAB's
directory for the files of failed jobs: on data make_locations.py would list such a file, and only check_data_lumis.py
would find its lumi sections in two files), or if a file is listed twice (a directory given twice, under its other
name, or inside another). Every .root file under each directory is opened over xrootd (cmseos.fnal.gov). One row per
file: dataset key, task label, kind (data or mc), path, the path as `eos find` prints it (the same for every name a
file is reached under), entries of Events (-1 if the file has no Events tree), number of Events branches; on
simulation the sums of genWeight and of its square over the written events, the Runs genEventSumw, genEventSumw2 and
genEventCount, which count every event the job read (the filtered jobs keep the generator-weight table on a path of
its own), and the number of Runs entries; on data the run numbers of the written events.

A run that the job processed in fragments (the framework ended and began it again) has one Runs entry per fragment,
with counts that grow from one entry to the next, and the last entry holds the whole job, so the last entry of each
run is taken, not the sum: in the 2024 production one file has three entries for run 1, 4,160,050, 4,160,775 and
7,001,325 events, and its job read 7,001,325 (the DAS count of its input files). That holds for the output of one job.
In a file merged from several outputs the entries of different outputs add, and neither rule is right if one of them
wrote a run in fragments; entries of a run whose event count goes down from one to the next are not the fragments of
one job, and the file is then not read (ERROR). Sums are taken in float64. A file that cannot be read after three
tries gets ERROR in the entries column. The files are read by WORKERS processes (4 by default; decoding the tree
headers of a file is Python work that threads do not share out). The scan first creates OUT.tsv.part, and stops if
that or OUT.tsv exists (the .part of a scan that stopped is to be removed by hand; a scan whose listing fails removes
its own), so two scans never write one table. The rows go into the .part, which gets its name when the last row is
in: an OUT.tsv is always the output of one complete scan. Needs uproot with xrootd and the eos CLI.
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
    failed = [p for p in found if "/failed/" in "/" + p.split(stamp, 1)[1]]
    if failed:
        raise RuntimeError(f"{len(failed)} file(s) of {directory} are under a failed/ directory, e.g. {failed[0]}")
    return sorted((directory.rstrip("/") + "/" + p.split(stamp, 1)[1], p) for p in found)


def runs_sums(runs):
    """genEventSumw, genEventSumw2 and genEventCount of a Runs tree, from the last entry of each run, then its number
    of entries and of runs. The entries of a run are the fragments of one job only if their event counts never go
    down; otherwise ValueError."""
    r = runs.arrays(["run", "genEventSumw", "genEventSumw2", "genEventCount"], library="np")
    last = {}  # run -> the three counters of its last entry
    for run, rsw, rsw2, rc in zip(r["run"], r["genEventSumw"], r["genEventSumw2"], r["genEventCount"]):
        if int(run) in last and int(rc) < last[int(run)][2]:
            raise ValueError(f"Runs entries of run {int(run)} with {last[int(run)][2]} then {int(rc)} events: not "
                             "the fragments of one job (a file merged from several outputs?)")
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


def list_rows(lines):
    """(key, label, kind, path, eos path) of every file of the tasks listed, and the number of directories; stops if
    the listing of any of them fails."""
    rows, bad, ndirs = [], [], 0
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
    return rows, ndirs


def main():
    """Take the table's .part, list the files of every task, then write one row per file."""
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    dirs_file, out_file = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    part = out_file + ".part"
    refused = (" exists (a table is the output of one complete scan: move it away first; a .part is the table of a "
               "scan that is running, or of one that stopped: remove it only then)")
    with open(dirs_file, encoding="utf-8") as f:
        lines = f.readlines()
    if os.path.lexists(out_file):
        sys.exit(out_file + refused)
    try:
        out = open(part, "x", encoding="utf-8")  # before the listing: a second scan of the table stops here
    except FileExistsError:
        sys.exit(part + refused)
    with out:
        try:
            rows, ndirs = list_rows(lines)
        except BaseException:
            os.remove(part)  # nothing was read: the .part of this scan is not left behind
            raise
        print(f"{len(rows)} files in {ndirs} directories", flush=True)
        done = 0
        spawn = multiprocessing.get_context("spawn")  # a fresh interpreter per worker, no xrootd state inherited
        with cf.ProcessPoolExecutor(workers, mp_context=spawn) as pool:
            out.write("\t".join(COLUMNS) + "\n")
            for res in pool.map(scan, rows):
                out.write("\t".join(str(x) for x in res) + "\n")
                done += 1
                if done % 250 == 0:
                    print(f"{done}/{len(rows)} {time.strftime('%H:%M:%S')}", flush=True)
    if os.path.lexists(out_file):
        sys.exit(f"{out_file} appeared during the scan: the table of this scan stays in {part}")
    os.replace(part, out_file)
    print("SCANDONE", flush=True)


if __name__ == "__main__":
    main()
