#!/usr/bin/env python3
"""Per-file table of the 2024 ntuple outputs, the input of make_locations.py.

usage: python3 scan_outputs.py OUTPUT_DIRS.txt OUT.tsv [WORKERS]

OUTPUT_DIRS.txt has one line per CRAB task: "<dataset key> <task label> <output directory under /store>". Every .root
file under each directory is opened over xrootd (cmseos.fnal.gov). One row per file: dataset key, task label, kind
(data or mc), path, entries of Events (-1 if the file has no Events tree), number of Events branches, and on simulation
the genWeight sum of the written events, the Runs genEventSumw and genEventCount, which count every event the job read
(the filtered jobs keep the generator-weight table on a path of its own), and the number of Runs entries. A run that
the job processed in fragments (the framework ended and began it again) has one Runs entry per fragment, with counts
that grow from one entry to the next, and the last entry holds the whole job, so the last entry of each run is taken,
not the sum: in the 2024 production one file has three entries for run 1, 4,160,050, 4,160,775 and 7,001,325 events,
and its job read 7,001,325 (the DAS count of its input files). Sums are taken in float64.
A file that cannot be read after three tries gets ERROR in the entries column. Needs uproot with xrootd and the eos CLI.
"""
import concurrent.futures as cf
import subprocess
import sys
import time

import numpy as np
import uproot

EOS = "root://cmseos.fnal.gov"


def list_files(directory):
    """The .root files under directory, as paths that start with directory itself (eos find prints the target of a
    linked area, e.g. /store/user/lpcmetx for /store/group/lpcmetx)."""
    res = subprocess.run(["eos", EOS, "find", "-f", "/eos/uscms" + directory], capture_output=True, text=True)
    if res.returncode:  # a task with no finished job never made its directory
        print(f"no directory (eos find exit {res.returncode}): {directory}", flush=True)
        return []
    out = res.stdout.split()
    stamp = "/" + directory.rstrip("/").split("/")[-1] + "/"
    return sorted(directory.rstrip("/") + "/" + p.split(stamp, 1)[1] for p in out if p.endswith(".root"))


def scan(row):
    key, label, kind, path = row
    for attempt in range(3):
        try:
            with uproot.open(EOS + "/" + path, timeout=300) as f:
                if "Events" not in f:
                    return row + (-1, 0, "", "", "", "")
                ev = f["Events"]
                n, nb = ev.num_entries, len(ev.keys())
                if kind != "mc":
                    return row + (n, nb, "", "", "", "")
                sw = float(ev["genWeight"].array(library="np").astype(np.float64).sum()) if n else 0.0
                r = f["Runs"].arrays(["run", "genEventSumw", "genEventCount"], library="np")
                last = {}  # run -> (genEventSumw, genEventCount) of its last entry
                for run, rsw, rc in zip(r["run"], r["genEventSumw"], r["genEventCount"]):
                    last[int(run)] = (float(rsw), int(rc))
                return row + (n, nb, repr(sw), repr(sum(v[0] for v in last.values())),
                              sum(v[1] for v in last.values()), len(r["run"]))
        except Exception as e:  # retried, then reported in the table
            err = f"{type(e).__name__}: {e}".replace("\t", " ").replace("\n", " ")[:200]
            time.sleep(10 * (attempt + 1))
    return row + ("ERROR", 0, err, "", "", "")


def main():
    dirs_file, out_file = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    rows = []
    for line in open(dirs_file):
        if not line.strip() or line.startswith("#"):
            continue
        key, label, directory = line.split()
        kind = "data" if "/data/" in directory else "mc"
        rows += [(key, label, kind, p) for p in list_files(directory)]
    print(f"{len(rows)} files in {sum(1 for _ in open(dirs_file))} directories", flush=True)
    done = 0
    with cf.ThreadPoolExecutor(workers) as pool, open(out_file, "w") as out:
        out.write("key\tlabel\tkind\tpath\tevents\tbranches\tsumw_written\truns_sumw\truns_count\truns_entries\n")
        for res in pool.map(scan, rows):
            out.write("\t".join(str(x) for x in res) + "\n")
            done += 1
            if done % 250 == 0:
                print(f"{done}/{len(rows)} {time.strftime('%H:%M:%S')}", flush=True)
    print("SCANDONE", flush=True)


if __name__ == "__main__":
    main()
