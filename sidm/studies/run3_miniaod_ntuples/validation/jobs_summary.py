#!/usr/bin/env python3
"""Summary of condor jobs run with run_job.sh: exit code, events read and written, fatal exceptions, CPU and memory.

usage: python3 jobs_summary.py <out_dir> <job> [<job> ...]

Per job, from <job>.log.gz (cmsRun output and the exit code appended by run_job.sh), <job>.time (/usr/bin/time -v),
<job>_fjr.xml (events read, input lumis) and <job>.root (entries of the Events tree).
"""
import gzip
import os
import re
import sys

import uproot


def main(d, jobs):
    print(f"{'job':<16s} {'exit':>4s} {'read':>6s} {'written':>7s} {'fatal':>5s} {'CPU s':>7s} {'CPU s/ev':>8s} {'RSS MB':>7s}  lumis")
    for j in jobs:
        p = lambda ext: os.path.join(d, j + ext)
        if not os.path.exists(p(".log.gz")):
            print(f"{j:<16s} not returned")
            continue
        log = gzip.open(p(".log.gz"), "rt", errors="replace").read()
        m = re.search(r"exit=(\d+)", log)
        code = int(m.group(1)) if m else -1
        tm = open(p(".time")).read()
        fatal = tm.count("Begin Fatal Exception") + log.count("Begin Fatal Exception")
        g = lambda k: float(re.search(rf"{k}: ([0-9.]+)", tm).group(1))
        cpu = g(r"User time \(seconds\)") + g(r"System time \(seconds\)")
        rss = g(r"Maximum resident set size \(kbytes\)") / 1024
        x = open(p("_fjr.xml")).read()
        read = int(re.search(r"<EventsRead>(\d+)</EventsRead>", x).group(1))
        lumis = sorted({int(v) for v in re.findall(r'<LumiSection ID="(\d+)"', x)})
        try:
            written = uproot.open(p(".root"))["Events"].num_entries
        except Exception:
            written = -1
        lum = ",".join(map(str, lumis)) if len(lumis) <= 6 else f"{len(lumis)} lumis {lumis[0]}..{lumis[-1]}"
        print(f"{j:<16s} {code:4d} {read:6d} {written:7d} {fatal:5d} {cpu:7.0f} {cpu / max(read, 1):8.3f} {rss:7.0f}  {lum}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
