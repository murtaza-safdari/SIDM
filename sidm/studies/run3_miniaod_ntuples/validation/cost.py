#!/usr/bin/env python3
"""CPU and bytes per event of a configuration, marginal between two job lengths.

usage: python3 cost.py <dir> <short_job> <long_job> [<long_job> ...]

Each job <name> left <name>.time (/usr/bin/time -v of cmsRun), <name>_fjr.xml and <name>.root in <dir>. CPU = user +
system time of the whole job (start-up included), events = events read (job report), bytes = output file size. The
marginal cost per event is (long - short) / (events long - events short), which removes the start-up; with several
long jobs, each is paired with the short one and the mean and spread are given.
"""
import os
import re
import sys


def job(d, name):
    t = open(os.path.join(d, f"{name}.time")).read()
    g = lambda k: float(re.search(rf"{k}: ([0-9.:]+)", t).group(1))
    cpu = g(r"User time \(seconds\)") + g(r"System time \(seconds\)")
    rss = g(r"Maximum resident set size \(kbytes\)") / 1024
    x = open(os.path.join(d, f"{name}_fjr.xml")).read()
    nev = int(re.search(r"<EventsRead>(\d+)</EventsRead>", x).group(1))
    size = os.path.getsize(os.path.join(d, f"{name}.root"))
    return cpu, nev, size, rss


def main(d, short, longs):
    cs, ns, bs, rs = job(d, short)
    print(f"{short}: events {ns}, CPU {cs:.0f} s, output {bs / 1e6:.1f} MB, peak RSS {rs:.0f} MB")
    marg_cpu, marg_b = [], []
    for name in longs:
        c, n, b, r = job(d, name)
        print(f"{name}: events {n}, CPU {c:.0f} s ({c / n:.3f} s/event incl. start-up), output {b / 1e6:.1f} MB"
              f" ({b / n:.0f} bytes/event), peak RSS {r:.0f} MB")
        marg_cpu.append((c - cs) / (n - ns))
        marg_b.append((b - bs) / (n - ns))
    mean = lambda v: sum(v) / len(v)
    spread = lambda v: (max(v) - min(v)) / 2
    print(f"marginal CPU per event {mean(marg_cpu):.4f} s (+- {spread(marg_cpu):.4f} half-range over {len(longs)} long jobs)")
    print(f"marginal bytes per event {mean(marg_b):.0f} (+- {spread(marg_b):.0f})")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
