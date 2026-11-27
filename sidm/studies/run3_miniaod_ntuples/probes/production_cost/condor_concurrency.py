#!/usr/bin/env python3
"""Peak number of simultaneously running jobs of this account on the LPC schedds, from condor_history.

Input: G5/condor_hist/hist_<schedd>.txt, lines 'JobCurrentStartDate CompletionDate RemoteWallClockTime' of completed
jobs (JobStatus 4) of Owner murtazas over the last 45 days (query in the G5 report). Jobs still running or removed are
not in it, so the peak is a lower bound on what the account obtained.
usage: python3 scripts/condor_concurrency.py
"""
import glob
import datetime

ev = []
n = 0
for f in glob.glob("/uscms_data/d3/murtazas/miniaod_probe/G5/condor_hist/hist_*.txt"):
    for ln in open(f):
        p = ln.split()
        if len(p) < 2 or not p[0].isdigit() or not p[1].isdigit():
            continue
        s, e = int(p[0]), int(p[1])
        if e <= s:
            continue
        n += 1
        ev += [(s, 1), (e, -1)]
ev.sort()
cur = best = 0
tbest = None
daily = {}
for t, d in ev:
    cur += d
    day = datetime.datetime.fromtimestamp(t).strftime("%Y-%m-%d")
    daily[day] = max(daily.get(day, 0), cur)
    if cur > best:
        best, tbest = cur, t
print(f"jobs={n} peak_running={best} at {datetime.datetime.fromtimestamp(tbest)}")
top = sorted(daily.items(), key=lambda kv: -kv[1])[:8]
print("highest daily peaks:", ", ".join(f"{d}:{v}" for d, v in top))
