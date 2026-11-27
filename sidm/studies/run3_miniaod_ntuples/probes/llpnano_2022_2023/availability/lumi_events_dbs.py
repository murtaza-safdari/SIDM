#!/usr/bin/env python3
"""Per-lumi event counts in DBS (global) for given (run, lumi) pairs in several candidate datasets.
    X509_USER_PROXY=... python3 lumi_events_dbs.py RUN:LS[,LS...] DATASET [DATASET ...]
"""
import json
import os
import subprocess
import sys
import urllib.parse


def rest(api, **params):
    p = os.environ["X509_USER_PROXY"]
    url = f"https://cmsweb.cern.ch/dbs/prod/global/DBSReader/{api}?{urllib.parse.urlencode(params)}"
    out = subprocess.run(["curl", "-s", "--max-time", "300", "--cert", p, "--key", p, "--capath",
                          "/etc/grid-security/certificates", url], capture_output=True, text=True).stdout
    return json.loads(out)


run, lss = sys.argv[1].split(":")
lss = [int(x) for x in lss.split(",")]
for ds in sys.argv[2:]:
    tot = {}
    for ls in lss:
        files = rest("files", dataset=ds, run_num=run, lumi_list=f"[{ls}]")
        n = 0
        for f in files:
            for r in rest("filelumis", logical_file_name=f["logical_file_name"]):
                if r["run_num"] == int(run) and r["lumi_section_num"] == ls:
                    n += r["event_count"] or 0
        tot[ls] = (n, len(files))
    print(ds, run, {k: v for k, v in tot.items()})
