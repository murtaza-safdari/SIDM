#!/usr/bin/env python3
"""Read-only DBS dump of datasets: status, blocks (origin site), files (validity, events, bytes)
and the per-file run/lumi lists (with per-lumi event counts where DBS has them).

Input: a text file, one dataset per line as "<instance> <dataset> <role>", instance = global|phys03.
Output: OUT/raw/<n>.json.gz per dataset and OUT/fetch_log.json (every REST call with status).

    X509_USER_PROXY=... python3 fetch_dbs.py --list datasets.txt --out OUT [--workers 4]

Uses curl with the VOMS proxy against https://cmsweb.cern.ch/dbs/prod/<instance>/DBSReader.
"""
import argparse
import gzip
import json
import os
import subprocess
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor

LOG = []


def rest(instance, api, **params):
    proxy = os.environ["X509_USER_PROXY"]
    q = urllib.parse.urlencode(params, safe="*")
    url = f"https://cmsweb.cern.ch/dbs/prod/{instance}/DBSReader/{api}?{q}"
    err = ""
    for attempt in range(4):
        p = subprocess.run(["curl", "-s", "--max-time", "600", "--cert", proxy, "--key", proxy,
                            "--capath", "/etc/grid-security/certificates", url],
                           capture_output=True, text=True)
        if p.returncode == 0:
            try:
                d = json.loads(p.stdout)
            except json.JSONDecodeError:
                err = "bad json: " + p.stdout[:200]
                time.sleep(5 * (attempt + 1))
                continue
            if isinstance(d, list) and d and isinstance(d[0], dict) and "error" in d[0]:
                err = json.dumps(d[0]["error"])[:300]
                time.sleep(5 * (attempt + 1))
                continue
            LOG.append({"url": url, "n": len(d)})
            return d
        err = f"curl rc={p.returncode} {p.stderr[:200]}"
        time.sleep(5 * (attempt + 1))
    LOG.append({"url": url, "n": None, "error": err})
    raise RuntimeError(f"{url}: {err}")


def dump(instance, dataset, role, outdir, workers):
    ds = rest(instance, "datasets", dataset=dataset, dataset_access_type="*", detail=1)
    blocks = rest(instance, "blocks", dataset=dataset, detail=1)
    bnames = [b["block_name"] for b in blocks]
    vfo = 0 if instance == "phys03" else 1

    def one_block(b):
        files = rest(instance, "files", block_name=b, detail=1, validFileOnly=vfo)
        fl = rest(instance, "filelumis", block_name=b, validFileOnly=vfo)
        return b, files, fl

    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(one_block, bnames))
    files, idx, lumis = [], {}, []
    for b, fs, fl in res:
        for f in fs:
            idx[f["logical_file_name"]] = len(files)
            files.append({"lfn": f["logical_file_name"], "valid": f["is_file_valid"],
                          "events": f["event_count"], "bytes": f["file_size"], "block": b,
                          "adler32": f.get("adler32")})
        for r in fl:
            lumis.append([idx[r["logical_file_name"]], r["run_num"], r["lumi_section_num"], r["event_count"]])
    rec = {"instance": instance, "dataset": dataset, "role": role,
           "status": ds[0].get("dataset_access_type") if ds else None,
           "creation_date": ds[0].get("creation_date") if ds else None,
           "blocks": [{k: b.get(k) for k in ("block_name", "origin_site_name", "open_for_writing",
                                             "file_count", "block_size", "creation_date")} for b in blocks],
           "files": files, "lumis": lumis}
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(os.path.join(a.out, "raw"), exist_ok=True)
    todo = [l.split() for l in open(a.list) if l.strip() and not l.startswith("#")]
    index = []
    for i, (inst, dsn, role) in enumerate(todo):
        name = f"{i:02d}_{dsn.strip('/').replace('/', '__')[:150]}.json.gz"
        path = os.path.join(a.out, "raw", name)
        if os.path.exists(path):
            index.append({"instance": inst, "dataset": dsn, "role": role, "file": name, "cached": True})
            continue
        t0 = time.time()
        rec = dump(inst, dsn, role, a.out, a.workers)
        with gzip.open(path, "wt") as f:
            json.dump(rec, f)
        nv = sum(1 for f in rec["files"] if f["valid"])
        print(f"{dsn} status={rec['status']} blocks={len(rec['blocks'])} files={len(rec['files'])} "
              f"valid={nv} lumi_rows={len(rec['lumis'])} {time.time()-t0:.0f}s", flush=True)
        index.append({"instance": inst, "dataset": dsn, "role": role, "file": name, "cached": False})
    with open(os.path.join(a.out, "raw", "index.json"), "w") as f:
        json.dump(index, f, indent=1)
    with open(os.path.join(a.out, f"fetch_log_{int(time.time())}.json"), "w") as f:
        json.dump(LOG, f)


if __name__ == "__main__":
    main()
