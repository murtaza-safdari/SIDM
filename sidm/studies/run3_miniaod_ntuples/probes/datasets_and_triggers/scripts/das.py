"""Small read-only wrapper around dasgoclient used by the inventory scripts.

Every query that enters a table is logged (query string, instance, number of records)
to the list QUERY_LOG so the outputs can state exactly what was asked.
"""
import json
import re
import subprocess
import time

QUERY_LOG = []


def das(query, instance=None, as_json=False, retries=3, timeout=300):
    q = query if instance is None else f"{query} instance={instance}"
    cmd = ["dasgoclient", "-query", q]
    if as_json:
        cmd.insert(1, "-json")
    err = ""
    for attempt in range(retries):
        try:
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            err = "timeout"
            time.sleep(5 * (attempt + 1))
            continue
        if p.returncode == 0:
            out = p.stdout
            if as_json:
                recs = json.loads(out) if out.strip() else []
                QUERY_LOG.append({"query": q, "n": len(recs)})
                return recs
            lines = [l.strip() for l in out.splitlines() if l.strip()]
            QUERY_LOG.append({"query": q, "n": len(lines)})
            return lines
        err = p.stderr.strip()[:300]
        time.sleep(5 * (attempt + 1))
    QUERY_LOG.append({"query": q, "n": None, "error": err})
    raise RuntimeError(f"dasgoclient failed: {q}: {err}")


def summary(dataset, instance=None):
    """nevents, nfiles, size in bytes, nlumis from 'summary dataset=...'."""
    recs = das(f"summary dataset={dataset}", instance, as_json=True)
    for r in recs:
        for s in r.get("summary", []):
            return {"nevents": s.get("nevents"), "nfiles": s.get("nfiles"),
                    "size_bytes": s.get("file_size"), "nlumis": s.get("nlumis")}
    return {"nevents": None, "nfiles": None, "size_bytes": None, "nlumis": None}


def _pct(s):
    try:
        return float(str(s).strip().rstrip("%"))
    except ValueError:
        return None


def sites(dataset):
    """Replica sites from 'site dataset=...' (DAS combines Rucio replica information).

    Returns a dict with the per-site list and a location class:
      disk          : at least one DISK site holds 100% of the files
      disk-partial  : DISK replicas exist but none is complete
      tape-only     : only TAPE replicas
      none          : no replica listed
    """
    recs = das(f"site dataset={dataset}", as_json=True)
    rows = []
    for r in recs:
        for s in r.get("site", []):
            rows.append({"name": s.get("name"), "kind": s.get("kind"),
                         "replica_fraction": _pct(s.get("replica_fraction")),
                         "block_completion": _pct(s.get("block_completion"))})
    disk = [s for s in rows if (s["kind"] or "").upper() == "DISK"]
    tape = [s for s in rows if (s["kind"] or "").upper() == "TAPE"]
    disk_full = [s for s in disk if (s["replica_fraction"] or 0) >= 99.995]
    if disk_full:
        loc = "disk"
    elif disk:
        loc = "disk-partial"
    elif tape:
        loc = "tape-only"
    else:
        loc = "none"
    return {
        "location": loc,
        "disk_sites": ";".join(f"{s['name']}({s['replica_fraction']:g}%)" for s in disk),
        "tape_sites": ";".join(s["name"] for s in tape),
        "n_disk_full": len(disk_full),
        "max_disk_fraction": max([s["replica_fraction"] or 0 for s in disk], default=0.0),
    }


def dataset_info(dataset, instance=None):
    """Merge every DAS record returned for the dataset (services return partial records)."""
    recs = das(f"dataset={dataset}", instance, as_json=True)
    merged = {}
    for r in recs:
        for d in r.get("dataset", []):
            if d.get("name") not in (None, dataset):
                continue
            for k, v in d.items():
                if v not in (None, "") and k not in merged:
                    merged[k] = v
    return merged


def owner_from_processed(name):
    """CRAB publishes /<PD>/<username>-<publish name>-<hash>/USER; the owner is the prefix."""
    proc = name.split("/")[2]
    return proc.split("-")[0]
