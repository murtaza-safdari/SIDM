#!/usr/bin/env python3
"""Per-module real time per event from the framework TimeReport (wantSummary; single thread, so real ~ CPU),
plus the compressed bytes per event of each output collection, for the EXO and standard runs of the same input.
usage: python3 module_timing.py <exo.err> <std.err> <exo.root> <std.root> <out_prefix>
writes <out_prefix>_modules.csv and <out_prefix>_collections.csv; prints the top entries.
"""
import sys, re, csv
from collections import defaultdict
import uproot

def modules(path):
    txt = open(path).read()
    blk = txt.split("TimeReport ---------- Module Summary ---[Real sec]----", 1)[1]
    out = {}
    for line in blk.splitlines()[2:]:
        m = re.match(r"TimeReport\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+(\S+)", line)
        if not m:
            if out: break
            continue
        out[m.group(4)] = float(m.group(1))
    tot = re.search(r"event loop Real/event = ([\d.]+)", txt)
    return out, float(tot.group(1))

def coll(b):
    if b.startswith("HLT_"): return "HLT"
    if b.startswith("L1_"): return "L1"
    if b.startswith("Flag_"): return "Flag"
    return b.split("_", 1)[0] if "_" in b else b

def collbytes(path):
    t = uproot.open(path)["Events"]
    d = defaultdict(int)
    names = {b.name for b in t.branches}
    for b in t.branches:
        c = coll(b.name)
        if c.startswith("n") and c[1:] in {coll(x) for x in names if "_" in x}: c = c[1:]
        d[c] += b.compressed_bytes
    return d, t.num_entries

exo_err, std_err, exo_root, std_root, pre = sys.argv[1:6]
me, te = modules(exo_err); ms, ts = modules(std_err)
rows = sorted(((k, v, ms.get(k), k not in ms) for k, v in me.items()), key=lambda r: -r[1])
with open(pre + "_modules.csv", "w", newline="") as fo:
    w = csv.writer(fo); w.writerow(["module", "exo_real_s_per_event", "std_real_s_per_event", "only_in_exo"])
    w.writerows(rows)
exo_only = sum(v for k, v, s, o in rows if o)
print(f"event loop real/event: exo {te:.4f}  std {ts:.4f}; sum over modules only in exo {exo_only:.4f}")
for k, v, s, o in rows[:12]:
    print(f"  {k:45s} exo {v:.4f}  std {s if s is None else round(s,4)}  {'EXO-only' if o else ''}")
be, ne = collbytes(exo_root); bs, ns = collbytes(std_root)
crow = sorted(((c, be[c] / ne, bs.get(c, 0) / ns) for c in be), key=lambda r: -(r[1] - r[2]))
with open(pre + "_collections.csv", "w", newline="") as fo:
    w = csv.writer(fo); w.writerow(["collection", "exo_zip_bytes_per_event", "std_zip_bytes_per_event"])
    w.writerows((c, round(a), round(b)) for c, a, b in crow)
print(f"Events-tree zip bytes/event over {ne} events: exo {sum(be.values())/ne:.0f}  std {sum(bs.values())/ns:.0f}")
for c, a, b in crow[:10]:
    print(f"  {c:32s} exo {a:8.0f}  std {b:8.0f}")
