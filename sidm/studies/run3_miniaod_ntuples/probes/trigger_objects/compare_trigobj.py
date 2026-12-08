"""Ntuples without (OLD) and with (NEW) the TrigObj rows of the trigger-selection paths, on the same events.
Checks: every branch outside TrigObj identical; every old TrigObj row present unchanged in the new table; the new
rows; per path and event, the rows with the path's bit against the HLT objects counted in MiniAOD
(count_hlt_objects.py). usage: compare_trigobj.py OLD_DIR NEW_DIR JSON_DIR NAME [NAME ...]"""
import sys, json, collections
import numpy as np, uproot, awkward as ak

from trigger_paths import PATHS, FIRST_BIT
od, nd, jd = sys.argv[1:4]
for name in sys.argv[4:]:
    fo = uproot.open(f"{od}/{name}_production_ws20.root")["Events"]
    fn = uproot.open(f"{nd}/{name}_production_ws20.root")["Events"]
    n = fo.num_entries
    assert fn.num_entries == n
    ob, nb = set(fo.keys()), set(fn.keys())
    trig = {b for b in ob if b.startswith("TrigObj_")} | {"nTrigObj"}
    diff = []
    for b in sorted((ob & nb) - trig):
        a, c = fo[b].array(library="ak"), fn[b].array(library="ak")
        if a.ndim > 1 and not ak.all(ak.num(a, axis=1) == ak.num(c, axis=1)):
            diff.append(b); continue
        fa, fc = ak.to_numpy(ak.flatten(a, axis=None)), ak.to_numpy(ak.flatten(c, axis=None))
        if not (np.array_equal(fa, fc, equal_nan=True) if fa.dtype.kind == "f" else np.array_equal(fa, fc)):
            diff.append(b)
    cols = sorted(b for b in ob if b.startswith("TrigObj_"))
    O = {b: fo[b].array(library="ak") for b in cols}
    N = {b: fn[b].array(library="ak") for b in cols}
    ev = fn.arrays(["run", "luminosityBlock", "event"], library="np")
    hlt = {p: fn[f"HLT_{p}"].array(library="np") if f"HLT_{p}" in nb else None for p in PATHS}
    counts = json.load(open(f"{jd}/{name}.json"))
    old_kept = old_rows = new_rows = 0
    extra_ids = collections.Counter(); low_bits_on_new = 0
    per = {p: collections.Counter() for p in PATHS}
    for i in range(n):
        orows = list(zip(*[ak.to_list(O[b][i]) for b in cols]))
        nrows = list(zip(*[ak.to_list(N[b][i]) for b in cols]))
        old_rows += len(orows)
        rest = collections.Counter(nrows)
        for r in orows:
            if rest[r] > 0:
                rest[r] -= 1; old_kept += 1
        added = list(rest.elements())
        new_rows += len(added)
        ib, iid = cols.index("TrigObj_filterBits"), cols.index("TrigObj_id")
        for r in added:
            extra_ids[r[iid]] += 1
            low_bits_on_new += (r[ib] & 0xFFFFFFFF) != 0
        key = "%d:%d:%d" % (ev["run"][i], ev["luminosityBlock"][i], ev["event"][i])
        for k, p in enumerate(PATHS):
            rows = sum(1 for r in nrows if r[iid] == 13 and (r[ib] >> (FIRST_BIT + k)) & 1)
            fired, nobj = counts[key][p]
            nano_fired = bool(hlt[p][i]) if hlt[p] is not None else None
            c = per[p]
            c["fired"] += fired
            c["fired, HLT_ branch disagrees"] += nano_fired is not None and nano_fired != fired
            c["rows"] += rows; c["MiniAOD objects"] += nobj
            c["events rows == objects"] += rows == nobj
            c["events rows < objects"] += rows < nobj
            c["events rows > objects"] += rows > nobj
            c["fired, < 2 rows"] += fired and rows < 2
            c["not fired, rows > 0"] += (not fired) and rows > 0
    size = lambda t, pre: sum(t[b].compressed_bytes for b in t.keys() if b.startswith(pre) or b == "n" + pre[:-1])
    print(f"== {name}: {n} events; branches outside TrigObj differing: {diff or 'none'}; "
          f"missing {sorted(ob - nb) or 'none'}, added {sorted(nb - ob) or 'none'}")
    print(f"  TrigObj rows old {old_rows}, kept unchanged {old_kept}; new rows {new_rows}, ids {dict(extra_ids)}, "
          f"new rows with a bit below 32 {low_bits_on_new}")
    print(f"  TrigObj compressed bytes per event: old {size(fo, 'TrigObj_') / n:.1f}, new {size(fn, 'TrigObj_') / n:.1f}")
    for p in PATHS:
        print(f"  {p}: {dict(per[p])}")
    bits_doc = fn["TrigObj_filterBits"].title
    print("  filterBits doc, muon part:", bits_doc[bits_doc.find("for Muon") - 400:bits_doc.find("for Muon")][-330:])
