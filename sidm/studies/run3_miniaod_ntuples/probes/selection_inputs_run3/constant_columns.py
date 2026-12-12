"""Branches of a NanoAOD-format file that hold a single value, or almost a single value, for every entry.

A column that a producer declares and never fills shows up here (Muon_trkNumPixelHits is -1 for every muon in
EXONanoAOD). Every numeric branch of Events is read for the first N events. A branch is listed as constant when
it has at least 50 entries and one distinct value; as one value besides a default when it has two distinct
values, the lower one a usual default (-1, -5, -99, -998, -999, -9999) and the other held by at least 50 entries
(a pair -1, +1 is a sign and is not listed); and as nearly constant when at least 99.5% of at least 200 entries
hold the same value. Branches with fewer than 50 entries are not judged and are counted per collection at the
end. Trigger, L1 and filter bits and counters (HLT_*, L1_*, Flag_*, n*) are left out.

usage: python -I constant_columns.py FILE [N_EVENTS]
"""
import sys

import awkward as ak
import numpy as np
import uproot

SKIP = ("HLT_", "L1_", "Flag_", "DST_", "HLTriggerF", "L1Reco_", "L1simulation_")
DEFAULTS = (-1.0, -5.0, -99.0, -998.0, -999.0, -9999.0)


def main(path, n_events=5000):
    tree = uproot.open(path)["Events"]
    n_events = min(n_events, tree.num_entries)
    names = [k for k in tree.keys() if not k.startswith(SKIP) and not (k.startswith("n") and k[1:2].isupper())]
    const, default, near, few, n_read = [], [], [], {}, 0
    for i in range(0, len(names), 150):
        arrays = tree.arrays(names[i:i + 150], entry_stop=n_events)
        for name in names[i:i + 150]:
            a = arrays[name]
            try:
                v = ak.to_numpy(ak.flatten(a, axis=None))
            except Exception:
                continue
            if v.dtype.kind not in "biuf":
                continue
            n_read += 1
            if len(v) < 50:
                few[name.split("_")[0]] = few.get(name.split("_")[0], 0) + 1
                continue
            v = v.astype(np.float64)
            vals, counts = np.unique(v[np.isfinite(v)], return_counts=True)
            n_nan = int((~np.isfinite(v)).sum())
            if len(vals) + (1 if n_nan else 0) == 1:
                const.append((name, len(v), "nan/inf" if n_nan else f"{vals[0]:g}"))
            elif (len(vals) == 2 and not n_nan and vals[0] in DEFAULTS and counts[1] >= 50
                  and not (vals[0] == -1.0 and vals[1] == 1.0)):
                default.append((name, len(v), f"{vals[0]:g}", int(counts[0]), f"{vals[1]:g}", int(counts[1])))
            elif len(v) >= 200 and len(vals) and counts.max() >= 0.995 * len(v):
                near.append((name, len(v), f"{vals[counts.argmax()]:g}", 100.0 * counts.max() / len(v)))
    print(f"file {path}\nevents read {n_events}; numeric branches examined {n_read} of {len(names)}")
    print(f"\nconstant ({len(const)}): branch, entries, value")
    for name, n, val in const:
        print(f"  {name:<46}{n:>9}  {val}")
    print(f"\none value besides a default ({len(default)}): branch, entries, default (entries), value (entries)")
    for name, n, dflt, n_dflt, val, n_val in default:
        print(f"  {name:<46}{n:>9}  {dflt:>6} ({n_dflt})  {val:>8} ({n_val})")
    print(f"\nnearly constant ({len(near)}): branch, entries, most frequent value, share")
    for name, n, val, share in near:
        print(f"  {name:<46}{n:>9}  {val:>8}  {share:.2f}%")
    print(f"\nnot judged, fewer than 50 entries ({sum(few.values())} branches): "
          + ", ".join(f"{c} {k}" for c, k in sorted(few.items())))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 5000)
