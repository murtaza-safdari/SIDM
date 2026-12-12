#!/usr/bin/env python
"""Interim against final CSV of the round-5 tables (key: part, item, sample, selection, bin, quantity): every number that
changed (old -> new for numerator, denominator, value, interval), the keys added in the final file, and the interim keys
the final file does not have. Prints markdown; exit 1 if an interim key is missing (the caller lists the reasons).

usage: python -I compare_csv.py INTERIM.csv FINAL.csv > changes.md
"""
import sys

import numpy as np, pandas as pd

KEY = ["part", "item", "sample", "selection", "bin", "quantity"]
NUM = ["numerator", "denominator", "value", "low", "high"]


def same(a, b):
    try:
        fa, fb = float(a), float(b)
    except (TypeError, ValueError):
        return str(a) == str(b)
    if np.isnan(fa) and np.isnan(fb):
        return True
    return np.isclose(fa, fb, rtol=1e-9, atol=0)


def fmt(x):
    try:
        f = float(x)
    except (TypeError, ValueError):
        return str(x)
    if np.isnan(f):
        return "—"
    return f"{f:.6g}"


def main():
    old = pd.read_csv(sys.argv[1], dtype={k: str for k in KEY}, keep_default_na=False, na_values=[""])
    new = pd.read_csv(sys.argv[2], dtype={k: str for k in KEY}, keep_default_na=False, na_values=[""])
    for d in (old, new):
        for k in KEY:
            d[k] = d[k].fillna("")
    dup_old, dup_new = int(old.duplicated(KEY).sum()), int(new.duplicated(KEY).sum())
    m = old.merge(new, on=KEY, how="outer", suffixes=("_old", "_new"), indicator=True)
    missing = m[m._merge == "left_only"]
    added = m[m._merge == "right_only"]
    both = m[m._merge == "both"]
    changed = both[[not all(same(r[f"{c}_old"], r[f"{c}_new"]) for c in NUM) for _, r in both.iterrows()]]
    print(f"Keys: interim {len(old):,}, final {len(new):,}; common {len(both):,}, changed {len(changed):,}, added {len(added):,}, "
          f"interim keys missing in the final file {len(missing):,}; duplicated keys: interim {dup_old}, final {dup_new}.\n")
    print("### Changed numbers (old -> new)\n")
    print("| part | item | sample | selection | bin | quantity | numerator | denominator | value [low, high] |")
    print("|---|---|---|---|---|---|---|---|---|")
    for _, r in changed.iterrows():
        v = lambda s: f"{fmt(r['value' + s])} [{fmt(r['low' + s])}, {fmt(r['high' + s])}]"
        print(f"| {r.part} | {r['item']} | {r['sample']} | {r.selection} | {r['bin']} | {r.quantity} | "
              f"{fmt(r.numerator_old)} -> {fmt(r.numerator_new)} | {fmt(r.denominator_old)} -> {fmt(r.denominator_new)} | "
              f"{v('_old')} -> {v('_new')} |")
    print("\n### Keys added in the final file\n")
    for (p, i), g in added.groupby(["part", "item"]):
        print(f"- {p} / {i}: {len(g):,} keys (samples: {', '.join(sorted(set(g['sample'])))})")
    print("\n### Interim keys missing in the final file\n")
    if len(missing):
        for _, r in missing.iterrows():
            print(f"- {' / '.join(str(r[k]) for k in KEY)}")
    else:
        print("none")
    sys.exit(1 if len(missing) or dup_new else 0)


if __name__ == "__main__":
    main()
