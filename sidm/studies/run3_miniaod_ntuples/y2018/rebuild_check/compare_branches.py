#!/usr/bin/env python
"""Compare every branch of the Events tree of two NanoAOD files written from the same input (before and after a code
change): same branch names, same number of entries, and, branch by branch, identical values (NaN equal to NaN).
Branch titles (doc strings) are compared and listed but do not count. Ends with RESULT: identical (exit 0) or
RESULT: NOT identical (exit 1).

usage: python -I compare_branches.py A.root B.root
"""
import sys

import awkward as ak
import numpy as np
import uproot


def same(x, y):
    if len(x) != len(y):
        return False
    if x.ndim > 1 and not ak.all(ak.num(x) == ak.num(y)):
        return False
    fx, fy = (ak.to_numpy(ak.flatten(v, axis=None)) for v in (x, y))
    if fx.dtype != fy.dtype or fx.shape != fy.shape:
        return False
    if np.issubdtype(fx.dtype, np.floating):
        return bool(np.all((fx == fy) | (np.isnan(fx) & np.isnan(fy))))
    return bool(np.all(fx == fy))


def main():
    a, b = (uproot.open(f)["Events"] for f in sys.argv[1:3])
    ka, kb = set(a.keys()), set(b.keys())
    ok = True
    print("branches", len(ka), len(kb), "entries", a.num_entries, b.num_entries)
    if ka != kb or a.num_entries != b.num_entries:
        ok = False
        print("only in A:", sorted(ka - kb))
        print("only in B:", sorted(kb - ka))
    diff, titles = [], []
    for k in sorted(ka & kb):
        if a[k].title != b[k].title:
            titles.append(k)
        if not same(a[k].array(), b[k].array()):
            diff.append(k)
    print("branches compared", len(ka & kb), "identical", len(ka & kb) - len(diff), "differing", len(diff))
    for k in diff:
        print("  differs:", k)
    print("titles differing (not counted):", len(titles))
    for k in titles:
        print("  title:", k, "|", a[k].title, "|", b[k].title)
    ok = ok and not diff
    print("RESULT:", "identical" if ok else "NOT identical")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
