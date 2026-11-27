#!/usr/bin/env python3
"""The parts of a split input against the evaluator's events: counts, events in more than one part, union = evaluator set.
Exit 1 if the union differs from the evaluator's set or an event sits in more than one part.

usage: python3 parts_check.py <evaluator.root> <part1.root> [<part2.root> ...]
"""
import sys

import uproot


def keys(f):
    t = uproot.open(f)["Events"]
    return [tuple(x) for x in zip(*[t[b].array(library="np").tolist() for b in ("run", "luminosityBlock", "event")])]


ev = keys(sys.argv[1])
parts = [keys(f) for f in sys.argv[2:]]
union, dup = set(), 0
for p in parts:
    dup += len(union & set(p))
    union |= set(p)
print(f"parts {[len(p) for p in parts]} sum {sum(len(p) for p in parts)}; distinct in the union {len(union)};"
      f" events in more than one part {dup}; evaluator {len(ev)} (distinct {len(set(ev))}); union == evaluator set: {union == set(ev)}")
sys.exit(0 if (union == set(ev) and dup == 0) else 1)
