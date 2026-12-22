#!/usr/bin/env python3
"""Lumi mask of the data ntuples: the golden lumi sections that the CRAB tasks of every primary dataset processed.

usage: python3 make_lumi_mask.py GOLDEN.json TASK_LUMIS.txt OUT.json PRIMARY_DATASET [PRIMARY_DATASET ...]
       (e.g. Muon0 Muon1)

TASK_LUMIS.txt has one line per data task: "<primary dataset> <processedLumis.json of the task>" (`crab report`
writes that file into the task's results/). The lumi sections of a primary dataset are the union over its tasks; the
script stops if two tasks of a primary dataset processed the same lumi section, whose events would then be in two
outputs, if the primary datasets with tasks are not exactly those named on the command line (a primary dataset
left out would leave its unprocessed lumi sections in the mask), if a JSON holds no lumi section or a range that
ends before it starts, or if the mask comes out empty. The mask is the golden JSON intersected with the
lumi sections of every primary dataset: Muon0 and Muon1 split the events of each lumi section between them, so a lumi
section missing from one of them holds only part of its events. Prints the lumi sections and runs of each step.
"""
import collections
import json
import sys


def pairs(path):
    """The (run, lumi section) pairs of a lumi JSON, which has at least one."""
    with open(path, encoding="utf-8") as f:
        lumis = json.load(f)
    backwards = [(run, a, b) for run, ranges in lumis.items() for a, b in ranges if a > b]
    if backwards:
        sys.exit(f"{path}: a range that ends before it starts, run {backwards[0][0]} [{backwards[0][1]}, "
                 f"{backwards[0][2]}]")
    out = {(int(run), ls) for run, ranges in lumis.items() for a, b in ranges for ls in range(a, b + 1)}
    if not out:
        sys.exit(f"{path}: no lumi section")
    return out


def ranges(lumis):
    """A lumi JSON, {run: [[first, last], ...]}, from (run, lumi section) pairs."""
    out = collections.defaultdict(list)
    for run, ls in sorted(lumis):
        if out[str(run)] and out[str(run)][-1][1] == ls - 1:
            out[str(run)][-1][1] = ls
        else:
            out[str(run)].append([ls, ls])
    return dict(out)


def main():
    """Read the golden JSON and the lumi sections of each task, write the mask."""
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    golden_json, tasks_txt, out_json = sys.argv[1:4]
    expected = sorted(sys.argv[4:])
    golden = pairs(golden_json)
    print(f"golden: {len(golden)} lumi sections in {len({r for r, _ in golden})} runs")
    processed = collections.defaultdict(set)
    with open(tasks_txt, encoding="utf-8") as lines:
        for line in lines:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            if len(line.split()) != 2:
                sys.exit(f"{tasks_txt}: not '<primary dataset> <processedLumis.json of the task>': {line.strip()}")
            dataset, path = line.split()
            lumis = pairs(path)
            twice = processed[dataset] & lumis
            if twice:
                sys.exit(f"{len(twice)} lumi section(s) of {dataset} are in {path} and in an earlier task, e.g. "
                         f"{sorted(twice)[0]}")
            processed[dataset] |= lumis
    if sorted(processed) != expected:
        sys.exit(f"primary datasets with tasks {sorted(processed)}, named on the command line {expected}")
    mask = golden
    for dataset in sorted(processed):
        print(f"{dataset}: {len(processed[dataset])} lumi sections processed, {len(processed[dataset] & golden)} of "
              "them golden")
        mask = mask & processed[dataset]
    print(f"mask: {len(mask)} lumi sections in {len({r for r, _ in mask})} runs")
    if not mask:
        sys.exit("no lumi section is golden and processed in every primary dataset: no mask written")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(ranges(mask), f)


if __name__ == "__main__":
    main()
