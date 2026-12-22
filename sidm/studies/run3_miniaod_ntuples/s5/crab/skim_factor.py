#!/usr/bin/env python3
"""Skim factor of a simulation sample made with a trigger filter (make_nano_job.py --hlt-paths).

usage: python3 skim_factor.py FILE.root [FILE.root ...]     (root:// URLs work)

Give every output file of one sample, each once, those without written events included (the output directories of
the tasks are in task_output_dirs.txt): the location YAMLs do not list those, and from a YAML's file list alone the
factor comes out too high. The events read that it prints are to be compared with the DAS event count of the sample:
nothing here knows whether a file is missing, or given under two names (the script stops only on a path that is
given twice).

The filtered jobs keep the generator-weight table on a path of its own, so the Runs tree counts every event read. The
skim factor is the genWeight sum of the written events over the genEventSumw of the Runs tree, summed over the files:
the value of `skim_factor` in the sample's entry of sidm/configs/ntuples/, which the processor divides the genWeight sum
of the events it reads by (scaled_sum_weights in sidm/tools/sidm_processor.py). The Runs sums come from the last entry
of each run (scan_outputs.runs_sums): a job that processed a run in fragments wrote one entry per fragment, each with
the counts up to there. That is right for the output of one job and wrong for a file merged from several outputs,
where the entries of different outputs add (and neither rule is right if one of them wrote a run in fragments), so a
file with several entries for a run is named with both counts, and one whose event count goes down from one entry of
a run to the next stops the script.
Also printed: the relative statistical uncertainty of genEventSumw over the n events read,
sqrt(genEventSumw2 / genEventSumw^2 - 1/n), with the effective number of events, and a WARNING where
make_locations.py leaves a sample out (genEventSumw negative or known to worse than 10%, or a negative skim factor).
Needs uproot and numpy.
"""
import math
import sys

import numpy as np
import uproot

from scan_outputs import runs_sums


def main():
    """Sum over the files given and print the skim factor."""
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    if len(set(sys.argv[1:])) != len(sys.argv) - 1:
        sys.exit("a path is given more than once")
    written, total, total2, nread, nwritten = 0.0, 0.0, 0.0, 0, 0
    for path in sys.argv[1:]:
        with uproot.open(path) as f:
            ev = f["Events"]
            nwritten += ev.num_entries
            if ev.num_entries:  # the Events tree of an output without written events has no genWeight
                written += float(ev["genWeight"].array(library="np").astype(np.float64).sum())
            try:
                sumw, sumw2, count, entries, nruns = runs_sums(f["Runs"])
            except ValueError as e:
                sys.exit(f"{path}: {e}")
            total += sumw
            total2 += sumw2
            nread += count
            if entries > nruns:
                summed = int(f["Runs"]["genEventCount"].array(library="np").sum())
                print(f"{path}: {entries} Runs entries for {nruns} run(s); the last entry of each run gives {count} "
                      f"events read (used), the sum of all entries {summed}")
    if not all(math.isfinite(x) for x in (written, total, total2)):
        sys.exit(f"files {len(sys.argv) - 1}; events read {nread}: a generator-weight sum is not a finite number")
    if not total or not total2:
        sys.exit(f"files {len(sys.argv) - 1}; events read {nread}: their genEventSumw is zero, no skim factor")
    square = total * total
    spread = (max(0.0, total2 * nread - square) / (square * nread)) ** 0.5
    print(f"files {len(sys.argv) - 1}; events read {nread}, written {nwritten}; genWeight sum written {written:.6g}, "
          f"genEventSumw {total:.6g}; skim_factor {written / total:.10g}")
    print(f"genEventSumw known to {100 * spread:.3g}% (effective number of events read {square / total2:.4g})")
    if total < 0 or written / total < 0 or spread > 0.1:
        print("WARNING genEventSumw is negative or known to worse than 10%, or the skim factor is negative: the "
              "sample cannot be normalised with this factor")


if __name__ == "__main__":
    main()
