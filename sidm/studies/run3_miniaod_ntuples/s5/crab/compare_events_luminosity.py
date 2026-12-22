#!/usr/bin/env python3
"""Written events of the data ntuples against the recorded luminosity, lumi section by lumi section and run by run.

usage: python3 compare_events_luminosity.py PER_LS.tsv BYLS.csv OUT.txt [NO_LUMINOSITY.json ZERO_LUMINOSITY.json]

PER_LS.tsv is the table check_data_lumis.py writes beside its results: the written events of each primary dataset in
every lumi section of the mask. BYLS.csv is the output of
brilcalc lumi --normtag .../normtag_PHYSICS.json -u /pb -i MASK.json --byls -o BYLS.csv
for the same mask (README, "Data luminosity"); the script stops unless its header gives the luminosities in /pb.

check_data_lumis.py compares the two primary datasets with each other and cannot see events that are missing in both.
Here the recorded luminosity of a lumi section predicts its written events, at the written events per /pb of its run.
That rate is taken from the lumi sections of the run that are within a factor of two of the prediction or are
predicted fewer than 20 events, and only a prediction of 20 events or more is compared. The prediction is relative to
the run: a loss common to every lumi section of a run lowers the rate of the run and does not show lumi section by
lumi section, so the rates of the runs are written as well. OUT.txt gets
- the number of lumi sections of the mask without a luminosity row, and of those with a row of zero recorded
  luminosity, with their written events; given the two further arguments, the lumi sections themselves are written
  to NO_LUMINOSITY.json and ZERO_LUMINOSITY.json as a mask is (the LIST.json files of check_data_lumis.py);
- the lumi sections that hold fewer than half, or more than twice, the predicted events, per run;
- the written events per /pb of the runs with 20 /pb or more, in rows of the recorded luminosity per lumi section of
  the run (that of its lumi sections with a recorded luminosity above zero, over their number), on which the rate
  depends: the runs of a row together, and its lowest and highest run.
A lumi section "flagged as CMS not running" has 0 as its CMS lumi section number, the second number of brilcalc's ls
column, which brilcalc writes where the luminosity database does not have CMS as running.
The script stops if a luminosity row is not a lumi section of the mask or is there twice.
"""
import collections
import csv
import json
import sys

import numpy as np

MIN_PREDICTED = 20
MIN_RUN_LUMI = 20  # /pb
PER_LS_EDGES = (0.20, 0.25, 0.30, 0.35, 0.40)  # rows of the run rates: recorded /pb per lumi section of the run
UNIT = "delivered(/pb),recorded(/pb)"


def ranges(lumis):
    """Sorted lumi sections as text: 3-5,7."""
    out = []
    for ls in sorted(lumis):
        if out and out[-1][1] == ls - 1:
            out[-1][1] = ls
        else:
            out.append([ls, ls])
    return ",".join(str(a) if a == b else f"{a}-{b}" for a, b in out)


def as_mask(keys):
    """(run, lumi section) keys in the JSON of a mask: {run: [[first, last], ...]}."""
    res = collections.defaultdict(list)
    for run, ls in sorted(keys):
        if res[str(run)] and res[str(run)][-1][1] == ls - 1:
            res[str(run)][-1][1] = ls
        else:
            res[str(run)].append([ls, ls])
    return json.dumps(res)


def read_events(path):
    """(run, lumi section) -> written events of the two primary datasets together."""
    events = {}
    with open(path, encoding="utf-8") as f:
        next(f)
        for line in f:
            run, ls, n0, n1 = line.split()
            events[(int(run), int(ls))] = int(n0) + int(n1)
    return events


def read_luminosity(path, events):
    """(run, lumi section) -> (delivered, recorded, not flagged as CMS not running), from the rows of a brilcalc
    --byls CSV in /pb."""
    lumi = {}
    with open(path, encoding="utf-8") as f:
        lines = f.readlines()
    if not any(line.startswith("#") and UNIT in line for line in lines):
        sys.exit(f"{path}: no header line with {UNIT} (the output of brilcalc lumi --byls -u /pb is expected)")
    for row in csv.reader(line for line in lines if not line.startswith("#")):
        key = (int(row[0].split(":")[0]), int(row[1].split(":")[0]))
        if key not in events:
            sys.exit(f"{path}: the row of {key} is not a lumi section of the mask")
        if key in lumi:
            sys.exit(f"{path}: two rows for {key}")
        lumi[key] = (float(row[5]), float(row[6]), int(row[1].split(":")[1]) != 0)
    return lumi


def predictions(events, lumi):
    """Per lumi section with a recorded luminosity: (key, written, predicted, recorded), keys sorted."""
    keys = sorted(k for k, v in lumi.items() if v[1] > 0)
    written = np.array([events[k] for k in keys], float)
    recorded = np.array([lumi[k][1] for k in keys])
    runs = np.array([k[0] for k in keys])
    use = np.ones(len(keys), bool)
    for _ in range(20):
        rate = {}
        for run in np.unique(runs):
            sel = (runs == run) & use
            if not sel.any():
                sel = runs == run
            rate[run] = written[sel].sum() / recorded[sel].sum()
        predicted = np.array([rate[run] for run in runs]) * recorded
        new = (predicted < MIN_PREDICTED) | ((written >= 0.5 * predicted) & (written <= 2 * predicted))
        if (new == use).all():
            break
        use = new
    else:
        sys.exit("the written events per /pb of the runs did not settle")
    return keys, written, predicted, recorded


def table(lines, title, sel, rows, lumi):
    """One block of OUT.txt: the selected lumi sections, per run, largest recorded luminosity first."""
    keys, written, predicted, recorded = rows
    per_run = collections.defaultdict(list)
    for i in np.nonzero(sel)[0]:
        per_run[keys[i][0]].append(i)
    lines += ["", f"# {title}: {int(sel.sum())} lumi sections in {len(per_run)} runs, recorded "
              f"{recorded[sel].sum():.3f} /pb, written events {int(written[sel].sum())}, predicted "
              f"{predicted[sel].sum():.0f}",
              "# run, lumi sections, recorded /pb, written events, predicted events, lumi sections of them flagged "
              "as CMS not running"]
    for run in sorted(per_run, key=lambda r: (-recorded[per_run[r]].sum(), r)):
        idx = per_run[run]
        lines.append(f"  {run} {ranges(keys[i][1] for i in idx)} {recorded[idx].sum():.3f} {int(written[idx].sum())} "
                     f"{predicted[idx].sum():.0f} {sum(not lumi[keys[i]][2] for i in idx)}")


def run_rates(lines, rows):
    """The last block of OUT.txt: the written events per /pb of the runs, over their lumi sections with a recorded
    luminosity."""
    keys, written, _, recorded = rows
    runs = np.array([k[0] for k in keys])
    numbers = np.unique(runs)
    lumi = np.array([recorded[runs == run].sum() for run in numbers])
    count = np.array([written[runs == run].sum() for run in numbers])
    per_ls = lumi / np.array([(runs == run).sum() for run in numbers])
    big = lumi >= MIN_RUN_LUMI
    head = ("# written events per /pb of the runs, over their lumi sections with a recorded luminosity above zero "
            "(recorded /pb per lumi section of a run: their luminosity over their number): "
            f"{len(numbers)} runs have such lumi sections, {int(big.sum())} of them with {MIN_RUN_LUMI} /pb or more")
    if not big.any():
        lines += ["", head]
        return
    rate = count[big] / lumi[big]
    low, high = numbers[big][rate.argmin()], numbers[big][rate.argmax()]
    corr = f"{np.corrcoef(rate, per_ls[big])[0, 1]:.3f}" if big.sum() > 2 else "not defined"
    lines += ["", f"{head} ({lumi[big].sum():.3f} /pb), which have between {rate.min():.1f} (run {low}) and "
              f"{rate.max():.1f} (run {high}); correlation with the recorded /pb per lumi section of the run {corr}",
              "# recorded /pb per lumi section of the run, runs, recorded /pb, written events per /pb of these runs "
              "together, lowest run and its rate, highest run and its rate"]
    edges = (0.0,) + PER_LS_EDGES + (np.inf,)
    for a, b in zip(edges[:-1], edges[1:]):
        sel = big & (per_ls >= a) & (per_ls < b)
        if not sel.any():
            continue
        name = f"below {b:.2f}" if not a else f"{a:.2f} or more" if b == np.inf else f"{a:.2f} to {b:.2f}"
        each = count[sel] / lumi[sel]
        lines.append(f"  {name}: {int(sel.sum())} {lumi[sel].sum():.3f} {count[sel].sum() / lumi[sel].sum():.1f} "
                     f"{numbers[sel][each.argmin()]} {each.min():.1f} {numbers[sel][each.argmax()]} {each.max():.1f}")


def main():
    """Read the two inputs and write OUT.txt, and the two lists if they are asked for."""
    if len(sys.argv) not in (4, 6):
        sys.exit(__doc__)
    per_ls, byls, out_txt = sys.argv[1:4]
    events = read_events(per_ls)
    lumi = read_luminosity(byls, events)
    no_row = [k for k in events if k not in lumi]
    zero = [k for k, v in lumi.items() if v[1] == 0]
    rows = predictions(events, lumi)
    keys, written, predicted, recorded = rows
    not_running = [k for k in keys if not lumi[k][2]]
    name = per_ls.rsplit("/", 1)[-1], byls.rsplit("/", 1)[-1]
    lines = [f"# {name[0]}: {len(events)} lumi sections of the mask, {sum(events.values())} written events; {name[1]}: "
             f"{len(lumi)} luminosity rows",
             f"# lumi sections without a luminosity row: {len(no_row)} in {len({k[0] for k in no_row})} runs, written "
             f"events {sum(events[k] for k in no_row)}",
             f"# lumi sections with a row of zero recorded luminosity: {len(zero)} in {len({k[0] for k in zero})} "
             f"runs, written events {sum(events[k] for k in zero)}, delivered "
             f"{sum(lumi[k][0] for k in zero):.3f} /pb",
             f"# lumi sections with a recorded luminosity: {len(keys)}, {recorded.sum():.3f} /pb, written events "
             f"{int(written.sum())}, {written.sum() / recorded.sum():.1f} per /pb; of them flagged as CMS not running "
             f"(0 as the CMS lumi section number of the luminosity row) {len(not_running)}, "
             f"{sum(lumi[k][1] for k in not_running):.3f} /pb",
             ""]
    big = predicted >= MIN_PREDICTED
    if not big.any():
        sys.exit(f"no lumi section is predicted {MIN_PREDICTED} events or more: nothing to compare")
    ratio = written[big] / predicted[big]
    points = (0.1, 1, 16, 50, 84, 99, 99.9)
    lines += [f"# written events against the prediction of the recorded luminosity, where it is {MIN_PREDICTED} or "
              f"more: {int(big.sum())} lumi sections, {recorded[big].sum():.3f} /pb (the other {int((~big).sum())}: "
              f"{recorded[~big].sum():.3f} /pb, written events {int(written[~big].sum())}, predicted "
              f"{predicted[~big].sum():.0f})",
              "# written / predicted at the " + ", ".join(f"{p}%" for p in points) + " points of the lumi sections: "
              + " ".join(f"{x:.3f}" for x in np.percentile(ratio, points))]
    low = big & (written < 0.5 * predicted)
    high = big & (written > 2 * predicted)
    table(lines, "fewer than half of the predicted events", low, rows, lumi)
    table(lines, "more than twice the predicted events", high, rows, lumi)
    run_rates(lines, rows)
    with open(out_txt, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    for path, listed in zip(sys.argv[4:], (no_row, zero)):
        with open(path, "w", encoding="utf-8") as f:
            f.write(as_mask(listed) + "\n")
    print("COMPAREDONE")


if __name__ == "__main__":
    main()
