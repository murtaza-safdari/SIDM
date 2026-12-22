#!/usr/bin/env python3
"""Lumi sections of the 2024 data ntuples: the files against the lumi mask, and Muon0 against Muon1.

usage: python3 check_data_lumis.py DATA.yaml MASK.json OUT.txt [WORKERS [LIST.json ...]]

DATA.yaml: sidm/configs/ntuples/data_run3_2024.yaml (samples named <primary dataset>_<era>). MASK.json: the lumi
mask of the data ntuples (README, "Data luminosity"). LIST.json: lumi sections, written as a mask is, whose written
events are counted run by run beside those of the run's other lumi sections (the lumi sections for which brilcalc
gives no luminosity or a luminosity of zero: results/lumi_sections_without_luminosity_2024.json and
results/lumi_sections_with_zero_luminosity_2024.json, which compare_events_luminosity.py writes from the table of a
run of this script without them). Every listed file is opened over xrootd and two things are
read: the LuminosityBlocks tree, which has one entry per lumi section the job processed, and the run, lumi section
and event number of every written event. Written to OUT.txt:
- per primary dataset, the lumi sections of the mask that are in no LuminosityBlocks tree of its listed files (an
  output lost after the mask was made would show here), the lumi sections that are in more than one file (their
  events came in several input files, read by different jobs), and the written events inside and outside the mask;
- the events written more than once, by run and event number, within a primary dataset and in both (compared era
  by era, to hold one era in memory at a time), and the runs that are in the files of more than one era;
- the events written per lumi section of the mask in the two primary datasets. The events of a lumi section are
  split evenly between the two, so the two counts differ as two halves of one sample do: z = (n0 - n1) /
  sqrt(n0 + n1) has a spread of about 1 over the lumi sections. A lumi section that lost a large part of its events
  in one primary dataset (an input file missing or not read; a third or more at the 2024 mean of about 350 events
  per primary dataset) or holds events twice stands out by |z| of several units; the same z per run and per era is
  sensitive to a small loss spread over many lumi sections;
- the lumi sections of the mask without a written event, in either primary dataset or in one, written as a mask is
  (the comparison of the two primary datasets does not see a lumi section that is empty in both: its luminosity
  tells whether events are missing).
The script judges nothing: it writes the counts, the distribution of z and its largest values. Beside OUT.txt it
writes OUT_per_lumi_section.tsv, the written events of each primary dataset in every lumi section of the mask (run,
lumi section, n0, n1), for the comparison with the luminosity in compare_events_luminosity.py: a loss common to both
primary datasets can show only there. Needs uproot with xrootd, numpy and yaml.
"""
import collections
import concurrent.futures as cf
import json
import multiprocessing
import os
import sys
import time

import numpy as np
import uproot
import yaml

XROOTD = "root://"
SCALE = 1_000_000  # key of a lumi section: run * SCALE + lumi section
EVENT_SCALE = 1 << 40  # key of an event: run * EVENT_SCALE + event number


def read(job):
    """One file: (sample, lumi-section keys of LuminosityBlocks, keys with written events, events of each, event
    keys, error)."""
    sample, url = job
    err = ""
    for attempt in range(3):
        try:
            with uproot.open(url, timeout=300) as f:
                lb = f["LuminosityBlocks"].arrays(["run", "luminosityBlock"], library="np")
                processed = np.unique(lb["run"].astype(np.int64) * SCALE + lb["luminosityBlock"].astype(np.int64))
                ev = f["Events"].arrays(["run", "luminosityBlock", "event"], library="np")
                keys, counts = np.unique(ev["run"].astype(np.int64) * SCALE + ev["luminosityBlock"].astype(np.int64),
                                         return_counts=True)
                if len(ev["event"]) and int(ev["event"].max()) >= EVENT_SCALE:
                    return sample, None, None, None, None, f"{url}: an event number of {int(ev['event'].max())}"
                ids = ev["run"].astype(np.int64) * EVENT_SCALE + ev["event"].astype(np.int64)
                return sample, processed, keys, counts, ids, ""
        except Exception as e:  # retried, then reported
            err = f"{type(e).__name__}: {e}".replace("\n", " ")[:200]
            time.sleep(10 * (attempt + 1))
    return sample, None, None, None, None, f"{url}: {err}"


def repeated(ids, pds):
    """Of one era's event keys (primary dataset -> arrays): per primary dataset the distinct events and those written
    more than once, then the events that are in both primary datasets."""
    unique, res = {}, {}
    for pd in pds:
        keys = np.concatenate(ids[pd]) if ids[pd] else np.zeros(0, np.int64)
        unique[pd], counts = np.unique(keys, return_counts=True)
        res[pd] = (len(unique[pd]), int((counts > 1).sum()))
    return res, int(np.intersect1d(unique[pds[0]], unique[pds[1]], assume_unique=True).size)


def as_mask(keys):
    """Lumi-section keys in the JSON of a mask: {run: [[first, last], ...]}."""
    res = collections.defaultdict(list)
    for key in sorted(int(k) for k in keys):
        run, ls = str(key // SCALE), key % SCALE
        if res[run] and res[run][-1][1] == ls - 1:
            res[run][-1][1] = ls
        else:
            res[run].append([ls, ls])
    return json.dumps(res)


def zscore(n0, n1):
    """(n0 - n1) / sqrt(n0 + n1), zero where both are zero."""
    tot = n0 + n1
    return np.where(tot > 0, (n0 - n1) / np.sqrt(np.maximum(tot, 1)), 0.0)


def main():
    """Read every listed file, then write the comparison."""
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    data_yaml, mask_json, out_txt = sys.argv[1:4]
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    with open(data_yaml, encoding="utf-8") as f:
        version, = yaml.safe_load(f).values()
    jobs = [(name, version["path"] + s["path"] + file_name)
            for name, s in sorted(version["samples"].items(), key=lambda kv: kv[0].split("_")[::-1])
            for file_name in s["files"]]                  # era by era, the primary datasets of an era together
    if not all(url.startswith(XROOTD) for _, url in jobs):
        sys.exit("the file names of the YAML are not root:// URLs")
    with open(mask_json, encoding="utf-8") as f:
        mask = np.array(sorted(int(run) * SCALE + ls for run, rr in json.load(f).items() for a, b in rr
                               for ls in range(a, b + 1)), dtype=np.int64)
    pds = sorted({name.split("_")[0] for name, _ in jobs})
    if len(pds) != 2:
        sys.exit(f"the comparison is between two primary datasets, the YAML has {pds}")
    print(f"{len(jobs)} files, primary datasets {pds}, mask {len(mask)} lumi sections", flush=True)

    in_files = {pd: collections.Counter() for pd in pds}  # lumi section -> files whose job processed it
    events = {pd: collections.Counter() for pd in pds}    # lumi section -> written events
    ids = {pd: [] for pd in pds}                          # event keys of the era being read, one array per file
    distinct, twice, both = {pd: 0 for pd in pds}, {pd: 0 for pd in pds}, 0
    ids_era = None
    era_of = {}                                           # run -> era (from the sample name)
    eras_of = collections.defaultdict(set)                # run -> eras whose files hold it
    unlisted, errors, done = 0, [], 0
    spawn = multiprocessing.get_context("spawn")
    with cf.ProcessPoolExecutor(workers, mp_context=spawn) as pool:
        for sample, processed, keys, counts, file_ids, err in pool.map(read, jobs):
            done += 1
            if done % 100 == 0:
                print(f"{done}/{len(jobs)} {time.strftime('%H:%M:%S')}", flush=True)
            if err:
                errors.append(err)
                continue
            pd, era = sample.split("_")
            if era != ids_era:                            # an era is complete: count its repeated events, free it
                res, n_both = repeated(ids, pds)
                for d in pds:
                    distinct[d], twice[d] = distinct[d] + res[d][0], twice[d] + res[d][1]
                both, ids, ids_era = both + n_both, {d: [] for d in pds}, era
            in_files[pd].update(processed.tolist())
            events[pd].update(dict(zip(keys.tolist(), counts.tolist())))
            ids[pd].append(file_ids)
            unlisted += int(np.setdiff1d(keys, processed).size)
            for run in np.unique(processed // SCALE).tolist():
                era_of[run] = era
                eras_of[run].add(era)
    if errors:
        sys.exit(f"{len(errors)} file(s) not read, nothing written, e.g. {errors[0]}")
    res, n_both = repeated(ids, pds)
    for d in pds:
        distinct[d], twice[d] = distinct[d] + res[d][0], twice[d] + res[d][1]
    both += n_both
    del ids

    out = [f"# {len(jobs)} files of {data_yaml.rsplit('/', 1)[-1]}; mask {mask_json.rsplit('/', 1)[-1]}, "
           f"{len(mask)} lumi sections in {len(np.unique(mask // SCALE))} runs",
           f"# lumi sections with written events that are not in the LuminosityBlocks tree of their file: {unlisted}",
           "", "# per primary dataset: lumi sections processed (in a LuminosityBlocks tree), of them in the mask, "
           "mask lumi sections in no file, lumi sections in more than one file (of them in the mask), written events "
           "in the mask, outside it"]
    mask_set = set(mask.tolist())
    n = {}
    for pd in pds:
        processed = set(in_files[pd])
        several = {k for k, c in in_files[pd].items() if c > 1}
        inside = sum(c for k, c in events[pd].items() if k in mask_set)
        total = sum(events[pd].values())
        lost = sorted(mask_set - processed)
        out.append(f"{pd}: {len(processed)} {len(processed & mask_set)} {len(lost)} {len(several)} "
                   f"({len(several & mask_set)}) {inside} {total - inside}"
                   + (f"  first missing: {[(k // SCALE, k % SCALE) for k in lost[:5]]}" if lost else ""))
        n[pd] = np.array([events[pd].get(k, 0) for k in mask.tolist()], dtype=np.float64)
    out += ["", "# events written more than once (same run and event number), compared within each era: "
            + ", ".join(f"in {pd} {twice[pd]} of {distinct[pd]} distinct events" for pd in pds)
            + f", in both primary datasets {both}",
            f"# runs in the files of more than one era: {sum(len(e) > 1 for e in eras_of.values())}"]
    n0, n1 = n[pds[0]], n[pds[1]]
    with open(os.path.splitext(out_txt)[0] + "_per_lumi_section.tsv", "w", encoding="utf-8") as f:
        f.write(f"run\tlumi_section\t{pds[0]}\t{pds[1]}\n")
        f.writelines(f"{k // SCALE}\t{k % SCALE}\t{int(a)}\t{int(b)}\n" for k, a, b in zip(mask.tolist(), n0, n1))
    z = zscore(n0, n1)
    out += ["", f"# events written per lumi section of the mask, {pds[0]} (n0) against {pds[1]} (n1); "
            "z = (n0 - n1) / sqrt(n0 + n1)",
            f"lumi sections {len(mask)}; without a written event in either {int(((n0 + n1) == 0).sum())}, in "
            f"{pds[0]} only {int(((n0 == 0) & (n1 > 0)).sum())}, in {pds[1]} only {int(((n1 == 0) & (n0 > 0)).sum())}",
            f"  without a written event in either: {as_mask(mask[(n0 + n1) == 0])}",
            f"  without a written event in {pds[0]} only: {as_mask(mask[(n0 == 0) & (n1 > 0)])}",
            f"  without a written event in {pds[1]} only: {as_mask(mask[(n1 == 0) & (n0 > 0)])}",
            f"events per lumi section: mean {n0.mean():.1f} and {n1.mean():.1f}, median {np.median(n0 + n1) / 2:.1f}; "
            f"lumi sections with fewer than 50 events in the two together {int(((n0 + n1) < 50).sum())}",
            f"z: mean {z.mean():+.4f}, standard deviation {z.std():.4f}; |z| > 3: {int((abs(z) > 3).sum())} "
            f"(a unit Gaussian gives {0.0026998 * len(mask):.0f}), > 4: {int((abs(z) > 4).sum())} "
            f"({0.00006334 * len(mask):.1f}), > 5: {int((abs(z) > 5).sum())} ({0.0000005733 * len(mask):.2f})",
            "largest |z| (run, lumi section, n0, n1, z):"]
    for i in np.argsort(-abs(z))[:15]:
        out.append(f"  {mask[i] // SCALE} {mask[i] % SCALE} {int(n0[i])} {int(n1[i])} {z[i]:+.2f}")
    runs = mask // SCALE
    out += ["", "# the same per run: runs, mean and standard deviation of z, runs with |z| > 3, and the 8 largest |z| "
            "(run, lumi sections, n0, n1, z)"]
    per_run = []
    for run in np.unique(runs):
        sel = runs == run
        per_run.append((int(run), int(sel.sum()), n0[sel].sum(), n1[sel].sum()))
    zr = zscore(np.array([r[2] for r in per_run]), np.array([r[3] for r in per_run]))
    out.append(f"runs {len(per_run)}; z: mean {zr.mean():+.4f}, standard deviation {zr.std():.4f}; |z| > 3: "
               f"{int((abs(zr) > 3).sum())} (a unit Gaussian gives {0.0026998 * len(per_run):.1f})")
    for i in np.argsort(-abs(zr))[:8]:
        out.append(f"  {per_run[i][0]} {per_run[i][1]} {int(per_run[i][2])} {int(per_run[i][3])} {zr[i]:+.2f}")
    out += ["", "# the same per era (era, runs, lumi sections, n0, n1, z)"]
    for era in sorted(set(era_of.values())):
        rows = [r for r in per_run if era_of.get(r[0]) == era]
        a, b = sum(r[2] for r in rows), sum(r[3] for r in rows)
        out.append(f"  {era} {len(rows)} {sum(r[1] for r in rows)} {int(a)} {int(b)} "
                   f"{float(zscore(np.array([a]), np.array([b]))[0]):+.2f}")
    a, b = n0.sum(), n1.sum()
    out.append(f"  all {len(per_run)} {len(mask)} {int(a)} {int(b)} "
               f"{float(zscore(np.array([a]), np.array([b]))[0]):+.2f}")
    for list_json in sys.argv[5:]:
        with open(list_json, encoding="utf-8") as f:
            listed = {int(run): {ls for a, b in rr for ls in range(a, b + 1)} for run, rr in json.load(f).items()}
        out += ["", f"# lumi sections of {list_json.rsplit('/', 1)[-1]} in the mask, per run: run, lumi sections "
                "of the list, written events in them (both primary datasets), other lumi sections of the run, written "
                "events in those"]
        sums = np.zeros(4, dtype=np.int64)
        for run in sorted(listed):
            sel = runs == run
            inlist = sel & np.isin(mask % SCALE, sorted(listed[run]))
            rest = sel & ~inlist
            row = np.array([inlist.sum(), (n0 + n1)[inlist].sum(), rest.sum(), (n0 + n1)[rest].sum()], dtype=np.int64)
            sums += row
            out.append(f"  {run} " + " ".join(str(int(x)) for x in row))
        out.append("  all " + " ".join(str(int(x)) for x in sums))
    with open(out_txt, "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")
    print("\n".join(out[:12]))
    print("CHECKDONE", flush=True)


if __name__ == "__main__":
    main()
