#!/usr/bin/env python3
"""Location YAMLs and skim factors of the 2024 ntuples from the per-file table of scan_outputs.py.

usage: python3 make_locations.py FILES.tsv DATASETS.txt EXCLUDED_INPUTS.txt OUT_DIR

FILES.tsv: scan_outputs.py output. DATASETS.txt: the dataset list of the production (kind, DAS name, files, events,
bytes). EXCLUDED_INPUTS.txt: input files left out of the production on purpose (DAS name, LFN, events), whose events
are therefore missing from the Runs sums. Writes OUT_DIR/data_run3_2024.yaml, OUT_DIR/backgrounds_run3_2024.yaml,
OUT_DIR/samples_left_out_2024.yaml and OUT_DIR/locations_summary_2024.txt once every check has passed, and stops with
an error (nothing written) if one fails:
- every row of the table and every line of the two lists is whole, every file was read (no ERROR row), has an
  Events tree and is in the table once, by the path EOS resolves it to (a file reached under two names of an area is
  one file);
- no dataset is in DATASETS.txt twice and no input file in EXCLUDED_INPUTS.txt twice (its events would be taken off
  the DAS count twice); every path of the table starts at /store/;
- every dataset of DATASETS.txt is a 2024 one and has files; every file belongs to a dataset of it, sits under that
  dataset's directories and has its kind (data or mc);
- simulation: the Runs genEventCount summed over a dataset's files equals the DAS event count minus the events of its
  excluded inputs (each job counts every event it read, so a file counted twice or a job lost would show here);
- simulation: the datasets of a sample are one primary dataset in one processing, each extension once;
- data: the datasets of a sample have no run in common (two processings of the same runs would count them twice).
  A data output lost after its job finished is not seen here; that needs the CRAB task records or
  check_data_lumis.py (README, "Production result and file lists");
- every sample has a file with written events (a data dataset without any, in a sample of several, is named in the
  summary); the generator-weight sums of a simulation dataset are finite numbers, and those of the written events of
  a sample do not sum to zero (skim_factor would be zero, and the processor divides by it);
- every file name, rebuilt from a written YAML as the analysis code does, is one of the scanned files, and none is
  missing; year, is_data and skim_factor read back from the YAML as they were computed;
- no comment line of a YAML is a list item with a file name ("# - x.root"): sidm/tools/file_census.py reads such a
  line as a file retired from the sample above it.
Samples whose files sit in two EOS areas (outputs of later reruns) get an empty path and file names that start below
/store/.

Samples: a data sample is one primary dataset in one era (its two 2024I datasets cover disjoint runs);
a simulation sample is one primary dataset with its extensions. Its name is the primary dataset without tune and
generator and with the collision energy kept (WW_13p6TeV): sidm/configs/cross_sections.yaml is keyed by sample name
alone, and its WW, WZ and ZZ are the 13 TeV cross sections of the 2018 samples, which a 2024 sample of that name
would be given without a warning.

skim_factor = genWeight sum of the written events over genEventSumw, both summed over every file of the sample, so
that the processor's sum of genWeight over the listed files divided by skim_factor (scaled_sum_weights in
sidm/tools/sidm_processor.py) is the generator-weight sum of every event read. Files without written events are left
out of the lists (their Events tree has no genWeight or object branch for the processor to read) but their Runs sums
stay in the skim factor: their input events were read and failed the trigger filter. The factor is exact whatever the
filter keeps. What a normalisation from it needs is a genEventSumw that a handful of events do not carry. The measure
is the relative statistical uncertainty of the sum over the n events read, sqrt(genEventSumw2 / genEventSumw^2 - 1/n):
zero for equal weights, 1/sqrt(k) when k events carry the sum (genEventSumw^2 / genEventSumw2 is the effective number
of events). A yield is a ratio to genEventSumw: read from the whole list, it carries this uncertainty on top of the
statistical error of its histogram in full when the events that carry the sum of squares fail the selection, none of
it when the selected events are typical of the sample (the error of the histogram alone then already overstates that
of the yield), and more than all of it where the weights of the selected events sum to a negative number (README,
"Production result and file lists"). A simulation sample gets a WARNING comment above its
YAML entry and a line in the summary if the measure is above 1%. It is left out of the location YAML (the summary says
"left out"; a comment in its place says why), and its entry goes to samples_left_out_2024.yaml, a file of the same
format that is kept with the results of this folder and not with the location YAMLs, if the measure is above 10% (the
sum is then a few events' and its uncertainty is not known either), if the sum is negative (the weight the sample is
normalised with, luminosity x cross section / genEventSumw, is then negative, and every event counts with the opposite
sign), or if the generator weights of the written events sum to a negative number while genEventSumw is positive
(skim_factor and the yield of the sample after the filter are negative; a WARNING of its own, in addition to any of
those above). The summary also gives, per dataset, the mean generator weight of the events read over that of the
events written and the effective number of events read, and per sample the measure and the effective number of written
events.
"""
import collections
import csv
import hashlib
import itertools
import math
import os
import re
import sys
import textwrap

import yaml

VERSION = "sidmnano_65e6969a_ws20_l2novtx_mu37"
YEAR = "2024"
PREFIX = "root://cmseos.fnal.gov//store/"
GENERATORS = ("_madgraphMLM-pythia8", "_powhegMINNLO-pythia8-photos", "_powheg-pythia8", "_pythia8")
TUNE_ENERGY = "_TuneCP5_13p6TeV"
MAX_SUM_UNCERTAINTY = 0.01
UNUSABLE_SUM_UNCERTAINTY = 0.1
LEFT_OUT_YAML = "samples_left_out_2024.yaml"
COMMENTED_FILE = re.compile(r"\s*#\s*-\s*\S+\.root\b")  # what sidm/tools/file_census.py takes for a retired file
LEFT_OUT = f"Left out of the location YAML: its entry is in results/{LEFT_OUT_YAML} next to make_locations.py."
NEEDED = ("key", "kind", "path", "eos_path", "events", "sumw_written", "sumw2_written", "runs_sumw", "runs_sumw2",
          "runs_count", "runs_entries", "data_runs")


def fail(msg):
    """Stop with the failed check."""
    sys.exit(f"CHECK FAILED: {msg}")


def sample_name(kind, das):
    """Sample of a dataset: primary dataset and era on data; on simulation the primary dataset without tune and
    generator, with the collision energy kept."""
    primary, processed = das.split("/")[1:3]
    if kind == "data":
        era = re.match(r"Run(2024[A-Z])-", processed)
        if not era:
            fail(f"not a 2024 data dataset: {das}")
        return f"{primary}_{era.group(1)}"
    if not processed.startswith("RunIII2024Summer24"):
        fail(f"not a 2024 simulation dataset: {das}")
    for g in GENERATORS:
        if primary.endswith(g) and primary[: -len(g)].endswith(TUNE_ENERGY):
            return primary[: -len(g) - len(TUNE_ENERGY)] + "_13p6TeV"
    fail(f"{primary} does not end with {TUNE_ENERGY} and one of the generators {GENERATORS}")
    return None


def processing(das):
    """Processing string of a simulation dataset without extension and version, and its extension number (0: none)."""
    processed = das.split("/")[2]
    m = re.fullmatch(r"(.+?)(?:_ext(\d+))?-v\d+", processed)
    if not m:
        fail(f"no version at the end of {processed}")
    return m.group(1), int(m.group(2) or 0)


def yaml_float(x):
    """repr of a float in a form YAML reads back as a float (PyYAML reads 1e-05 as a string)."""
    text = repr(float(x))
    if "e" in text and "." not in text.split("e")[0]:
        text = text.replace("e", ".0e")
    return text


def list_lines(path, fields):
    """The fields of each line of a list, comments and empty lines left out; a line with another number of fields is
    an error."""
    with open(path, encoding="utf-8") as lines:
        for line in lines:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            if len(line.split()) != len(fields):
                fail(f"{path}: not '{' '.join(f'<{name}>' for name in fields)}': {line.strip()}")
            yield line.split()


def read_lists(datasets_txt, excluded_txt):
    """The datasets of the production, das -> (kind, DAS events), and the excluded input events per dataset. A dataset
    or an excluded file listed twice is an error."""
    datasets = {}
    for kind, das, _, nev, _ in list_lines(datasets_txt, ("kind", "DAS name", "files", "events", "bytes")):
        if das in datasets:
            fail(f"{datasets_txt}: {das} is listed twice")
        datasets[das] = (kind, int(nev))
    excluded, lfns = collections.Counter(), set()
    for das, lfn, nev in list_lines(excluded_txt, ("DAS name", "LFN", "events")):
        if lfn in lfns:
            fail(f"{excluded_txt}: {lfn} is listed twice")
        lfns.add(lfn)
        excluded[das] += int(nev)
    return datasets, excluded


def read_table(tsv, datasets, datasets_txt):
    """The rows of the per-file table by dataset, after the checks on the table itself."""
    with open(tsv, encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        columns = reader.fieldnames or ()
    lacking = sorted(set(NEEDED) - set(columns))
    if lacking:
        fail(f"{tsv} has no column {lacking}: made by an earlier scan_outputs.py")
    if not rows:
        fail(f"{tsv} has no row")
    cut = [i for i, r in enumerate(rows, 2) if None in r or None in r.values()]
    if cut:
        fail(f"line {cut[0]} of {tsv} has not the {len(columns)} columns of the header (a table cut short?)")
    errors = [r["path"] for r in rows if r["events"] == "ERROR"]
    if errors:
        fail(f"{len(errors)} file(s) not read, e.g. {errors[0]}")
    no_tree = [r["path"] for r in rows if int(r["events"]) < 0]
    if no_tree:
        fail(f"{len(no_tree)} file(s) without an Events tree, e.g. {no_tree[0]}")
    for column in ("path", "eos_path"):
        twice = sorted(p for p, n in collections.Counter(r[column] for r in rows).items() if n > 1)
        if twice:
            fail(f"{len(twice)} file(s) in the table more than once, e.g. {twice[0]}")
    by_hash = {hashlib.sha1(d.encode()).hexdigest()[:8]: d for d in datasets}
    per = collections.defaultdict(list)
    for r in rows:
        if not r["path"].startswith("/store/"):
            fail(f"{r['path']}: not a path from /store/ down")
        das = by_hash.get(r["key"][-8:])
        if das is None:
            fail(f"{r['path']}: key {r['key']} does not end in the sha1 (first 8 hex digits) of a dataset of "
                 f"{datasets_txt}")
        if r["kind"] != datasets[das][0]:
            fail(f"{r['path']}: {r['kind']} in the table, {datasets[das][0]} for {das} in {datasets_txt}")
        primary, processed = das.split("/")[1:3]
        if f"/{primary}/{processed}/" not in r["path"]:
            fail(f"{r['path']} is not under the directories of its dataset, {das}")
        per[das].append(r)
    missing = sorted(set(datasets) - set(per))
    if missing:
        fail(f"no files for {missing}")
    return per


def yaml_top(entries):
    """The lines above the entries of a YAML. One without entries gets an empty mapping: a bare key reads as null."""
    return [f"{VERSION}:", f"  path: {PREFIX}", "  samples:" + ("" if entries else " {}")]


def main():
    """Check the table, group its datasets into samples, write the YAMLs and the summary."""
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    tsv, datasets_txt, excluded_txt, out_dir = sys.argv[1:5]
    datasets, excluded = read_lists(datasets_txt, excluded_txt)
    per = read_table(tsv, datasets, datasets_txt)
    for das in excluded:
        if das not in per:
            fail(f"excluded input of a dataset outside the list: {das}")

    samples = collections.defaultdict(lambda: {"datasets": [], "files": [], "zero": 0, "sw": 0.0, "sw2": 0.0,
                                               "rsw": 0.0, "rsw2": 0.0, "read": 0, "written": 0, "spread": 0.0,
                                               "warn": [], "out": False})
    runs = {}  # data dataset -> runs of its written events
    split = []  # simulation outputs whose job wrote a run in fragments (the scan takes the last entry of each run)
    lines = ["# per dataset: files (listed + without events), events written; simulation: Runs genEventCount, DAS "
             "events, excluded input events, dataset skim factor, mean genWeight of the events read over that of the "
             "events written, effective number of events read (genEventSumw^2 / genEventSumw2)",
             f"{'dataset':130s} {'files':>6s} {'empty':>5s} {'written':>11s} {'read':>11s} {'DAS':>11s} "
             f"{'excl':>6s} {'skim':>12s} {'w read/wr':>9s} {'eff. read':>11s}"]
    for das in sorted(per):
        kind, das_events = datasets[das]
        rs = per[das]
        listed = sorted(r["path"] for r in rs if int(r["events"]) > 0)
        empty = len(rs) - len(listed)
        written = sum(int(r["events"]) for r in rs)
        s = samples[(kind, sample_name(kind, das))]
        s["datasets"].append(das)
        s["files"] += listed
        s["zero"] += empty
        s["written"] += written
        if kind == "mc":
            sw, sw2, rsw, rsw2 = (sum(float(r[c]) for r in rs)
                                  for c in ("sumw_written", "sumw2_written", "runs_sumw", "runs_sumw2"))
            read = sum(int(r["runs_count"]) for r in rs)
            if read != das_events - excluded[das]:
                fail(f"{das}: Runs genEventCount {read} != DAS {das_events} - excluded {excluded[das]}")
            if not all(math.isfinite(x) for x in (sw, sw2, rsw, rsw2)):
                fail(f"{das}: a generator-weight sum of its files is not a finite number")
            if not rsw or not rsw2:
                fail(f"{das}: the Runs genEventSumw or genEventSumw2 of its files sum to zero")
            s["sw"] += sw
            s["sw2"] += sw2
            s["rsw"] += rsw
            s["rsw2"] += rsw2
            s["read"] += read
            ratio = f"{(rsw / read) / (sw / written):9.4g}" if sw and written else f"{'-':>9s}"
            lines.append(f"{das:130s} {len(rs):6d} {empty:5d} {written:11d} {read:11d} {das_events:11d} "
                         f"{excluded[das]:6d} {sw / rsw:12.6g} {ratio} {rsw * rsw / rsw2:11.6g}")
        else:
            runs[das] = {int(x) for r in rs for x in r["data_runs"].split(",") if x}
            lines.append(f"{das:130s} {len(rs):6d} {empty:5d} {written:11d}")
        split.extend(f"{r['path']} ({r['runs_entries']} Runs entries)" for r in rs
                     if r["runs_entries"] not in ("", "1"))

    merged = []  # data samples of several datasets, with the runs of each
    for (kind, name), s in sorted(samples.items()):
        if not s["files"]:
            fail(f"{name}: no output file with written events")
        if kind == "mc":
            families = {(d.split("/")[1], processing(d)[0]) for d in s["datasets"]}
            extensions = [processing(d)[1] for d in s["datasets"]]
            if len(families) != 1 or len(set(extensions)) != len(extensions):
                fail(f"{name} would merge datasets that are not one primary dataset in one processing, each "
                     f"extension once: {s['datasets']}")
            if not s["rsw"]:
                fail(f"{name}: the Runs genEventSumw of its datasets sum to zero")
            if not s["sw"]:
                fail(f"{name}: the generator weights of its written events sum to zero")
            if not math.isfinite(s["sw"] / s["rsw"]) or not s["sw"] / s["rsw"]:
                fail(f"{name}: skim_factor {s['sw'] / s['rsw']}")
            square = s["rsw"] * s["rsw"]
            s["spread"] = spread = (max(0.0, s["rsw2"] * s["read"] - square) / (square * s["read"])) ** 0.5
            power = (f"the {s['read']} events read have an effective number of {square / s['rsw2']:.3g} "
                     "(genEventSumw^2 / genEventSumw2)")
            if s["rsw"] < 0:
                s["out"] = True
                s["warn"].append(f"the generator weights of the events read sum to a negative number, {s['rsw']:.4g} "
                                 f"(known to {100 * spread:.3g}%). The weight the sample is normalised with, "
                                 "luminosity x cross section / genEventSumw, is then negative: every event counts "
                                 "with the opposite sign, and a yield still comes out positive wherever the selected "
                                 f"weights sum to a negative number too. {LEFT_OUT}")
            elif spread > UNUSABLE_SUM_UNCERTAINTY:
                s["out"] = True
                s["warn"].append(f"genEventSumw is carried by a few events: {power}. The sample cannot be "
                                 f"normalised with this skim_factor. {LEFT_OUT}")
            elif spread > MAX_SUM_UNCERTAINTY:
                s["warn"].append(f"genEventSumw is known to {100 * spread:.3g}% only: {power}. A yield from the "
                                 "whole list, normalised with this skim_factor, carries up to that uncertainty on "
                                 "top of the statistical error of its histogram if the weights of the selected "
                                 "events sum to a positive number, and more if they sum to a negative number "
                                 "(README, \"Production result and file lists\").")
            if s["sw"] < 0 < s["rsw"]:
                s["out"] = True
                s["warn"].append("the generator weights of the written events sum to a negative number, "
                                 f"{s['sw']:.4g}: skim_factor is negative, and so is the yield of the sample after "
                                 f"the filter. {LEFT_OUT}")
            continue
        for a, b in itertools.combinations(s["datasets"], 2):
            shared = sorted(runs[a] & runs[b])
            if shared:
                fail(f"{name}: {a} and {b} have {len(shared)} run(s) in common, e.g. {shared[:3]}")
        if len(s["datasets"]) > 1:
            merged.append(f"{name}: " + "; ".join(
                f"{d} runs {min(runs[d])} to {max(runs[d])} ({len(runs[d])})" if runs[d] else f"{d} no written events"
                for d in s["datasets"]))

    lines += ["", f"# simulation outputs whose job wrote a run in fragments (last Runs entry of each run used): "
              f"{len(split)}"] + split
    warns = [f"{name}: {w}" for (_, name), s in sorted(samples.items()) for w in s["warn"]]
    lines += ["", "# WARNINGs of the simulation samples (the relative uncertainty of genEventSumw, "
              "sqrt(genEventSumw2 / genEventSumw^2 - 1 / events read), is above "
              f"{100 * MAX_SUM_UNCERTAINTY:g}%; a sample is left out of the location YAML, its entry written to "
              f"{LEFT_OUT_YAML}, if that is above {100 * UNUSABLE_SUM_UNCERTAINTY:g}%, if genEventSumw is negative, "
              f"or if skim_factor is negative with genEventSumw positive): {len(warns)}"
              ] + warns
    lines += ["", f"# data samples made of several datasets, which have no run in common: {len(merged)}"] + merged
    lines += ["", "# per sample: datasets, listed files, files without events, skim_factor, events written, effective "
              "number of events written (their genWeight sum squared over the sum of the squares), relative "
              f"uncertainty of genEventSumw; 'left out': the entry is in {LEFT_OUT_YAML}, not in the location YAML"]
    for (kind, name), s in sorted(samples.items()):
        tail = "-"
        if kind == "mc":
            tail = (f"{yaml_float(s['sw'] / s['rsw'])} {s['written']} {s['sw'] * s['sw'] / s['sw2']:.6g} "
                    f"{s['spread']:.3g}" + (" left out" if s["out"] else ""))
        lines.append(f"{kind:4s} {name:45s} {len(s['datasets']):2d} {len(s['files']):5d} {s['zero']:4d} {tail}")

    texts = {"locations_summary_2024.txt": "\n".join(lines) + "\n"}
    # the entries of the samples left out of the location YAML
    left = [LEFT_HEADER.rstrip("\n")] + yaml_top(any(s["out"] for s in samples.values()))
    for kind, fname in (("data", "data_run3_2024.yaml"), ("mc", "backgrounds_run3_2024.yaml")):
        live = any(k == kind and not s["out"] for (k, _), s in samples.items())
        out = [HEADER[kind].rstrip("\n")] + yaml_top(live)
        for (k, name), s in sorted(samples.items()):
            if k != kind:
                continue
            rel = [f[len("/store/"):] for f in s["files"]]
            # files of later reruns sit in another EOS area: then the common directory is "" and the files keep
            # their full path below /store/
            base = os.path.commonpath([os.path.dirname(f) for f in rel])
            base = base + "/" if base else ""
            head = [f"    # {', '.join(s['datasets'])}"]
            warn = [line for w in s["warn"] for line in textwrap.wrap("WARNING " + w, 110)]
            head += ["    # " + line for line in warn]
            if s["zero"]:
                head.append(f"    # {s['zero']} output file(s) without written events left out"
                            + (" (their Runs sums are in skim_factor)" if kind == "mc" else ""))
            entry = [f"    {name}:", f"      path: '{base}'", f"      year: '{YEAR}'"]
            entry.append("      is_data: true" if kind == "data"
                         else f"      skim_factor: {yaml_float(s['sw'] / s['rsw'])}")
            entry.append("      files:")
            entry += [f"      - {f[len(base):]}" for f in rel]
            if s["out"]:
                left += head + entry
                out += [f"    # {name} is not in this file."] + ["    # " + line for line in warn]
            else:
                out += head + entry
        texts[fname] = "\n".join(out) + "\n"
    texts[LEFT_OUT_YAML] = "\n".join(left) + "\n"
    # read the YAMLs back as the analysis code does: file names (path + sample path + file) and metadata
    seen = set()
    for fname, text in texts.items():
        if not fname.endswith(".yaml"):
            continue
        if any(COMMENTED_FILE.match(line) for line in text.splitlines()):
            fail(f"{fname}: a comment line is a list item with a file name")
        parsed = yaml.safe_load(text)[VERSION]
        kind = "data" if fname.startswith("data") else "mc"
        names = sorted(name for (k, name), s in samples.items() if k == kind and s["out"] == (fname == LEFT_OUT_YAML))
        if sorted(parsed["samples"] or {}) != names:
            fail(f"{fname}: samples read back {sorted(parsed['samples'] or {})}, written {names}")
        for name in names:
            s, v = samples[(kind, name)], parsed["samples"][name]
            got = sorted(parsed["path"] + v["path"] + f for f in v["files"])
            if got != sorted(PREFIX + f[len("/store/"):] for f in s["files"]):
                fail(f"{fname}: the file names of {name} do not rebuild to the scanned ones")
            want = {"year": YEAR, "is_data": True} if kind == "data" else {"year": YEAR,
                                                                         "skim_factor": s["sw"] / s["rsw"]}
            meta = {key: value for key, value in v.items() if key not in ("path", "files")}
            if meta != want or not isinstance(meta.get("skim_factor", 0.0), float):
                fail(f"{fname}: {name} reads back {meta}, computed {want}")
            seen.add((kind, name))
    if seen != set(samples):
        fail(f"samples in no YAML: {sorted(set(samples) - seen)}")
    os.makedirs(out_dir, exist_ok=True)
    for fname, text in texts.items():
        with open(os.path.join(out_dir, fname), "w", encoding="utf-8") as f:
            f.write(text)
    print("\n".join(lines[-(len(samples) + 1):]))
    print("MAKEDONE")


COMMON = """\
# Made by sidm/studies/run3_miniaod_ntuples/s5/crab/make_locations.py from the files written by the 2024 CRAB
# production (ntuple definition 65e6969a, window scale 20, trigger filter l2novtx_mu37); see that folder's README.
# Only events that fired one of the four L2 NoVtx paths (HLT_DoubleL2Mu23NoVtx_2Cha,
# HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed, HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4,
# HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4) or HLT_Mu37_TkMu27 are written, so every other trigger bit is biased.
# Files sit under two base directories (lpcmetx and the producer's user area).
"""
HEADER = {
    "data": COMMON + """\
# Muon0 and Muon1, eras C to I (2024B, PromptReco only, was not produced). Each event is in one of the two primary
# datasets, and the golden lumi sections processed in both are the 2024 golden_json of sidm/configs/run_periods.yaml,
# sidm/data/Cert_Collisions2024_378981_386951_Golden_processed_Muon0_Muon1.json: 109.380 /fb (brilcalc,
# normtag_PHYSICS; for 75 of its lumi sections, about 0.016 /fb by their written events, brilcalc returns no
# luminosity, with the normtag or without, and they are not in that number, and at least 0.012 /fb of the number is
# luminosity without events, most of it recorded after a beam dump). The luminosity is that of the two primary
# datasets read together.
# Consume via make_fileset(samples, 'sidmnano_65e6969a_ws20_l2novtx_mu37', location_cfg='data_run3_2024.yaml').
""",
    "mc": COMMON + """\
# Summer24 (RunIII2024Summer24MiniAODv6), each sample one primary dataset with its extensions, named by the primary
# dataset without tune and generator and with the collision energy kept: sidm/configs/cross_sections.yaml is keyed
# by sample name alone, and its WW, WZ and ZZ are 13 TeV values. skim_factor is the genWeight sum of the written
# events over the Runs genEventSumw, which counts every event read, summed over every output file of the sample
# (files without written events included). It is exact for the whole list and holds for any part of it that is a
# fair sample of the whole (README, "Production result and file lists"). A genEventSumw taken from the Runs trees of
# the listed files would miss the outputs without written events. A WARNING comment above a sample says so where its
# genEventSumw is negative or known to 1% or worse, or where its genEventSumw is positive and its skim_factor
# negative; a sample that cannot be normalised (genEventSumw negative or known to worse than 10%, or skim_factor
# negative) is not in this file: a comment in its place says why, and its entry is in
# results/samples_left_out_2024.yaml of that folder. One input file of TTto4Q ext2 is corrupt in every replica and
# was not processed (18,000 of the 199 million events of that dataset).
# DYto2Mu-4Jets_Bin-MLL-* (madgraph) and DYto2Mu_Bin-MLL-* (powheg) cover the same dimuon masses: do not use two
# samples for the same mass range.
# Consume via make_fileset(samples, 'sidmnano_65e6969a_ws20_l2novtx_mu37', location_cfg='backgrounds_run3_2024.yaml').
""",
}
LEFT_HEADER = """\
# Made by sidm/studies/run3_miniaod_ntuples/s5/crab/make_locations.py: the simulation samples of the 2024 CRAB
# production that are left out of sidm/configs/ntuples/backgrounds_run3_2024.yaml because they cannot be normalised
# (the WARNING above each entry says why; README of that folder, "Production result and file lists"). The format is
# that of a location YAML, for a study of the samples themselves: skim_factor is what its definition (the genWeight
# sum of the written events over genEventSumw) gives for them, and no yield normalised with it is meaningful.
"""

if __name__ == "__main__":
    main()
