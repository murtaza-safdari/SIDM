#!/usr/bin/env python3
"""Location YAMLs and skim factors of the 2024 ntuples from the per-file table of scan_outputs.py.

usage: python3 make_locations.py FILES.tsv DATASETS.txt EXCLUDED_INPUTS.txt OUT_DIR

FILES.tsv: scan_outputs.py output. DATASETS.txt: the dataset list of the production (kind, DAS name, files, events,
bytes). EXCLUDED_INPUTS.txt: input files left out of the production on purpose (DAS name, LFN, events), whose events
are therefore missing from the Runs sums. Writes OUT_DIR/data_run3_2024.yaml, OUT_DIR/backgrounds_run3_2024.yaml and
OUT_DIR/summary_2024.txt, and stops with an error if any check fails:
- every file of the table was read (no ERROR row);
- every dataset of DATASETS.txt has files, and no file belongs to a dataset outside it;
- simulation: the Runs genEventCount summed over a dataset's files equals the DAS event count minus the events of its
  excluded inputs (each job counts every event it read, so a file counted twice or a job lost would show here);
- every file name, rebuilt from a written YAML as the analysis code does, is one of the scanned files, and none is
  missing.
A simulation dataset whose mean generator weight over the events read differs from that over the events written by
more than a factor 10 gets a WARNING comment in its YAML entry and a line in the summary: its genEventSumw is carried
by events the filter rejected, so the normalization does not describe the written events. Samples whose files sit in
two EOS areas (outputs of later reruns) get an empty path and files named from /store/ down.

Samples: a data sample is one primary dataset in one era (the two 2024I datasets of a stream cover disjoint runs);
a simulation sample is one primary dataset with its extensions. Files without written events are left out of the
lists (the processor cannot read an Events tree without branches) but their Runs sums stay in the skim factor:
their input events were read and failed the trigger filter. skim_factor = genWeight sum of the written events over
genEventSumw, both summed over every file of the sample, so that the processor's sum of genWeight over the listed
files divided by skim_factor (scaled_sum_weights in sidm/tools/sidm_processor.py) is the generator-weight sum of every
event read.
"""
import collections
import csv
import hashlib
import os
import re
import sys

import yaml

VERSION = "sidmnano_65e6969a_ws20_l2novtx_mu37"
PREFIX = "root://cmseos.fnal.gov//store/"
GENERATORS = ("_madgraphMLM-pythia8", "_powhegMINNLO-pythia8-photos", "_powheg-pythia8", "_pythia8")


def sample_name(kind, das):
    primary, processed = das.split("/")[1:3]
    if kind == "data":
        return f"{primary}_{re.match(r'Run(2024[A-Z])', processed).group(1)}"
    name = primary.replace("_TuneCP5_13p6TeV", "")
    for g in GENERATORS:
        if name.endswith(g):
            return name[: -len(g)]
    raise ValueError(f"no generator suffix in {primary}")


def fail(msg):
    sys.exit(f"CHECK FAILED: {msg}")


def main():
    tsv, datasets_txt, excluded_txt, out_dir = sys.argv[1:5]
    datasets = {}  # das -> (kind, das events)
    for line in open(datasets_txt):
        if line.startswith("#") or not line.strip():
            continue
        kind, das, _, nev, _ = line.split()
        datasets[das] = (kind, int(nev))
    by_hash = {hashlib.sha1(d.encode()).hexdigest()[:8]: d for d in datasets}
    excluded = collections.Counter()
    for line in open(excluded_txt):
        if line.startswith("#") or not line.strip():
            continue
        das, _, nev = line.split()
        excluded[das] += int(nev)

    rows = list(csv.DictReader(open(tsv), delimiter="\t"))
    errors = [r["path"] for r in rows if r["events"] == "ERROR"]
    if errors:
        fail(f"{len(errors)} files not read, e.g. {errors[0]}")
    per = collections.defaultdict(list)
    for r in rows:
        das = by_hash.get(r["key"][-8:])
        if das is None:
            fail(f"dataset key {r['key']} is not in {datasets_txt}")
        per[das].append(r)
    missing = sorted(set(datasets) - set(per))
    if missing:
        fail(f"no files for {missing}")

    samples = collections.defaultdict(lambda: {"datasets": [], "files": [], "zero": 0, "sw": 0.0, "rsw": 0.0,
                                               "warn": []})
    split = []  # simulation outputs whose job wrote a run in fragments (the scan takes the last entry of each run)
    lines = ["# per dataset: files (listed + without events), events written; simulation: Runs genEventCount, DAS "
             "events, excluded input events, dataset skim factor",
             f"{'dataset':130s} {'files':>6s} {'empty':>5s} {'written':>11s} {'read':>11s} {'DAS':>11s} "
             f"{'excl':>6s} {'skim':>10s}"]
    for das in sorted(per):
        kind, das_events = datasets[das]
        rs = per[das]
        listed = sorted(r["path"] for r in rs if int(r["events"]) > 0)
        empty = len(rs) - len(listed)
        written = sum(max(int(r["events"]), 0) for r in rs)
        s = samples[(kind, sample_name(kind, das))]
        s["datasets"].append(das)
        s["files"] += listed
        s["zero"] += empty
        if kind == "mc":
            sw = sum(float(r["sumw_written"]) for r in rs)
            rsw = sum(float(r["runs_sumw"]) for r in rs)
            read = sum(int(r["runs_count"]) for r in rs)
            if read != das_events - excluded[das]:
                fail(f"{das}: Runs genEventCount {read} != DAS {das_events} - excluded {excluded[das]}")
            s["sw"] += sw
            s["rsw"] += rsw
            # Mean generator weight of the events read over that of the events written: close to 1 when the filter
            # keeps a fair sample of the weights (0.94 to 1.01 in the 2024 backgrounds). Far from 1, a few events
            # outside the written ones carry most of genEventSumw, and the normalization rests on them.
            ratio = (rsw / read) / (sw / written) if sw and written else float("nan")
            if not 0.1 < ratio < 10:
                s["warn"].append(f"{das}: mean genWeight of the events read is {ratio:.2g} times that of the "
                                 "events written")
            lines.append(f"{das:130s} {len(rs):6d} {empty:5d} {written:11d} {read:11d} {das_events:11d} "
                         f"{excluded[das]:6d} {sw / rsw:10.6f}")
        else:
            lines.append(f"{das:130s} {len(rs):6d} {empty:5d} {written:11d}")
        split.extend(f"{r['path']} ({r['runs_entries']} Runs entries)" for r in rs if r["runs_entries"] not in ("", "1"))
    for das in excluded:
        if das not in per:
            fail(f"excluded input of a dataset outside the list: {das}")

    lines += ["", f"# simulation outputs whose job wrote a run in fragments (last Runs entry of each run used): "
              f"{len(split)}"] + split
    warns = [w for s in samples.values() for w in s["warn"]]
    lines += ["", f"# simulation datasets whose normalization rests on events outside the written ones: {len(warns)}"]
    lines += warns
    lines += ["", "# per sample: datasets, listed files, files without events, skim_factor"]
    for (kind, name), s in sorted(samples.items()):
        sk = f"{s['sw'] / s['rsw']!r}" if kind == "mc" else "-"
        lines.append(f"{kind:4s} {name:45s} {len(s['datasets']):2d} {len(s['files']):5d} {s['zero']:4d} {sk}")

    for kind, fname in (("data", "data_run3_2024.yaml"), ("mc", "backgrounds_run3_2024.yaml")):
        out = [HEADER[kind].rstrip("\n"), f"{VERSION}:", f"  path: {PREFIX}", "  samples:"]
        for (k, name), s in sorted(samples.items()):
            if k != kind:
                continue
            rel = [f[len("/store/"):] for f in s["files"]]
            # files of later reruns sit in another EOS area: then the common directory is "" and the files keep
            # their full path below /store/
            base = os.path.commonpath([os.path.dirname(f) for f in rel])
            base = base + "/" if base else ""
            out.append(f"    # {', '.join(s['datasets'])}")
            for w in s["warn"]:
                out.append(f"    # WARNING {w}: events that fail the filter dominate genEventSumw, so skim_factor "
                           "and any normalization from it do not describe the written events")
            if s["zero"]:
                out.append(f"    # {s['zero']} output file(s) without written events left out"
                           + (" (their Runs sums are in skim_factor)" if kind == "mc" else ""))
            out += [f"    {name}:", f"      path: '{base}'", "      year: '2024'"]
            out.append("      is_data: true" if kind == "data" else f"      skim_factor: {s['sw'] / s['rsw']!r}")
            out.append("      files:")
            out += [f"      - {f[len(base):]}" for f in rel]
        text = "\n".join(out) + "\n"
        # rebuild every file name as the analysis code does (path + sample path + file) and compare with the scan
        parsed = yaml.safe_load(text)[VERSION]
        for (k, name), s in samples.items():
            if k != kind:
                continue
            v = parsed["samples"][name]
            got = sorted(parsed["path"] + v["path"] + f for f in v["files"])
            if got != sorted(PREFIX + f[len("/store/"):] for f in s["files"]):
                fail(f"{fname}: the file names of {name} do not rebuild to the scanned ones")
        open(os.path.join(out_dir, fname), "w").write(text)
    open(os.path.join(out_dir, "summary_2024.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines[-(len(samples) + 1):]))
    print("MAKEDONE")


COMMON = """\
# Made by sidm/studies/run3_miniaod_ntuples/s5/crab/make_locations.py from the files written by the 2024 CRAB
# production (ntuple definition 65e6969a, window scale 20, trigger filter l2novtx_mu37); see that folder's README. Only events that fired one of the four L2 NoVtx paths or HLT_Mu37_TkMu27 are written, so every other
# trigger bit is biased. Files sit under two base directories (lpcmetx and the producer's user area).
"""
HEADER = {
    "data": COMMON + """\
# Muon0 and Muon1, eras C to I (2024B, PromptReco only, was not produced). Each event is in one of the two streams,
# and the golden lumi sections processed in both streams are the 2024 golden_json of sidm/configs/run_periods.yaml,
# sidm/data/Cert_Collisions2024_378981_386951_Golden_processed_Muon0_Muon1.json: 109.380 /fb (brilcalc,
# normtag_PHYSICS).
# Consume via make_fileset(samples, 'sidmnano_65e6969a_ws20_l2novtx_mu37', location_cfg='data_run3_2024.yaml').
""",
    "mc": COMMON + """\
# Summer24 (RunIII2024Summer24MiniAODv6), each sample one primary dataset with its extensions. skim_factor is the
# genWeight sum of the written events over the Runs genEventSumw, which counts every event read, summed over every
# output file of the sample (files without written events included): read exactly these files, or the
# normalization is wrong. One input file of TTto4Q ext2 is corrupt in every replica and was not processed (18,000
# of 199 million events of that sample).
# Consume via make_fileset(samples, 'sidmnano_65e6969a_ws20_l2novtx_mu37', location_cfg='backgrounds_run3_2024.yaml').
""",
}

if __name__ == "__main__":
    main()
