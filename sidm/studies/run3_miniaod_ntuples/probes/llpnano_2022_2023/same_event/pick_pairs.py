#!/usr/bin/env python3
"""Pick, per pair, private LLPNanoAOD file(s) and the central 22Sep2023 MINIAOD files holding the same lumi sections.

Usage (cmslpc, after cmsset_default.sh, X509_USER_PROXY set):
  pick_pairs.py OUTDIR [NCAND]
For each of the four pairs: the first NCAND (default 8) files of the private dataset in DAS listing order are the
candidates. Their lumi sections come from DAS (instance prod/phys03); the MINIAOD files and per-lumi event counts of
the same runs from DAS (`file,run,lumi,events`). A candidate's MINIAOD cover is the set of MINIAOD files holding any
of its lumis; the pick is the candidate with nevents >= 22000 whose cover holds the fewest MINIAOD events in total
(if no single candidate has >= 22000 events in MINIAOD, candidates are added cheapest first until the
MINIAOD events in the picked lumis reach 22000). Lumis shared with other private files are counted against the VALID
files of the dataset only (`file dataset=` lists valid files; `file,run,lumi` also returns invalidated ones). Writes OUTDIR/pick_<pair>.json and prints a summary.
Every DAS command is logged in OUTDIR/das_commands.log.
"""
import collections
import json
import os
import subprocess
import sys

PAIRS = {
    "Muon_2022D": ("/Muon/lrygaard-LLPnanoAODv1_Run2022D-27Jun2023-v2-00000000000000000000000000000000/USER",
                   "/Muon/Run2022D-22Sep2023-v1/MINIAOD", "/Muon/Run2022D-27Jun2023-v2/AOD"),
    "Muon_2022F": ("/Muon/lrygaard-LLPnanoAODv1_Run2022F-PromptReco-v1-00000000000000000000000000000000/USER",
                   "/Muon/Run2022F-22Sep2023-v2/MINIAOD", "/Muon/Run2022F-PromptReco-v1/AOD"),
    "Muon0_2023C": ("/Muon0/lrygaard-LLPnanoAODv1_LLPminiAODv1_Run2023C-PromptReco-v4-00000000000000000000000000000000/USER",
                    "/Muon0/Run2023C-22Sep2023_v4-v1/MINIAOD", "/Muon0/Run2023C-PromptReco-v4/AOD"),
    "Muon0_2023D": ("/Muon0/lrygaard-LLPnanoAODv1_Run2023D-PromptReco-v1-00000000000000000000000000000000/USER",
                    "/Muon0/Run2023D-22Sep2023_v1-v1/MINIAOD", "/Muon0/Run2023D-PromptReco-v1/AOD"),
}
MIN_EVENTS = 22000
LOG = None


def das(query, js=False):
    cmd = ["dasgoclient", f"-query={query}"] + (["-json"] if js else [])
    LOG.write(" ".join(cmd) + "\n")
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return json.loads(out) if js else [l for l in out.splitlines() if l.strip()]


def ints(s):
    return [int(x) for x in s.strip("[]").split(",") if x.strip()]


def main():
    global LOG
    outdir = sys.argv[1]
    ncand = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    os.makedirs(outdir, exist_ok=True)
    LOG = open(os.path.join(outdir, "das_commands.log"), "a")
    for pair, (priv, mini, aod) in PAIRS.items():
        files = das(f"file dataset={priv} instance=prod/phys03")
        valid = set(files)
        cands = files[:ncand]
        cinfo = {}
        for f in cands:
            nev = das(f"file={f} instance=prod/phys03", js=True)
            nev = [x["file"][0]["nevents"] for x in nev if x.get("file")][0]
            lumis = sorted({(x["lumi"][0]["run_number"], x["lumi"][0]["number"])
                            for x in das(f"lumi file={f} instance=prod/phys03", js=True)})
            cinfo[f] = {"nevents": nev, "lumis": lumis}
        runs = sorted({r for v in cinfo.values() for r, _ in v["lumis"]})
        mini_lumi_files = collections.defaultdict(list)   # (run, lumi) -> [(file, events)]
        mini_file_events = collections.Counter()
        priv_lumi_files = collections.defaultdict(set)
        for r in runs:
            for line in das(f"file,run,lumi,events dataset={mini} run={r}"):
                fn, run, ls, ev = line.split()
                for l, e in zip(ints(ls), ints(ev)):
                    mini_lumi_files[(int(run), l)].append((fn, e))
                    mini_file_events[fn] += e
            for line in das(f"file,run,lumi dataset={priv} run={r} instance=prod/phys03"):
                fn, run, ls = line.split()
                if fn not in valid:
                    continue
                for l in ints(ls):
                    priv_lumi_files[(int(run), l)].add(fn)
        for f, v in cinfo.items():
            cover = sorted({fn for k in v["lumis"] for fn, _ in mini_lumi_files.get(tuple(k), [])})
            v["mini_cover"] = cover
            v["mini_cover_events"] = sum(mini_file_events[fn] for fn in cover)
            v["mini_events_in_lumis"] = sum(e for k in v["lumis"] for _, e in mini_lumi_files.get(tuple(k), []))
            v["lumis_missing_in_mini"] = [k for k in v["lumis"] if tuple(k) not in mini_lumi_files]
            v["lumis_split_mini"] = [k for k in v["lumis"] if len(mini_lumi_files.get(tuple(k), [])) > 1]
            v["lumis_in_other_private_files"] = [k for k in v["lumis"] if len(priv_lumi_files[tuple(k)] - {f}) > 0]
        ok = [f for f in cands if cinfo[f]["mini_events_in_lumis"] >= MIN_EVENTS and not cinfo[f]["lumis_missing_in_mini"]]
        pick = sorted(ok, key=lambda f: cinfo[f]["mini_cover_events"])[:1]
        if not pick:  # add candidates without missing lumis, cheapest cover first, until MIN_EVENTS is reached
            for f in sorted((f for f in cands if not cinfo[f]["lumis_missing_in_mini"]),
                            key=lambda f: cinfo[f]["mini_cover_events"]):
                pick.append(f)
                if sum(cinfo[g]["mini_events_in_lumis"] for g in pick) >= MIN_EVENTS:
                    break
        res = {"pair": pair, "private_dataset": priv, "mini_dataset": mini, "aod_dataset": aod,
               "candidates": cinfo, "pick_private": pick,
               "pick_mini": sorted({fn for f in pick for fn in cinfo[f]["mini_cover"]}),
               "pick_lumis": sorted({tuple(k) for f in pick for k in cinfo[f]["lumis"]})}
        res["pick_mini_events_in_lumis"] = sum(cinfo[f]["mini_events_in_lumis"] for f in pick)
        res["pick_mini_cover_events"] = sum(mini_file_events[fn] for fn in res["pick_mini"])
        json.dump(res, open(os.path.join(outdir, f"pick_{pair}.json"), "w"), indent=1)
        print(f"== {pair}: {len(files)} private files; candidates:")
        for f in cands:
            v = cinfo[f]
            print(f"   {f.rsplit('/', 1)[1]:<16} nev {v['nevents']:>6} lumis {len(v['lumis']):>4} runs "
                  f"{sorted({r for r, _ in v['lumis']})} mini files {len(v['mini_cover'])} "
                  f"(events {v['mini_cover_events']}) mini events in lumis {v['mini_events_in_lumis']} "
                  f"missing {len(v['lumis_missing_in_mini'])} split-mini {len(v['lumis_split_mini'])} "
                  f"in-other-private {len(v['lumis_in_other_private_files'])}")
        print(f"   PICK {pick} -> {len(res['pick_mini'])} MINIAOD files, {res['pick_mini_cover_events']} events to "
              f"read, {res['pick_mini_events_in_lumis']} in the picked lumis")
    LOG.close()


if __name__ == "__main__":
    main()
