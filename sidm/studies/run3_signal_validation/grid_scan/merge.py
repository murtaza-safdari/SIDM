#!/usr/bin/env python3
"""Merge the outputs of the grid scan into results/grid_scan.json.gz and check that they are complete.
usage: merge.py WORKDIR   (the 84 grid_<production>_<era>_<part>.json of job_args.txt)
Stops unless every job of job_args.txt has its output with its points in order, every file of every point was read
(the job reads every file of its location YAML or stops; the chunks and events of a Run 3 point are counted here against
../miniaod_census/production/rows.txt, the 2018 list against nothing else), the lepton-jet part read four files
(2018: five; the first four files of a Run 3 point hold 2,000 events) with one event count and one acceptance count in all modes, equal to
the trigger part's where both read the same files, and all outputs carry one code commit. The pass counts of the HLT paths are stored per set as one row per point."""
import collections, gzip, json, os, re, sys

S = os.path.dirname(os.path.abspath(__file__))


def need(ok, *what):
    if not ok:
        raise SystemExit("merge: " + " ".join(map(str, what)))


def key_of(name):
    m = re.match(r"SIDM_BsTo2DpTo(\w+?)_MBs-(\d+)_MDp-([\dp]+)_ctau-([\dp]+)$", name)
    return f"{m[1]}_{m[2]}GeV_{m[3]}GeV_{m[4]}mm"


work = sys.argv[1]
nev, nfile = collections.Counter(), collections.Counter()
for line in open(os.path.join(S, "..", "miniaod_census", "production", "rows.txt")):
    if line.strip() and not line.startswith("#"):
        f = line.split(); nev[key_of(f[6])] += int(f[4]); nfile[key_of(f[6])] += 1
sets, commits = collections.OrderedDict(), set()
for line in open(os.path.join(S, "job_args.txt")):
    production, era, part, names = line.split()
    rows = json.load(open(os.path.join(work, f"grid_{production}_{era}_{part}.json")))
    need([r["key"] for r in rows] == [key_of(n) for n in names.split(",")], production, era, part, "other points")
    sets.setdefault((production, era), []).extend(rows)
out = []
for (production, era), rows in sets.items():
    need(len({r["key"] for r in rows}) == len(rows) == len(nev), production, era, len(rows), "points")
    paths = sorted(rows[0]["trigger"]["paths"])
    for r in rows:
        t, k = r["trigger"], r["key"]
        commits.add(r["code_commit"])
        need((r["production"], r["era"]) == (production, era), k, "belongs to", r["production"], r["era"])
        need(t["files"] == r["files_expected"], production, era, k, t["files"], "files read")
        need(sorted(t["paths"]) == paths, production, era, k, "another list of HLT paths")
        need(set(r["lj"]) == {"geom", "real_v2def"} | ({"real_stored"} if production != "v2" else set()), production, era, k, "LJ modes")
        need(all(x["files"] == (5 if production == "2018" else 4) for x in r["lj"].values()), production, era, k, "LJ files")
        lj = {(x["n"], x["n_acc"]) for x in r["lj"].values()}
        need(len(lj) == 1, production, era, k, "LJ modes read different events")
        need(t["files"] > 5 or lj == {(t["n"], t["n_acc"])}, production, era, k, "LJ and trigger parts read different events")
        need(production == "2018" or lj.copy().pop()[0] == 2000, production, era, k, "LJ events")
        if production != "2018":
            need(t["files"] == nfile[k] and t["n"] == nev[k], production, era, k, t["files"], "files", t["n"], "events")
        r["lj"] = {m: {x: v[x] for x in ("n", "n_acc", "incl", "excl")} for m, v in r["lj"].items()}
    out.append(dict(production=production, era=era, hlt_paths=paths,
                    points=[{x: r[x] for x in ("key", "chan", "mbs", "mdp", "ctau", "lj", "paired")} |
                            {"trigger": {x: r["trigger"][x] for x in ("files", "n", "n_acc", "or", "or_acc", "analysis_acc")},
                             "passes": [r["trigger"]["paths"][p] for p in paths]}
                            for r in sorted(rows, key=lambda r: (r["chan"], r["mbs"], r["mdp"], r["ctau"]))]))
need(len(commits) == 1 and re.fullmatch("[0-9a-f]{7,}", *commits), "code commits", commits)
os.makedirs(os.path.join(S, "results"), exist_ok=True)
path = os.path.join(S, "results", "grid_scan.json.gz")
with gzip.GzipFile(path, "wb", mtime=0) as f:
    f.write(json.dumps(dict(code_commit=commits.pop(), sets=out)).encode())
print("wrote", path, os.path.getsize(path), "bytes:", ", ".join(f"{s['production']} {s['era']} {len(s['points'])}" for s in out))
