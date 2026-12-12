"""Luminosity of the golden JSON in which the four DoubleL2Mu NoVtx paths were live, and the state of their L1
seeds, per year, weighted per lumisection.

Reads, in the directory given as argument: byls_<year>.csv (brilcalc lumi --normtag normtag_PHYSICS.json --byls
-o), optionally byls_<year>_online.csv (the same without --normtag) and byls_<year>_bril.csv (with
normtag_BRIL.json), trg/<run>.csv (brilcalc trg --prescale -o, one file per run) and path_<year>_<path>.csv
(brilcalc lumi --hltpath -o, used as a cross-check only). A row of a trigger table holds
from its lumisection to the next row of the same run and path. Lumisections to which the normtag gives a negative
luminosity are counted and left out of every share. "No row for the path in the run" means the database returned
no prescale row for the path; it does not say whether the path ran. Runs given after the directory get one line
each at the end, with their recorded luminosity.
Usage: python3 summarise.py DIR [RUN ...]"""
import bisect, csv, os, sys
from collections import defaultdict

d = sys.argv[1]
asked, asked_lines = [int(r) for r in sys.argv[2:]], []
PATHS = ("DoubleL2Mu23NoVtx_2Cha", "DoubleL2Mu23NoVtx_2Cha_CosmicSeed",
         "DoubleL2Mu25NoVtx_2Cha_Eta2p4", "DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4")


def rows(path):
    with open(path) as f:
        for r in csv.reader(l for l in f if not l.startswith("#")):
            if r:
                yield r


def per_ls(path):
    """(run, lumisection) -> (recorded /pb, source, CMS lumisection)"""
    return {(int(r[0].split(":")[0]), int(r[1].split(":")[0])): (float(r[6]), r[8], int(r[1].split(":")[1])) for r in rows(path)}


def tables(run_list):
    """path -> run -> sorted list of (first lumisection, total prescale, HLT prescale, ((seed, prescale), ...))"""
    t = {p: defaultdict(list) for p in PATHS}
    missing = []
    for run in run_list:
        f = os.path.join(d, "trg", f"{run}.csv")
        if not os.path.exists(f):
            missing.append(run)
            continue
        for r in rows(f):
            name = r[4].rsplit("/", 1)[0].rsplit("_v", 1)[0][4:]
            if name in t:
                seeds = tuple((s.rsplit("/", 1)[0], float(s.rsplit("/", 1)[1])) for s in r[6].split())
                t[name][int(r[0])].append((int(r[1]), float(r[3]), float(r[4].rsplit("/", 1)[1]), seeds))
    for tp in t.values():
        for v in tp.values():
            v.sort()
    return t, missing


for year in ("2022", "2023", "2024"):
    ls = per_ls(os.path.join(d, f"byls_{year}.csv"))
    run_list = sorted({k[0] for k in ls})
    neg = {k: v for k, v in ls.items() if v[0] < 0}
    good = {k: v[0] for k, v in ls.items() if v[0] >= 0}
    total = sum(good.values())
    print(f"== {year}: golden JSON, {len(run_list)} runs, {len(ls)} lumisections")
    print(f"  with normtag_PHYSICS.json as returned: {sum(v[0] for v in ls.values())/1000:.3f} /fb; lumisections with a negative "
          f"luminosity: {len(neg)}" + (f" in {len({k[0] for k in neg})} runs, {sum(v[0] for v in neg.values())/1000:.3f} /fb, "
          f"source {sorted({v[1] for v in neg.values()})}" if neg else ""))
    print(f"  without them: {total/1000:.3f} /fb (the total of every share below)")
    online = os.path.join(d, f"byls_{year}_online.csv")
    if os.path.exists(online):
        o = per_ls(online)
        print(f"  online (no normtag): {sum(v[0] for v in o.values())/1000:.3f} /fb; for the lumisections kept "
              f"{sum(o[k][0] for k in good if k in o)/1000:.3f} /fb; for the negative ones {sum(o[k][0] for k in neg if k in o)/1000:.3f} /fb")
    bril = os.path.join(d, f"byls_{year}_bril.csv")
    if os.path.exists(bril):
        b = per_ls(bril)
        bneg = {k: v for k, v in b.items() if v[0] < 0}
        print(f"  with normtag_BRIL.json as returned: {sum(v[0] for v in b.values())/1000:.3f} /fb; lumisections with a negative "
              f"luminosity: {len(bneg)}" + (f" in {len({k[0] for k in bneg})} runs, {sum(v[0] for v in bneg.values())/1000:.3f} /fb, "
              f"source {sorted({v[1] for v in bneg.values()})}; without them {sum(v[0] for v in b.values() if v[0] >= 0)/1000:.3f} /fb"
              if bneg else ""))
    for run in asked:
        if run in run_list:
            v = [x[0] for k, x in ls.items() if k[0] == run]
            asked_lines.append(f"  {run} ({year}): {len(v)} lumisections, {sum(x for x in v if x >= 0):.2f} /pb")
    all_tables, missing = tables(run_list)
    if missing:
        print(f"  runs without a trigger-table file: {len(missing)} {missing[:10]}")
    results = {}
    for p in PATHS:
        t = all_tables[p]
        starts = {run: [x[0] for x in v] for run, v in t.items()}
        state, runs, with_neg = defaultdict(float), defaultdict(set), 0.0
        for (run, _), (rec, _, l) in ls.items():
            tr = t.get(run)
            if not tr:
                key = ("no row for the path in the run", None)
            else:
                i = bisect.bisect_right(starts[run], l) - 1
                if i < 0:
                    key = ("before the first row of the table", None)
                else:
                    _, tot, hlt, seeds = tr[i]
                    if tot > 0:
                        with_neg += rec / tot
                    if tot == 1:
                        key = ("live, total prescale 1", seeds)
                    elif tot == 0:
                        key = ("off, HLT prescale 0" if hlt == 0 else "off, every L1 seed at 0"
                               if all(v == 0 for _, v in seeds) else "off, other", None)
                    else:
                        key = (f"total prescale {tot:g}", seeds)
            if rec >= 0:
                state[key] += rec
                runs[key].add(run)
        f = os.path.join(d, f"path_{year}_{p}.csv")
        ref = sum(float(r[-1]) for r in rows(f)) if os.path.exists(f) else None
        results[p] = (dict(state), {k: sorted(v) for k, v in runs.items()}, with_neg, ref)
    groups = []
    for p in PATHS:
        for g in groups:
            a, b = results[g[0]][0], results[p][0]
            if set(a) == set(b) and all(abs(a[k] - b[k]) < 1e-6 for k in a):
                g.append(p)
                break
        else:
            groups.append([p])
    for g in groups:
        state, runs, with_neg, ref = results[g[0]]
        print("  paths: " + ", ".join(g))
        cls, cls_runs = defaultdict(float), defaultdict(set)
        for (c, cfg), v in state.items():
            cls[c] += v
            cls_runs[c] |= set(runs[(c, cfg)])
        for c, v in sorted(cls.items(), key=lambda kv: -kv[1]):
            r = sorted(cls_runs[c])
            print(f"    {c}: {v/1000:.3f} /fb = {100*v/total:.3f}%" + (f"; runs {r}" if c == "no row for the path in the run" and len(r) <= 12
                  else f"; {len(r)} runs" if not c.startswith("live") else ""))
        with_row = set().union(*(v for c, v in cls_runs.items() if c != "no row for the path in the run"))
        print(f"    runs with a row for the path: {len(with_row)}, {sum(v for (run, _), v in good.items() if run in with_row)/1000:.3f} /fb")
        if ref is not None:
            print(f"    cross-check, negative lumisections included: this table {with_neg/1000:.3f} /fb, brilcalc lumi --hltpath {ref/1000:.3f} /fb")
        on = {k[1]: v for k, v in state.items() if k[0] == "live, total prescale 1"}
        live = sum(on.values())
        seeds = []
        for cfg in sorted(on, key=lambda c: min(runs[("live, total prescale 1", c)])):
            for s, _ in cfg:
                if s not in seeds:
                    seeds.append(s)
        print(f"    L1 seeds, share of the {live/1000:.3f} /fb live: at prescale 1 | at another value | at 0 | not in the list")
        for s in seeds:
            a = sum(v for cfg, v in on.items() if dict(cfg).get(s) == 1)
            b = sum(v for cfg, v in on.items() if s in dict(cfg) and dict(cfg)[s] not in (0, 1))
            z = sum(v for cfg, v in on.items() if dict(cfg).get(s) == 0)
            n = sum(v for cfg, v in on.items() if s not in dict(cfg))
            vals = sorted({dict(cfg)[s] for cfg in on if s in dict(cfg) and dict(cfg)[s] not in (0, 1)})
            print(f"      {s:38s} {100*a/live:8.3f}% | {100*b/live:7.3f}% | {100*z/live:7.3f}% | {100*n/live:7.3f}%"
                  + (f"   values {vals[:6]}" if vals else ""))
        print(f"    seed configurations while live: {len(on)}; the largest:")
        for cfg, v in sorted(on.items(), key=lambda kv: -kv[1])[:6]:
            r = runs[("live, total prescale 1", cfg)]
            off = [s for s, x in cfg if x == 0]
            other = [f"{s}/{x:g}" for s, x in cfg if x not in (0, 1)]
            print(f"      {100*v/live:7.3f}%  runs {r[0]}-{r[-1]} ({len(r)}): {len(cfg)} seeds, {sum(1 for _, x in cfg if x == 1)} at 1"
                  + (f"; at 0: {', '.join(off)}" if off else "") + (f"; other: {', '.join(other)}" if other else ""))
if asked_lines:
    print("== recorded luminosity of the runs given (golden lumisections, normtag_PHYSICS.json)")
    print("\n".join(asked_lines))
