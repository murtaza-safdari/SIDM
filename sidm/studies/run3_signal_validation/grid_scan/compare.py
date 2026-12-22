#!/usr/bin/env python3
"""Trigger pass fractions and lepton-jet efficiencies of the MiniAOD-route production against v2 at all 120 points of
the grid, and the pass criteria B8 and B9 of ../README.md (section "Third production").
usage: compare.py [INPUT, default results/grid_scan.json.gz] [--out DIR, default results] [--figure]
Reads the output of merge.py, writes OUT/grid_scan.md (and OUT/grid_scan.png with --figure); no EOS access. A missing set,
point or path stops it.

At a point, difference = miniaod - v2 with the binomial error of the pooled efficiency p, sqrt(p (1 - p) (1/n1 + 1/n2)).
Averages over points have equal weights and propagate the errors of their points; the totals of a HLT path weight the points by
events. A point where the two together have fewer than 10 passes or 10 fails is left out of the chi2, not of the averages.
2018: the v10 samples, of which the first five files per point were read.
"""
import argparse, collections, gzip, json, os
import numpy as np
from scipy import stats

S = os.path.dirname(os.path.abspath(__file__))
ERAS = ("2022", "2022EE", "2023", "2023BPix", "2024")
CHANS, LENGTHS = ("4Mu", "2Mu2E"), (0.4, 4.0, 40.0, 200.0, 400.0)      # nominal decay length [cm]
ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("input", nargs="?", default=os.path.join(S, "results", "grid_scan.json.gz"))
ap.add_argument("--out", default=os.path.join(S, "results"))
ap.add_argument("--figure", action="store_true")
args = ap.parse_args()


def need(ok, *what):
    if not ok:
        raise SystemExit("compare: " + " ".join(map(str, what)))


def length(r):
    """nominal decay length: the value of LENGTHS within 5% of MBs / (2 MDp) ctau (the names round ctau)."""
    x = r["mbs"] / (2 * r["mdp"]) * r["ctau"] / 10
    near = [v for v in LENGTHS if abs(x / v - 1) < 0.05]
    need(len(near) == 1, r["key"], "decay length", x)
    return near[0]


D = json.load(gzip.open(args.input, "rt"))
SETS = {(s["production"], s["era"]): s for s in D["sets"]}
P = {}                                  # (production, era) -> {key: point}
for se in [(p, e) for p in ("miniaod", "v2") for e in ERAS] + [("2018", "2018")]:
    need(se in SETS, se, "is missing")
    P[se] = {r["key"]: r for r in SETS[se]["points"]}
KEYS = {}                               # (channel, length) -> its 12 points
for r in P["miniaod", "2022"].values():
    KEYS.setdefault((r["chan"], length(r)), []).append(r["key"])
need(set(KEYS) == {(c, x) for c in CHANS for x in LENGTHS} and all(len(v) == 12 for v in KEYS.values()), "grid")
ALL = [k for v in KEYS.values() for k in v]
for se, pts in P.items():
    need(sorted(pts) == sorted(ALL), se, "has other points")


def counts(se, key, what):
    """(passes, events) of a quantity at a point: 'acceptance' among all events; 'trigger', 'path <0-3>' (one path of the
    analysis trigger) and '<LJ mode> <incl|excl>' among events in acceptance."""
    r = P[se][key]
    if what == "acceptance":
        return r["trigger"]["n_acc"], r["trigger"]["n"]
    if what.startswith("path "):
        return r["trigger"]["analysis_acc"][int(what[5:])], r["trigger"]["n_acc"]
    if what == "trigger":
        return r["trigger"]["or_acc"], r["trigger"]["n_acc"]
    mode, eff = what.split()
    return r["lj"][mode][eff], r["lj"][mode]["n_acc"]


def diff(a, b):
    """(difference, variance, informative) of two (passes, events)."""
    (k1, n1), (k2, n2) = a, b
    need(n1 > 0 and n2 > 0 and 0 <= k1 <= n1 and 0 <= k2 <= n2, "counts", a, b)
    k, n = k1 + k2, n1 + n2
    return k1 / n1 - k2 / n2, k / n * (1 - k / n) * (1 / n1 + 1 / n2), min(k, n - k) >= 10


def chi2(what, keys):
    d = [diff(counts(("miniaod", e), k, what), counts(("v2", e), k, what)) for e in ERAS for k in keys]
    t = [x * x / v for x, v, ok in d if ok]
    return sum(t), len(t), len(d) - len(t), float(stats.chi2.sf(sum(t), len(t)))


def left_out(what, keys):
    """text for the comparisons left out of a chi2: too few events that pass, or too few that fail."""
    low = [np.add(counts(("miniaod", e), k, what), counts(("v2", e), k, what)) for e in ERAS for k in keys]
    few = sum(k < 10 for k, n in low), sum(n - k < 10 for k, n in low)
    return "".join(f"; {m} left out (fewer than 10 {x} events)" for m, x in zip(few, ("passing", "failing")) if m)


def average(se, what, keys):
    k, n = np.array([counts(se, x, what) for x in keys], float).T
    q = (k + 1) / (n + 2)                       # only in the error: not 0 at an efficiency of 0 or 1
    return (k / n).mean(), np.sqrt((q * (1 - q) / n).sum()) / len(k)


def mean_diff(what, keys, eras):
    """(difference, error) of the averages over points and eras."""
    d = [diff(counts(("miniaod", e), k, what), counts(("v2", e), k, what)) for e in eras for k in keys]
    return np.mean([x for x, _, _ in d]), np.sqrt(sum(v for _, v, _ in d)) / len(d)


def verdict(ok):
    return "PASS" if ok else "FAIL"


def nsig(d, s):
    """text of d / s; '-' without an error (at every point no event passes, or none fails)."""
    return f"{d / s:+.1f}" if s > 0 else "-"


def beyond(z):
    k = int((np.abs(z) > 2).sum())
    return k, 0.0455 * len(z), float(stats.binom.sf(k - 1, len(z), 0.0455))


out, crit = [], []
w = out.append


def averages(what, lengths):
    z = [np.divide(*mean_diff(what, KEYS[c, x], (e,))) for c in CHANS for x in lengths for e in ERAS]
    need(np.isfinite(z).all(), what, "average without an error")
    return np.array(z)


def table(what, title):
    w(f"\n### {title}\n")
    w("| channel | decay length [cm] | " + " | ".join(ERAS) + " | five eras: v2 | this production | difference | n σ | 2018 | "
      "2022 to 2023BPix - 2018 | 2024 - 2018 |")
    w("|---|" + "---|" * (len(ERAS) + 8))
    for c in CHANS:
        for x in LENGTHS:
            k = KEYS[c, x]
            cells = [f"{100 * average(('miniaod', e), what, k)[0]:.1f} ({nsig(*mean_diff(what, k, (e,)))})" for e in ERAS]
            m, v = (np.mean([average((p, e), what, k)[0] for e in ERAS]) for p in ("miniaod", "v2"))
            d, s = mean_diff(what, k, ERAS)
            r, sr = average(("2018", "2018"), what, k)
            old = []
            for eras in (ERAS[:4], ERAS[4:]):
                a = np.array([average(("miniaod", e), what, k) for e in eras])
                old.append(f"{100 * (a[:, 0].mean() - r):+.2f} ± {100 * np.hypot(np.sqrt((a[:, 1] ** 2).sum()) / len(eras), sr):.2f}")
            w(f"| {c} | {x:g} | " + " | ".join(cells) + f" | {100 * v:.2f} | {100 * m:.2f} | {100 * d:+.2f} ± {100 * s:.2f} | {nsig(d, s)} | "
              f"{100 * r:.2f} ± {100 * sr:.2f} | " + " | ".join(old) + " |")


# ---------------------------------------------------------------- B8
w("## Trigger pass fractions (B8)")
b8 = []
for c in CHANS:
    x2, dof, _, p = chi2("trigger", [k for x in LENGTHS for k in KEYS[c, x]])
    b8.append(p >= 0.01)
    crit.append(f"| B8 | analysis trigger, {c}: χ² over 60 points × 5 eras | {x2:.1f} / {dof}, p = {p:.3f}"
                + left_out("trigger", [k for x in LENGTHS for k in KEYS[c, x]]) + f" | {verdict(b8[-1])} |")
z8 = averages("trigger", LENGTHS); k, exp, p = beyond(z8)
b8.append(p >= 0.01 and np.abs(z8).max() < 4)
crit.append(f"| B8 | analysis trigger, 50 averages over the 12 mass points | {k} beyond 2σ ({exp:.1f} expected, P = {p:.3f}), "
            f"max {np.abs(z8).max():.2f}, mean {z8.mean():+.2f} | {verdict(b8[-1])} |")
paths, dropped, always, fails, merged, by_era, menu = [], 0, 0, np.inf, collections.defaultdict(lambda: [0.0, 0.0]), {}, {}
for e in ERAS:
    a, b = SETS["miniaod", e], SETS["v2", e]
    need(a["hlt_paths"] == b["hlt_paths"], e, "HLT path lists differ")
    menu[e] = len(a["hlt_paths"])
    n1, n0 = (np.array([P[s, e][k]["trigger"]["n"] for k in ALL], float) for s in ("miniaod", "v2"))
    k1, k0 = (np.array([P[s, e][k]["passes"] for k in ALL], float) for s in ("miniaod", "v2"))
    need((n1 == n0).all() and n1.sum() == sum(P["miniaod", ERAS[0]][k]["trigger"]["n"] for k in ALL), e, "different numbers of events")
    need(((0 <= k1) & (k1 <= n1[:, None]) & (0 <= k0) & (k0 <= n0[:, None])).all(), e, "more passes than events")
    need((k1 != k0).any(1).sum() > 100, e, "the two productions have the same counts: the same files?")
    pool = (k1 + k0) / (n1 + n0)[:, None]
    var = (pool * (1 - pool) * (1 / n1 + 1 / n0)[:, None] * (n1 / n1.sum())[:, None] ** 2).sum(0)
    for i, name in enumerate(a["hlt_paths"]):
        tot = k1[:, i].sum() + k0[:, i].sum()
        if tot < 50:
            dropped += 1
            continue
        f1, f0 = k1[:, i].sum() / n1.sum(), k0[:, i].sum() / n0.sum()
        if var[i] == 0:                      # the same fraction, 0 or 1, at every point in both productions
            always += 1
            continue
        paths.append((e, name, f0, f1, (f1 - f0) / np.sqrt(var[i])))
        fails = min(fails, n1.sum() + n0.sum() - tot)
        merged[name][0] += f1 - f0; merged[name][1] += var[i]          # the same number of events in every era
        by_era.setdefault(name, []).append(f"{e} {paths[-1][4]:+.1f}")
zp = np.array([x[4] for x in paths])
b8.append(np.abs(zp).max() < 5)
crit.append(f"| B8 | every HLT path of each era with ≥ 50 passes | {len(zp)} tested ({dropped} with fewer passes, {always} that pass every event; the others fail at least {fails:,.0f} events), max {np.abs(zp).max():.2f}, "
            f"mean {zp.mean():+.2f}, std {zp.std(ddof=1):.2f}, {int((np.abs(zp) > 3).sum())} beyond 3σ | {verdict(b8[-1])} |")
table("trigger", "Analysis trigger among events that pass the 2018 generator filter [%]: average over the 12 mass points; in brackets n σ against v2")
w("\n### HLT paths with the largest differences\n")
w("| era | path | v2 [%] | this production [%] | n σ | n σ of the path in each era | all eras together |\n|---|---|---|---|---|---|---|")
for e, name, f0, f1, z in sorted(paths, key=lambda x: -abs(x[4]))[:10]:
    w(f"| {e} | {name} | {100 * f0:.3f} | {100 * f1:.3f} | {z:+.2f} | {', '.join(by_era[name])} | {merged[name][0] / np.sqrt(merged[name][1]):+.2f} |")
zm = np.array([d / np.sqrt(v) for d, v in merged.values()])
col = sum(P["miniaod", ERAS[0]][k]["trigger"]["n"] for c in CHANS for k in KEYS[c, 40.0]) / sum(P["miniaod", ERAS[0]][k]["trigger"]["n"] for k in ALL)
w(f"\nThe 40 cm points hold {100 * col:.1f}% of the events of an era, so these totals test the paths at 40 cm; the four paths of the analysis "
  "trigger are compared at every decay length at the end of this page.")
w("\nHLT paths in the menu of each era: " + ", ".join(f"{e} {n}" for e, n in menu.items()) + f"; {sum(menu.values()):,} in all.")
w(f"\nEach path summed over the eras in which it has at least 50 passes: {len(zm)} paths, std {zm.std(ddof=1):.2f}, max {np.abs(zm).max():.2f}, "
  f"{int((np.abs(zm) > 3).sum())} beyond 3σ.")
w("\n### Muon paths in 2024 against the earlier Run 3 eras, all events [%]\n")
w("Average over the 12 mass points; 22-23 = mean of 2022, 2022EE, 2023 and 2023BPix. The last columns: v2.\n")
SHOW = ("analysis trigger", "HLT_IsoMu24", "HLT_Mu50")
w("| channel | decay length [cm] | " + " | ".join(f"{n}: 22-23 | 2024" for n in SHOW) + " | " + " | ".join(f"v2 {n}: 22-23 | 2024" for n in SHOW) + " |")
w("|---|---|" + "---|" * 12)


def raw(se, name, keys):
    """mean pass fraction over the points, all events; name: a HLT path or 'analysis trigger'."""
    pts = [P[se][k] for k in keys]
    if name == SHOW[0]:
        return np.mean([r["trigger"]["or"] / r["trigger"]["n"] for r in pts])
    i = SETS[se]["hlt_paths"].index(name)
    return np.mean([r["passes"][i] / r["trigger"]["n"] for r in pts])


for c in CHANS:
    for x in LENGTHS:
        w(f"| {c} | {x:g} | " + " | ".join(f"{100 * np.mean([raw((s, e), n, KEYS[c, x]) for e in ERAS[:4]]):.1f} | {100 * raw((s, '2024'), n, KEYS[c, x]):.1f}"
                                           for s in ("miniaod", "v2") for n in SHOW) + " |")

# ---------------------------------------------------------------- B9
w("\n## Lepton-jet efficiencies at every decay length (B9)")
b9 = []
GRID = [x for x in LENGTHS if x != 40.0]
grid_keys = [k for c in CHANS for x in GRID for k in KEYS[c, x]]
for what, name in (("geom incl", "geometry, inclusive"), ("real_v2def incl", "real selection, inclusive"),
                   ("real_v2def excl", "real selection, exclusive")):
    x2, dof, _, p = chi2(what, grid_keys)
    b9.append(p >= 0.01)
    crit.append(f"| B9 | {name}: χ² over 96 points × 5 eras | {x2:.1f} / {dof}, p = {p:.3f}"
                + left_out(what, grid_keys) + f" | {verdict(b9[-1])} |")
z9 = np.concatenate([averages(m, GRID) for m in ("geom incl", "real_v2def incl")]); k, exp, p = beyond(z9)
b9.append(p >= 0.01 and np.abs(z9).max() < 4)
crit.append(f"| B9 | inclusive efficiency, 80 averages over the 12 mass points | {k} beyond 2σ ({exp:.1f} expected, P = {p:.3f}), "
            f"max {np.abs(z9).max():.2f}, mean {z9.mean():+.2f} | {verdict(b9[-1])} |")
for what, name in (("geom incl", "Geometry mode, inclusive"), ("real_v2def incl", "Real selection, inclusive"),
                   ("real_v2def excl", "Real selection, exclusive")):
    table(what, f"{name} efficiency in acceptance [%]: average over the 12 mass points; in brackets n σ against v2"
          + ("; both with v2's segment count" if "real" in what else ""))
w("\n### Real selection of this production with the stored segment count instead of v2's definition (same events, five eras)\n")
w("| channel | decay length [cm] | change of the inclusive efficiency | events gained / lost | change of the exclusive | gained / lost |\n|---|---|---|---|---|---|")
paired = 0
for c in CHANS:
    for x in LENGTHS:
        cell = []
        paired += sum(P["miniaod", e][key]["lj"]["real_stored"]["n_acc"] for e in ERAS for key in KEYS[c, x])
        for eff in ("incl", "excl"):
            g = l = 0; d = []
            for e in ERAS:
                for key in KEYS[c, x]:
                    r = P["miniaod", e][key]
                    a, b = r["lj"]["real_stored"], r["lj"]["real_v2def"]
                    up, down = r["paired"][f"{eff}_stored_only"], r["paired"][f"{eff}_v2def_only"]
                    need(a[eff] - b[eff] == up - down and a["n_acc"] == b["n_acc"], key, e, "paired counts")
                    g += up; l += down; d.append((up - down) / a["n_acc"])
            cell.append(f"{100 * np.mean(d):+.2f} | {g} / {l}")
        w(f"| {c} | {x:g} | " + " | ".join(cell) + " |")
w(f"\nThe table covers {paired:,} events in acceptance: the first four files of all 120 points in five eras.")

# ---------------------------------------------------------------- further comparisons, added after B8 and B9 were read (no criterion)
w("\n## Further comparisons of the two productions (no criterion)\n")
w("Same statistics as in B8 and B9. The acceptance is the fraction of all events that pass the 2018 generator filter, the denominator of B8 and B9. An average "
  "is left out if its 12 points together have fewer than 10 passing or 10 failing events.\n")
w("| quantity | channel | χ² over points and eras | averages per era beyond 2σ, largest | five-era averages: n σ at " + ", ".join(f"{x:g}" for x in LENGTHS)
  + " cm | largest \\|n σ\\| of a single point |\n|---|---|---|---|---|---|")
PATHS = ("DoubleL2Mu23", "DoubleL2Mu23 CosmicSeed", "DoubleL2Mu25 Eta2p4", "DoubleL2Mu25 CosmicSeed Eta2p4")
for what, name in [("acceptance", "acceptance"), ("trigger", "analysis trigger")] + [(f"path {i}", n) for i, n in enumerate(PATHS)] + [
        ("geom incl", "LJ geometry, inclusive"), ("real_v2def incl", "LJ real, inclusive"), ("real_v2def excl", "LJ real, exclusive")]:
    for c in CHANS:
        use = GRID if "cl" in what else LENGTHS
        x2, dof, _, p = chi2(what, [k for x in use for k in KEYS[c, x]])
        z, five = [], []
        for x in LENGTHS:
            if x not in use:
                five.append("-"); continue
            for e in ERAS:
                k, n = np.sum([np.add(counts(("miniaod", e), q, what), counts(("v2", e), q, what)) for q in KEYS[c, x]], axis=0)
                if min(k, n - k) >= 10:
                    z.append(np.divide(*mean_diff(what, KEYS[c, x], (e,))))
            five.append(nsig(*mean_diff(what, KEYS[c, x], ERAS)))
        one = [(x / np.sqrt(v), k, e) for e in ERAS for u in use for k in KEYS[c, u]
               for x, v, ok in [diff(counts(("miniaod", e), k, what), counts(("v2", e), k, what))] if ok]
        m = max(one, key=lambda t: abs(t[0]))
        w(f"| {name} | {c} | {x2:.1f} / {dof}, p = {p:.3f} | {int((np.abs(z) > 2).sum())} of {len(z)}, {np.abs(z).max():.2f} | {', '.join(five)} | "
          f"{m[0]:+.1f} ({m[1]}, {m[2]}) |")
table("acceptance", "Acceptance of the 2018 generator filter [%]: average over the 12 mass points; in brackets n σ against v2")

# ---------------------------------------------------------------- cross-checks with other scans of this study (no criterion)
w("\n## Cross-checks with the earlier scans (no criterion)\n")
w("First production: `trig_grid_<era>.json` (independent samples and code; its 2018-menu set, efficiencies stored to 0.1%) against the analysis trigger "
  "among all events here, 120 common points.\n")
w("| era | v2 - first: mean [%] | pull std | max | this production - first: mean [%] | pull std | max |\n|---|---|---|---|---|---|---|")
for e in ERAS[:4]:
    first = {(r["chan"], r["mbs"], r["mdp"], r["ctau"]): r for r in json.load(open(os.path.join(S, "..", f"trig_grid_{e}.json")))}
    cell = []
    for s in ("v2", "miniaod"):
        d, z = [], []
        for r in P[s, e].values():
            f, t = first[r["chan"], r["mbs"], r["mdp"], r["ctau"]], r["trigger"]
            k, n = t["or"] + f["e2018"] / 100 * f["n"], t["n"] + f["n"]
            d.append(t["or"] / t["n"] - f["e2018"] / 100)
            z.append(d[-1] / np.sqrt(k / n * (1 - k / n) * (1 / t["n"] + 1 / f["n"]) + 0.001 ** 2 / 12))
        cell.append(f"{100 * np.mean(d):+.3f} | {np.std(z, ddof=1):.2f} | {np.abs(z).max():.2f}")
    w(f"| {e} | " + " | ".join(cell) + " |")
w("\nLepton jets at the 40 cm points: the first four files here against the other 116 files in the `lj_eff_*.json` of the same samples.\n")
w("| production | numbers compared | pull mean | std | max |\n|---|---|---|---|---|")
for s in ("miniaod", "v2"):
    z = []
    for mode, m in (("geom", "geom"), ("real", "real_stored" if s == "miniaod" else "real_v2def")):
        for e in ERAS:
            for r in json.load(open(os.path.join(S, "..", f"lj_eff_{mode}_{s}_{e}.json"))):
                if r["key"] not in P[s, e]:
                    continue                                  # v2 has the MBs 100 and 150 points too
                a = P[s, e][r["key"]]["lj"][m]
                for f in ("incl", "excl"):
                    b = r["run3"][f + "_acc"]; k, n = b["k"] - a[f], b["n"] - a["n_acc"]
                    need(0 <= k <= n and n > 0, s, e, r["key"], "is not part of the full scan")
                    if 0 < b["p"] < 1:
                        z.append((a[f] / a["n_acc"] - k / n) / np.sqrt(b["p"] * (1 - b["p"]) * (1 / a["n_acc"] + 1 / n)))
    w(f"| {s} | {len(z)} | {np.mean(z):+.2f} | {np.std(z, ddof=1):.2f} | {np.abs(z).max():.2f} |")

head = ["# Trigger and lepton-jet efficiencies over the whole grid", "",
        "Written by `compare.py` from `grid_scan.json.gz`; the criteria (B8, B9) are in the README of the study. Counts: "
        f"code commit {D['code_commit']}.", "", "| criterion | quantity | result | verdict |", "|---|---|---|---|"]
os.makedirs(args.out, exist_ok=True)
with open(os.path.join(args.out, "grid_scan.md"), "w") as f:
    f.write("\n".join(head + crit + [""] + out) + "\n")
print("\n".join(crit)); print(f"B8 {verdict(all(b8))}, B9 {verdict(all(b9))}")

if args.figure:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#666666"})
    INK, GRID_C, C_A, C_B, C_18 = "#191919", "#e4e4e4", "#257de0", "#f47230", "#2b2b2b"
    fig, axes = plt.subplots(4, 3, figsize=(11.5, 9.8), sharex=True, height_ratios=(3, 1.3, 3, 1.3))
    lows, lim = [], 1.0                     # the six lower panels share one symmetric range
    for j, (what, name) in enumerate((("trigger", "Analysis trigger"), ("geom incl", "Lepton jets, geometry mode"),
                                      ("real_v2def incl", "Lepton jets, real selection"))):
        for i, c in enumerate(CHANS):
            ax, lo = axes[2 * i, j], axes[2 * i + 1, j]
            top = 0.0
            # circles for 2022 to 2023BPix and smaller squares for 2024, so that both show where they coincide; white edges
            # separate the filled markers stacked at one point
            for eras, col, mk, big, small, lab in ((ERAS[:4], C_A, "o", 10, 6, "2022 to 2023BPix (mean of four eras)"),
                                                   (ERAS[4:], C_B, "s", 8, 4, "2024")):
                for p, kw in (("v2", dict(ms=big, mfc="none", mew=1.6, lw=1.2)), ("miniaod", dict(ms=small, ls="none", mec="white", mew=0.5))):
                    a = [[average((p, e), what, KEYS[c, x]) for e in eras] for x in LENGTHS]
                    y = [np.mean([m for m, _ in r]) for r in a]; top = max(top, *y)
                    ax.errorbar(LENGTHS, [100 * v for v in y], [100 * np.sqrt(sum(s * s for _, s in r)) / len(r) for r in a], marker=mk,
                                color=col, label=f"{lab}, {'v2' if p == 'v2' else 'this production'}", **kw)
            # 2018 last and on top: a small dark marker and a thin dashed line leave the Run 3 markers and lines visible
            ref = [average(("2018", "2018"), what, KEYS[c, x]) for x in LENGTHS]
            top = max(top, *(p for p, _ in ref))
            ax.errorbar(LENGTHS, [100 * p for p, _ in ref], [100 * s for _, s in ref], fmt="--D", color=C_18, ms=3.4, lw=0.9,
                        mec="white", mew=0.5, zorder=3, label="2018 (v10, 13 TeV)")
            d = [mean_diff(what, KEYS[c, x], ERAS) for x in LENGTHS]
            lo.axhline(0, color="#999999", lw=1)
            lo.errorbar(LENGTHS, [100 * m for m, _ in d], [100 * s for _, s in d], fmt="o", color=INK, ms=4.5)
            lim = max(lim, 1.15 * max(100 * (abs(x) + s) for x, s in d)); lows.append(lo); ax.set_ylim(0, 108 * top)
            for q in (ax, lo):
                q.set_xscale("log"); q.set_xticks(LENGTHS, [f"{x:g}" for x in LENGTHS]); q.minorticks_off()
                q.grid(axis="y", color=GRID_C, lw=0.7); q.set_axisbelow(True); q.tick_params(colors=INK)
            ax.set_title(f"{name}, {'4μ' if c == '4Mu' else '2μ2e'}", fontsize=10.5, color=INK, loc="left")
            if j == 0:
                ax.set_ylabel("efficiency [%]"); lo.set_ylabel("this production - v2\nfive eras\n[percentage points]", fontsize=9)
        axes[3, j].set_xlabel("nominal decay length [cm]")
    for lo in lows:
        lo.set_ylim(-lim, lim)
    h, labels = axes[0, 0].get_legend_handles_labels()    # 2018 first, alone in the first column
    fig.legend([h[-1], plt.Line2D([], [], ls="none")] + h[:-1], [labels[-1], ""] + labels[:-1], loc="upper center", ncols=3, frameon=False,
               columnspacing=2.0, handletextpad=0.4, bbox_to_anchor=(0.5, 0.965))
    fig.suptitle("Efficiency in acceptance against decay length: mean of 12 mass points", fontsize=12, y=0.99)
    fig.text(0.995, 0.005, "Simulation, private work; Run 3 at 13.6 TeV", ha="right", va="bottom", fontsize=8.5, color="#666666")
    fig.tight_layout(rect=(0, 0.02, 1, 0.94))
    fig.savefig(os.path.join(args.out, "grid_scan.png"), dpi=150)
