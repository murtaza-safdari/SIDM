#!/usr/bin/env python3
"""Generator scan of the whole grid (gen_scan_job.py): merge the job outputs, then write the tables.
usage: gen_scan.py merge WORKDIR    the 80 gen_<production>_<era>_<part>.json of the job list -> results/gen_scan.json.gz
       gen_scan.py report           results/gen_scan.md from results/gen_scan.json.gz (numpy and scipy, no EOS access)
merge stops unless every job of job_args.txt (2018 apart) has its output with its points in order, every point has the
chunks of ../miniaod_census/production/rows.txt with their events (v2 has the same chunks), each file once, every event
has four filter leptons, and all outputs carry one code commit. Per point it also keeps the sums of the chunks of each size.
The tables have no criterion: the scan was added after the results of B8 and B9 were read (README of the study)."""
import collections, gzip, json, os, re, sys
import numpy as np

S = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(S, "results", "gen_scan.json.gz")
PRODS, ERAS = ("v2", "miniaod"), ("2022", "2022EE", "2023", "2023BPix", "2024")
CHANS, LENGTHS = ("4Mu", "2Mu2E"), (0.4, 4.0, 40.0, 200.0, 400.0)
VMIN = 10                               # smallest variance of a count for which a Gaussian n σ is quoted
NAME = {"v2": "v2", "miniaod": "this production"}
SMALL, BIG = 500, 1000                  # events of a chunk: chunks 0 to 39 of a 40 cm point and every chunk elsewhere; chunks 40 to 119
# per file: chunk index, events, events passing each cut alone, pT and |eta|, the filter; dark photons and events decaying
# inside; expected count and variance of the last two and of the filter from the decay model
FCOL = ("j", "n", "pt", "eta", "vtx", "kin", "acc", "zd_in", "both_in", "p_zd", "v_zd", "p_ev", "v_ev", "p_acc", "v_acc")
QUANT = (("bs_pt", "bound state pT [GeV]"), ("bs_absy", "bound state \\|y\\|"), ("zd_pt", "dark photon pT [GeV]"),
         ("zd_abseta", "dark photon \\|η\\|"), ("ll_dr", "ΔR of a dark photon's daughters"), ("lep_pt", "lepton pT [GeV]"),
         ("lep_ptmin", "smallest lepton pT [GeV]"), ("lep_absetamax", "largest lepton \\|η\\|"))


def need(ok, *what):
    if not ok:
        raise SystemExit("gen_scan: " + " ".join(map(str, what)))


def key_of(name):
    m = re.match(r"SIDM_BsTo2DpTo(\w+?)_MBs-(\d+)_MDp-([\dp]+)_ctau-([\dp]+)$", name)
    return f"{m[1]}_{m[2]}GeV_{m[3]}GeV_{m[4]}mm"


def merge(work):
    nev, chunks = collections.Counter(), collections.defaultdict(dict)
    for line in open(os.path.join(S, "..", "miniaod_census", "production", "rows.txt")):
        if line.strip() and not line.startswith("#"):
            f = line.split(); nev[key_of(f[6])] += int(f[4]); chunks[key_of(f[6])][int(f[5].lstrip("j"))] = int(f[4])
    sets, commits = collections.OrderedDict(), set()
    for line in open(os.path.join(S, "job_args.txt")):
        production, era, part, names = line.split()
        if production == "2018":
            continue
        rows = json.load(open(os.path.join(work, f"gen_{production}_{era}_{part}.json")))
        keys = [key_of(n) for n in names.split(",")]
        need(list(dict.fromkeys(r["key"] for r in rows)) == keys, production, era, part, "other points")
        need(all((r["production"], r["era"]) == (production, era) for r in rows), production, era, part, "belongs elsewhere")
        sets.setdefault((production, era), []).extend(rows)
    need(set(sets) == {(p, e) for p in PRODS for e in ERAS}, "sets", sorted(sets))
    out = []
    for (production, era), rows in sets.items():
        points = collections.OrderedDict()
        for r in rows:
            commits.add(r["code_commit"])
            points.setdefault(r["key"], []).append(r)
        need(sorted(points) == sorted(nev), production, era, len(points), "points")
        pts = []
        for k, fr in points.items():
            idx = [int(re.search(r"_j(\d+)(?:_SIDMNANO)?\.root$", r["file"])[1]) for r in fr]
            need(sorted(idx) == sorted(chunks[k]) and len({r["file"] for r in fr}) == len(fr), production, era, k, len(fr), "files")
            need(sum(r["n"] for r in fr) == nev[k], production, era, k, sum(r["n"] for r in fr), "events")
            need(all(r["n"] == chunks[k][j] for j, r in zip(idx, fr)), production, era, k, "events of a chunk")
            need(all(r["cuts"]["n4"] == r["n"] for r in fr), production, era, k, "an event without exactly four filter leptons")
            need(all(0 <= r["cuts"]["acc"] <= r["cuts"]["kin"] <= r["n"] and r["cuts"]["acc"] <= r["decay"]["both_in"] for r in fr),
                 production, era, k, "counts")
            add = lambda get: [float(sum(v)) for v in zip(*(get(r) for r in fr))]
            first = fr[0]
            sizes = {}
            for r in fr:                                  # initial states and quantity sums of the chunks of each size
                b = sizes.setdefault(str(r["n"]), dict(init=collections.Counter(), sums={q: [0.0, 0.0] for q in first["sums"]}))
                b["init"].update(r["init"])
                b["sums"] = {q: [x + y for x, y in zip(b["sums"][q], r["sums"][q])] for q in b["sums"]}
            pts.append(dict(
                {x: first[x] for x in ("key", "chan", "mbs", "mdp", "ctau", "length")},
                files=[[j, r["n"]] + [r["cuts"][c] for c in ("pt", "eta", "vtx", "kin", "acc")] + [r["decay"]["zd_in"], r["decay"]["both_in"]]
                       + [float(f"{v:.6g}") for m in ("zd", "ev", "acc") for v in r["model"][m]] for j, r in sorted(zip(idx, fr))],
                leptons={c: sum(r["cuts"][c] for r in fr) for c in first["cuts"] if c[:2] in ("e_", "mu")},
                ct=add(lambda r: r["decay"]["ct"]), init=dict(sum((collections.Counter(r["init"]) for r in fr), collections.Counter())),
                sums={q: add(lambda r, q=q: r["sums"][q]) for q in first["sums"]},
                other={x: add(lambda r, x=x: r["other"][x]) for x in first["other"]},
                sizes={n: dict(init=dict(b["init"]), sums=b["sums"]) for n, b in sorted(sizes.items())}))
        out.append(dict(production=production, era=era, points=sorted(pts, key=lambda p: (p["chan"], p["mbs"], p["mdp"], p["ctau"]))))
    need(len(commits) == 1 and re.fullmatch("[0-9a-f]{7,}", *commits), "code commits", commits)
    os.makedirs(os.path.dirname(PATH), exist_ok=True)
    with gzip.GzipFile(PATH, "wb", mtime=0) as f:
        f.write(json.dumps(dict(code_commit=commits.pop(), columns=FCOL, sets=out), separators=(",", ":")).encode())
    print("wrote", PATH, os.path.getsize(PATH), "bytes:", ", ".join(f"{s['production']} {s['era']} {len(s['points'])}" for s in out))


def report():
    from scipy import stats
    D = json.load(gzip.open(PATH, "rt"))
    need(tuple(D["columns"]) == FCOL, "columns")
    P = {}
    for s in D["sets"]:
        P[s["production"], s["era"]] = {p["key"]: dict(p, a=np.array(p["files"], float)) for p in s["points"]}
    need(set(P) == {(p, e) for p in PRODS for e in ERAS}, "sets")
    C = {c: i for i, c in enumerate(FCOL)}
    KEYS, MASS = {}, {}                                   # (channel, length) -> 12 points; (channel, mbs, mdp) -> {length: key}
    for p in P["miniaod", "2022"].values():
        KEYS.setdefault((p["chan"], p["length"]), []).append(p["key"])
        MASS.setdefault((p["chan"], p["mbs"], p["mdp"]), {})[p["length"]] = p["key"]
    need(set(KEYS) == {(c, x) for c in CHANS for x in LENGTHS} and all(len(v) == 12 for v in KEYS.values()), "grid")
    need(all(sorted(v) == list(LENGTHS) for v in MASS.values()) and len(MASS) == 24, "masses")
    ALL = [k for v in KEYS.values() for k in v]
    GRID = [x for x in LENGTHS if x != 40.0]
    for pts in P.values():
        need(sorted(pts) == sorted(ALL), "points")

    def tot(prod, key, col, eras=ERAS, rows=None):
        """sum of a column over the files of a point (rows: a selection of chunk indices) and eras"""
        t = 0.0
        for e in eras:
            a = P[prod, e][key]["a"]
            t += a[:, C[col]].sum() if rows is None else a[rows(a[:, 0]), C[col]].sum()
        return t

    def sig(d, s):
        """n σ; "-" where the difference has no error (a fraction that is 0 or 1 by construction)"""
        return f"{d / s:+.1f}" if s > 0 else "-"

    def pval(x2, dof):
        return f"{x2:.1f} / {dof} | {stats.chi2.sf(x2, dof):.3g}"

    states = collections.Counter()
    for pts in P.values():
        for p in pts.values():
            states.update(p["init"])
    top = states.most_common(1)[0][0]                    # the most common initial state, "|id1|,|id2|"

    out = []
    w = out.append
    nfile = sum(len(p["files"]) for pts in P.values() for p in pts.values())
    nevt = {p: int(sum(tot(p, k, "n") for k in ALL)) for p in PRODS}
    w("# Generator scan of the whole grid\n")
    w(f"Written by `gen_scan.py report` from `gen_scan.json.gz` (jobs: `gen_scan_job.py`, code commit {D['code_commit']}): the generator record of "
      f"every file of the 120 points in both productions and five eras, {nfile:,} files, {nevt['v2']:,} events of v2 and {nevt['miniaod']:,} of this "
      "production. No table has a criterion: the scan was added after B8 and B9 were read, to follow the acceptance of the 2018 generator filter "
      "(the denominator of B8 and B9) through the grid. Every event holds one bound state, two dark photons with two daughters each and exactly four "
      "leptons that the filter counts.\n")
    w("Notation. *kin*: the four leptons pass the filter's pT and |η| cuts. *acc*: they also start inside its volume (ρ < 740 cm, |z| < 960 cm), which "
      "is the whole filter. Averages are over the 12 mass points of a channel and nominal decay length, with the eras pooled at each point. "
      "n σ: difference over its error.\n")

    # ------------------------------------------------------------ the decay law on each sample's own events
    w("## Decays inside the volume against the exponential law\n")
    w("For a dark photon of momentum p and mass m, P = 1 - exp(-s m / (p cτ)) is the probability to decay before the wall of the volume; s is its "
      "path from the production vertex to the wall and cτ the value in the sample's name. Compared on the events of each sample: the number of dark "
      "photons decaying inside with the sum of P (error sqrt(Σ P (1 - P))), the number of events passing the filter with the sum of kin × P1 × P2, "
      "and the mean proper decay length d m / p with cτ. The lepton cuts enter only through kin, which is taken from the same events.\n")
    w("| channel | decay length [cm] | " + " | ".join(f"{NAME[p]}: dark photons inside, observed - expected | n σ | events in acc, observed - expected | n σ | "
                                                      "mean proper decay length / cτ - 1 [%]" for p in PRODS) + " |")
    w("|---|---|" + "---|---|---|---|---|" * 2)
    closure, few, outside, far_sets, closure_ev = [], [], [], [], {p: [] for p in PRODS}
    for c in CHANS:
        for x in LENGTHS:
            cells = []
            for p in PRODS:
                o, m, v = (sum(tot(p, k, col) for k in KEYS[c, x]) for col in ("zd_in", "p_zd", "v_zd"))
                oa, ma, va = (sum(tot(p, k, col) for k in KEYS[c, x]) for col in ("acc", "p_acc", "v_acc"))
                r, n = [], 0
                for k in KEYS[c, x]:
                    nz = 2 * tot(p, k, "n")
                    r.append(sum(P[p, e][k]["ct"][0] for e in ERAS) / nz / P[p, "2022"][k]["ctau"] - 1); n += nz
                if v >= VMIN:
                    closure.append((o - m) / np.sqrt(v))
                else:
                    few.append(f"{c} {x:g} cm {NAME[p]} {n - o:.0f} ({n - m:.2f})")
                if va >= VMIN:
                    closure_ev[p].append((oa - ma) / np.sqrt(va))
                    if abs(oa - ma) >= 2.5 * np.sqrt(va):
                        nk = sum(tot(p, k, "kin") for k in KEYS[c, x])
                        outside.append(f"{c} {x:g} cm {NAME[p]} {nk - oa:,.0f} ({nk - ma:,.0f}, {100 * (ma - oa) / (nk - ma):+.1f}%)")
                        far_sets.append((c, x, p))
                cells.append(f"{o:.0f} - {m:.0f} = {o - m:+.0f} | {sig(o - m, np.sqrt(v)) if v >= VMIN else '-'} | {oa:.0f} - {ma:.0f} = {oa - ma:+.0f} | "
                             f"{sig(oa - ma, np.sqrt(va)) if va >= VMIN else '-'} | {100 * np.mean(r):+.2f} ± {100 / np.sqrt(n):.2f}")
            w(f"| {c} | {x:g} | " + " | ".join(cells) + " |")
    w(f"\nThe {len(closure)} values of n σ for the dark photons: mean {np.mean(closure):+.2f}, χ² = {pval(float(np.sum(np.square(closure))), len(closure)).replace(' | ', ', p = ')}. "
      f"No n σ where the variance of the count is below {VMIN}, since few decays outside the volume are expected there; dark photons that decay outside, "
      "observed (expected): " + "; ".join(few) + ".")
    w("\nThe n σ of the events in acc, per production: " + "; ".join(
        f"{NAME[p]} χ² = {pval(float(np.sum(np.square(z))), len(z)).replace(' | ', ', p = ')}, largest in size {z[np.abs(z).argmax()]:+.1f}"
        for p, z in ((p, np.array(z)) for p, z in closure_ev.items())) + ". An event in acc that is missing here is an event with the lepton "
      "kinematics and a decay outside the volume beyond the expected number. Events with the lepton kinematics and a decay outside, observed "
      "(expected, relative difference), where the events in acc are at least 2.5σ from the expectation: " + "; ".join(outside) + ".")

    def acc_part(prod, keys, eras=ERAS, rows=None):
        d = sum(tot(prod, k, "acc", eras, rows) - tot(prod, k, "p_acc", eras, rows) for k in keys)
        v = sum(tot(prod, k, "v_acc", eras, rows) for k in keys)
        return f"{d:+.0f} ({sig(d, np.sqrt(v))})" if v >= VMIN else f"{d:+.0f} (-)"

    if far_sets:
        mdps, mbss = sorted({q["mdp"] for q in P["miniaod", "2022"].values()}), sorted({q["mbs"] for q in P["miniaod", "2022"].values()})
        w("\nThese sets in parts: events in acc, observed - expected, in brackets n σ.\n")
        w("| set | " + " | ".join(ERAS) + " | " + " | ".join(f"MDp {m:g} GeV" for m in mdps) + " | " + " | ".join(f"MBs {m:g} GeV" for m in mbss)
          + " | chunks of 500 events | chunks of 1,000 events |")
        w("|---|" + "---|" * (len(ERAS) + len(mdps) + len(mbss) + 2))
        for c, x, p in far_sets:
            keys = KEYS[c, x]
            point = P[p, "2022"]
            sizes = [acc_part(p, keys, rows=lambda j: j < 40), acc_part(p, keys, rows=lambda j: j >= 40)] if x == 40.0 else [acc_part(p, keys), "-"]
            w(f"| {c} {x:g} cm {NAME[p]} | " + " | ".join(acc_part(p, keys, (e,)) for e in ERAS) + " | "
              + " | ".join(acc_part(p, [k for k in keys if point[k]["mdp"] == m]) for m in mdps) + " | "
              + " | ".join(acc_part(p, [k for k in keys if point[k]["mbs"] == m]) for m in mbss) + " | " + " | ".join(sizes) + " |")

    # ------------------------------------------------------------ acceptance expected from the 40 cm samples
    def expected(mass, x):
        """(acc, variance of acc, kin, events, variance of acc / kin) expected at decay length x from the 40 cm events of these
        masses, productions pooled. The weight of an event is w = kin × P1 × P2: acc = Σ w / n and acc / kin = Σ w / Σ kin."""
        k40 = MASS[mass][40.0]
        n, kin = (sum(tot(p, k40, col) for p in PRODS) for col in ("n", "kin"))
        sw, sw2 = (sum(P[p, e][k40]["other"][f"{x:g}"][i] for p in PRODS for e in ERAS) for i in (0, 1))
        return sw / n, (sw2 / n - (sw / n) ** 2) / n, kin / n, n, (sw2 / kin - (sw / kin) ** 2) / kin

    def against(p, mass, x, eras=ERAS):
        """observed - expected and its variance at one point, for acc, kin and acc / kin"""
        k = MASS[mass][x]
        n, kin, acc = (tot(p, k, col, eras) for col in ("n", "kin", "acc"))
        e_acc, v_acc, e_kin, n40, v_r = expected(mass, x)
        r = e_acc / e_kin
        return ((acc / n - e_acc, e_acc * (1 - e_acc) / n + v_acc), (kin / n - e_kin, e_kin * (1 - e_kin) * (1 / n + 1 / n40)),
                (acc / kin - r, r * (1 - r) / kin + v_r))

    def mean_of(pairs):
        d, v = np.array(pairs).T
        return 100 * d.mean(), 100 * np.sqrt(v.sum()) / len(d)

    w("\n## Acceptance against the expectation from the 40 cm samples\n")
    txt = []
    for c in CHANS:           # the error from the pooled fraction of each mass point, since kin differs between the mass points
        cells = [(tot("miniaod", k, "kin"), tot("miniaod", k, "n"), tot("v2", k, "kin"), tot("v2", k, "n")) for k in KEYS[c, 40.0]]
        a1, n1, a0, n0 = (sum(x) for x in zip(*cells))
        var = sum(q * (1 - q) * (m1 / n1 ** 2 + m0 / n0 ** 2) for b1, m1, b0, m0 in cells for q in [(b1 + b0) / (m1 + m0)])
        txt.append(f"{c} {100 * a0 / n0:.2f}% in v2 and {100 * a1 / n1:.2f}% in this production ({sig(a1 / n1 - a0 / n0, np.sqrt(var))} σ)")
    w("The kinematics of an event do not depend on the lifetime, and the 40 cm samples hold 50 times the events of the others. Each event of a 40 cm "
      "sample, weighted with kin × P1 × P2 at the cτ of another sample of the same masses, gives the acceptance expected there. The two productions "
      f"are pooled for the expectation; their kin fractions at 40 cm, all events: {'; '.join(txt)}. Observed - expected in percentage points; the error "
      f"combines the binomial error of the observed sample at the expected value with the error of the expectation. acc / kin has no n σ where fewer than {VMIN} "
      "events with the kinematics are expected to have a decay outside.\n")
    w("| channel | decay length [cm] | expected acc [%] | " + " | ".join(f"{NAME[p]}: acc | n σ | kin | n σ | acc / kin | n σ" for p in PRODS) + " |")
    w("|---|---|---|" + "---|---|---|---|---|---|" * 2)
    zk = []
    for c in CHANS:
        masses = [m for m in MASS if m[0] == c]
        for x in GRID:
            cells = []
            for p in PRODS:
                res = [against(p, m, x) for m in masses]
                (a, sa), (b, sb), (r, sr) = (mean_of([t[i] for t in res]) for i in range(3))
                zk.append(b / sb)
                out_exp = sum(tot(p, MASS[m][x], "kin") * (1 - expected(m, x)[0] / expected(m, x)[2]) for m in masses)   # kin events expected outside
                cells.append(f"{a:+.2f} ± {sa:.2f} | {sig(a, sa)} | {b:+.2f} ± {sb:.2f} | {sig(b, sb)} | {r:+.2f} ± {sr:.2f} | {sig(r, sr) if out_exp >= VMIN else '-'}")
            w(f"| {c} | {x:g} | {100 * np.mean([expected(m, x)[0] for m in masses]):.2f} | " + " | ".join(cells) + " |")
    w(f"\nThe {len(zk)} values of n σ for kin: χ² = {pval(float(np.sum(np.square(zk))), len(zk)).replace(' | ', ', p = ')}, largest |n σ| {np.abs(zk).max():.1f}.")
    w("\nkin of every sample against the expectation of its masses, one term per point and era:\n")
    w("| production | " + " | ".join(f"{x:g} cm: χ² / dof | p" for x in GRID) + " | all four: χ² / dof | p |")
    w("|---|" + "---|---|" * (len(GRID) + 1))
    for p in PRODS:
        cells, x2all = [], 0.0
        for x in GRID:
            x2 = sum(d * d / v for c in CHANS for m in MASS if m[0] == c for e in ERAS for d, v in [against(p, m, x, (e,))[1]])
            x2all += x2; cells.append(pval(x2, 120))
        w(f"| {NAME[p]} | " + " | ".join(cells) + f" | {pval(x2all, 480)} |")
    cell = {(p, c, x, e): mean_of([against(p, m, x, (e,))[1] for m in MASS if m[0] == c]) for p in PRODS for c in CHANS for x in GRID for e in ERAS}
    zc = {k: d / sd for k, (d, sd) in cell.items()}
    far = max(zc, key=lambda k: abs(zc[k]))
    rest = np.array([z for k, z in zc.items() if k != far])
    grid = np.linspace(0, 10, 20001)
    top2 = float(np.sum(grid[1:] ** 2 * np.diff((1 - 2 * stats.norm.sf(grid)) ** len(zc))))        # mean square of the largest of len(zc) normal values
    rest_sd = np.sqrt((len(zc) - top2) / len(rest))
    w(f"\nkin of the 12 samples of a channel, decay length and era taken together, against the expectation: {len(zc)} values of n σ. The largest "
      f"in size is {zc[far]:+.2f} ({NAME[far[0]]}, {far[1]}, {far[2]:g} cm, {far[3]}: {cell[far][0]:+.2f} ± {cell[far][1]:.2f} percentage points); a "
      f"value of this size among {len(zc)} has a probability of at most {min(1.0, len(zc) * 2 * stats.norm.sf(abs(zc[far]))):.1e} (the sum of the single probabilities). The other {len(rest)} have a "
      f"standard deviation of {rest.std(ddof=1):.2f} ({rest_sd:.2f} expected for normal values once the largest of {len(zc)} is left out), and the largest of them "
      f"in size is {rest[np.abs(rest).argmax()]:+.2f}. Sum of the n σ of a production over the square root of their number: "
      + ", ".join(f"{NAME[p]} {np.sum([z for k, z in zc.items() if k[0] == p]) / np.sqrt(len(zc) / len(PRODS)):+.2f}" for p in PRODS) + ".")

    # ------------------------------------------------------------ 2Mu2E at 200 cm
    w("\n### 2Mu2E at 200 cm: observed - expected [percentage points], in brackets n σ\n")
    w("| production | quantity | " + " | ".join(ERAS) + " | five eras |\n|---|---|" + "---|" * (len(ERAS) + 1))
    masses = [m for m in MASS if m[0] == "2Mu2E"]
    for p in PRODS:
        for i, lab in ((1, "kin"), (2, "acc / kin"), (0, "acc")):
            cells = []
            for eras in [(e,) for e in ERAS] + [ERAS]:
                d, s = mean_of([against(p, m, 200.0, eras)[i] for m in masses])
                cells.append(f"{d:+.2f} ({sig(d, s)})")
            w(f"| {NAME[p]} | {lab} | " + " | ".join(cells) + " |")
    w("\nkin at the 12 mass points (MBs / MDp [GeV]), five eras, n σ against the expectation:\n")
    w("| production | " + " | ".join(f"{m[1]} / {m[2]:g}" for m in masses) + " |\n|---|" + "---|" * len(masses))
    for p in PRODS:
        w(f"| {NAME[p]} | " + " | ".join(sig(d, np.sqrt(v)) for m in masses for d, v in [against(p, m, 200.0)[1]]) + " |")

    # ------------------------------------------------------------ other generator quantities, grid samples against the 40 cm samples
    w("\n## Generator quantities of the other samples against the 40 cm samples of the same masses\n")
    w("n σ of (sample - 40 cm sample of the same masses in the same production), averaged over the 12 mass points with the eras pooled. "
      f"Initial state: the fraction of events with incoming partons \\|id1\\|, \\|id2\\| = {top}. The other columns are means over events of the quantities "
      "defined in `gen_scan_job.py`; their errors come from the spread over events.\n")
    w("| channel | decay length [cm] | production | kin | initial state | " + " | ".join(lab for _, lab in QUANT) + " |")
    w("|---|---|---|---|---|" + "---|" * len(QUANT))
    zq = []
    for c in CHANS:
        masses = [m for m in MASS if m[0] == c]
        for x in GRID:
            for p in PRODS:
                row = []
                for get in (lambda k: tot(p, k, "kin"), lambda k: sum(P[p, e][k]["init"].get(top, 0) for e in ERAS)):
                    d, v = [], []
                    for m in masses:
                        k, k40 = MASS[m][x], MASS[m][40.0]
                        n, n40 = tot(p, k, "n"), tot(p, k40, "n")
                        f = (get(k) + get(k40)) / (n + n40)
                        d.append(get(k) / n - get(k40) / n40); v.append(f * (1 - f) * (1 / n + 1 / n40))
                    row.append(np.mean(d) / (np.sqrt(np.sum(v)) / len(d)))
                for q, _ in QUANT:
                    d, v = [], []
                    for m in masses:
                        k, k40 = MASS[m][x], MASS[m][40.0]
                        n, n40 = tot(p, k, "n"), tot(p, k40, "n")
                        s1, s2 = (sum(P[p, e][k]["sums"][q][i] for e in ERAS) for i in (0, 1))
                        t1, t2 = (sum(P[p, e][k40]["sums"][q][i] for e in ERAS) for i in (0, 1))
                        d.append(s1 / n - t1 / n40); v.append((s2 / n - (s1 / n) ** 2) / n + (t2 / n40 - (t1 / n40) ** 2) / n40)
                    row.append(np.mean(d) / (np.sqrt(np.sum(v)) / len(d)))
                zq.extend(row)
                w(f"| {c} | {x:g} | {NAME[p]} | " + " | ".join(f"{z:+.1f}" for z in row) + " |")
    zq = np.array(zq)
    w(f"\nOf these {len(zq)} values, {int((np.abs(zq) > 2).sum())} are beyond 2σ and {int((np.abs(zq) > 3).sum())} beyond 3σ "
      f"({0.0455 * len(zq):.1f} and {0.0027 * len(zq):.1f} expected for independent values; the quantities of a row share events and are correlated).")

    # ------------------------------------------------------------ classes of chunks at the 40 cm points
    w("\n## Chunks of the 40 cm points\n")
    w("A 40 cm point has 120 chunks; chunks 0 to 3 are the files that the lepton-jet scan of B9 reads. kin fraction [%], mean of the 12 points with "
      "the eras pooled; a class against the other chunks of the same samples in n σ.\n")
    classes = (("0-3", lambda j: j < 4), ("4-39", lambda j: (j >= 4) & (j < 40)), ("40-119", lambda j: j >= 40))
    w("| channel | production | events per chunk in the classes | " + " | ".join(f"chunks {n}" for n, _ in classes) + " | all | "
      + " | ".join(f"{n} against the rest: n σ" for n, _ in classes) + " |")
    w("|---|---|---|" + "---|" * (2 * len(classes) + 1))
    for c in CHANS:
        for p in PRODS:
            fr, zs, sizes = [], [], []
            for _, sel in classes:
                d, v, f_, vf = [], [], [], []
                for k in KEYS[c, 40.0]:
                    a, n = tot(p, k, "kin", rows=sel), tot(p, k, "n", rows=sel)
                    A, N = tot(p, k, "kin"), tot(p, k, "n")
                    q = A / N
                    f_.append(a / n); vf.append(a / n * (1 - a / n) / n)
                    d.append(a / n - (A - a) / (N - n)); v.append(q * (1 - q) * (1 / n + 1 / (N - n)))
                fr.append(f"{100 * np.mean(f_):.2f} ± {100 * np.sqrt(np.sum(vf)) / len(f_):.2f}")
                zs.append(sig(np.mean(d), np.sqrt(np.sum(v)) / len(d)))
                ns = sorted({int(n) for e in ERAS for k in KEYS[c, 40.0] for n in P[p, e][k]["a"][sel(P[p, e][k]["a"][:, 0]), 1]})
                sizes.append("/".join(map(str, ns)))
            allf = np.mean([tot(p, k, "kin") / tot(p, k, "n") for k in KEYS[c, 40.0]])
            w(f"| {c} | {NAME[p]} | {', '.join(sizes)} | " + " | ".join(fr) + f" | {100 * allf:.2f} | " + " | ".join(zs) + " |")

    # ------------------------------------------------------------ chunks of 500 events against chunks of 1,000 events
    for pts in P.values():
        for k, pt in pts.items():
            need(set(pt["sizes"]) == ({str(SMALL), str(BIG)} if pt["length"] == 40.0 else {str(SMALL)}), "chunk sizes of", k)

    def size_part(p, key, size, eras):
        """sums over the chunks of one size at a point: events, cut counts, the most common initial state, quantity sums"""
        t = dict(n=0.0, kin=0.0, eta=0.0, pt=0.0, init=0.0, **{q: np.zeros(2) for q, _ in QUANT})
        for e in eras:
            a = P[p, e][key]["a"]
            rows = a[:, C["n"]] == size
            for col in ("n", "kin", "eta", "pt"):
                t[col] += a[rows, C[col]].sum()
            b = P[p, e][key]["sizes"][str(size)]
            t["init"] += b["init"].get(top, 0)
            for q, _ in QUANT:
                t[q] = t[q] + np.array(b["sums"][q])
        return t

    def group_part(p, m, group, size, eras, skip=()):
        """size_part summed over the decay lengths in group at one mass point, without the (era, decay length) pairs in skip"""
        parts = [size_part(p, MASS[m][x], size, [e for e in eras if (e, x) not in skip]) for x in group]
        return {k: sum(u[k] for u in parts) for k in parts[0]}

    def chunk_shift(p, c, group, eras=ERAS, skip=()):
        """the 500-event chunks of the decay lengths in group against the 1,000-event chunks of the 40 cm point of the same masses"""
        return shift([(group_part(p, m, group, SMALL, eras, skip), size_part(p, MASS[m][40.0], BIG, eras)) for m in MASS if m[0] == c])

    def shift(parts):
        """{quantity: (mean over the mass points of first - second, its error)} for pairs of sums, one pair per mass point"""
        res = {}
        for col in ("kin", "eta", "pt", "init"):
            d, v = [], []
            for t, b in parts:
                f = (t[col] + b[col]) / (t["n"] + b["n"])
                d.append(t[col] / t["n"] - b[col] / b["n"]); v.append(f * (1 - f) * (1 / t["n"] + 1 / b["n"]))
            res[col] = (np.mean(d), np.sqrt(np.sum(v)) / len(d))
        for q, _ in QUANT:
            d, v = [], []
            for t, b in parts:
                mt, mb = t[q][0] / t["n"], b[q][0] / b["n"]
                d.append(mt - mb); v.append((t[q][1] / t["n"] - mt ** 2) / t["n"] + (b[q][1] / b["n"] - mb ** 2) / b["n"])
            res[q] = (np.mean(d), np.sqrt(np.sum(v)) / len(d))
        return res

    w(f"\n## Chunks of {SMALL} and of {BIG:,} events\n")
    w(f"Chunks 0 to 39 of a 40 cm point and all chunks of the other points hold {SMALL} events, chunks 40 to 119 of a 40 cm point {BIG:,}. The chunks of "
      f"{SMALL} events against the chunks of {BIG:,} events of the 40 cm point of the same masses in the same production, eras pooled: mean difference over "
      "the 12 mass points, and its n σ. kin in percentage points; cuts: the four leptons pass that cut alone.\n")
    groups = (("40 cm, chunks 0 to 39", (40.0,)), ("0.4, 4, 200 and 400 cm", tuple(GRID)), (f"all chunks of {SMALL} events", LENGTHS))
    w("| channel | production | chunks | kin: difference | n σ | \\|η\\| cut: n σ | pT cut: n σ | initial state: n σ | bound state \\|y\\|: difference | "
      + " | ".join(f"{lab}: n σ" for _, lab in QUANT) + " |")
    w("|---|---|---|---|---|---|---|---|---|" + "---|" * len(QUANT))
    cols = [("kin", "kin"), ("eta", "\\|η\\| cut"), ("pt", "pT cut"), ("init", "initial state")] + list(QUANT)
    zall = []                                # the n σ of the rows of chunks 0 to 39: (|n σ|, n σ, channel, production, quantity)
    for c in CHANS:
        for p in PRODS:
            for lab, group in groups:
                r = chunk_shift(p, c, group)
                w(f"| {c} | {NAME[p]} | {lab} | {100 * r['kin'][0]:+.3f} ± {100 * r['kin'][1]:.3f} | {sig(*r['kin'])} | {sig(*r['eta'])} | {sig(*r['pt'])} | "
                  f"{sig(*r['init'])} | {r['bs_absy'][0]:+.4f} ± {r['bs_absy'][1]:.4f} | " + " | ".join(sig(*r[q]) for q, _ in QUANT) + " |")
                if group == (40.0,):
                    zall += [(abs(r[q][0] / r[q][1]), r[q][0] / r[q][1], c, NAME[p], qlab) for q, qlab in cols if r[q][1] > 0]
    far = max(zall)
    w(f"\nThe four rows of chunks 0 to 39 compare the two chunk sizes within the same samples. They hold {len(zall)} values of n σ; the largest in size "
      f"is {far[1]:+.1f} ({far[2]}, {far[3]}, {far[4].split(' [')[0]}). One value of this size among {len(zall)} has a probability of at most "
      f"{min(1.0, len(zall) * 2 * stats.norm.sf(far[0])):.2g} (the sum of the single probabilities, an upper limit whatever the correlations; the "
      "quantities of a row share events). The rows of the other decay lengths and of all chunks contain the 2Mu2E samples of 2024 at 200 cm, the set "
      "that the section above singles out in this production; the 2Mu2E rows are repeated without these samples at the end of this section.")
    w(f"\nBoth productions ran the same gridpacks with the same request sizes, so a dependence of the events on the size of the request would show in "
      f"both. The differences of the rows of chunks 0 to 39 and of all chunks of {SMALL} events, averaged over the two productions, and this "
      "production - v2. The mean estimates the effect of the request size only if the two productions differ in their seeds alone; its error "
      "is multiplied by the n σ of their difference where that is above 1:\n")
    w("| channel | chunks | quantity | mean of the two productions | n σ | this production - v2 | n σ |")
    w("|---|---|---|---|---|---|---|")
    for c in CHANS:
        for glab, group in (groups[0], groups[2]):
            both = [chunk_shift(p, c, group) for p in PRODS]
            for q, lab, f, nd in (("kin", "kin [points]", 100, 3), ("bs_absy", "bound state \\|y\\|", 1, 4)):
                (a, ea), (b, eb) = both[0][q], both[1][q]
                e = np.hypot(ea, eb)
                em = e / 2 * max(1.0, abs(b - a) / e)
                w(f"| {c} | {glab} | {lab} | {f * (a + b) / 2:+.{nd}f} ± {f * em:.{nd}f} | {sig((a + b) / 2, em)} | {f * (b - a):+.{nd}f} ± {f * e:.{nd}f} | "
                  f"{sig(b - a, e)} |")
    w(f"\nThis production - v2 within a chunk size, mean over the 12 mass points, eras pooled:\n")
    w("| channel | chunks | events per chunk | kin: difference | n σ | \\|η\\| cut: n σ | pT cut: n σ | bound state \\|y\\|: difference | n σ | "
      "largest lepton \\|η\\|: n σ |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for c in CHANS:
        for lab, group, size in (("40 cm, chunks 40 to 119", (40.0,), BIG),) + tuple((g, x, SMALL) for g, x in groups):
            r = shift([(group_part("miniaod", m, group, size, ERAS), group_part("v2", m, group, size, ERAS)) for m in MASS if m[0] == c])
            w(f"| {c} | {lab} | {size:,} | {100 * r['kin'][0]:+.3f} ± {100 * r['kin'][1]:.3f} | {sig(*r['kin'])} | {sig(*r['eta'])} | {sig(*r['pt'])} | "
              f"{r['bs_absy'][0]:+.4f} ± {r['bs_absy'][1]:.4f} | {sig(*r['bs_absy'])} | {sig(*r['lep_absetamax'])} |")
    w(f"\nPer era, all chunks of {SMALL} events of the era against its own chunks of {BIG:,} events, n σ:\n")
    w("| channel | production | quantity | " + " | ".join(ERAS) + " |\n|---|---|---|" + "---|" * len(ERAS))
    for c in CHANS:
        for p in PRODS:
            per = [chunk_shift(p, c, LENGTHS, (e,)) for e in ERAS]
            for q, lab in (("kin", "kin"), ("bs_absy", "bound state \\|y\\|")):
                w(f"| {c} | {NAME[p]} | {lab} | " + " | ".join(sig(*r[q]) for r in per) + " |")

    skip = {("2024", 200.0)}
    w("\n### The 2Mu2E rows without the samples of 2024 at 200 cm\n")
    w(f"The 48 chunks of the 2Mu2E samples of 2024 at 200 cm are left out, in both productions. Differences as in the first table of this section; "
      "the last table is this production - v2.\n")
    w("| production | chunks | kin: difference | n σ | \\|η\\| cut: n σ | pT cut: n σ | bound state \\|y\\|: difference | n σ |")
    w("|---|---|---|---|---|---|---|---|")
    for p in PRODS:
        for lab, group, eras in tuple((lab, group, ERAS) for lab, group in groups[1:]) + ((f"2024 alone, all chunks of {SMALL} events", LENGTHS, ("2024",)),):
            r = chunk_shift(p, "2Mu2E", group, eras, skip)
            w(f"| {NAME[p]} | {lab} | {100 * r['kin'][0]:+.3f} ± {100 * r['kin'][1]:.3f} | {sig(*r['kin'])} | {sig(*r['eta'])} | {sig(*r['pt'])} | "
              f"{r['bs_absy'][0]:+.4f} ± {r['bs_absy'][1]:.4f} | {sig(*r['bs_absy'])} |")
    w("\n| chunks | this production - v2, kin: difference | n σ | bound state \\|y\\|: difference | n σ |")
    w("|---|---|---|---|---|")
    for lab, group in groups[1:]:
        r = shift([(group_part("miniaod", m, group, SMALL, ERAS, skip), group_part("v2", m, group, SMALL, ERAS, skip)) for m in MASS if m[0] == "2Mu2E"])
        w(f"| {lab} | {100 * r['kin'][0]:+.3f} ± {100 * r['kin'][1]:.3f} | {sig(*r['kin'])} | {r['bs_absy'][0]:+.4f} ± {r['bs_absy'][1]:.4f} | {sig(*r['bs_absy'])} |")

    # ------------------------------------------------------------ spread between chunks and between eras
    w("\n## Spread between chunks and between eras\n")
    w("If the events of a sample are independent draws, the counts of its chunks scatter binomially around the sample's fraction: "
      "χ² = Σ (k - n f)² / (n f (1 - f)) over the chunks of each point and era, with one degree of freedom less than chunks per sample. The same "
      "between the five eras of a point: neither kin nor acc depends on the era. p: probability of a larger χ².\n")
    w("| production | points | kin, between chunks: χ² / dof | p | acc, between chunks | p | kin, between eras | p | acc, between eras | p |")
    w("|---|---|---|---|---|---|---|---|---|---|")

    def spread(p, keys, col):
        x2, dof = 0.0, 0
        for e in ERAS:
            for k in keys:
                a = P[p, e][k]["a"]; n, y = a[:, 1], a[:, C[col]]; f = y.sum() / n.sum()
                x2 += (((y - n * f) ** 2) / (n * f * (1 - f))).sum(); dof += len(n) - 1
        return x2, dof

    def spread_eras(p, keys, col):
        x2, dof = 0.0, 0
        for k in keys:
            n, y = (np.array([tot(p, k, q, (e,)) for e in ERAS]) for q in ("n", col)); f = y.sum() / n.sum()
            x2 += (((y - n * f) ** 2) / (n * f * (1 - f))).sum(); dof += len(n) - 1
        return x2, dof

    for p in PRODS:
        for lab, keys in [("40 cm (120 chunks)", [k for c in CHANS for k in KEYS[c, 40.0]])] \
                + [(f"{x:g} cm (4 chunks)", [k for c in CHANS for k in KEYS[c, x]]) for x in GRID] + [("all 120", ALL)] \
                + [("all without the 12 2Mu2E points at 200 cm", [k for k in ALL if k not in KEYS["2Mu2E", 200.0]])] \
                + [(f"the 60 {c} points", [k for x in LENGTHS for k in KEYS[c, x]]) for c in CHANS]:
            w(f"| {NAME[p]} | {lab} | " + " | ".join(pval(*t) for t in (spread(p, keys, "kin"), spread(p, keys, "acc"), spread_eras(p, keys, "kin"),
                                                                              spread_eras(p, keys, "acc"))) + " |")

    # no chunk twice: chunks with the same events have the same sums over their events
    sums, flat = collections.Counter(), 0
    for p in PRODS:
        for e in ERAS:
            for k in ALL:
                for r in P[p, e][k]["a"]:
                    if abs(r[C["p_zd"]] - 2 * r[C["n"]]) < 0.5:          # every decay inside: the sums of the probabilities carry no information
                        flat += 1
                    else:
                        sums[(k,) + tuple(float(r[C[q]]) for q in ("n", "kin", "acc", "p_zd", "v_zd", "p_ev", "p_acc"))] += 1
    w(f"\nTwo chunks with the same events would have the same counts and the same sums of the decay probabilities over their events. Among "
      f"{sum(sums.values()):,} chunks of the two productions together, {sum(v for v in sums.values() if v > 1)} have the counts and sums of "
      f"another chunk of their point, in any era of either production; the {flat:,} chunks in which nearly every decay is inside the volume are "
      "left out, because their sums do not tell chunks apart."
      + (" Among the chunks tested, no file holds the events of another, within a production or in both. The test reads the events after the "
         "parton shower, so it would not see two chunks that share their LHE events and differ in the shower; `lhe_passes.md` tests the LHE "
         "record of the chunks of the 40 cm points." if max(sums.values()) == 1 else ""))

    # ------------------------------------------------------------ the two productions point by point
    w("\n## The two productions point by point\n")
    w("At every point and era, this production - v2 in units of the combined error (fractions: binomial with the pooled fraction; means: from the "
      "spread over events). χ² over the points and eras, 600 terms unless the row says otherwise: a point and era is a term of a fraction if the two "
      "productions together have at least 10 events that pass and 10 that fail (nearly every decay is inside at the short decay lengths). Common "
      "shift: the sum of the n σ over the square root of their number, every point and era with the same weight. Weighted: the mean of the "
      "differences with the weights 1/σ², over its error; it tests one absolute shift at all points, and the 24 points at 40 cm, which hold 93% of "
      "the events, dominate it. The ΔR of a dark photon's daughters is listed per channel.\n")
    w("| quantity | χ² / dof | p | common shift: n σ | weighted: n σ | largest \\|n σ\\| of a point and era | mean over the points: v2 | this production |\n"
      "|---|---|---|---|---|---|---|---|")

    def line(lab, ds, es, mv, mm, fmt):
        ds, es = np.array(ds), np.array(es); zs = ds / es; x2 = float((zs ** 2).sum())
        w(f"| {lab} | {pval(x2, len(zs))} | {zs.sum() / np.sqrt(len(zs)):+.2f} | {(ds / es ** 2).sum() / np.sqrt((1 / es ** 2).sum()):+.2f} | "
          f"{np.abs(zs).max():.2f} | {fmt % mv} | {fmt % mm} |")

    def fractions(lab, get):
        ds, es, f = [], [], {p: [] for p in PRODS}
        for e in ERAS:
            for k in ALL:
                (a1, n1), (a0, n0) = (get(p, e, k) for p in ("miniaod", "v2"))
                q = (a1 + a0) / (n1 + n0)
                if min(a1 + a0, n1 + n0 - a1 - a0) >= 10:
                    ds.append(a1 / n1 - a0 / n0); es.append(np.sqrt(q * (1 - q) * (1 / n1 + 1 / n0)))
                f["miniaod"].append(a1 / n1); f["v2"].append(a0 / n0)
        line(lab, ds, es, 100 * np.mean(f["v2"]), 100 * np.mean(f["miniaod"]), "%.3f")

    for lab, col in (("kin [%]", "kin"), ("four leptons with pT > 4 GeV [%]", "pt"), ("four leptons with \\|η\\| < 2.4 [%]", "eta"),
                     ("acc [%]", "acc"), ("both dark photons decay inside [%]", "both_in")):
        fractions(lab, lambda p, e, k, col=col: (tot(p, k, col, (e,)), tot(p, k, "n", (e,))))
    fractions(f"initial state \\|id1\\|, \\|id2\\| = {top} [%]", lambda p, e, k: (P[p, e][k]["init"].get(top, 0), tot(p, k, "n", (e,))))
    for q, lab in QUANT:
        for sub, keys in ([(f", {c}", [k for x in LENGTHS for k in KEYS[c, x]]) for c in CHANS] if q == "ll_dr" else [("", ALL)]):
            ds, es, f = [], [], {p: [] for p in PRODS}
            for e in ERAS:
                for k in keys:
                    st = {}
                    for p in PRODS:
                        n = tot(p, k, "n", (e,)); s1, s2 = P[p, e][k]["sums"][q]
                        st[p] = (s1 / n, (s2 / n - (s1 / n) ** 2) / n); f[p].append(s1 / n)
                    ds.append(st["miniaod"][0] - st["v2"][0]); es.append(np.sqrt(st["miniaod"][1] + st["v2"][1]))
            line(lab + sub, ds, es, np.mean(f["v2"]), np.mean(f["miniaod"]), "%.4f")
    tot_n = sum(states.values())
    w("\nInitial states of the incoming partons over both productions: " + ", ".join(f"{k}: {100 * v / tot_n:.2f}%" for k, v in states.most_common()) + ".")

    with open(os.path.join(S, "results", "gen_scan.md"), "w") as f:
        f.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "merge":
        merge(sys.argv[2])
    elif sys.argv[1:] == ["report"]:
        report()
    else:
        raise SystemExit(__doc__)
