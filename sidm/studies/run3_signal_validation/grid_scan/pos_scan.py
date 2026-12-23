#!/usr/bin/env python3
"""Position scan (pos_scan_job.py): merge the job outputs, then write the page of the position test.
usage: pos_scan.py merge WORKDIR    the 80 pos_<production>_<era>_<part>.json of the job list -> results/pos_scan.json.gz
       pos_scan.py report           results/pos_scan.md from results/pos_scan.json.gz, results/lhe_passes.json.gz and
                                    unwgt_sequence.py (numpy and scipy, no EOS access)
The test, its differences D and E and their readings were fixed in the README of the study before the scan was run.
merge stops unless every job of job_args.txt (2018 apart) has its output with its points in order, every point has the
chunks of ../miniaod_census/production/rows.txt with their events (v2 has the same chunks), each file once, all outputs
carry one code commit, and the sums of a file over its positions equal the row of an earlier scan of the LHE record
wherever one read the file (lhe_passes_events.json.gz, lhe_passes_weights.json.gz, lhe_cuts.json.gz). A file whose event
numbers are not 1 to n is left out and counted. It keeps, per sample, the two parts of each chunk of 500 events and, per
production, era, gridpack and class of chunk, the sums by 20 positions."""
import collections, gzip, json, math, os, re, sys
import numpy as np

S = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, S)
import lhe_passes  # pylint: disable=wrong-import-position
import unwgt_sequence as U  # pylint: disable=wrong-import-position
from gen_scan import ERAS, LENGTHS, NAME, PRODS, key_of  # pylint: disable=wrong-import-position

PATH = os.path.join(S, "results", "pos_scan.json.gz")
PAGE = os.path.join(S, "results", "pos_scan.md")
BIN = 20
COLS = ("n", "pt", "eta", "kin", "y", "y2")           # per BIN positions: events, passing the pT cut, the |eta| cut, both, sum of |y|, of y^2
ALL1000 = "1,000 events"                             # v2's chunks of 1,000 events, which have no run record to classify them
SEVERAL, ONE = lhe_passes.CLASSES[2], lhe_passes.CLASSES[1]
CUT = 3.0                                            # n sigma beyond which a difference counts, as the README fixes
LEVER = 7.0                                          # smallest ratio of the predicted difference of D to that between the chunk sizes
REF6 = (-0.107, 0.031)                               # chunk-size difference of finding 6 in kin, LHE record, as the criterion quotes it
REF6Y = (0.0012, 0.0005)                             # the same in the mean |y|, the two channels together (lhe_passes.md)


def need(ok, *what):
    if not ok:
        raise SystemExit("pos_scan: " + " ".join(map(str, what)))


def span(part):
    """the bins of the positions part[0] to part[1]"""
    need((part[0] - 1) % BIN == 0 and part[1] % BIN == 0, "positions", part, "do not end on bins")
    return slice((part[0] - 1) // BIN, part[1] // BIN)


def point(key):
    c, m, d, t = key.split("_")
    return c, int(m[:-3]), float(d[:-3].replace("p", ".")), float(t[:-2].replace("p", "."))


def length(key):
    _, m, d, t = point(key)
    return min(LENGTHS, key=lambda v: abs(math.log(m / (2 * d) * t / 10 / v)))


def merge(work):
    nev, chunks = collections.Counter(), collections.defaultdict(dict)
    for line in open(os.path.join(S, "..", "miniaod_census", "production", "rows.txt")):
        if line.strip() and not line.startswith("#"):
            f = line.split(); nev[key_of(f[6])] += int(f[4]); chunks[key_of(f[6])][int(f[5].lstrip("j"))] = int(f[4])
    stored = collections.defaultdict(list)             # rows of the earlier scans: (production, era, key, chunk) -> [n, pt, eta, kin, y, y2]
    for name in ("lhe_passes_events.json.gz", "lhe_passes_weights.json.gz"):
        for s in json.load(gzip.open(os.path.join(S, "results", name)))["samples"]:
            for r in s["files"]:
                stored[s.get("production", "miniaod"), s["era"], key_of(s["name"]), int(r[0])].append(r[1:7])
    at = {(point(k)[1], point(k)[2], length(k)): k for k in nev if point(k)[0] == "2Mu2E"}
    for s in json.load(gzip.open(os.path.join(S, "results", "lhe_cuts.json.gz")))["samples"]:
        for r in s["files"]:
            stored[s["production"], s["era"], at[s["mbs"], s["mdp"], s["length"]], int(r[0])].append(r[1:7])
    cls_of = {}                                          # this production's chunks of the 40 cm samples: (era, key) -> {chunk: class}
    for s in json.load(gzip.open(lhe_passes.PATH))["samples"]:
        cls_of[s["era"], key_of(s["name"])] = dict(zip((int(r[0]) for r in s["files"]), lhe_passes.classes(s["files"])))
    sets, commits = collections.OrderedDict(), set()
    for line in open(os.path.join(S, "job_args.txt")):
        production, era, part, names = line.split()
        if production == "2018":
            continue
        rows = json.load(open(os.path.join(work, f"pos_{production}_{era}_{part}.json")))
        need(list(dict.fromkeys(r["key"] for r in rows)) == [key_of(n) for n in names.split(",")], production, era, part, "other points")
        need(all((r["production"], r["era"]) == (production, era) for r in rows), production, era, part, "belongs elsewhere")
        sets.setdefault((production, era), []).extend(rows)
    need(set(sets) == {(p, e) for p in PRODS for e in ERAS}, "sets", sorted(sets))
    a, b = span(U.PART_A), span(U.PART_B)
    samples, prof, other, checked = [], collections.OrderedDict(), collections.Counter(), collections.Counter()
    for (production, era), rows in sets.items():
        points = collections.OrderedDict()
        for r in rows:
            commits.add(r["code_commit"])
            points.setdefault(r["key"], []).append(r)
        need(sorted(points) == sorted(nev), production, era, len(points), "points")
        for k, fr in sorted(points.items(), key=lambda kv: point(kv[0])):
            need(sorted(r["j"] for r in fr) == sorted(chunks[k]) and len({r["file"] for r in fr}) == len(fr), production, era, k, len(fr), "files")
            need(all(r["n"] == chunks[k][r["j"]] and r["n"] in (500, 1000) for r in fr), production, era, k, "events of a chunk")
            chan, mbs, mdp, _ = point(k)
            files = []
            for r in sorted(fr, key=lambda r: r["j"]):
                x = np.array(r["bins"], float)
                need(x.shape == (r["n"] // BIN, len(COLS)) and (x[:, 0] == BIN).all() and (x[:, 3] <= np.minimum(x[:, 1], x[:, 2])).all(),
                     production, era, k, r["j"], "bins")
                for ref in stored.get((production, era, k, r["j"]), ()):
                    t = x.sum(axis=0)
                    need(tuple(t[:4]) == tuple(ref[:4]) and abs(t[4] - ref[4]) < 5e-3 and abs(t[5] - ref[5]) < 5e-3,
                         production, era, k, r["j"], "sums differ from an earlier scan of the LHE record", t, ref)
                    checked[production] += 1
                if not r["ok"]:
                    other[production] += 1
                    continue
                if r["n"] == 500:
                    cls = lhe_passes.CLASSES[0]
                    files.append([r["j"]] + [float(f"{v:.4f}") if i > 2 else int(v) for part in (a, b) for i, v in enumerate(x[part, 1:].sum(axis=0))])
                else:
                    cls = ALL1000 if production == "v2" else lhe_passes.CLASSES[cls_of[era, k][r["j"]]]
                    need(cls != lhe_passes.CLASSES[0], production, era, k, r["j"], "a chunk of 1,000 events classed as 500")
                e = prof.setdefault((production, era, chan, mbs, mdp, cls), [0, 0])
                e[0], e[1] = e[0] + 1, e[1] + x
            samples.append(dict(production=production, era=era, key=k, chan=chan, mbs=mbs, mdp=mdp, files=files))
    need(len(commits) == 1, "code commits", commits)
    commit = commits.pop()
    need(re.fullmatch("[0-9a-f]{7,}", commit), "code commit", commit)
    out = dict(code_commit=commit, bin=BIN, columns=COLS, parts=dict(A=U.PART_A, B=U.PART_B, dip=U.DIP), other_numbering=dict(other),
               checked=dict(checked), file_columns=["j"] + [f"{p}_{c}" for p in "AB" for c in COLS[1:]], samples=samples,
               profiles=[dict(production=k[0], era=k[1], chan=k[2], mbs=k[3], mdp=k[4], cls=k[5], chunks=n,
                              bins=[[int(v) for v in r[:4]] + [float(f"{v:.4f}") for v in r[4:]] for r in x]) for k, (n, x) in prof.items()])
    with gzip.GzipFile(PATH, "wb", mtime=0) as f:
        f.write(json.dumps(out, separators=(",", ":")).encode())
    n = collections.Counter((p["production"], p["cls"]) for p in out["profiles"] for _ in range(p["chunks"]))
    print("wrote", PATH, os.path.getsize(PATH), "bytes; files compared with an earlier scan:", dict(checked), "; other numbering:", dict(other),
          "; chunks:", {f"{k[0]} {k[1]}": v for k, v in sorted(n.items())})


def report():
    from scipy import stats
    D = json.load(gzip.open(PATH))
    need(D["bin"] == BIN and tuple(D["columns"]) == COLS and D["parts"] == dict(A=list(U.PART_A), B=list(U.PART_B), dip=list(U.DIP)),
         "the stored scan has other bins or parts")
    I, hand, grid = U.summary()
    grid1 = U.summary(U.LARGEST[0])[2]
    prof = [dict(p, bins=np.array(p["bins"], float)) for p in D["profiles"]]
    packs = sorted({(p["chan"], p["mbs"], p["mdp"]) for p in prof})
    need(packs == sorted({k for k, _ in grid}), "gridpacks")
    SMALL = lhe_passes.CLASSES[0]
    a, b = span(U.PART_A), span(U.PART_B)
    dip = np.zeros(1000 // BIN, bool); dip[span(U.DIP)] = True
    ia, ib = np.zeros(500 // BIN, bool), np.zeros(500 // BIN, bool); ia[a] = True; ib[b] = True

    def take(cls, prods=PRODS, **cut):
        return [p for p in prof if p["cls"] == cls and p["production"] in prods and all(p[k] in v for k, v in cut.items())]

    need({p["production"] for p in take(SEVERAL) + take(ONE)} == {"miniaod"}, "chunks classified by their passes outside this production")

    def diff(rows, m1, m2, col):
        """(value over the positions m1) - (over m2) and its error: a fraction in percentage points (pt, eta, kin) or the mean |y|"""
        by = collections.defaultdict(lambda: np.zeros((2, len(COLS))))
        for p in rows:
            by[p["chan"], p["mbs"], p["mdp"]] += [p["bins"][m1].sum(axis=0), p["bins"][m2].sum(axis=0)]
        v = np.array(list(by.values()))                                   # gridpack, part, column
        n1, n2 = v[:, 0, 0].sum(), v[:, 1, 0].sum()
        need(np.allclose(v[:, 0, 0] / n1, v[:, 1, 0] / n2), "the two parts hold the gridpacks in different shares")
        if col == "y":
            d = v[:, 0, 4].sum() / n1 - v[:, 1, 4].sum() / n2
            var = v[:, :, 5].sum(axis=1) / v[:, :, 0].sum(axis=1) - (v[:, :, 4].sum(axis=1) / v[:, :, 0].sum(axis=1)) ** 2
            scale = 1.0
        else:
            i = COLS.index(col)
            d = v[:, 0, i].sum() / n1 - v[:, 1, i].sum() / n2
            q = v[:, :, i].sum(axis=1) / v[:, :, 0].sum(axis=1)
            var, scale = q * (1 - q), 100.0
        return scale * d, scale * math.sqrt((var * (v[:, 0, 0] / n1 ** 2 + v[:, 1, 0] / n2 ** 2)).sum()), int(n1), int(n2)

    def cell(x, digits=3):
        return f"{x[0]:+.{digits}f} ± {x[1]:.{digits}f} ({x[0] / x[1]:+.1f})"

    def line(label, rows, m1, m2):
        d = {c: diff(rows, m1, m2, c) for c in ("kin", "pt", "eta", "y")}
        return (f"| {label} | {sum(p['chunks'] for p in rows):,} | {d['kin'][2]:,} | {d['kin'][3]:,} | {cell(d['kin'])} | {cell(d['pt'])} | {cell(d['eta'])} | "
                f"{cell(d['y'], 4)} |")

    HEAD = ("| chunks | number | events, first part | events, second part | kin [points] (n σ) | pT cut [points] (n σ) | \\|η\\| cut [points] (n σ) | "
            "mean \\|y\\| (n σ) |\n|---|---|---|---|---|---|---|---|")
    out = []
    w = out.append
    w("# Position test of the generator's unweighting\n")
    w(f"Written by `pos_scan.py report` from `pos_scan.json.gz` (code commit {D['code_commit']}), `lhe_passes.json.gz` and `unwgt_sequence.py`. The test, "
      "its two differences D and E and their readings were fixed in the README of the study on 2026-12-22, before the scan of this page was run. "
      "Every number here is from the LHE record: the events whose four leptons pass pT > 4 GeV, |η| < 2.4 and both (*kin*), and the rapidity |y| of "
      "the bound state, as `lhe_cuts.py` takes them. The position of an event is its event number, which is its place in the gridpack's LHE file "
      "(README).\n")
    files = sum(p["chunks"] for p in prof)
    oth = D["other_numbering"]
    w(f"Read: {files:,} files of the two productions in the five eras, binned by {BIN} positions. "
      + ("Every file numbers its events from 1 to its number of events, each once. " if not oth else
         "Left out, because their event numbers are not 1 to the number of events: " + ", ".join(f"{v:,} files of {NAME[k]}" for k, v in sorted(oth.items())) + ". ")
      + "The sums of a file over its positions equal the row of an earlier scan of the LHE record in all "
      + " and ".join(f"{v:,} comparisons of {NAME[k]}" for k, v in sorted(D["checked"].items()))
      + " (`lhe_passes_events.json.gz`, `lhe_passes_weights.json.gz`, `lhe_cuts.json.gz`; counts equal, sums of |y| within 0.005).\n")

    w("## What the sequence predicts\n")
    g, ln = hand["gamma"], hand["log-normal"]
    m = U.LARGEST[1]
    mean = lambda i, shape: float(np.mean([grid[k, shape][i] for k in packs]))
    cD, cE, cR = [[100 * mean(i, s) for s in ("gamma", "log-normal")] for i in range(3)]
    lo = lambda i: 100 * min(grid[k, s][i] for k in packs for s in ("gamma", "log-normal"))
    hi = lambda i: 100 * max(grid[k, s][i] for k in packs for s in ("gamma", "log-normal"))
    w(f"`unwgt_sequence.py` reproduces the values against which MadEvent accepts its points, the same in every run. Inputs, gridpack "
      f"{U.GRIDPACK[0]} MBs-{U.GRIDPACK[1]} MDp-{U.GRIDPACK[2]}: the mean of w / (10 twgt) over the non-zero points of pass 1 is {I['mean1']:.4f} "
      f"({I['sum1']:.1f} summed over the 4,000 points, from the logs of the 7 independent first passes) and {I['ratio']:.3f} times that of later passes; "
      f"the relative spread of the weights is {I['cv']:.3f} ± {I['cv_err']:.3f} (scatter of the cross sections of {I['runs']} runs of 500 events). "
      f"Check: the first passes wrote {I['r1'][0]:.4f} ± {I['r1'][1]:.4f} of that sum, the sequence gives {g['written1'] / I['sum1']:.4f} (gamma) and "
      f"{ln['written1'] / I['sum1']:.4f} (log-normal), and independent values give 1.000 ± "
      f"{math.sqrt(I['sum1'] * (1 - I['mean1'] * (1 + I['cv'] ** 2)) / 7) / I['sum1']:.3f}; the third passes wrote {I['r3'][0]:.4f} ± {I['r3'][1]:.4f} "
      f"of theirs, against {g['written3'] / (16000 * I['mean1'] / I['ratio']):.4f} and {ln['written3'] / (16000 * I['mean1'] / I['ratio']):.4f}. "
      f"Predicted variance of the number of events of pass 1: {g['var1']:.0f} and {ln['var1']:.0f}, against "
      f"{I['sum1'] * (1 - I['mean1'] * (1 + I['cv'] ** 2)):.0f} for independent values.\n")
    w("Differences in the mean weight of the events, in percent of the mean weight of an exact unweighted sample (gamma / log-normal), with the spread "
      f"of each gridpack and a largest weight of the run of {m} times the target (the target, on this page: the weight above which a pass keeps "
      "every point, 10 twgt in the code):\n")
    w("| | gridpack run by hand | mean of the 24 gridpacks | smallest and largest of the 24 |\n|---|---|---|---|")
    hd = lambda i: " / ".join(f"{100 * grid[U.GRIDPACK, s][i]:+.2f}" for s in ("gamma", "log-normal"))
    for i, lab in enumerate((f"positions {U.PART_A[0]}-{U.PART_A[1]} - positions {U.PART_B[0]}-{U.PART_B[1]}, chunk of 500 events (D)",
                             f"positions {U.DIP[0]}-{U.DIP[1]} - the other positions, chunk of three passes (E)",
                             "chunk of 500 events - chunk of three passes")):
        w(f"| {lab} | {hd(i)} | {[cD, cE, cR][i][0]:+.2f} / {[cD, cE, cR][i][1]:+.2f} | {lo(i):+.2f} and {hi(i):+.2f} |")
    w(f"\nThe spread of the weights, over the non-zero points, lies between {min(grid[k, 'gamma'][3] for k in packs):.2f} and "
      f"{max(grid[k, 'gamma'][3] for k in packs):.2f} of the mean in the 24 gridpacks. For a largest weight of 1 and of {U.LARGEST[2]} times the target "
      "the first row of the gridpack run by hand reads "
      + " and ".join(" / ".join(f"{100 * (h['parts'][x][0] - h['parts'][x][1]):+.2f}" for h in (g, ln)) for x in (U.LARGEST[0], U.LARGEST[2]))
      + ", and the third "
      + " and ".join(" / ".join(f"{100 * (h['parts'][x][2] - h['three']):+.2f}" for h in (g, ln)) for x in (U.LARGEST[0], U.LARGEST[2])) + ".\n")

    w("## D and E\n")
    w("An exact unweighting gives zero in every cell. *First part*, *second part*: positions "
      f"{U.PART_A[0]}-{U.PART_A[1]} and {U.PART_B[0]}-{U.PART_B[1]} for D, positions {U.DIP[0]}-{U.DIP[1]} and the other positions for E. "
      "Errors are binomial within the gridpacks, for |y| from its variance. The class of several passes holds an unknown share of runs of two "
      "MadEvent jobs (one of the six runs of 1,000 events made by hand, `lhe_passes.md`); their last positions, about 170 of 1,000 in that "
      "run, hold events of a first job that stopped after pass 1, and the prediction for E, made for a job of three passes, does not apply "
      "to them.\n")
    w(HEAD)
    w(line("D, v2: chunks of 500 events", take(SMALL, ("v2",)), ia, ib))
    w(line("D, this production: chunks of 500 events", take(SMALL, ("miniaod",)), ia, ib))
    w(line("**D, the two productions together**", take(SMALL), ia, ib))
    w(line("**E, this production: chunks of 1,000 events of several passes**", take(SEVERAL), dip, ~dip))
    w(line("E, v2: all chunks of 1,000 events (for description)", take(ALL1000), dip, ~dip))
    w(line("E, this production: chunks of 1,000 events of one pass (for description)", take(ONE), dip, ~dip))
    four = dict(Dk=diff(take(SMALL), ia, ib, "kin"), Dy=diff(take(SMALL), ia, ib, "y"), Ek=diff(take(SEVERAL), dip, ~dip, "kin"),
                Ey=diff(take(SEVERAL), dip, ~dip, "y"))
    z = {k: v[0] / v[1] for k, v in four.items()}
    lab = dict(Dk="D in kin", Dy="D in |y|", Ek="E in kin", Ey="E in |y|")
    beyond = [k for k in four if abs(z[k]) > CUT]
    w("\n**Reading, by the rules fixed in the README.** The four numbers: " + ", ".join(f"{lab[k]} {z[k]:+.1f}σ" for k in four) + ". "
      + (f"{', '.join(lab[k] for k in beyond)} lie{'s' if len(beyond) == 1 else ''} beyond {CUT:.0f}σ: the stretch of the sequence that accepted the "
         "events shapes them. " if beyond else
         f"None lies beyond {CUT:.0f}σ: no dependence of the delivered events on the stretch of the sequence is seen. "))
    sD = [four["Dk"][0] / c for c in cD]; eD = [four["Dk"][1] / abs(c) for c in cD]
    share = lambda sl: "{:+.0f} to {:+.0f}%".format(*sorted((100 * sl[j] * cR[j] / REF6[0] for j in range(2)), key=abs))
    got = tuple(int(np.sign(four[k][0])) for k in ("Dk", "Dy", "Ek", "Ey"))
    signs = ("All four numbers have the sign opposite to the one that the README derives for a dependence linear in the weight that made the "
             "chunk-size differences (D negative in kin and positive in |y|, E the reverse). " if got == (1, -1, -1, 1) else
             "All four numbers have the sign that the README derives for a dependence linear in the weight that made the chunk-size differences. "
             if got == (-1, 1, 1, -1) else
             "The signs of the four numbers are neither those that the README derives for a dependence linear in the weight that made the "
             "chunk-size differences (D negative in kin and positive in |y|, E the reverse) nor all opposite to them. ")
    sE = [four["Ek"][0] / c for c in cE]; eE = [four["Ek"][1] / abs(c) for c in cE]
    w(f"Change of kin per percent of mean weight (gamma / log-normal, the predicted differences of the 24 gridpacks averaged): from D "
      f"{sD[0]:+.3f} ± {eD[0]:.3f} / {sD[1]:+.3f} ± {eD[1]:.3f} points, from E {sE[0]:+.3f} ± {eE[0]:.3f} / {sE[1]:+.3f} ± {eE[1]:.3f} points. "
      f"With the {cR[0]:.2f} / {cR[1]:.2f}% between the chunk sizes, a dependence linear in the weight makes "
      f"{sD[0] * cR[0]:+.4f} ± {eD[0] * cR[0]:.4f} / {sD[1] * cR[1]:+.4f} ± {eD[1] * cR[1]:.4f} points (from D) and "
      f"{sE[0] * cR[0]:+.4f} ± {eE[0] * cR[0]:.4f} / {sE[1] * cR[1]:+.4f} ± {eE[1] * cR[1]:.4f} points (from E) of the chunk-size difference in kin, "
      f"which finding 6 of the README gives as {REF6[0]:+.3f} ± {REF6[1]:.3f} points: {share(sD)} of it from D and {share(sE)} from E. " + signs
      + ("" if beyond else f"By the fixed bound, (|D| + 2σ) / {LEVER:.0f}, a linear dependence makes at most "
         f"{(abs(four['Dk'][0]) + 2 * four['Dk'][1]) / LEVER:.3f} points of it.") + "\n")

    w("## For description\n")
    w("No reading was fixed for the tables below.\n")
    w("### D by production, channel, era and dark-photon mass\n")
    w(HEAD)
    for p in PRODS:
        for c in ("4Mu", "2Mu2E"):
            w(line(f"{NAME[p]}, {c}", take(SMALL, (p,), chan=(c,)), ia, ib))
    for e in ERAS:
        w(line(f"both, {e}", take(SMALL, era=(e,)), ia, ib))
    for d in sorted({k[2] for k in packs}):
        w(line(f"both, MDp = {d:g} GeV (predicted difference in mean weight "
               + " / ".join(f"{100 * np.mean([grid[k, s][0] for k in packs if k[2] == d]):+.2f}" for s in ("gamma", "log-normal")) + "%)",
               take(SMALL, mdp=(d,)), ia, ib))
    w("\n### E by channel and era, this production's chunks of several passes\n")
    w(HEAD)
    for c in ("4Mu", "2Mu2E"):
        w(line(c, take(SEVERAL, chan=(c,)), dip, ~dip))
    for e in ERAS:
        w(line(e, take(SEVERAL, era=(e,)), dip, ~dip))

    # scatter of D between the chunks
    w("\n### D chunk by chunk\n")
    cols = D["file_columns"]
    ka, kb = cols.index("A_kin"), cols.index("B_kin")
    n_part = U.PART_A[1] - U.PART_A[0] + 1
    w("Per chunk of 500 events, (events passing both cuts in the first part) - (in the second part), against the binomial scatter of its sample "
      "(the fraction of the sample's chunks of 500 events in the two parts together):\n")
    w("| production | chunks | χ² / chunks | p | mean difference [events of 200] |\n|---|---|---|---|---|")
    for p in PRODS:
        x2 = n = tot = 0
        for s in D["samples"]:
            if s["production"] != p or not s["files"]:
                continue
            f = np.array(s["files"], float)
            q = (f[:, ka].sum() + f[:, kb].sum()) / (2 * n_part * len(f))
            x2 += (((f[:, ka] - f[:, kb]) ** 2) / (2 * n_part * q * (1 - q))).sum(); n += len(f); tot += (f[:, ka] - f[:, kb]).sum()
        w(f"| {NAME[p]} | {n:,} | {x2:.1f} / {n:,} | {stats.chi2.sf(x2, n):.2f} | {tot / n:+.3f} |")
    w("\nThe χ² is taken around zero, so a common shift adds to it; a value near the number of chunks says that the chunks scatter as "
      "independent events do.\n")

    def profile(rows, step, col):
        """per `step` positions: value minus that of all positions, and its error (fraction in points, or mean |y|)"""
        x = sum(p["bins"] for p in rows)
        k = step // BIN
        x = x.reshape(-1, k, len(COLS)).sum(axis=1)
        need(len({v for v in x[:, 0]}) == 1, "bins of unequal size")
        res = []
        for i in range(len(x)):
            sel = np.zeros(len(x) * k, bool); sel[i * k:(i + 1) * k] = True
            res.append(diff(rows, sel, ~sel, col))
        # difference to all positions and its error, from the difference to the other positions
        f = 1 - 1 / len(x)
        return [(f * r[0], f * r[1]) for r in res]

    def fit(vals, tmpl):
        """slope of the values against the template (both minus their means) with its error, and the chi-squares without and with it"""
        v, t = np.array([x[0] for x in vals]), np.array(tmpl) - np.mean(tmpl)
        e = np.array([x[1] for x in vals]) * math.sqrt(len(vals) / (len(vals) - 1))        # error of the value of the positions themselves
        s = (v * t / e ** 2).sum() / (t * t / e ** 2).sum()
        return s, 1 / math.sqrt((t * t / e ** 2).sum()), ((v / e) ** 2).sum(), (((v - s * t) / e) ** 2).sum()

    w("### By 20 positions, chunks of 500 events\n")
    t1 = [100 * np.mean([h["bins500"][U.LARGEST[0]][i] for h in (g, ln)]) for i in range(25)]
    t2 = [100 * np.mean([h["bins500"][m][i] for h in (g, ln)]) for i in range(25)]
    pr = {k: (profile(take(SMALL, v), BIN, "kin"), profile(take(SMALL, v), BIN, "y")) for k, v in (("both", PRODS), ("v2", ("v2",)), ("miniaod", ("miniaod",)))}
    w("kin and mean |y| of the events at the positions, minus those of all positions of the chunks. *Predicted*: the mean weight of the events at the "
      "positions, minus that of an exact sample, in percent, for the gridpack run by hand (mean of the two shapes) and a largest weight of the run of "
      f"1 and of {m} times the target; the positions shift with the largest weight, which differs from run to run and is not known for a chunk.\n")
    w(f"| positions | predicted, largest weight 1 [%] | predicted, largest weight {m} [%] | kin, both productions [points] | kin, v2 | kin, this production | "
      "\\|y\\|, both productions |\n|---|---|---|---|---|---|---|")
    for i in range(25):
        w(f"| {i * BIN + 1}-{(i + 1) * BIN} | {t1[i]:+.2f} | {t2[i]:+.2f} | " + " | ".join(f"{pr[k][0][i][0]:+.3f} ± {pr[k][0][i][1]:.3f}" for k in ("both", "v2", "miniaod"))
          + f" | {pr['both'][1][i][0]:+.4f} ± {pr['both'][1][i][1]:.4f} |")
    w("\nAgainst no dependence on the position, and with a slope against the predicted mean weight:\n")
    w("| quantity | χ² / 24, no dependence | p | slope against the prediction for largest weight 1 [per percent] | χ² / 23 with it | "
      f"slope against the prediction for largest weight {m} | χ² / 23 with it |\n|---|---|---|---|---|---|---|")
    for k, lab2 in (("both", "both productions"), ("v2", "v2"), ("miniaod", "this production")):
        for j, q in enumerate(("kin [points]", "\\|y\\|")):
            f1, f2 = fit(pr[k][j], t1), fit(pr[k][j], t2)
            dg = 4 if j else 3
            w(f"| {q}, {lab2} | {f1[2]:.1f} | {stats.chi2.sf(f1[2], 24):.3f} | {f1[0]:+.{dg}f} ± {f1[1]:.{dg}f} ({f1[0] / f1[1]:+.1f}) | {f1[3]:.1f} | "
              f"{f2[0]:+.{dg}f} ± {f2[1]:.{dg}f} ({f2[0] / f2[1]:+.1f}) | {f2[3]:.1f} |")

    w("\n### By 100 positions, chunks of 1,000 events\n")
    t3 = [100 * np.mean([h["bins1000"][i] for h in (g, ln)]) for i in range(10)]
    t4 = [100 * np.mean([h["one"][i] for h in (g, ln)]) for i in range(10)]
    pq = {k: (profile(rows, 100, "kin"), profile(rows, 100, "y")) for k, rows in (("several", take(SEVERAL)), ("v2", take(ALL1000)), ("one", take(ONE)))}
    w("As above. *Predicted, three passes*: for a chunk whose events come from the third pass of one MadEvent job; *predicted, one pass*: for a chunk "
      "that holds all events of a first pass. The scan bins by 20 positions, so these profiles are by 100 positions and not by 50 as the README announced.\n")
    w("| positions | predicted, three passes [%] | kin, this production, several passes [points] | kin, v2, all chunks of 1,000 events | "
      "\\|y\\|, this production, several passes | predicted, one pass [%] | kin, this production, one pass |\n|---|---|---|---|---|---|---|")
    for i in range(10):
        w(f"| {i * 100 + 1}-{(i + 1) * 100} | {t3[i]:+.2f} | {pq['several'][0][i][0]:+.3f} ± {pq['several'][0][i][1]:.3f} | "
          f"{pq['v2'][0][i][0]:+.3f} ± {pq['v2'][0][i][1]:.3f} | {pq['several'][1][i][0]:+.4f} ± {pq['several'][1][i][1]:.4f} | {t4[i]:+.2f} | "
          f"{pq['one'][0][i][0]:+.3f} ± {pq['one'][0][i][1]:.3f} |")
    w("\n| quantity | χ² / 9, no dependence | p | slope against the prediction [per percent] | χ² / 8 with it |\n|---|---|---|---|---|")
    for k, lab2, t in (("several", "this production, several passes", t3), ("v2", "v2, all chunks of 1,000 events", t3), ("one", "this production, one pass", t4)):
        for j, q in enumerate(("kin [points]", "\\|y\\|")):
            f1 = fit(pq[k][j], t)
            dg = 4 if j else 3
            w(f"| {q}, {lab2} | {f1[2]:.1f} | {stats.chi2.sf(f1[2], 9):.3f} | {f1[0]:+.{dg}f} ± {f1[1]:.{dg}f} ({f1[0] / f1[1]:+.1f}) | {f1[3]:.1f} |")
    # ------------------------------------------------------------------ not planned when the test was fixed
    w("\n## Added after the result was read\n")
    w("The tables of this section were not planned when the test was fixed, and no reading was fixed for them. They describe the dependence on "
      "the position that D and E show: the linear reading with another largest weight and for |y|, whether the two productions have the same "
      "profile, whether a stretch of the sequence gives the same profile in another request size, how much the profile scatters between "
      "stretches, how much the two halves of a chunk of 1,000 events differ, and what is left between the classes of passes on the same "
      "stretch.\n")
    quantities = (("kin", "kin [points]", 3), ("pt", "pT cut [points]", 3), ("eta", "\\|η\\| cut [points]", 3), ("y", "mean \\|y\\|", 4))

    def own(vals):
        """the values of a profile and the errors of the positions themselves (a profile carries those of value - mean of all positions)"""
        v, e = np.array([x[0] for x in vals]), np.array([x[1] for x in vals])
        return v, e * math.sqrt(len(v) / (len(v) - 1))

    def start(rows, n):
        """the rows cut to their first n positions"""
        return [dict(p, bins=p["bins"][:n // BIN]) for p in rows]

    def excess(vals):
        """standard deviation of a profile around its mean beyond that of its errors"""
        v, e = own(vals)
        return math.sqrt(max(0.0, (v ** 2).sum() / (len(v) - 1) - (e ** 2).mean()))

    def slope(v1, e1, v0, e0):
        """slope of the profile v1 on the profile v0, weighted with the errors of v1, and its error from the errors of both"""
        wgt = 1 / e1 ** 2
        s0 = (wgt * v0 * v0).sum()
        b = (wgt * v1 * v0).sum() / s0
        return b, math.sqrt(1 / s0 + (wgt ** 2 * (v1 - 2 * b * v0) ** 2 * e0 ** 2).sum() / s0 ** 2)

    w("### The linear reading with a largest weight of 1, and for |y|\n")
    w(f"The fixed reading took the largest weight of a run as {m} times the target. The profiles by 20 positions are closer to the prediction "
      "for a largest weight of 1 (table of slopes above), although neither prediction describes them, so the reading is repeated with it, and "
      "for the mean |y|. Per percent of mean weight: D and E over their predicted differences in mean weight. Between the chunk sizes: that "
      "slope times the predicted difference between a chunk of 500 events and a chunk of three passes. Gamma / log-normal, the 24 gridpacks "
      "averaged; the errors are statistical.\n")
    w("| quantity | largest weight | predicted, D [%] | predicted, chunk sizes [%] | per percent, from D | per percent, from E | "
      "between the chunk sizes, from D | from E |\n|---|---|---|---|---|---|---|---|")
    gap = {}
    for key, name, dg in (("k", "kin [points]", 3), ("y", "mean \\|y\\|", 4)):
        for mm, g_ in ((m, grid), (U.LARGEST[0], grid1)):
            pD, pE, pR = ([100 * float(np.mean([g_[k, sh][i] for k in packs])) for sh in ("gamma", "log-normal")] for i in range(3))
            d, e = four["D" + key], four["E" + key]
            gap[key, mm] = [abs(d[0] / pD[j] - e[0] / pE[j]) / math.hypot(d[1] / pD[j], e[1] / pE[j]) for j in range(2)]
            two = lambda f: " / ".join(f(j) for j in range(2))
            w(f"| {name} | {mm:g} | {two(lambda j: f'{pD[j]:+.2f}')} | {two(lambda j: f'{pR[j]:+.2f}')} | "
              f"{two(lambda j: f'{d[0] / pD[j]:+.{dg}f} ± {d[1] / abs(pD[j]):.{dg}f}')} | {two(lambda j: f'{e[0] / pE[j]:+.{dg}f} ± {e[1] / abs(pE[j]):.{dg}f}')} | "
              f"{two(lambda j: f'{d[0] / pD[j] * pR[j]:+.{dg + 1}f} ± {d[1] / abs(pD[j]) * abs(pR[j]):.{dg + 1}f}')} | "
              f"{two(lambda j: f'{e[0] / pE[j] * pR[j]:+.{dg + 1}f} ± {e[1] / abs(pE[j]) * abs(pR[j]):.{dg + 1}f}')} |")
    rD, rE = four["Dk"][0] / four["Dy"][0], four["Ek"][0] / four["Ey"][0]
    uD, uE = (abs(r) * math.hypot(four[a][1] / four[a][0], four[b][1] / four[b][0]) for r, a, b in ((rD, "Dk", "Dy"), (rE, "Ek", "Ey")))
    both = lambda key, mm: " / ".join(f"{x:.1f}" for x in gap[key, mm])

    def per_unit(chan):
        """kin per unit of |y| in D and in E for one channel, with their errors and their distance"""
        dk, dy = (diff(take(SMALL, chan=(chan,)), ia, ib, c) for c in ("kin", "y"))
        ek, ey = (diff(take(SEVERAL, chan=(chan,)), dip, ~dip, c) for c in ("kin", "y"))
        r = dk[0] / dy[0], ek[0] / ey[0]
        u = abs(r[0]) * math.hypot(dk[1] / dk[0], dy[1] / dy[0]), abs(r[1]) * math.hypot(ek[1] / ek[0], ey[1] / ey[0])
        return f"{chan} {r[0]:+.1f} ± {u[0]:.1f} and {r[1]:+.1f} ± {u[1]:.1f}, {abs(r[0] - r[1]) / math.hypot(*u):.1f}σ"

    share = collections.Counter()
    for q in take(SEVERAL):
        share[q["chan"], q["mbs"], q["mdp"]] += q["chunks"]
    shares = [100 * v / sum(share.values()) for v in share.values()]
    w(f"\nThe prediction for E does not depend on the largest weight of a first pass. The chunk-size difference in |y| is "
      f"{REF6Y[0]:+.4f} ± {REF6Y[1]:.4f} in the two channels together (`lhe_passes.md`), so in |y| as in kin the linear part has the sign opposite to the "
      f"difference seen. The slopes from D and from E differ by {both('k', m)}σ in kin and {both('y', m)}σ in |y| for a largest weight of {m:g}, and by "
      f"{both('k', U.LARGEST[0])}σ and {both('y', U.LARGEST[0])}σ for 1 (gamma / log-normal), so in kin the errors of the table do not cover "
      f"the choice between D and E. Without the predicted weights: kin changes by {rD:+.1f} ± {uD:.1f} points per unit of |y| in D and by "
      f"{rE:+.1f} ± {uE:.1f} in E ({abs(rD - rE) / math.hypot(uD, uE):.1f}σ apart, with the errors of kin and |y| taken as independent; by "
      f"channel: {'; '.join(per_unit(c) for c in sorted({q['chan'] for q in prof}))}). If kin and |y| were both linear in the weight, the two "
      "numbers would agree in a gridpack whatever the weights of its stretches are. Here the 24 gridpacks are averaged, with equal shares in D "
      f"and with shares of {min(shares):.1f} to {max(shares):.1f}% in E, so the comparison is a tension with such a dependence and not a test "
      "of it.\n")

    w("### The two productions, position by position\n")
    thousand = [p for p in prof if p["cls"] != SMALL]
    here = [p for p in thousand if p["production"] == "miniaod"]
    w("The profile of v2 minus that of this production, by 20 positions, each taken around its own mean. The two productions are separate "
      "runs of the same gridpacks, so a profile that the position makes is common to them. The rows of the chunks of 1,000 events take all "
      "classes of passes together, which compares like with like only if the two productions hold the same share of one-pass chunks (this "
      f"production: {100 * sum(p['chunks'] for p in take(ONE)) / sum(p['chunks'] for p in here):.1f}%; v2's chunks cannot be classified).\n")
    w("| chunks | quantity | χ² / (bins - 1) | p | largest difference [n σ] |\n|---|---|---|---|---|")
    for label, r1, r2 in (("500 events", take(SMALL, ("v2",)), take(SMALL, ("miniaod",))),
                          ("1,000 events, all classes", [p for p in thousand if p["production"] == "v2"], here)):
        for col, name, _ in quantities:
            (v1, e1), (v2, e2) = own(profile(r1, BIN, col)), own(profile(r2, BIN, col))
            z = (v1 - v2) / np.hypot(e1, e2)
            w(f"| {label} | {name} | {(z ** 2).sum():.1f} / {len(z) - 1} | {stats.chi2.sf((z ** 2).sum(), len(z) - 1):.2f} | {z[np.argmax(abs(z))]:+.1f} |")

    w("\n### The same stretch in another request size\n")
    w(f"A chunk of 1,000 events of one pass holds the events of a first pass in their order, so its first 500 positions were accepted against "
      f"about the stretch that serves a chunk of 500 events; the first 500 positions of a chunk of several passes come from a later pass and "
      f"another stretch. Their profiles by 20 positions (this production, {sum(p['chunks'] for p in take(ONE)):,} and "
      f"{sum(p['chunks'] for p in take(SEVERAL)):,} chunks) against that of the chunks of 500 events of the two productions, each around its "
      "mean over the 500 positions. *Slope*: of the first profile on the second, with its statistical error from both. *Shifted profiles*: "
      "the standard deviation of that slope when the second profile is shifted cyclically by 3 to 22 bins, about what profiles without a "
      "common dependence on the position give (shifts of one and two bins are left out: neighbouring bins are related, next table). The χ² "
      "are of the first profile against no profile and against the second.\n")
    w("| first 500 positions of | quantity | slope | shifted profiles | χ² / 24, no profile | "
      "χ² / 24, the profile of the chunks of 500 events | p of the latter |\n|---|---|---|---|---|---|---|")
    for label, rows in (("chunks of one pass", take(ONE)), ("chunks of several passes", take(SEVERAL))):
        for col, name, _ in quantities:
            (v1, e1), (v0, e0) = own(profile(start(rows, 500), BIN, col)), own(profile(take(SMALL), BIN, col))
            b, err = slope(v1, e1, v0, e0)
            chance = np.std([slope(v1, e1, np.roll(v0, k), np.roll(e0, k))[0] for k in range(3, len(v0) - 2)])
            x0, x1 = ((v1 / e1) ** 2).sum(), ((v1 - v0) ** 2 / (e1 ** 2 + e0 ** 2)).sum()
            w(f"| {label} | {name} | {b:+.2f} ± {err:.2f} | {chance:.2f} | {x0:.1f} | {x1:.1f} | {stats.chi2.sf(x1, 24):.3f} |")

    w("\n### Scatter between stretches\n")
    w("The standard deviation of a profile around its mean, beyond what its statistical errors give, by 20 and by 100 positions. If stretches "
      "that do not overlap shifted a quantity independently, the value for 100 positions would be that for 20 positions over √5 = 2.24, and "
      "the mean over the n positions of a chunk would lie about (the value for 100 positions) / √(n / 100) from that of an exact sample: the "
      "last column, an extrapolation.\n")
    w("| chunks | quantity | by 20 positions | by 100 positions | ratio | extrapolated to the mean of a chunk |\n|---|---|---|---|---|---|")
    ratios = []
    for label, rows, n in (("500 events, the two productions", take(SMALL), 500), ("1,000 events of several passes, this production", take(SEVERAL), 1000),
                           ("1,000 events of one pass, this production", take(ONE), 1000), ("1,000 events, v2", take(ALL1000), 1000)):
        for col, name, dg in quantities:
            s20, s100 = excess(profile(rows, BIN, col)), excess(profile(rows, 100, col))
            ratios.append(s20 / s100 if s100 else float("nan"))
            w(f"| {label} | {name} | {s20:.{dg}f} | {s100:.{dg}f} | {ratios[-1]:.2f} | {s100 / math.sqrt(n / 100):.{dg}f} |")
    w(f"\nThe ratios are {min(ratios[:4]):.2f} to {max(ratios[:4]):.2f} in the chunks of 500 events, {min(ratios[4:12]):.2f} to "
      f"{max(ratios[4:12]):.2f} in this production's chunks of 1,000 events and {min(ratios[12:]):.2f} to {max(ratios[12:]):.2f} in v2's, "
      "where the classes of passes are mixed. Where the ratio is below 2.24, stretches of 20 positions next to each other do not shift "
      "independently. One reason is known: a position is not a fixed place in the sequence, because the number of values that a run uses up "
      "to a given event differs from run to run, which smooths a profile by 20 positions. Whether that accounts for the ratios was not "
      "checked. The extrapolation starts from 100 positions for this reason. The values by 100 positions are standard deviations of 5 values "
      "in the chunks of 500 events and of 10 in the chunks of 1,000, uncertain by about a third and a quarter. The profiles are taken around "
      "their means, so this table does not measure how far the mean of a chunk lies from that of an exact sample.\n")

    w("### The two halves of a chunk of 1,000 events\n")
    w("Positions 1 to 500 minus positions 501 to 1,000: the two halves of a chunk, compared directly. In a chunk of one pass they are "
      "adjacent stretches of the length that serves a chunk of 500 events. In a chunk of several passes the events come from a later pass "
      "with a higher target, where 500 positions span more than twice as many values of the sequence, and an unknown share of these chunks "
      "also holds events of a first job (`lhe_passes.md`). *If independent*: the standard deviation of this difference if stretches of 100 "
      "positions shifted independently, √(2/5) of the scatter by 100 positions of the table above. v2's chunks hold both classes of passes.\n")
    w("| chunks of 1,000 events | quantity | first half - second half | n σ | if independent |\n|---|---|---|---|---|")
    first = np.arange(1000 // BIN) < 500 // BIN
    below = []
    for label, rows in (("this production, one pass", take(ONE)), ("this production, several passes", take(SEVERAL)), ("v2", take(ALL1000))):
        for col, name, dg in quantities:
            v, e = diff(rows, first, ~first, col)[:2]
            free = excess(profile(rows, 100, col)) * math.sqrt(2 / 5)
            below.append(abs(v) < free)
            w(f"| {label} | {name} | {v:+.{dg}f} ± {e:.{dg}f} | {v / e:+.1f} | {free:.{dg}f} |")
    w(f"\nThe difference is smaller than the value for independent stretches in {sum(below)} of the {len(below)} rows (the rows are not "
      "independent of each other): halves of 500 positions differ by less than the extrapolation of the table above assumes.")
    w("\n### The classes of passes on the same stretch\n")
    w("`lhe_passes.md` compares the classes over all their positions, where the chunks of one pass and of 500 events hold events of a first "
      "pass and the chunks of several passes those of a later pass, accepted against another stretch. Here the first 500 positions of the "
      "one-pass chunks are set against the chunks of 500 events, which were accepted against about the same stretch, so that what is left "
      "includes what the rule that stops a run after its first pass selects. The comparison depends on how the positions of the two classes "
      "line up, which the last table of this section takes up. Differences within each sample of this production (era and mass point), "
      "averaged with the weights n1 n0 / (n1 + n0); the chunks of 500 events of a mass point include those of its other decay lengths, which "
      "come from the same gridpack. Fractions in percentage points, in brackets n σ.\n")

    def between(rows1, sel1, rows0, sel0, col, chans=None, skip=None):
        """(rows1 over the positions sel1) - (rows0 over sel0) within the samples, weighted with n1 n0 / (n1 + n0), and its error"""
        key = lambda q: (q["era"], q["chan"], q["mbs"], q["mdp"])
        a, b = ({key(q): q["bins"][sel].sum(axis=0) for q in rows} for rows, sel in ((rows1, sel1), (rows0, sel0)))
        need(len(a) == len(rows1) and len(b) == len(rows0), "two profiles of one class in a sample")
        num = den = var = 0.0
        for k in sorted(a.keys() & b.keys()):
            if (chans and k[1] not in chans) or (skip and skip(k)):
                continue
            x1, x0 = a[k], b[k]
            n1, n0 = x1[0], x0[0]
            wt = n1 * n0 / (n1 + n0)
            if col == "y":
                d = x1[4] / n1 - x0[4] / n0
                v = (x1[5] / n1 - (x1[4] / n1) ** 2) / n1 + (x0[5] / n0 - (x0[4] / n0) ** 2) / n0
            else:
                i = COLS.index(col)
                q = (x1[i] + x0[i]) / (n1 + n0)
                d, v = 100 * (x1[i] / n1 - x0[i] / n0), 100 ** 2 * q * (1 - q) * (1 / n1 + 1 / n0)
            num += wt * d; den += wt; var += wt ** 2 * v
        return num / den, math.sqrt(var) / den

    half = np.arange(1000 // BIN) < 500 // BIN
    every, small = np.ones(1000 // BIN, bool), np.ones(500 // BIN, bool)
    mine = take(SMALL, ("miniaod",))
    chan2 = sorted({q["chan"] for q in mine if "2Mu2E" in q["chan"]})
    need(len(chan2) == 1, "the 2Mu2E channel is not named as expected")
    w("| quantity | one pass, positions 1-500 - chunks of 500 events | one pass, positions 501-1,000 - chunks of 500 events | "
      "several passes - chunks of 500 events | one pass - several passes |\n|---|---|---|---|---|")
    for col, name, dg, chans in [q + (None,) for q in quantities] + [("y", "mean \\|y\\|, 2Mu2E", 4, chan2), ("kin", "kin, 2Mu2E [points]", 3, chan2)]:
        cells = (between(take(ONE), half, mine, small, col, chans), between(take(ONE), ~half, mine, small, col, chans),
                 between(take(SEVERAL), every, mine, small, col, chans), between(take(ONE), every, take(SEVERAL), every, col, chans))
        w(f"| {name} | " + " | ".join(cell(c, dg) for c in cells) + " |")
    w("\nThe second column sets the second half of the one-pass chunks, another stretch, against the same chunks of 500 events. It agrees "
      "with the first, as the two halves of the one-pass chunks agree with each other (table above). The last column repeats the comparison "
      "of `lhe_passes.md`, one pass against several passes over all positions, and reproduces its numbers.\n")
    set2024 = lambda k: k[0] == "2024" and k[1] in chan2
    left = sum(1 for q in mine if set2024((q["era"], q["chan"])))
    w(f"The chunks of 500 events of the 2Mu2E samples of 2024 include the set at 200 cm whose kin is low (README, finding 6), 4 of the 56 "
      f"chunks of each sample. Without those {left} samples the three columns that use the chunks of 500 events read:\n")
    w("| quantity | one pass, positions 1-500 - chunks of 500 events | one pass, positions 501-1,000 - chunks of 500 events | "
      "several passes - chunks of 500 events |\n|---|---|---|---|")
    for col, name, dg, chans in (("kin", "kin [points]", 3, None), ("kin", "kin, 2Mu2E [points]", 3, chan2), ("y", "mean \\|y\\|", 4, None),
                                 ("y", "mean \\|y\\|, 2Mu2E", 4, chan2)):
        cells = (between(take(ONE), half, mine, small, col, chans, set2024), between(take(ONE), ~half, mine, small, col, chans, set2024),
                 between(take(SEVERAL), every, mine, small, col, chans, set2024))
        w(f"| {name} | " + " | ".join(cell(c, dg) for c in cells) + " |")

    def moved(rows, s):
        """chunks of 500 events with the content of position s k put at position k; the content of a bin of positions is taken as flat"""
        n = 500 // BIN
        i, j = np.arange(n)[:, None], np.arange(n)[None, :]
        return [dict(q, bins=np.clip(np.minimum(s * (i + 1), j + 1) - np.maximum(s * i, j), 0, None) @ q["bins"]) for q in rows]

    def flat(s):
        """chi-square of (one pass - chunks of 500 events moved by s) in |y|, by bin of positions, around its mean over the 500 positions"""
        ref = moved(mine, s)
        d = np.array([between(take(ONE), np.arange(1000 // BIN) == i, ref, np.arange(500 // BIN) == i, "y") for i in range(500 // BIN)])
        mean = (d[:, 0] / d[:, 1] ** 2).sum() / (1 / d[:, 1] ** 2).sum()
        return (((d[:, 0] - mean) / d[:, 1]) ** 2).sum()

    scan = np.round(np.arange(0.86, 1.0001, 0.005), 3)
    chi = np.array([flat(x) for x in scan])
    at = int(chi.argmin())
    need(0 < at < len(scan) - 1, "the alignment scan has its minimum at an end")
    par = np.polyfit(scan[at - 1:at + 2], chi[at - 1:at + 2], 2)
    best = -par[1] / (2 * par[0])
    wide = math.sqrt(np.polyval(par, best) / (500 // BIN - 1) / par[0])
    emu = {mm: float(np.mean([hand[sh]["written1"] for sh in hand])) / 1000 / (U.SHARE * mm) for mm in (U.LARGEST[0], m)}
    w("\n**How the positions line up.** A one-pass run wrote more events in its first pass than an average run, so it used fewer values of "
      "the sequence up to a given event, and a chunk of 500 events takes more written events per position if its file holds an event above "
      "the target. Position k of a one-pass chunk therefore need not lie at position k of a chunk of 500 events. In this table the content "
      "of position s k of the chunks of 500 events is set against position k of the one-pass chunks, the content of 20 positions taken as "
      "flat. *χ²*: of the difference in |y| by 20 positions around its mean, 24 degrees of freedom (the bins of a moved profile share "
      f"events, which it ignores). The emulation gives s = {emu[U.LARGEST[0]]:.3f} for a largest weight of 1 and {emu[m]:.3f} for {m:g}: the "
      f"events that pass 1 writes, spread over 1,000 positions, against {U.SHARE} written events per position times the largest weight.\n")
    w("| s | χ² / 24, \\|y\\| | mean \\|y\\| | mean \\|y\\|, 2Mu2E | pT cut [points] | \\|η\\| cut [points] | kin [points] |\n|---|---|---|---|---|---|---|")
    rows_s = sorted([(emu[m], f"emulation, largest weight {m:g}"), (0.96, ""), (best, "smallest χ²"),
                     (emu[U.LARGEST[0]], "emulation, largest weight 1"), (1.0, "the first column of the table above")])
    for x, note in rows_s:
        ref = moved(mine, x)
        cells = [cell(between(take(ONE), half, ref, small, col, chans), dg)
                 for col, dg, chans in (("y", 4, None), ("y", 4, chan2), ("pt", 3, None), ("eta", 3, None), ("kin", 3, None))]
        w(f"| {x:.3f}{' (' + note + ')' if note else ''} | {flat(x):.1f} | " + " | ".join(cells) + " |")
    clean = [cell(between(take(ONE), half, moved(mine, best), small, col, chans, set2024), dg)
             for col, dg, chans in (("y", 4, None), ("y", 4, chan2), ("pt", 3, None), ("kin", 3, None))]
    w(f"\nThe χ² is smallest at s = {best:.3f} ± {wide:.3f} (scan from {scan[0]:g} to 1 in steps of 0.005; the error is that of a change of "
      "χ² by 1 times √(χ² / 24), because no s makes the difference flat). The positions line up as the emulation gives for a largest weight "
      f"of 1, and not as for the {m:g} of the fixed reading. At the best alignment and without the {left} samples of 2Mu2E in 2024, the "
      f"first 500 positions of the one-pass chunks minus the chunks of 500 events: mean |y| {clean[0]}, in 2Mu2E {clean[1]}, pT cut "
      f"{clean[2]} points, kin {clean[3]} points. With the alignment for {m:g} the difference in |y| is absent (first row). The difference "
      "varies along the chunk at every s, so the two classes differ by more than one shift common to all positions: what is left at the best "
      "alignment includes what the stopping rule selects and is not shown to be only that.\n")
    open(PAGE, "w").write("\n".join(out))
    print("wrote", os.path.relpath(PAGE, S) + ";", ", ".join(f"{lab[k]} {cell(four[k], 4 if k[1] == 'y' else 3)}" for k in four))


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "merge":
        merge(sys.argv[2])
    elif sys.argv[1:] == ["report"]:
        report()
    else:
        raise SystemExit(__doc__)
