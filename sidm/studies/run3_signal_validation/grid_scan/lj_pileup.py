#!/usr/bin/env python3
"""Real-selection lepton-jet efficiency against pileup at the points with 200 and 400 cm nominal decay length.
usage: lj_pileup.py scan OUT.json.gz COMMIT [WORKERS]   the events of B9 at these points: the first four files of each of
                                                        the 48 points per era in both productions, read over xrootd with
                                                        WORKERS processes (default 6); COMMIT names the code in the output
       lj_pileup.py report [IN.json.gz]                 results/lj_pileup.md from results/lj_pileup.json.gz (no EOS access)
Per event in the acceptance of the 2018 generator filter: the number of true interactions, the inclusive decision of the
real selection with v2's segment count in both productions (as in B9), and the same decision when only the muon lepton
jets within ΔR < 0.4 of a generated muon from a dark photon are counted (run3_lj_eff.lj_counts, masks). One record per
sample: events, passes of both decisions and the sum of true interactions in the bins EDGES.
No criterion: the scan was added after B9 was read (README of the study)."""
import collections, gzip, json, os, re, sys, time
import numpy as np

S = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(S, "results", "lj_pileup.json.gz")
PRODS, ERAS = ("v2", "miniaod"), ("2022", "2022EE", "2023", "2023BPix", "2024")
CHANS, LENGTHS, EDGES = ("4Mu", "2Mu2E"), (200.0, 400.0), (0, 30, 40, 50, 60, 1000)
NAME = {"v2": "v2", "miniaod": "this production"}
BINS = ["< 30", "30-40", "40-50", "50-60", "> 60"]


def need(ok, *what):
    if not ok:
        raise SystemExit("lj_pileup: " + " ".join(map(str, what)))


def one(job):
    import uproot
    production, era, name, chan, mbs, mdp, x, urls = job
    for attempt in range(3):
        try:
            m = {}
            d = L.lj_counts(urls, chan == "2Mu2E", nseg="v2", masks=m)
            pu = np.concatenate([uproot.open(u)["Events"]["Pileup_nTrueInt"].array(library="np") for u in urls])
            break
        except Exception as e:  # pylint: disable=broad-except
            err = e
            time.sleep(20 * (attempt + 1))
    else:
        raise RuntimeError(f"{production} {era} {name}: {err}")
    if d is None or d["n_files_read"] != len(urls) or len(pu) != len(m["acc"]):
        raise RuntimeError(f"{production} {era} {name}: files skipped")
    a = m["acc"]
    h = lambda sel, w=None: np.histogram(pu[sel], EDGES, weights=None if w is None else w[sel])[0].tolist()
    return dict(production=production, era=era, name=name, chan=chan, mbs=mbs, mdp=mdp, length=x, events=int(len(a)),
                n=h(a), incl=h(a & m["incl"]), incl_gen=h(a & m["incl_gen"]), pu=h(a, pu.astype(float)))


def scan(out, commit, workers):
    from concurrent.futures import ProcessPoolExecutor
    names = sorted({line.split()[6] for line in open(os.path.join(S, "..", "miniaod_census", "production", "rows.txt"))
                    if line.strip() and not line.startswith("#")})
    jobs = []
    for production in PRODS:
        for era in ERAS:
            L.PRODUCTION, L.ERA = production, era
            for name in names:
                m = re.match(r"SIDM_BsTo2DpTo(\w+?)_MBs-(\d+)_MDp-([\dp]+)_ctau-([\dp]+)$", name)
                mbs, mdp, ctau = int(m[2]), float(m[3].replace("p", ".")), float(m[4].replace("p", "."))
                near = [v for v in LENGTHS if abs(mbs / (2 * mdp) * ctau / 10 / v - 1) < 0.05]
                if near:
                    urls = L.run3_files(name, 4)
                    need(len(urls) == 4, production, era, name, len(urls), "files")
                    jobs.append((production, era, name, m[1], mbs, mdp, near[0], urls))
    need(len(jobs) == len(PRODS) * len(ERAS) * 48, len(jobs), "samples")
    rows, t0 = [], time.time()
    with ProcessPoolExecutor(workers) as pool:
        for r in pool.map(one, jobs):
            rows.append(r)
            if len(rows) % 48 == 0:
                print(f"{len(rows)} of {len(jobs)} samples, {time.time() - t0:.0f} s", flush=True)
    need(all(r["events"] == 2000 for r in rows), "events of a sample")
    with gzip.GzipFile(out, "wb", mtime=0) as f:
        f.write(json.dumps(dict(code_commit=commit, edges=EDGES, samples=rows), separators=(",", ":")).encode())
    print("wrote", out)


def report(path):
    from scipy import stats
    D = json.load(gzip.open(path, "rt"))
    need(tuple(D["edges"]) == EDGES and len(D["samples"]) == len(PRODS) * len(ERAS) * 48, "content of", path)
    rows = D["samples"]

    def tot(what, **sel):
        """sum over the samples with these values (a tuple: any of them) -> array over the pileup bins"""
        t = np.zeros(len(BINS))
        for r in rows:
            if all(r[k] in v if isinstance(v, tuple) else r[k] == v for k, v in sel.items()):
                t += r[what]
        return t

    def slope(what, within=False, **sel):
        """weighted least-squares slope of the efficiency against the mean pileup of the bins [points per 10 interactions];
        within: one slope with an offset of its own for each era, from the bins of each era around that era's mean"""
        sxy = sxx = 0.0
        for eras in ([(e,) for e in ERAS] if within else [ERAS]):
            n, k, s = (tot(q, era=eras, **sel) for q in ("n", what, "pu"))
            ok = (k >= 10) & (n - k >= 10)
            x, p = s[ok] / n[ok], k[ok] / n[ok]
            w = n[ok] / (p * (1 - p))
            xm = (w * x).sum() / w.sum()
            sxy += (w * (x - xm) * p).sum(); sxx += (w * (x - xm) ** 2).sum()
        return 1000 * sxy / sxx, 1000 / np.sqrt(sxx)

    def eras_agree(what, c, x, binned):
        """chi2 of one efficiency for the five eras: in each pileup bin (binned) or over all events"""
        x2, dof = 0.0, 0
        n, k = (np.array([tot(q, chan=c, length=x, era=e) for e in ERAS]) for q in ("n", what))     # era x bin
        if not binned:
            n, k = n.sum(1, keepdims=True), k.sum(1, keepdims=True)
        for b in range(n.shape[1]):
            use = n[:, b] >= 100
            p = k[use, b].sum() / n[use, b].sum()
            x2 += ((k[use, b] - n[use, b] * p) ** 2 / (n[use, b] * p * (1 - p))).sum(); dof += use.sum() - 1
        return x2, dof, stats.chi2.sf(x2, dof)

    def eras_line(what, c, x):
        """weighted least-squares straight line of the efficiency of each era and pileup bin (the bins of eras_agree) against
        that point's own mean pileup: (i) one line for all eras, (ii) a common slope and an intercept for each era
        -> (chi2, ndf) of (i), (chi2, ndf) of (ii), intercepts of (ii) minus their mean weighted by the summed weights of each era [points]"""
        n, k, s = (np.array([tot(q, chan=c, length=x, era=e) for e in ERAS]) for q in ("n", what, "pu"))     # era x bin
        use = n >= 100
        need(use.any(1).all(), "an era without a bin of 100 events:", c, x)
        p, xs = k[use] / n[use], s[use] / n[use]
        wt = n[use] / (p * (1 - p))
        era = (np.nonzero(use)[0][:, None] == np.arange(len(ERAS))).astype(float)                       # point x era
        fits = []
        for A in (np.column_stack([np.ones(len(p)), xs]), np.column_stack([era, xs])):
            b = np.linalg.lstsq(A * np.sqrt(wt)[:, None], p * np.sqrt(wt), rcond=None)[0]
            fits.append(((wt * (p - A @ b) ** 2).sum(), len(p) - A.shape[1], b))
        a, W = fits[1][2][:-1], era.T @ wt
        return fits[0][:2], fits[1][:2], 100 * (a - (W * a).sum() / W.sum())

    out = []
    w = out.append
    nacc = int(tot("n").sum())
    w("# Real-selection lepton-jet efficiency against pileup at 200 and 400 cm\n")
    w(f"Written by `lj_pileup.py report` from `lj_pileup.json.gz` (code commit {D['code_commit']}): the events of B9 at the 48 points per era "
      f"with a nominal decay length of 200 or 400 cm, both productions, {nacc:,} events in the acceptance of the 2018 generator filter. No criterion; "
      "added after B9 was read, because the efficiencies of the eras differ at these decay lengths (tables of `grid_scan.md`).\n")
    w("*all*: the inclusive efficiency of the real selection as in B9 (4Mu: at least two muon lepton jets; 2Mu2E: at least one muon lepton jet and one "
      "e/gamma lepton jet matched to a generated electron). *matched*: the same with only the muon lepton jets within ΔR < 0.4 of a generated muon "
      "from a dark photon counted. Efficiencies in %, both productions together, in bins of the number of true interactions; errors binomial.\n")
    for c in CHANS:
        for x in LENGTHS:
            w(f"\n## {c}, {x:g} cm\n")
            w("| era | mean true interactions | " + " | ".join(f"all, {b}" for b in BINS) + " | all, every event | "
              + " | ".join(f"matched, {b}" for b in BINS) + " | matched, every event |")
            w("|---|---|" + "---|" * (2 * len(BINS) + 2))
            for e in ERAS + (ERAS,):
                n, pu = tot("n", chan=c, length=x, era=e), tot("pu", chan=c, length=x, era=e)
                cells = []
                for what in ("incl", "incl_gen"):
                    k = tot(what, chan=c, length=x, era=e)
                    for kk, nn in list(zip(k, n)) + [(k.sum(), n.sum())]:
                        p = kk / nn if nn else 0
                        cells.append(f"{100 * p:.1f} ± {100 * np.sqrt(p * (1 - p) / nn):.1f}" if nn >= 100 else "-")
                w(f"| {'five eras' if e == ERAS else e} | {pu.sum() / n.sum():.1f} | " + " | ".join(cells) + " |")
    w("\nA bin with fewer than 100 events is not shown.")

    w("\n## Do the eras agree at equal pileup?\n")
    w("χ² of one common efficiency for the five eras, over all events (4 degrees of freedom) and within each bin of true interactions "
      "(bins of an era with at least 100 events). p: probability of a larger χ².\n")
    w("| channel | decay length [cm] | all, every event: χ² / dof | p | all, within pileup bins | p | matched, every event | p | matched, within pileup bins | p |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for c in CHANS:
        for x in LENGTHS:
            cells = [f"{x2:.1f} / {dof} | {p:.2g}" for what in ("incl", "incl_gen") for b in (False, True)
                     for x2, dof, p in [eras_agree(what, c, x, b)]]
            w(f"| {c} | {x:g} | " + " | ".join(cells) + " |")

    w("\n## The eras at the mean pileup of each bin\n")
    w("No criterion; added after the results above were read, because the mean number of true interactions within a bin differs between "
      "the eras, so that the χ² within pileup bins compares them at nearly but not exactly equal pileup. The efficiency of each era in each "
      "bin of true interactions (the bins of the χ² above) is fitted with a weighted least-squares straight line against that era's mean "
      "number of true interactions in the bin, with binomial errors: (i) one line for all eras, (ii) a common slope with an intercept of its "
      "own for each era.\n")
    w("Decrease: χ² of (i) minus χ² of (ii), for the 4 added parameters; p: probability of a larger decrease. Offsets: the intercept of each "
      "era in (ii) minus the mean of the five intercepts weighted by the summed weights of the era's points, in percentage points; with the "
      "common slope, the difference of two offsets is the difference of the two eras at equal pileup.\n")
    w("| channel | decay length [cm] | muon lepton jets | (i) one line: χ² / ndf | (ii) one intercept per era: χ² / ndf | decrease of χ² | p | "
      + " | ".join(f"offset, {e}" for e in ERAS) + " |")
    w("|---|---|---|---|---|---|---|" + "---|" * len(ERAS))
    drop = collections.defaultdict(float)
    for c in CHANS:
        for x in LENGTHS:
            for what, lab in (("incl", "all"), ("incl_gen", "matched")):
                (x1, d1), (x2, d2), off = eras_line(what, c, x)
                drop[lab] += x1 - x2
                w(f"| {c} | {x:g} | {lab} | {x1:.1f} / {d1} | {x2:.1f} / {d2} | {x1 - x2:.1f} | {stats.chi2.sf(x1 - x2, d1 - d2):.2g} | "
                  + " | ".join(f"{o:+.2f}" for o in off) + " |")
    npar = len(CHANS) * len(LENGTHS) * (len(ERAS) - 1)
    w(f"\nSum of the decreases over the four combinations of channel and decay length ({npar} added parameters): "
      + "; ".join(f"{lab}, {v:.1f} (p = {stats.chi2.sf(v, npar):.2g})" for lab, v in drop.items())
      + ". The two sums share their events.")
    mpu = {e: tot("pu", era=e) / tot("n", era=e) for e in ERAS}
    w(f"\nMean number of true interactions of all samples in the bins {BINS[-2]} and {BINS[-1]}: "
      + ", ".join(f"{e} {mpu[e][-2]:.1f} and {mpu[e][-1]:.1f}" for e in ERAS) + ".")

    w("\n## Slope against pileup\n")
    w("Weighted straight-line fit of the efficiency against the mean number of true interactions of the five bins, eras pooled: "
      "percentage points per 10 interactions. *Within eras*: one slope with an offset of its own for each era, so that a difference between "
      "the eras cannot enter it.\n")
    cols = [("all samples", {}), ("all samples, within eras", dict(within=True))] + [(NAME[p], dict(production=p)) for p in PRODS] \
        + [(f"MDp {d:g} GeV", dict(mdp=d)) for d in (0.25, 1.2, 5.0)] + [(f"MBs {m} GeV", dict(mbs=m)) for m in (200, 500, 800, 1000)]
    w("| channel | decay length [cm] | muon lepton jets | " + " | ".join(n for n, _ in cols) + " |")
    w("|---|---|---|" + "---|" * len(cols))
    for c in CHANS:
        for x in LENGTHS:
            for what, lab in (("incl", "all"), ("incl_gen", "matched")):
                w(f"| {c} | {x:g} | {lab} | " + " | ".join("{:+.2f} ± {:.2f}".format(*slope(what, chan=c, length=x, **sel)) for _, sel in cols) + " |")
    with open(os.path.join(S, "results", "lj_pileup.md"), "w") as f:
        f.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    if len(sys.argv) in (4, 5) and sys.argv[1] == "scan":
        args = sys.argv[2:]
        sys.argv = ["run3_lj_eff.py"]                       # its mode is read from the arguments at import: real
        sys.path.insert(0, os.path.join(S, ".."))
        import run3_lj_eff as L  # pylint: disable=wrong-import-position
        scan(args[0], args[1], int(args[2]) if len(args) > 2 else 6)
    elif sys.argv[1:2] == ["report"] and len(sys.argv) <= 3:
        report(sys.argv[2] if len(sys.argv) == 3 else PATH)
    else:
        raise SystemExit(__doc__)
