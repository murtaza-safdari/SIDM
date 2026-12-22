#!/usr/bin/env python3
"""The lepton cuts of the 2018 generator filter on the leptons of the LHE record, before the parton shower.
usage: lhe_cuts.py scan OUT.json.gz COMMIT [WORKERS]   2Mu2E, both productions: every file of the 200 cm points in the five
                                                       eras and of the 40 cm points of 2024 (3,360 files over xrootd,
                                                       WORKERS processes, default 4); COMMIT names the code in the output
       lhe_cuts.py report                               results/lhe_cuts.md from results/lhe_cuts.json.gz and
                                                       results/gen_scan.json.gz (numpy, no EOS access)
Per file: the events, those whose four leptons of the LHE record pass pT > 4 GeV, |η| < 2.4 and both, and the sum of the
bound-state rapidity |y| = |ln(x1 / x2)| / 2. The LHE record holds the hard process and the decays as MadGraph wrote
them; the generator scan (gen_scan.py) applies the same cuts to the leptons after the parton shower.
No criterion: added after the generator scan was read, to place the low lepton acceptance of the 2Mu2E samples of 2024
at 200 cm (README of the study, finding 6) before or after the shower."""
import gzip, json, math, os, re, sys, time
import numpy as np

S = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(S, "results", "lhe_cuts.json.gz")
GEN = os.path.join(S, "results", "gen_scan.json.gz")
PRODS, ERAS = ("v2", "miniaod"), ("2022", "2022EE", "2023", "2023BPix", "2024")
NAME = {"v2": "v2", "miniaod": "this production"}
REF = "2024"                              # era of the 40 cm samples that give the expectation
LCOL = ("j", "n", "pt", "eta", "kin", "y", "y2")
PT, ETA = 4.0, 2.4


def need(ok, *what):
    if not ok:
        raise SystemExit("lhe_cuts: " + " ".join(map(str, what)))


def one(job, weight=False):
    """the rows of a job's files, columns LCOL; with weight, two more: the weight of the file's events on the LHE record
    (that of its first event) and the number of distinct weights among its events"""
    import awkward as ak
    import uproot
    production, era, mbs, mdp, length, urls = job
    rows = []
    for u in urls:
        for attempt in range(3):
            try:
                a = uproot.open(u)["Events"].arrays(["LHEPart_pt", "LHEPart_eta", "LHEPart_pdgId", "LHEPart_status", "Generator_x1", "Generator_x2"]
                                                    + ["LHEWeight_originalXWGTUP"] * weight)
                break
            except Exception as e:  # pylint: disable=broad-except
                err = e
                time.sleep(20 * (attempt + 1))
        else:
            raise RuntimeError(f"{u}: {err}")
        lep = (a.LHEPart_status == 1) & ((abs(a.LHEPart_pdgId) == 11) | (abs(a.LHEPart_pdgId) == 13))
        need(ak.all(ak.sum(lep, axis=1) == 4), u, "an event without four outgoing leptons in the LHE record")
        pt, eta = ak.all(a.LHEPart_pt[lep] > PT, axis=1), ak.all(abs(a.LHEPart_eta[lep]) < ETA, axis=1)
        y = np.abs(np.log(ak.to_numpy(a.Generator_x1) / ak.to_numpy(a.Generator_x2))) / 2
        rows.append([int(re.search(r"_j(\d+)", u)[1]), len(y), int(ak.sum(pt)), int(ak.sum(eta)), int(ak.sum(pt & eta)), float(y.sum()), float((y ** 2).sum())])
        if weight:
            wgt = ak.to_numpy(a.LHEWeight_originalXWGTUP)
            rows[-1] += [float(wgt[0]), len(np.unique(wgt))]
    return dict(production=production, era=era, mbs=mbs, mdp=mdp, length=length, files=sorted(rows))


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
                near = [v for v in (40.0, 200.0) if abs(mbs / (2 * mdp) * ctau / 10 / v - 1) < 0.05]
                if m[1] == "2Mu2E" and near and (near[0] == 200.0 or era == REF):
                    urls = L.run3_files(name, 0)
                    need(len(urls) == (4 if near[0] == 200.0 else 120), production, era, name, len(urls), "files")
                    jobs.append((production, era, mbs, mdp, near[0], urls))
    need(len(jobs) == len(PRODS) * (len(ERAS) + 1) * 12, len(jobs), "samples")
    jobs.sort(key=lambda j: len(j[-1]))
    rows, t0 = [], time.time()
    with ProcessPoolExecutor(workers) as pool:
        for r in pool.map(one, jobs):
            rows.append(r)
            if len(rows) % 24 == 0:
                print(f"{len(rows)} of {len(jobs)} samples, {time.time() - t0:.0f} s", flush=True)
    with gzip.GzipFile(out, "wb", mtime=0) as f:
        f.write(json.dumps(dict(code_commit=commit, columns=LCOL, samples=rows), separators=(",", ":")).encode())
    print("wrote", out)


def report():
    D, G = json.load(gzip.open(PATH, "rt")), json.load(gzip.open(GEN, "rt"))
    need(tuple(D["columns"]) == LCOL, "columns")
    lhe = {(s["production"], s["era"], s["mbs"], s["mdp"], s["length"]): np.array(s["files"], float) for s in D["samples"]}
    gcol = {c: i for i, c in enumerate(G["columns"])}
    after = {(s["production"], s["era"], p["mbs"], p["mdp"], p["length"]): np.array(p["files"], float)[:, [gcol[c] for c in ("j", "n", "pt", "eta", "kin")]]
             for s in G["sets"] for p in s["points"] if p["chan"] == "2Mu2E"}
    masses = sorted({k[2:4] for k in lhe})
    need(len(masses) == 12 and set(lhe) == {(p, e) + m + (200.0,) for p in PRODS for e in ERAS for m in masses}
         | {(p, REF) + m + (40.0,) for p in PRODS for m in masses}, "samples")
    for k, a in lhe.items():                                 # the same files with the same events as in the generator scan
        need(np.array_equal(a[:, :2], after[k][:, :2]), k, "chunks or events differ from the generator scan")
    col = {"pt": 2, "eta": 3, "kin": 4}

    def frac(a, c, rows=None):
        a = a if rows is None else a[rows(a[:, 0])]
        return a[:, col[c]].sum(), a[:, 1].sum()

    def shift(table, p, e, c, rows=None):
        """mean over the mass points of (200 cm samples of the era - 40 cm samples of REF, all chunks or those that rows
        selects by chunk number), in percentage points, and its error"""
        d = v = 0.0
        for m in masses:
            (k, n), (k0, n0) = frac(table[(p, e) + m + (200.0,)], c), frac(table[(p, REF) + m + (40.0,)], c, rows)
            f = k0 / n0
            d += k / n - f
            v += f * (1 - f) * (1 / n + 1 / n0)
        return 100 * d / len(masses), 100 * v ** 0.5 / len(masses)

    def cell(x):
        return f"{x[0]:+.2f} ± {x[1]:.2f} | {x[0] / x[1]:+.1f}"

    out = []
    w = out.append
    w("# The lepton cuts on the LHE record\n")
    w(f"Written by `lhe_cuts.py report` from `lhe_cuts.json.gz` (code commit {D['code_commit']}) and `gen_scan.json.gz`: 2Mu2E, both productions, every file of "
      f"the 200 cm points in the five eras and of the 40 cm points of {REF}, {int(sum(a[:, 1].sum() for a in lhe.values())):,} events. No criterion; added after the "
      "generator scan was read, to place the low lepton acceptance of the 2Mu2E samples of 2024 at 200 cm in this production before or after the parton shower.\n")
    w(f"*LHE record*: the four leptons as MadGraph wrote them, where the bound state has no transverse momentum. *After the shower*: the leptons that the generator "
      f"scan reads, in the same files. Cuts: pT > {PT:g} GeV and |η| < {ETA:g} for all four leptons. The lepton kinematics do not depend on the lifetime or the era, "
      f"so the 40 cm samples of {REF} of the same production and masses (100,000 events per mass point) give the expectation for the 200 cm samples (2,000 events "
      "per mass point and era). Differences in percentage points, mean over the 12 mass points; n σ: difference over its binomial error. The "
      f"40 cm samples of {REF} are the one reference of the five eras of a production: its error, "
      + " and ".join(f"{100 * sum(f * (1 - f) / n0 for k0, n0 in (frac(lhe[(p, REF) + m + (40.0,)], 'kin') for m in masses) for f in [k0 / n0]) ** 0.5 / len(masses):.3f}"
                     for p in PRODS)
      + f" percentage points for both cuts on the LHE record ({' and '.join(NAME[p] for p in PRODS)}), is part of the error of each of the five rows.\n")
    w("## The 200 cm samples against the 40 cm samples\n")
    w("| production | era | LHE record, \\|η\\| cut | n σ | pT cut | n σ | both cuts | n σ | after the shower, \\|η\\| cut | n σ | pT cut | n σ | both cuts | n σ |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for p in PRODS:
        for e in ERAS:
            w(f"| {NAME[p]} | {e} | " + " | ".join(cell(shift(t, p, e, c)) for t in (lhe, after) for c in ("eta", "pt", "kin")) + " |")
    SIZES = (("all chunks", None), ("chunks 0 to 39 (500 events each)", lambda j: j < 40), ("chunks 40 to 119 (1,000 events each)", lambda j: j >= 40))
    w("\n### The reference by chunk size\n")
    w(f"The 200 cm samples are chunks of 500 events; the 40 cm samples hold chunks 0 to 39 of 500 events and chunks 40 to 119 of 1,000 events. Both cuts on "
      f"the LHE record, the 200 cm samples of an era against the 40 cm samples of {REF} restricted to chunks of one size; percentage points, in brackets n σ. "
      "Last column: the events of the 200 cm samples that pass and, in brackets, the number expected from chunks 0 to 39.\n")
    w("| production | era | " + " | ".join(f"reference: {lab}" for lab, _ in SIZES) + " | events that pass (expected) |")
    w("|---|---|" + "---|" * (len(SIZES) + 1))
    for p in PRODS:
        for e in ERAS:
            got = sum(frac(lhe[(p, e) + m + (200.0,)], "kin")[0] for m in masses)
            exp = sum(frac(lhe[(p, e) + m + (200.0,)], "kin")[1] * np.divide(*frac(lhe[(p, REF) + m + (40.0,)], "kin", SIZES[1][1])) for m in masses)
            w(f"| {NAME[p]} | {e} | " + " | ".join("{:+.2f} ± {:.2f} ({:+.1f})".format(d, s_, d / s_) for d, s_ in (shift(lhe, p, e, "kin", rows) for _, rows in SIZES))
              + f" | {got:,.0f} ({exp:,.0f}) |")
    d, s_ = shift(lhe, "miniaod", REF, "kin", SIZES[1][1])
    one = math.erfc(abs(d / s_) / math.sqrt(2))
    w(f"\nAgainst chunks 0 to 39, the request size of the 200 cm samples, this production's set of {REF} lies at {d / s_:+.1f}σ. A value of this size "
      f"has a probability of {one:.1e}, and one such value among the 80 sets of the generator scan (channel, decay length, era, production) a "
      f"probability of at most {min(1.0, 80 * one):.1e} (the sum of the single probabilities, an upper limit whatever the correlations).")
    w("\nThe 48 chunks of a set on the LHE record, each against the 40 cm sample of its mass point: the fraction that passes both cuts in units of the chunk's "
      "binomial error, and the mean bound-state |y| in units of its error in the chunk. The error of the 40 cm sample is left out; it adds 2% to the variance "
      "of the sum of the 48 n σ over √48.\n")
    w("| production | era | both cuts: sum of the 48 n σ / √48 | standard deviation | smallest | largest | mass points below the expectation | "
      "events that pass | expected | \\|y\\|: sum of the 48 n σ / √48 |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for p in PRODS:
        for e in ERAS:
            z, zy, low, got, exp = [], [], 0, 0, 0.0
            for m in masses:
                a, ref = lhe[(p, e) + m + (200.0,)], lhe[(p, REF) + m + (40.0,)]
                k0, n0 = frac(ref, "kin")
                f = k0 / n0
                z += list((a[:, col["kin"]] / a[:, 1] - f) / np.sqrt(f * (1 - f) / a[:, 1]))
                low += int(a[:, col["kin"]].sum() / a[:, 1].sum() < f)
                got += int(a[:, col["kin"]].sum())
                exp += f * a[:, 1].sum()
                mean = ref[:, 5].sum() / n0
                zy += list((a[:, 5] / a[:, 1] - mean) / np.sqrt((ref[:, 6].sum() / n0 - mean ** 2) / a[:, 1]))
            z, zy = np.array(z), np.array(zy)
            w(f"| {NAME[p]} | {e} | {z.sum() / len(z) ** 0.5:+.1f} | {z.std(ddof=1):.2f} | {z.min():+.1f} | {z.max():+.1f} | {low} of {len(masses)} | "
              f"{got:,} | {exp:,.0f} | {zy.sum() / len(zy) ** 0.5:+.1f} |")
    w(f"\nFraction of the events of the 40 cm samples of {REF} that pass both cuts, LHE record and after the shower: "
      + "; ".join(f"{NAME[p]} {100 * np.divide(*map(sum, zip(*(frac(lhe[(p, REF) + m + (40.0,)], 'kin') for m in masses)))):.2f}% and "
                  f"{100 * np.divide(*map(sum, zip(*(frac(after[(p, REF) + m + (40.0,)], 'kin') for m in masses)))):.2f}%" for p in PRODS) + ".\n")
    w(f"## Chunks of 500 and of 1,000 events in the 40 cm samples of {REF}\n")
    w("Chunks 0 to 39 (500 events each) against chunks 40 to 119 (1,000 events each) of the same sample, mean over the 12 mass points.\n")
    w("| production | LHE record, both cuts | n σ | after the shower, both cuts | n σ | bound state \\|y\\| | n σ |")
    w("|---|---|---|---|---|---|---|")
    for p in PRODS:
        r = []
        for t in (lhe, after):
            d = v = 0.0
            for m in masses:
                (k, n), (k0, n0) = frac(t[(p, REF) + m + (40.0,)], "kin", lambda j: j < 40), frac(t[(p, REF) + m + (40.0,)], "kin", lambda j: j >= 40)
                f = (k + k0) / (n + n0)
                d += k / n - k0 / n0
                v += f * (1 - f) * (1 / n + 1 / n0)
            r.append((100 * d / len(masses), 100 * v ** 0.5 / len(masses)))
        d = v = 0.0
        for m in masses:
            a = lhe[(p, REF) + m + (40.0,)]
            s, b = a[a[:, 0] < 40], a[a[:, 0] >= 40]
            mean = a[:, 5].sum() / a[:, 1].sum()
            var = a[:, 6].sum() / a[:, 1].sum() - mean ** 2
            d += s[:, 5].sum() / s[:, 1].sum() - b[:, 5].sum() / b[:, 1].sum()
            v += var * (1 / s[:, 1].sum() + 1 / b[:, 1].sum())
        d, v = d / len(masses), v ** 0.5 / len(masses)
        w(f"| {NAME[p]} | {cell(r[0])} | {cell(r[1])} | {d:+.4f} ± {v:.4f} | {d / v:+.1f} |")
    path = os.path.join(S, "results", "lhe_cuts.md")
    open(path, "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    if len(sys.argv) in (4, 5) and sys.argv[1] == "scan":
        args = sys.argv[2:]
        sys.argv = sys.argv[:1]
        sys.path.insert(0, os.path.join(S, ".."))
        import run3_lj_eff as L  # pylint: disable=wrong-import-position
        scan(args[0], args[1], int(args[2]) if len(args) > 2 else 4)
    elif sys.argv[1:] == ["report"]:
        report()
    else:
        raise SystemExit(__doc__)
