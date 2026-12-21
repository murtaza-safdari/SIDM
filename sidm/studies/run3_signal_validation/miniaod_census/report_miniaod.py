#!/usr/bin/env python3
"""Sample identity and proper decay lengths of the MiniAOD-route production (the SIDM ntuples), with the checks
of the v2 census (../v2_census/report.py: nominal, storage_step, identity_checks, file_ctau_pull) and the pass
criteria A1-A6 and B7 of the study README (section "Third production").

join   (needs the work directories of make_joblists.py and the identity pass; several when eras were run apart):
       merges <work>/expected.csv with the identity rows <work>/condor_id/out/identity_*.csv of every --work
       (../v2_census/identity_files.py, run on condor from <work>/condor_id with ../v2_census/condor/identity.sub)
       into results/identity_miniaod.csv.gz, one row per expected file; an expected file without an identity row
       gets id_error 'no identity row'. Likewise the census rows <work>/condor_census/out/census_*.csv
       (census_miniaod.py, condor/census.sub) into results/census_miniaod.csv.gz, when there are any.
render (needs only results/, ../v2_census/results/ctau_v2.csv and the committed v10/run3 location YAMLs):
       applies the checks; writes results/miniaod_validation.md, results/ctau_miniaod.csv (one row per era and
       sample: mean proper decay length over every chunk, its statistical error, pull against the name's value,
       and v2's value with the pull of the difference) and sidm/configs/ntuples/signal_run3_miniaod_<era>.yaml
       (every expected file; a failing one commented out with the reason). An era without rows is pending.
Standard library only.
"""
import argparse, collections, csv, glob, gzip, io, json, math, os, sys

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_DIR, "..", "v2_census"))
import report as R  # pylint: disable=import-error,wrong-import-position  # the v2 census checks
from make_joblists import BASE, ERAS, read_rows  # pylint: disable=wrong-import-position

RESULTS = os.path.join(_DIR, "results")
JOINED = "identity_miniaod.csv.gz"
CENSUS = "census_miniaod.csv.gz"
ROWS = os.path.join(_DIR, "production", "rows.txt")          # the production's job list, the same for every era
CTAU_V2 = os.path.join(_DIR, "..", "v2_census", "results", "ctau_v2.csv")
N_SAMPLES = 120
PULL_MEAN_MAX = 3 / math.sqrt(N_SAMPLES)    # A5/A6, per era of 120 samples
PULL_STD_RANGE = (1 - 3 / math.sqrt(240), 1 + 3 / math.sqrt(240))
PULL_MAX = 4.0                              # A5/A6, over all eras; B7
SQRTS, SQRTS_STEP = 13600.0, 0.5 / 200 * 13600          # B7: GeV, one stored-mass step at 200 GeV
FINGERPRINT_V2 = os.path.join(_DIR, "..", "era_fingerprint_v2.csv")


def write_gz(path, rows, cols):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, restval="", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    with gzip.GzipFile(path, "wb", mtime=0) as fo:
        fo.write(buf.getvalue().encode())


def read_gz(path):
    with gzip.open(path, "rt") as fh:
        return list(csv.DictReader(fh))


def join(a):
    exp, ident, cens = [], {}, {}
    for work in a.work:                                 # one work directory per pass (e.g. 2023BPix run later)
        exp += R.load_csv(os.path.join(work, "expected.csv"))
        for p in sorted(glob.glob(os.path.join(work, "condor_census", "out", "census_*.csv"))):
            for r in R.load_csv(p):
                cens[r["url"]] = r
        for p in sorted(glob.glob(os.path.join(work, "condor_id", "out", "identity_*.csv"))):
            for r in R.load_csv(p):
                ident[r["url"]] = r                     # a re-run job list replaces the earlier rows
    urls = [e["url"] for e in exp]
    if len(set(urls)) != len(urls):
        sys.exit("join: an expected file is listed in more than one work directory")
    rows = []
    for e in exp:
        r = dict(e)
        r.update({k: v for k, v in ident.get(e["url"], dict(id_error="no identity row")).items() if k != "url"})
        rows.append(r)
    cols = list(dict.fromkeys(k for r in rows for k in r))
    os.makedirs(a.results, exist_ok=True)
    write_gz(os.path.join(a.results, JOINED), rows, cols)
    print(f"{len(rows)} expected files, {sum(r['url'] in ident for r in exp)} with an identity row -> {JOINED}")
    if cens:
        cr = [{**cens.get(e["url"], dict(error="no census row")), **e} for e in exp]
        write_gz(os.path.join(a.results, CENSUS), cr, list(dict.fromkeys(k for r in cr for k in r)))
        print(f"{sum(r['url'] in cens for r in exp)} with a census row -> {CENSUS}")


def per_sample(rows, keys, v2):
    """One row per (era, sample) of the files without an identity error, as ctau_v2.csv, plus the v2 comparison."""
    groups = collections.defaultdict(list)
    for r in rows:
        if not r["id_error"]:
            groups[(r["era"], r["sample"])].append(r)
    out = []
    for (e, d), rs in sorted(groups.items(), key=lambda t: (ERAS.index(t[0][0]), t[0][1])):
        n = sum(int(r["id_ctau_n"]) for r in rs)
        s1 = sum(float(r["id_ctau_sum_mm"]) for r in rs); s2 = sum(float(r["id_ctau_sum2_mm2"]) for r in rs)
        mean = s1 / n; err = math.sqrt(max(s2 / n - mean ** 2, 0.0) / n)
        nom = R.nominal(rs[0])[3]; k = keys[d]; o = v2.get((e, k))
        row = dict(era=e, sample=k, n_files=len(rs), n_decays=n, n_events=sum(int(r["id_events"]) for r in rs),
                   mean_mm=f"{mean:.6g}", stat_err_mm=f"{err:.3g}", nominal_mm=f"{nom:g}",
                   ratio=f"{mean / nom:.5f}", pull=f"{(mean - nom) / err:.3f}",
                   v2_mean_mm="", v2_stat_err_mm="", v2_n_decays="", pull_vs_v2="")
        if o:
            m2, e2 = float(o["mean_mm"]), float(o["stat_err_mm"])
            row.update(v2_mean_mm=o["mean_mm"], v2_stat_err_mm=o["stat_err_mm"], v2_n_decays=o["n_decays"],
                       pull_vs_v2=f"{(mean - m2) / math.hypot(err, e2):.3f}")
        out.append(row)
    return out


def pull_verdict(p):
    """A5/A6 per era: (mean, std, max |pull|, pass of the mean and std conditions)."""
    if len(p) < 2:
        return math.nan, math.nan, math.nan, False
    m = sum(p) / len(p); s = R.statistics_std(p); mx = max(map(abs, p))
    return m, s, mx, (len(p) == N_SAMPLES and abs(m) <= PULL_MEAN_MAX and PULL_STD_RANGE[0] <= s <= PULL_STD_RANGE[1]
                      and mx < PULL_MAX)


def census_checks(r, prov):
    """Reasons a file fails B7; empty when it passes."""
    if r["error"]:
        return [f"census: {r['error']}"]
    bad = []
    if r["open_ok"] != "True" or r["full_read_ok"] != "True":
        bad.append(f"open_ok {r['open_ok']}, full_read_ok {r['full_read_ok']}")
    if not r["adler32"] or r["adler32"] != r["adler32_eos"]:
        bad.append(f"adler32 {r['adler32']} != EOS server {r['adler32_eos']}")
    for c in ("events", "genEventCount", "genEventSumw"):
        if float(r[c]) != float(r["nev"]):
            bad.append(f"{c} {r[c]} != NEV {r['nev']}")
    want = dict(prov, SIDMNANO_release=prov["NANO_release"], SIDMNANO_gt=prov["NANO_gt"])
    for k, v in want.items():
        got = r.get(k, "")
        if not ((float(got) == float(v)) if R._num(k) and got else got == v):  # pylint: disable=protected-access
            bad.append(f"{k} {got!r} != era setting {v!r}")
    if not abs(float(r["sqrt_s_median"]) - SQRTS) <= SQRTS_STEP:          # a nan fails
        bad.append(f"median sqrt(s) {r['sqrt_s_median']} GeV")
    if int(r["dsa_nseg_differs"]):
        bad.append(f"{r['dsa_nseg_differs']} of {r['dsa_n']} DSA muons with nSegments != nDT + nCSC")
    return bad


def era_moments(rs, stem):
    """(n, mean, standard deviation) of a quantity whose sums the census rows hold."""
    n = sum(int(r["pu_n"]) for r in rs)
    m = sum(float(r[f"{stem}_sum"]) for r in rs) / n
    return n, m, math.sqrt(max(sum(float(r[f"{stem}_sum2"]) for r in rs) / n - m * m, 0.0))


def beamspot_and_width(good, ref):
    """Table rows, not criteria: the mean generated vertex x and y against v2's stored means (the 2024 beam spot comes
    from the conditions database, so no parameters of the file give it), and the width of the pileup profile."""
    out = []
    by = collections.defaultdict(list)
    for r in good:
        by[r["sample"]].append(r)
    mean = lambda rs, c: sum(float(r[f"vtx_{c}_sum"]) for r in rs) / sum(int(r["pu_n"]) for r in rs)
    for c in "xy":
        m = mean(good, c); far = max(abs(mean(rs, c) - m) for rs in by.values())
        out.append((f"generated vertex {c} (cm)", f"{m:.5f}", ref[f"genvtx_{c}_mean_cm"], f"{far:.5f}"))
    _, _, s = era_moments(good, "pu")
    z = [(era_moments(rs, "pu")[2] / s - 1) * math.sqrt(2 * era_moments(rs, "pu")[0]) for rs in by.values()]
    out.append(("width of the true interactions", f"{s:.3f}", ref["pileup_nTrueInt_std"],
                f"{max(map(abs, z)):.1f} (in units of width / sqrt(2n))"))
    return out


def census_section(rows, n_jobs):
    """B7: (markdown lines, {era: pass}, {url: reasons})."""
    cfg = json.load(open(os.path.join(_DIR, "..", "v2_census", "results", "expected_config.json")))["eras"]
    ref = {r["era"]: r for r in R.load_csv(FINGERPRINT_V2)}
    failed, ok_era, tab, tab2, tab3 = {}, {}, [], [], []
    for e in ERAS:
        rs = [r for r in rows if r["era"] == e]
        if not rs:
            tab.append((e, "pending", *[""] * 6)); continue
        prov = R.expected_prov(cfg[e])
        bad = {r["url"]: w for r in rs for w in [census_checks(r, prov)] if w}
        failed.update(bad)
        good = [r for r in rs if not r["error"]]
        lists = {r["branch_hash"] for r in good}
        ok = not bad and len(lists) == 1 and len(rs) == n_jobs
        for stem, q, cm, cs in (("pu", "true interactions", "pileup_nTrueInt_mean", "pileup_nTrueInt_std"),
                                ("vtx_z", "generated vertex z (cm)", "genvtx_z_mean_cm", "genvtx_z_std_cm")):
            if not good:
                continue
            n, m, s = era_moments(good, stem)
            v, sv, nv = float(ref[e][cm]), float(ref[e][cs]), int(ref[e]["events"])
            z = (m - v) / math.hypot(s / math.sqrt(n), sv / math.sqrt(nv))
            by = collections.defaultdict(list)
            for r in good:
                by[r["sample"]].append(r)
            pulls = []
            for srs in by.values():
                k, ms, ss = era_moments(srs, stem)
                pulls.append((ms - m) / (ss / math.sqrt(k)) if ss > 0 else math.inf)
            mx = max(map(abs, pulls)); sd = R.statistics_std(pulls) if mx < math.inf else math.nan
            okq = abs(z) < PULL_MAX and len(pulls) == N_SAMPLES and PULL_STD_RANGE[0] <= sd <= PULL_STD_RANGE[1] \
                and mx < PULL_MAX
            ok &= okq
            tab2.append((e, q, f"{m:.4f}", f"{v:g}", f"{z:+.1f}", len(pulls), f"{sd:.3f}", f"{mx:.2f}",
                         "PASS" if okq else "FAIL"))
        ok_era[e] = ok
        tab3 += [(e, *t) for t in beamspot_and_width(good, ref[e])] if good else []
        tab.append((e, len(rs), len(good), f"{sum(int(r['events_baskets']) for r in good):,}",
                    f"{sum(int(r['dsa_n']) for r in good):,}", len(lists), len(bad), "PASS" if ok else "FAIL"))
    L = ["## Every file: content and era settings (B7)", "",
         "From `census_miniaod.csv.gz` (`census_miniaod.py`, one row per expected ntuple). Per file: readable to the last "
         "basket, checksum, event counts and weights of the Runs tree, release and global tag of every process, HLT menu, "
         "comEnergy, beam-spot parameters, sqrt(s), segment count of the displaced standalone muons.", ""]
    L += R.md_table(["era", "files expected", "read", "baskets decompressed", "DSA muons", "branch lists",
                     "files failing", "B7"], tab) + [""]
    L += R.md_table(["era", "quantity", "mean, all samples", "v2", "n sigma", "samples", "pull std against the era mean",
                     "largest abs(pull)", "result"], tab2) + [""]
    L += ["Listed, not criteria:", ""]
    L += R.md_table(["era", "quantity", "all samples", "v2", "largest deviation of a sample"], tab3) + [""]
    if failed:
        L += [f"Failing files ({len(failed)}; the first 50):", ""]
        L += R.md_table(["file", "reasons"], [(os.path.basename(u), "; ".join(w)) for u, w in sorted(failed.items())[:50]])
        L += [""]
    return L, ok_era, failed


def record_section(rows, eras):
    """Two further looks at the decay lengths that are not criteria: repeated random seeds and the exponential shape."""
    ok = [r for r in rows if not r["id_error"]]
    seen = collections.Counter(r["id_ctau_sum_mm"] for r in ok)
    tab = []
    for e in eras:
        g = collections.defaultdict(lambda: [0, 0.0, 0.0])
        for r in ok:
            if r["era"] == e:
                x = g[r["sample"]]
                x[0] += int(r["id_ctau_n"]); x[1] += float(r["id_ctau_sum_mm"]); x[2] += float(r["id_ctau_sum2_mm2"])
        z = [(math.sqrt(s2 / n - (s1 / n) ** 2) / (s1 / n) - 1) * math.sqrt(n) for n, s1, s2 in g.values()]
        if len(z) > 1:
            tab.append((e, len(z), f"{sum(z) / len(z):+.2f}", f"{R.statistics_std(z):.2f}", f"{max(map(abs, z)):.2f}"))
    return ["## Decay lengths: repeated seeds and shape (not criteria)", "",
            f"Files sharing their sum of decay lengths with another file, over all eras (two jobs with one seed would): "
            f"{sum(v for v in seen.values() if v > 1)} of {len(ok)}. An exponential has a standard deviation equal to its "
            "mean: z = (s / mean - 1) sqrt(n) per sample, of unit width for an exponential.", ""] + \
        R.md_table(["era", "samples", "z mean", "z std", "largest abs(z)"], tab) + [""]


def write_yaml(path, era, rows, keys, failed):
    order = {}
    for ch in ("4mu", "2mu2e"):
        for line in open(os.path.join(R.NTUPLES, f"signal_{ch}_v10.yaml")):
            if line.startswith("    ") and not line.startswith("     ") and line.rstrip().endswith(":"):
                order.setdefault(line.strip()[:-1], len(order))
    by = collections.defaultdict(list)
    for r in rows:
        by[r["sample"]].append(r)
    L = [f"# Run 3 {era} SIDM signal, MiniAOD-route production: the SIDM ntuples (process SIDMNANO) made from the",
         "# MINIAODSIM of each job, both channels. Written by",
         "# sidm/studies/run3_signal_validation/miniaod_census/report_miniaod.py from the identity pass over every",
         "# expected file: a file failing a check is commented out with the reason (see that study's README).",
         f"# Consume via make_fileset(samples, 'sidmNano_miniaod', location_cfg='{os.path.basename(path)}', replace_xcache=True).",
         "sidmNano_miniaod:",
         f"  path: root://xcache/{BASE[era]}/{era}/",
         "  samples:"]
    for d in sorted(by, key=lambda d: order[keys[d]]):
        L += [f"    {keys[d]}:", f"      path: {d}/", f"      year: '{era}'", "      files:"]
        for r in sorted(by[d], key=lambda r: r["chunk"]):
            fn = os.path.basename(r["url"]); why = failed.get(r["url"])
            L.append(f"      # - {fn} # {'; '.join(why)}" if why else f"      - {fn}")
    open(path, "w").write("\n".join(L) + "\n")


def render(a):
    rows = read_gz(os.path.join(a.results, JOINED))
    n_jobs = len(read_rows(ROWS))
    for r in rows:
        r["events"] = r["nev"]                          # identity_checks compares with the census count: here NEV
    keys = R.sample_keys()
    v2 = {(r["era"], r["sample"]): r for r in R.load_csv(CTAU_V2)}
    failed = {r["url"]: R.identity_checks(r) for r in rows}
    failed = {u: why for u, why in failed.items() if why}
    b7_lines, b7, b7_failed = [], {}, {}
    if os.path.exists(os.path.join(a.results, CENSUS)):
        b7_lines, b7, b7_failed = census_section(read_gz(os.path.join(a.results, CENSUS)), n_jobs)
    eras = [e for e in ERAS if any(r["era"] == e for r in rows)]
    # A5/A6 use every readable file of a sample, as the v2 census does ("all its chunks"); a file failing A2-A4
    # would still enter its sample's mean while its location YAML comments it out (no file fails here)
    ctau = per_sample(rows, keys, v2)
    with open(os.path.join(a.results, "ctau_miniaod.csv"), "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(ctau[0]), lineterminator="\n"); w.writeheader(); w.writerows(ctau)
    for e in eras:
        write_yaml(os.path.join(a.yaml_dir, f"signal_run3_miniaod_{e}.yaml"), e, [r for r in rows if r["era"] == e],
                   keys, {u: failed.get(u, []) + b7_failed.get(u, []) for u in {**failed, **b7_failed}})

    top = ["# MiniAOD-route production: sample identity and proper decay lengths", "",
           "Written by `report_miniaod.py render` from `identity_miniaod.csv.gz` (one row per expected SIDM ntuple of the "
           "production's job list; generator branches read by `../v2_census/identity_files.py`). Criteria A1-A6 of the "
           "study README, section \"Third production\". Eras without rows: pending.", ""]
    verdict = {}
    # A1-A4: per file
    head = ["era", "files expected", "read without error", "events read / NEV", "files failing", "A1", "A2", "A3", "A4"]
    tab = []
    for e in ERAS:
        rs = [r for r in rows if r["era"] == e]
        if not rs:
            tab.append((e, "pending", "", "", "", "", "", "", "")); continue
        ok = [r for r in rs if not r["id_error"]]
        why = [w for r in rs for w in failed.get(r["url"], [])]
        full = len(ok) == len(rs) == n_jobs             # an unread or unlisted file passes none of A1-A4
        a1 = full and all(int(r["id_events"]) == int(r["nev"]) for r in ok)
        a2 = full and not any(("bound states" in w or "two dark photons" in w or "daughters" in w) for w in why) \
            and not any(int(r["id_zd_daughters_nonlepton"]) for r in ok)
        a3 = full and not any("mass median" in w for w in why)
        a4 = full and not any("decay length" in w for w in why)
        verdict[e] = dict(A1=a1, A2=a2, A3=a3, A4=a4)
        tab.append((e, len(rs), len(ok), f"{sum(int(r['id_events']) for r in ok):,} / {sum(int(r['nev']) for r in rs):,}",
                    sum(r["url"] in failed for r in rs), *("PASS" if verdict[e][k] else "FAIL" for k in ("A1", "A2", "A3", "A4"))))
    top += ["## Files (A1-A4)", ""] + R.md_table(head, tab) + [""]
    fails = sorted((r["era"], os.path.basename(r["url"]), "; ".join(failed[r["url"]])) for r in rows if r["url"] in failed)
    if fails:
        top += [f"Failing files ({len(fails)}; the first 50):", ""] + R.md_table(["era", "file", "reasons"], fails[:50]) + [""]

    def steps_off(r, which, i):
        nom = R.nominal(r)[i]
        return (float(r[f"id_{which}_median"]) - nom) / R.storage_step(nom)
    tab = []
    for e in eras:
        ok = [r for r in rows if r["era"] == e and not r["id_error"]]
        o35 = [steps_off(r, "m35", 1) for r in ok]; o32 = [steps_off(r, "m32", 2) for r in ok]
        r32 = [abs(float(r["id_m32_median"]) / R.nominal(r)[2] - 1) for r in ok]
        tab.append((e, len(ok), f"{min(o35):+.0f} .. {max(o35):+.0f}", f"{min(o32):+.0f} .. {max(o32):+.0f} (max {max(r32):.2%})",
                    sum(int(r["id_events_2zd"]) for r in ok),
                    sum(int(r["id_events_4mu" if R.nominal(r)[0] == "4Mu" else "id_events_2mu2e"]) for r in ok),
                    sum(int(r["id_zd_daughters_nonlepton"]) for r in ok)))
    top += ["## Generator record (A2, A3)", "",
            "Bound state: the first pdgId 35 of each event; dark photons: the pdgId 32 whose mother is the bound state. "
            "Masses are stored with 8 mantissa bits; offsets in storage steps of the name's value.", ""]
    top += R.md_table(["era", "files read", "bound-state median - name (steps)", "dark-photon median - name (steps)",
                       "events with 2 dark photons", "events with the channel's daughters", "non-lepton dark-photon daughters"],
                      tab) + [""]

    # A5, A6: per sample
    allp = [abs(float(c["pull"])) for c in ctau]; allv = [abs(float(c["pull_vs_v2"])) for c in ctau if c["pull_vs_v2"]]
    tab = []
    for e in eras:
        p = [float(c["pull"]) for c in ctau if c["era"] == e]
        q = [float(c["pull_vs_v2"]) for c in ctau if c["era"] == e and c["pull_vs_v2"]]
        m, s, mx, ok5 = pull_verdict(p)
        mq, sq, mxq, ok6 = pull_verdict(q)
        verdict[e].update(A5=ok5, A6=ok6)
        r = [float(c["ratio"]) for c in ctau if c["era"] == e]
        tab.append((e, len(p), f"{m:+.3f}", f"{s:.3f}", f"{mx:.2f}", f"{sum(r) / max(len(r), 1):.4f}", "PASS" if ok5 else "FAIL",
                    len(q), f"{mq:+.3f}", f"{sq:.3f}", f"{mxq:.2f}", "PASS" if ok6 else "FAIL"))
    top += ["## Proper decay length per sample (A5, A6)", "",
            "Mean proper decay length of the dark photons over every chunk of a sample (definition of `../ctau_all_samples.py`); "
            "pull = (mean - name's value) / (s / sqrt(n)); against v2 (`../v2_census/results/ctau_v2.csv`, independent "
            f"events): difference / combined error. Per era: |pull mean| <= {PULL_MEAN_MAX:.2f}, pull std in "
            f"[{PULL_STD_RANGE[0]:.2f}, {PULL_STD_RANGE[1]:.2f}], {N_SAMPLES} samples; no |pull| >= {PULL_MAX:g}. "
            "Full table: `ctau_miniaod.csv`.", ""]
    top += R.md_table(["era", "samples", "pull mean", "pull std", "largest abs(pull)", "ratio mean", "A5",
                       "samples in v2", "vs v2: pull mean", "pull std", "largest abs(pull)", "A6"], tab) + [""]
    a5max, a6max = max(allp), max(allv) if allv else 0.0
    top += [f"Largest |pull| over all eras: {a5max:.2f} against the names ({'PASS' if a5max < PULL_MAX else 'FAIL'}), "
            f"{a6max:.2f} against v2 ({'PASS' if a6max < PULL_MAX else 'FAIL'}).", ""]
    top += record_section(rows, eras) + b7_lines
    for e in verdict:
        verdict[e]["B7"] = b7.get(e)
    cols = [f"A{i}" for i in range(1, 7)] + ["B7"]
    word = {True: "PASS", False: "FAIL", None: "pending"}
    top += ["## Verdict", ""] + R.md_table(["era"] + cols, [(e, *(word[verdict[e][c]] for c in cols)) if e in verdict
                                                            else (e, *["pending"] * 7) for e in ERAS]) + [""]
    md = a.md or os.path.join(a.results, "miniaod_validation.md")
    open(md, "w").write("\n".join(top))
    print("\n".join(top))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="stage", required=True)
    j = sub.add_parser("join")
    j.add_argument("--work", required=True, nargs="+", help="work directories of make_joblists.py (one or more)")
    j.add_argument("--results", default=RESULTS)
    r = sub.add_parser("render")
    r.add_argument("--results", default=RESULTS)
    r.add_argument("--yaml-dir", default=R.NTUPLES)
    r.add_argument("--md", help="report path (default <results>/miniaod_validation.md)")
    a = ap.parse_args()
    dict(join=join, render=render)[a.stage](a)


if __name__ == "__main__":
    main()
