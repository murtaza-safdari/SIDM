#!/usr/bin/env python
"""Results tables of the link comparison (DSA/PF cross-cleaning: our windows, the hit-based reference, the
arbitrated-identity links), and the CSV of every number, from stored per-entry tables only.

Sections
  M   methods per sample: agreement with the hit-based reference, generator truth, kept near a good PF muon
  W   window-size scan on the frozen-test files and the background pairs
  A1  J/psi -> mumu: which DSA muon belongs to muon i (ownership), and the sibling false-removal rate
  A2  J/psi -> mumu against signal: distance of the DSA track to the other muon at the first common station
  A3  Z -> mumu: probes whose PF muon has no DT/CSC segment match, and the surviving-duplicate rate
  A4  Z -> mumu: the DSA muon's distance and pT relative to the probe
  A5  window variants: W-cms pull widths and calibration, DT segments with a z projection only
  A6  statistics and weights: same-charge Z pairs, weighted and unweighted simulation
  A7  generator truth with "distinct" defined against the candidates of the arbitrated-identity links
  B   DSA muon availability on Z probes
  N1  calibrated W-cms per data era
  N2  window-size scan on the Z and J/psi control samples
  N3  the no-match class of truth duplicates
Conventions
- Z: opposite-charge (tag, probe) pairs, 81 < m < 101 GeV, sidebands not subtracted; same-charge pairs in the same window
  are the background check. Probe DSA muon: nearest selected DSA muon within dR < 0.2 at the vertex.
- J/psi: opposite-charge ordered pairs (i, j) of good PF muons, 2.9 < m < 3.3 GeV, no sideband subtraction, both PF muons
  pT > 10 GeV, DSA muon of i with pT > 10 GeV; simulation: prompt J/psi only (Jpsito2Mu_JpsiPT8). "Removed by j": the match
  slot holding PF muon j fails (our windows), or a segment link of the DSA's displaced PAT muon to j (D1: nShared(j) / nArb
  > 0.49).
- Simulation weights: sign of genWeight x a pileup weight, the ratio of the data's to the simulation's normalized PV_npvs
  distributions of the events of that control sample (Z: events with a window pair; J/psi: events with an entry).
  Weighted rates use effective counts for the Clopper-Pearson interval.
- Intervals: 68%. Clopper-Pearson for rates of independent entries (two-sided); for 0 of n the one-sided upper bound at 68%
  in high and at 95% in upper95. J/psi rates and the data/simulation ratios: the 16-84% range of 2000 bootstrap replicas
  over events; each quantity has its own generator, seeded from its CSV key, and is computed once (a quantity printed in
  two sections uses one key, and same_quantity_check fails the build if the two rows differ). Every replica is kept: a
  replica whose simulation value is 0 gives an infinite ratio, and when more than 16% of them do the upper bound is
  unbounded (inf in the CSV, note column). A ratio whose data side has no entry is not a bootstrap: 0 with the upper bound
  the data's one-sided 68% bound divided by the simulation's central value (note column: data bound / simulation central
  value).

usage: python -I results_tables.py --ana DIR --export DIR --vrows DIR --pull FILE --scan DIR --csv OUT.csv --md OUT.md
                                   [--cal CAL.json] [--provenance OUT.json] [--muons-out DIR]
--ana: per-entry tables of entry_tables.py (z5, jpsi5, sib5, truthd1, refprobe); --export: per-muon tables of
export_segments.py; --vrows: per-DSA decisions of variant_scan.py; --pull: the table of pull_calib.py; --scan: rows of
window_scan.py; --muons-out: per-muon tables with the no-match class. The tables and the CSV depend only on these files.
"""
import argparse, glob, hashlib, io, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "frozen_test", "tools"))
import numpy as np, pandas as pd
from scipy.stats import beta

NBOOT = 2000
CL = 0.6827
SIGNAL = ["TP1", "TA1", "TB1", "TP2", "TA2"]
MZD = {"0.25 GeV": ["TA1", "TA2", "TB1"], "1.2 GeV": ["TP1", "TP2"]}
DATA3 = ["T22F", "T23D", "T24I"]
BGS = ["DY22", "DY23", "TT22", "QCD22"]
LXY = [0.0, 0.1, 1.0, 10.0, 30.0, 60.0, 110.0, 300.0, 700.0, 1e9]
PT = [10, 20, 30, 45, 60, np.inf]
METHODS = ["ref", "Ours", "Wnoy", "Wcms", "Wcms_cal", "D0", "D1", "D1dx", "D2pp_0.1", "D3"]
MNAME = {"ref": "hit-based reference", "Ours": "ours, scaled windows", "Wnoy": "W-noy", "Wcms": "W-cms", "Wcms_cal": "W-cms, calibrated",
         "D0": "stored matches D0", "D1": "segment identity D1", "D1dx": "segment identity D1, DX mask", "D2pp_0.1": "D1 or position dR < 0.1 (D2pp)",
         "D3": "segment identity D1 on our candidates (D3)"}
NOMATCH = {0: "all with a segment match", 1: "no-match", 2: "mixed match / no-match", 3: "a PF muon beyond the first five"}
CSV = []
BOOT = {}


def key_of(*k):
    return "|".join(str(x) for x in k)


def upper1(n, cl):
    return 1.0 - (1.0 - cl) ** (1.0 / n)


def out(part, item, sample, sel, bin_, quantity, num, den, value, lo=np.nan, hi=np.nan, note=""):
    up95 = np.nan
    try:
        zero = float(num) == 0 and float(den) > 0 and float(value) == 0
    except (TypeError, ValueError):
        zero = False
    if zero:
        lo, hi, up95 = 0.0, upper1(float(den), CL), upper1(float(den), 0.95)
    CSV.append(dict(part=part, item=item, sample=sample, selection=sel, bin=str(bin_), quantity=quantity, numerator=num,
                    denominator=den, value=value, low=lo, high=hi, upper95=up95, note=note))


def cp(k, n, cl=CL):
    if n <= 0:
        return np.nan, np.nan, np.nan
    k = min(max(k, 0), n)
    if k == 0:
        return 0.0, 0.0, upper1(n, cl)
    a = (1 - cl) / 2
    lo = beta.ppf(a, k, n - k + 1)
    hi = 1.0 if k >= n else beta.ppf(1 - a, k + 1, n - k)
    return k / n, lo, hi


def wrate(f, w):
    """weighted rate with an effective-count Clopper-Pearson interval; (p, lo, hi, k, n) with k, n the raw counts"""
    f, w = np.asarray(f, bool), np.asarray(w, float)
    n = len(f)
    if n == 0 or w.sum() <= 0:
        return np.nan, np.nan, np.nan, 0, n
    p = (w * f).sum() / w.sum()
    if not f.any():
        return 0.0, 0.0, upper1(n, CL), 0, n
    neff = w.sum() ** 2 / (w * w).sum()
    _, lo, hi = cp(p * neff, neff)
    return p, lo, hi, int(f.sum()), n


def boot(key, ev, f, w):
    """NBOOT bootstrap replicas over events of sum(w f) / sum(w); one generator per key, computed once per key"""
    ev = np.asarray(ev); f = np.asarray(f, bool); w = np.asarray(w, float)
    u, inv = np.unique(ev, return_inverse=True)
    num = np.bincount(inv, weights=w * f, minlength=len(u)); den = np.bincount(inv, weights=w, minlength=len(u))
    sig = hashlib.sha256(u.tobytes() + num.tobytes() + den.tobytes()).hexdigest()
    if key in BOOT:
        if BOOT[key][0] != sig:
            sys.exit(f"bootstrap key {key} reused for different entries")
        return BOOT[key][1]
    rng = np.random.default_rng(int(hashlib.sha256(key.encode()).hexdigest()[:16], 16))
    res = np.empty(NBOOT)
    for b in range(NBOOT):
        c = np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u))
        d = c @ den
        res[b] = (c @ num) / d if d > 0 else np.nan
    BOOT[key] = (sig, res)
    return res


def pctl(r, q):
    """q-th percentile of every replica (numpy's linear interpolation); infinite replicas sort last, and a percentile that
    reaches one is infinite (unbounded)"""
    if np.isfinite(r).all():
        return np.percentile(r, q)
    s = np.sort(np.where(np.isnan(r), np.inf, r))
    x = q / 100 * (len(s) - 1)
    i = int(np.floor(x)); t = x - i
    if t == 0 or i + 1 >= len(s):
        return s[i]
    a, b = s[i], s[i + 1]
    if not np.isfinite(b):
        return np.inf
    d = b - a
    return b - d * (1 - t) if t >= 0.5 else a + d * t


DATA_BOUND = "upper bound: data bound / simulation central value (no data entry)"
UNBOUNDED = "upper bound unbounded: more than 16% of the replicas have a simulation value of 0"


def bratio(kd, ks, a_ev, fa, b_ev, fb, wb):
    """data / simulation of the rate sum(w f) / sum(w) (data unweighted): central value and the 16-84% range of the ratio of
    the NBOOT replicas of the two sides, every replica kept (a replica whose simulation value is 0 counts as infinite).
    kd, ks: the bootstrap keys of the two sides. With no data entry the upper bound is the data's one-sided 68% bound divided
    by the simulation's central value. Returns (value, low, high, note)."""
    fa, fb, wb = np.asarray(fa, bool), np.asarray(fb, bool), np.asarray(wb, float)
    if len(fa) == 0 or len(fb) == 0:
        return np.nan, np.nan, np.nan, ""
    ps = np.average(fb, weights=wb)
    if ps <= 0:
        return np.nan, np.nan, np.nan, ""
    if not fa.any():
        return 0.0, 0.0, upper1(len(fa), CL) / ps, DATA_BOUND
    d, s_ = boot(kd, a_ev, fa, np.ones(len(fa))), boot(ks, b_ev, fb, wb)
    r = np.where(s_ > 0, d / np.where(s_ > 0, s_, 1), np.inf)
    lo, hi = pctl(r, 16), pctl(r, 84)
    return fa.mean() / ps, lo, hi, (UNBOUNDED if not np.isfinite(hi) else "")


def fmt(r, pct=True):
    p, lo, hi, k, n = r
    if n == 0 or p != p:
        return "—"
    s = 100 if pct else 1
    return f"{s * p:.2f} [{s * lo:.2f}, {s * hi:.2f}] ({k:,}/{n:,})"


def fr(r, d=4):
    if r[0] != r[0]:
        return "—"
    hi = "unbounded" if not np.isfinite(r[2]) else f"{r[2]:.{d}f}"
    return f"{r[0]:.{d}f} [{r[1]:.{d}f}, {hi}]" + (" (upper: data bound / simulation central value)" if len(r) > 3 and r[3] == DATA_BOUND else "")


def load(pat):
    fs = sorted(glob.glob(pat))
    return pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True) if fs else pd.DataFrame()


def evkey(df):
    return pd.factorize(df.run.astype(str) + ":" + df.lumi.astype(str) + ":" + df.event.astype(str))[0]


def pu_weights(dnpv, snpv, sgw):
    bins = np.arange(0, 101)
    hd, _ = np.histogram(np.clip(dnpv, 0, 99), bins)
    hs, _ = np.histogram(np.clip(snpv, 0, 99), bins, weights=np.sign(sgw))
    hd, hs = hd / max(hd.sum(), 1), hs / max(hs.sum(), 1e-12)
    r = np.where(hs > 0, hd / np.where(hs > 0, hs, 1), 0.0)
    return lambda npv: r[np.clip(np.asarray(npv, int), 0, 99)]


def main():
    ap = argparse.ArgumentParser()
    for a in ("--ana", "--export", "--vrows", "--pull", "--scan", "--csv", "--md"):
        ap.add_argument(a, required=True)
    ap.add_argument("--cal")
    ap.add_argument("--provenance")
    ap.add_argument("--muons-out")
    args = ap.parse_args()
    A_ = args.ana
    buf = io.StringIO()
    stdout, sys.stdout = sys.stdout, buf
    try:
        tables(args, A_)
    finally:
        sys.stdout = stdout
    same_quantity_check()
    open(args.md, "w").write(lead_ins(buf.getvalue()))
    pd.DataFrame(CSV).to_csv(args.csv, index=False)
    bad = [r for r in CSV if r["low"] == 0 and r["high"] == 0 and r["value"] == 0 and str(r["denominator"]) not in ("", "nan")]
    if bad:
        sys.exit(f"{len(bad)} rows with an interval [0, 0]")
    if args.provenance:
        files = sorted(set(glob.glob(os.path.join(A_, "*")) + glob.glob(os.path.join(args.export, "*")) + glob.glob(os.path.join(args.vrows, "*"))
                           + glob.glob(os.path.join(args.scan, "*")) + [args.pull] + ([args.cal] if args.cal else [])))
        sh = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
        c = subprocess.run(["git", "-C", HERE, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", HERE, "status", "--porcelain", "--", "."], capture_output=True, text=True).stdout.strip()
        json.dump({"commit": c + ("-dirty" if dirty else ""), "calibration": sh(args.cal) if args.cal else "not given",
                   "script": sh(os.path.abspath(__file__)), "csv": sh(args.csv), "inputs": {os.path.basename(p): sh(p) for p in files}},
                  open(args.provenance, "w"), indent=1)


# rows that hold the same quantity in two sections: (part, item, sample, selection, bin, quantity) pairs that must be equal
SAME = [(("N2", "window_scan_Jpsi", "Jpsi_ratio", "scaled_1", "nominal ownership", "sibling_false_removal_ratio"),
          ("A1", "ownership", "ratio", "nominal (a, b, c)", "all", "sibling_false_removal_Ours_ratio")),
         (("N2", "window_scan_Jpsi", "Jpsi_data", "scaled_1", "nominal ownership", "sibling_false_removal"),
          ("A1", "ownership", "data", "nominal (a, b, c)", "all", "sibling_false_removal_Ours")),
         (("N2", "window_scan_Jpsi", "Jpsi_simulation_w", "scaled_1", "nominal ownership", "sibling_false_removal"),
          ("A1", "ownership", "simulation_w", "nominal (a, b, c)", "all", "sibling_false_removal_Ours")),
         (("N2", "window_scan_Z", "Z_ratio", "scaled_1", "all", "removal_ratio"), ("A6", "weights", "ratio", "Z removal, all", "", "removal_Ours_ratio")),
         (("N2", "window_scan_Z", "Z_ratio", "scaled_1", "dsa_pt_10_20", "removal_ratio"),
          ("A6", "weights", "ratio", "Z removal, DSA pT 10-20 GeV", "", "removal_Ours_ratio")),
         (("N2", "window_scan_Z", "Z_data", "scaled_1", "all", "removal"), ("A6", "weights", "data", "Z removal, all", "", "removal_Ours")),
         (("N2", "window_scan_Z", "Z_simulation_w", "scaled_1", "all", "removal"), ("A6", "weights", "simulation_w", "Z removal, all", "", "removal_Ours")),
         (("A2", "distance_bins", "J/psi data", "", "0-5", "removed_by_j_Ours"),
          ("A1", "ownership_variants", "data", "(a), (b), (c), 0-5 cm", "all", "sibling_false_removal_Ours")),
         (("A2", "distance_bins", "J/psi simulation", "", "0-5", "removed_by_j_Ours"),
          ("A1", "ownership_variants", "simulation_w", "(a), (b), (c), 0-5 cm", "all", "sibling_false_removal_Ours"))]
for _m in ("Ours", "D1"):
    for _n, _o in (("data", "data"), ("simulation", "simulation_unw")):
        SAME.append((("A1", "nearer_counts", _n, "nearer to i than to j", "all", f"removed_by_j_{_m}"),
                     ("A1", "ownership", _o, "nearer to i than to j", "all", f"sibling_false_removal_{_m}")))


def lead_ins(md):
    """state the interval level in the lead-in of every table that prints an interval: appended to the paragraph before
    the table, or a paragraph of its own when the table follows a heading or another table"""
    L = md.split("\n")
    out_, i = [], 0
    while i < len(L):
        if L[i].startswith("|") and i + 1 < len(L) and L[i + 1].startswith("|---") and not (i > 0 and L[i - 1].startswith("|")):
            j = i + 2
            while j < len(L) and L[j].startswith("|"):
                j += 1
            has_iv = any("[" in r for r in L[i + 2:j])
            k = len(out_) - 1
            while k >= 0 and out_[k] == "":
                k -= 1
            if has_iv and not (k >= 0 and "68%" in out_[k]):
                if k >= 0 and out_[k] and not out_[k].startswith(("#", "|", "- ")):
                    t = out_[k].rstrip()
                    out_[k] = t[:-1] + " (intervals 68%):" if t.endswith(":") else t + " Intervals 68%."
                else:
                    out_ += ["Intervals 68%.", ""]
        out_.append(L[i])
        i += 1
    return "\n".join(out_)


def same_quantity_check():
    """fail the build when a quantity printed in two sections has two different numbers or intervals"""
    by = {(r["part"], r["item"], r["sample"], r["selection"], r["bin"], r["quantity"]): r for r in CSV}
    bad = []
    for a, b in SAME:
        if a not in by or b not in by:
            bad.append(f"missing row {a if a not in by else b}")
            continue
        x, y = by[a], by[b]
        for c in ("numerator", "denominator", "value", "low", "high"):
            u, v = x[c], y[c]
            try:
                eq = (float(u) == float(v)) or (np.isnan(float(u)) and np.isnan(float(v)))
            except (TypeError, ValueError):
                eq = str(u) == str(v)
            if not eq:
                bad.append(f"{a} {c}={u} against {b} {c}={v}")
    if bad:
        sys.exit("same quantity, different numbers:\n" + "\n".join(bad))


def tables(args, A_):
    V = {os.path.basename(f)[:-len("_vrows.parquet")]: f for f in glob.glob(os.path.join(args.vrows, "*_vrows.parquet"))}
    variants = [c[5:] for c in pd.read_parquet(V["TP1"]).columns if c.startswith("keep_")]
    print("# Link comparison: results\n")
    print("Cross-cleaning of DSA muons against PF muons, three ways: our rebuilt cut with geometric windows (ours, and the "
          "window variants W-noy, W-cms, calibrated W-cms), the hit-based reference (the AOD-level columns), and the "
          "arbitrated-identity links (D1, D2pp, D3; D0 = the displaced PAT muon's stored segment matches). Section codes and "
          "conventions are defined in the header of link_comparison/results_tables.py; intervals are 68% (Clopper-Pearson for "
          "independent entries, one-sided upper bound for 0 of n; 2000 bootstrap replicas over events for J/psi rates and the "
          "data/simulation ratios, every replica kept, the upper bound printed as unbounded when more than 16% of the replicas "
          "have a simulation value of 0; a ratio with no data entry is not a bootstrap: its upper bound is the data's one-sided "
          "68% bound divided by the simulation's central value, marked 'data bound / simulation central value'). A quantity "
          "printed in two sections has one interval. CSV column note: those two cases. "
          f"Per-DSA window variants: {', '.join(variants)}.\n")

    def vjoin(df, names, on_dsa="dsa", cols=None):
        """per-DSA decisions joined file by file (the simulation files share run:lumi:event keys)"""
        sc = "sample" if "sample" in df.columns else "tag"
        parts = []
        for n in names:
            d = df[df[sc] == n]
            if n not in V or len(d) == 0:
                continue
            v = pd.read_parquet(V[n], columns=cols).rename(columns={"dsa": on_dsa})
            parts.append(d.merge(v, on=["run", "lumi", "event", on_dsa], how="left", validate="many_to_one"))
        o = pd.concat(parts, ignore_index=True)
        if len(o) != int(df[sc].isin(names).sum()):
            sys.exit("vjoin: rows lost or duplicated")
        return o

    # ------------------------------------------------------------------ populations of the per-muon tables
    exp = args.export
    names_all = sorted({os.path.basename(f)[:-len("_muons.parquet")] for f in glob.glob(os.path.join(exp, "*_muons.parquet"))})
    bg_names = [n for n in names_all if n.rsplit("_", 1)[0] in BGS]
    mt = {}
    for n in names_all:
        m = pd.read_parquet(os.path.join(exp, f"{n}_muons.parquet")).rename(columns={c: "e_" + c for c in ["keep_Ours", "keep_Wnoy", "keep_Wcms"]})
        mt[n] = vjoin(m.rename(columns={"idx": "dsa"}), [n])
        for v in variants:
            mt[n]["keep_" + v] = mt[n]["keep_" + v].astype(bool)
        if not ((mt[n].e_keep_Ours.astype(bool) == mt[n].keep_Ours).all() and (mt[n].e_keep_Wnoy.astype(bool) == mt[n].keep_Wnoy).all()
                and (mt[n].e_keep_Wcms.astype(bool) == mt[n].keep_Wcms).all()):
            sys.exit(f"{n}: the variant scan and the method evaluation disagree on ours, W-noy or W-cms")
    cat = lambda names: pd.concat([mt[n] for n in names], ignore_index=True)
    pops = {"signal5": cat(SIGNAL), "T1000": cat(["T1000"]), "data3": cat(DATA3), "background": cat(bg_names)}

    # ================================================================== M
    print("## M. Methods per sample\n")
    print("Selected DSA muons (pt > 10 GeV, |eta| < 2.4, displaced ID, on both sides); agreement = same decision as the "
          "hit-based reference; truth (simulation): duplicate = matched to the generated muon of a good PF muon, distinct = "
          "matched to a generated muon no good PF muon is matched to; surviving = duplicates kept; kept near = kept with a "
          "good PF muon within dR < 0.4.\n")
    groups = [(t, [t]) for t in SIGNAL] + [("signal5", SIGNAL)] + [(f"signal, m(Zd) {k}", v) for k, v in MZD.items()] + [("T1000", ["T1000"])]
    groups += [(s, [n for n in bg_names if n.rsplit("_", 1)[0] == s]) for s in BGS] + [("background", bg_names)] + [(t, [t]) for t in DATA3] + [("data3", DATA3)]
    print("| sample | method | selected | agreement | duplicates removed | distinct kept | surviving duplicates | kept near (reference) |")
    print("|---|---|---|---|---|---|---|---|")
    for g, names in groups:
        m = cat(names)
        kr = m.keep_ref.astype(bool).values
        nr = m.near_ref.astype(bool).values
        sim = g not in DATA3 + ["data3"]
        for meth in METHODS:
            kv = kr if meth == "ref" else m["keep_" + meth].astype(bool).values
            nv = nr if meth == "ref" else (m["near_" + meth].astype(bool).values if f"near_{meth}" in m.columns else m.near_Ours.astype(bool).values)
            ag = int((kv == kr).sum())
            p, lo, hi = cp(ag, len(m))
            out("M", "methods", g, meth, "", "agreement", ag, len(m), p, lo, hi)
            out("M", "methods", g, meth, "", "reference_removes_method_keeps", int((~kr & kv).sum()), len(m), (~kr & kv).mean())
            out("M", "methods", g, meth, "", "reference_keeps_method_removes", int((kr & ~kv).sum()), len(m), (kr & ~kv).mean())
            kn, knr = int((kv & nv).sum()), int((kr & nr).sum())
            out("M", "methods", g, meth, "", "kept_near", kn, "", kn)
            out("M", "methods", g, meth, "", "kept_near_reference", knr, "", knr)
            cells = [f"{len(m):,}", f"{100 * p:.2f}% ({ag:,})"]
            if sim:
                dup, dist = m.truth.values == 0, m.truth.values == 1
                c_ = (int((dup & ~kv).sum()), int(dup.sum()), int((dist & kv).sum()), int(dist.sum()), int((dup & kv).sum()))
                for q, k, n in (("duplicates_removed", c_[0], c_[1]), ("distinct_kept", c_[2], c_[3]), ("surviving_duplicates", c_[4], c_[1])):
                    p2, l2, h2 = cp(k, n)
                    out("M", "methods", g, meth, "", q, k, n, p2, l2, h2)
                cells += [f"{c_[0]:,}/{c_[1]:,}", f"{c_[2]:,}/{c_[3]:,}", f"{c_[4]:,}"]
            else:
                cells += ["", "", ""]
            cells.append(f"{kn:,} ({knr:,})")
            print(f"| {g} | {MNAME[meth]} | " + " | ".join(cells) + " |")
    print()

    # ================================================================== W
    from window_scan import KS, FAMILIES
    print("## W. Window-size scan on the frozen-test files and the background pairs\n")
    print("Our cut with the windows scaled by k (scaled: 3k s x 5k s cm, s = max(1, 20 GeV / pT); x only: 3k s, no y cut; "
          "fixed: 3k x 5k cm); k = 1 of the scaled family is ours.\n")
    sc = {}
    for g in ("signal5", "T1000", "background", "data3"):
        m = pops[g]
        parts = []
        for n in sorted(set(m.tag)):
            r = pd.read_parquet(os.path.join(args.scan, f"{n}_rows.parquet"))
            parts.append(m[m.tag == n].merge(r, on=["run", "lumi", "event", "dsa"], how="left", validate="one_to_one"))
        sc[g] = pd.concat(parts, ignore_index=True)
        if sc[g]["keep_scaled_1"].isna().any() or not (sc[g]["keep_scaled_1"].astype(bool) == sc[g].keep_Ours).all():
            sys.exit(f"W {g}: scaled k = 1 does not equal ours")
    print("| family | k | signal 5: agreement, dup. removed / 998, distinct kept / 524 | T1000: agreement, dup. removed, distinct kept | "
          "background: agreement, dup. removed, distinct kept, surviving | data 3: agreement, kept near (reference) |")
    print("|---|---|---|---|---|---|")
    for fam in FAMILIES:
        for k in KS:
            c = f"keep_{fam}_{k:g}"
            cells = []
            for g in ("signal5", "T1000", "background", "data3"):
                m = sc[g]; kv = m[c].astype(bool).values; kr = m.keep_ref.astype(bool).values
                ag = int((kv == kr).sum())
                p, lo, hi = cp(ag, len(m))
                out("W", "window_scan", g, f"{fam}_{k:g}", "", "agreement", ag, len(m), p, lo, hi)
                if g == "data3":
                    kn, knr = int((kv & m.near_Ours.astype(bool)).sum()), int((kr & m.near_ref.astype(bool)).sum())
                    out("W", "window_scan", g, f"{fam}_{k:g}", "", "kept_near", kn, "", kn)
                    out("W", "window_scan", g, f"{fam}_{k:g}", "", "kept_near_reference", knr, "", knr)
                    cells.append(f"{100 * p:.2f}%, {kn:,} ({knr:,})")
                else:
                    dup, dist = m.truth.values == 0, m.truth.values == 1
                    c_ = (int((dup & ~kv).sum()), int(dup.sum()), int((dist & kv).sum()), int(dist.sum()), int((dup & kv).sum()))
                    for q, kk, nn in (("duplicates_removed", c_[0], c_[1]), ("distinct_kept", c_[2], c_[3]), ("surviving_duplicates", c_[4], c_[1])):
                        p2, l2, h2 = cp(kk, nn)
                        out("W", "window_scan", g, f"{fam}_{k:g}", "", q, kk, nn, p2, l2, h2)
                    cells.append(f"{100 * p:.2f}%, {c_[0]:,}, {c_[2]:,}" + (f", {c_[4]:,}" if g == "background" else ""))
            print(f"| {fam} | {k:g} | " + " | ".join(cells) + " |")
    print()

    # ------------------------------------------------------------------ Z
    zD, zS = load(os.path.join(A_, "Data_*_z5.parquet")), load(os.path.join(A_, "DY_*_z5.parquet"))
    zfiles = {"data": sorted(set(zD["sample"])), "simulation": sorted(set(zS["sample"]))}
    win = lambda z: (z.mass > 81) & (z.mass < 101)
    zw = {"data": zD[zD.os & win(zD)].copy(), "simulation": zS[zS.os & win(zS)].copy()}
    ed = zw["data"].drop_duplicates(["run", "lumi", "event"]); es = zw["simulation"].drop_duplicates(["run", "lumi", "event"])
    puZ = pu_weights(ed.npv.values, es.npv.values, es.genWeight.values)
    for n, z in zw.items():
        z["w"] = 1.0 if n == "data" else np.sign(z.genWeight.values) * puZ(z.npv.values)
        z["ev"] = evkey(z)
    zp = {n: vjoin(z[z.dsa >= 0], zfiles[n]) for n, z in zw.items()}
    for n, z in zp.items():
        if z["keep_Ours"].isna().any():
            sys.exit(f"Z {n}: probe DSA muons without decisions")
        for v in variants:
            z["keep_" + v] = z["keep_" + v].astype(bool)
            z["rem_" + v] = ~z["keep_" + v]

    def zrate(n, mask, flag, weighted):
        z = zp[n][mask(zp[n])] if mask is not None else zp[n]
        return wrate(z[flag].values, z.w.values if weighted else np.ones(len(z)))

    def zratio(key, flag, mask=None, weighted=True):
        a = zp["data"][mask(zp["data"])] if mask is not None else zp["data"]
        b = zp["simulation"][mask(zp["simulation"])] if mask is not None else zp["simulation"]
        wb = b.w.values if weighted else np.ones(len(b))
        return bratio(key + "|data", key + "|simulation", a.ev, a[flag].values, b.ev, b[flag].values, wb)

    # ------------------------------------------------------------------ J/psi
    jD, jS = load(os.path.join(A_, "Data_*_jpsi5.parquet")), load(os.path.join(A_, "Jpsi_*_jpsi5.parquet"))
    jfiles = {"data": sorted(set(jD["sample"])), "simulation": sorted(set(jS["sample"]))}
    J = {}
    for n, j in (("data", jD), ("simulation", jS)):
        j = j[(j.mass > 2.9) & (j.mass < 3.3) & (j.pt_i > 10) & (j.pt_j > 10) & (j.dsa >= 0)]
        j = vjoin(j[j.dsa_pt > 10].copy(), jfiles[n])
        for v in [v for v in variants if f"slotidx_{v}_0" in j.columns]:
            j[f"byj_{v}"] = np.zeros(len(j), bool)
            j[f"withi_{v}"] = np.zeros(len(j), bool)
            for k in range(5):
                si = j[f"slotidx_{v}_{k}"].values
                j[f"byj_{v}"] |= (si == j.j.values) & j[f"slotfail_{v}_{k}"].astype(bool).values
                j[f"withi_{v}"] |= (si == j.i.values) & (j[f"slotn_{v}_{k}"].values >= 1)
        j["byj_D1"] = (j.nArb > 0) & (j.arb_shared_j / j.nArb.where(j.nArb > 0, 1) > 0.49)
        j["ev"] = evkey(j)
        J[n] = j
    edJ, esJ = J["data"].drop_duplicates(["run", "lumi", "event"]), J["simulation"].drop_duplicates(["run", "lumi", "event"])
    puJ = pu_weights(edJ.npv.values, esJ.npv.values, esJ.genWeight.values)
    J["data"]["w"] = 1.0
    J["simulation"]["w"] = np.sign(J["simulation"].genWeight.values) * puJ(J["simulation"].npv.values)
    jvars = [v for v in ("Ours", "Wnoy", "Wcms", "Wcms_cal", "Wnoy_noz", "Wcms_noz") if f"byj_{v}" in J["data"].columns] + ["D1"]

    def jrate(key, n, mask, flag, weighted=False):
        j = J[n][mask(J[n])]
        if len(j) == 0:
            return (np.nan, np.nan, np.nan, 0, 0)
        w = j.w.values if weighted else np.ones(len(j))
        f = j[flag].astype(bool).values
        p = (w * f).sum() / w.sum()
        if not f.any():
            return 0.0, 0.0, upper1(len(j), CL), 0, len(j)
        b = boot(key, j.ev, f, w)
        return p, np.nanpercentile(b, 16), np.nanpercentile(b, 84), int(f.sum()), len(j)

    def jratio(key, mask, flag):
        a, b = J["data"][mask(J["data"])], J["simulation"][mask(J["simulation"])]
        return bratio(key + "|data", key + "|simulation_w", a.ev, a[flag].astype(bool).values, b.ev, b[flag].astype(bool).values, b.w.values)

    print("## Samples of the control channels\n")
    for n in ("data", "simulation"):
        print(f"- Z {n}: files {len(zfiles[n])}, opposite-charge window pairs {len(zw[n]):,}, with a probe DSA muon {len(zp[n]):,}; "
              f"J/psi {n}: files {len(jfiles[n])}, entries before the ownership requirements {len(J[n]):,} from {J[n].ev.nunique():,} events")
    print()

    # ================================================================== A1
    print("## A1. J/psi: ownership of the DSA muon and the sibling false-removal rate\n")
    print("Data: all opposite-sign pairs in 2.9-3.3 GeV, no sideband subtraction; simulation: prompt J/psi only.\n")
    near = lambda j: j.dr_dsa_i < j.dr_dsa_j
    pr = lambda j: (j.ptratio > 0.67) & (j.ptratio < 1.5)
    reqA = lambda j: j.withi_Ours | (j.dro_dsa_i < 0.1)
    reqAm = lambda j: (j.arb_shared_i >= 1) | (j.dro_dsa_i < 0.1)
    reqC = lambda j: j.dr_dsa_i < 0.5 * j.dr_dsa_j
    defs = {"nominal (a, b, c)": lambda j: reqA(j) & pr(j) & reqC(j), "without (a)": lambda j: pr(j) & reqC(j),
            "without (b)": lambda j: reqA(j) & reqC(j), "without (c)": lambda j: reqA(j) & pr(j),
            "nearer to i than to j": near}
    S_ = "nearer to i than to j"
    print(f"DSA muon taken as the one nearest to i at the vertex ({S_}): removals by j of ours, and where they sit.\n")
    print("| quantity | data | simulation |")
    print("|---|---|---|")
    for lab, m_ in (("all", lambda j: np.ones(len(j), bool)), ("station_dist > 100 cm", lambda j: j.station_dist > 100),
                    ("|eta_DSA| <= 1.2", lambda j: j.dsa_eta.abs() <= 1.2), ("|eta_DSA| > 1.2", lambda j: j.dsa_eta.abs() > 1.2),
                    ("0.67 < pT(DSA)/pT(i) < 1.5", pr)):
        cells = []
        for n in ("data", "simulation"):
            # 'all' is the ownership row "nearer to i than to j" of the same method: same entries, same bootstrap
            kb = (key_of("A1", "ownership", S_, "all", "sibling_false_removal_Ours") + ("|data" if n == "data" else "|simulation_unw")) \
                if lab == "all" else key_of("A1", "nearer_counts", n, S_, lab, "removed_by_j_Ours")
            r = jrate(kb, n, (lambda m_: lambda j: near(j) & m_(j))(m_), "byj_Ours")
            out("A1", "nearer_counts", n, S_, lab, "removed_by_j_Ours", r[3], r[4], r[0], r[1], r[2])
            cells.append(f"{r[3]:,}/{r[4]:,}")
        print(f"| removed by j, {lab} | {cells[0]} | {cells[1]} |")
    cells = []
    for n in ("data", "simulation"):
        kb = key_of("A1", "ownership", S_, "all", "sibling_false_removal_D1") + ("|data" if n == "data" else "|simulation_unw")
        r = jrate(kb, n, near, "byj_D1")
        out("A1", "nearer_counts", n, S_, "all", "removed_by_j_D1", r[3], r[4], r[0], r[1], r[2])
        cells.append(f"{r[3]:,}/{r[4]:,}")
    print(f"| removed by j through the segment identity D1, all | {cells[0]} | {cells[1]} |")
    cells = []
    for n in ("data", "simulation"):
        r = J[n][near(J[n]) & J[n].byj_Ours]
        out("A1", "nearer_counts", n, S_, "removed by j", "median_ptratio", "", len(r), r.ptratio.median())
        out("A1", "nearer_counts", n, S_, "removed by j", "ptratio_above_1.5", int((r.ptratio > 1.5).sum()), len(r), (r.ptratio > 1.5).mean())
        cells.append(f"{r.ptratio.median():.2f}, {int((r.ptratio > 1.5).sum())} of {len(r)}")
    print(f"| removed by j: median pT(DSA)/pT(i), above 1.5 | {cells[0]} | {cells[1]} |\n")
    print(f"Removed by j ({S_}): arbitrated shared counts of the DSA's displaced PAT muon\n")
    print("| sample | removed | j fraction > 0.49 and 0 shared with i | 0 shared with i | i has another selected DSA within 0.2 | median nArb |")
    print("|---|---|---|---|---|---|")
    for n in ("data", "simulation"):
        r = J[n][near(J[n]) & J[n].byj_Ours]
        jf = (r.nArb > 0) & (r.arb_shared_j / r.nArb.where(r.nArb > 0, 1) > 0.49)
        a_, b_, c_ = int((jf & (r.arb_shared_i == 0)).sum()), int((r.arb_shared_i == 0).sum()), int((r.n_sel_dsa_i > 1).sum())
        print(f"| {n} | {len(r)} | {a_} | {b_} | {c_} | {r.nArb.median():.0f} |")
        for q, v in (("removed", len(r)), ("jfrac_gt_0.49_and_0_with_i", a_), ("0_with_i", b_), ("other_selected_DSA_of_i", c_)):
            out("A1", "removed_rows", n, S_, "", q, v, "", v)
    print()
    print("Ownership: (a) at least one segment shared with i under our counting, or outer-direction dR(DSA, i) < 0.1; (b) 0.67 < "
          "pT(DSA)/pT(i) < 1.5; (c) dR(DSA, i) < 0.5 dR(DSA, j) at the vertex. Sibling false-removal rate (%), data / simulation "
          "(weighted; unweighted alongside), and the ratio.\n")
    print("| ownership | method | data | simulation | simulation, unweighted | data / simulation |")
    print("|---|---|---|---|---|---|")
    for dn, dm in defs.items():
        for v in jvars:
            f = f"byj_{v}"
            kb = key_of("A1", "ownership", dn, "all", f"sibling_false_removal_{v}")
            a_ = jrate(kb + "|data", "data", dm, f)
            b_ = jrate(kb + "|simulation_w", "simulation", dm, f, True)
            c_ = jrate(kb + "|simulation_unw", "simulation", dm, f, False)
            rr = jratio(kb, dm, f)
            print(f"| {dn} | {v} | {fmt(a_)} | {fmt(b_)} | {fmt(c_)} | {fr(rr, 2)} |")
            for nm, r in (("data", a_), ("simulation_w", b_), ("simulation_unw", c_)):
                out("A1", "ownership", nm, dn, "all", f"sibling_false_removal_{v}", r[3], r[4], r[0], r[1], r[2])
            out("A1", "ownership", "ratio", dn, "all", f"sibling_false_removal_{v}_ratio", "", "", rr[0], rr[1], rr[2], rr[3])
    print()
    print("Requirement (a) without our windows: arbitrated shared count with i >= 1 or outer dR(DSA, i) < 0.1 (method-independent). "
          "Ratio data / simulation (weighted) of ours' sibling false-removal rate for each ownership:\n")
    od = {"(a), (b), (c)": defs["nominal (a, b, c)"], "(a) method-independent, (b), (c)": lambda j: reqAm(j) & pr(j) & reqC(j),
          "without (a)": defs["without (a)"], "without (b)": defs["without (b)"], "without (c)": defs["without (c)"],
          "(a), (b), (c), 0-5 cm": lambda j: defs["nominal (a, b, c)"](j) & (j.dist_dsa_j < 5),
          "(a) method-independent, (b), (c), 0-5 cm": lambda j: reqAm(j) & pr(j) & reqC(j) & (j.dist_dsa_j < 5)}
    print("| ownership | data | simulation | data / simulation |")
    print("|---|---|---|---|")
    for dn, dm in od.items():
        kb = key_of("A1", "ownership", "nominal (a, b, c)", "all", "sibling_false_removal_Ours") if dn == "(a), (b), (c)" else \
            key_of("A1", "ownership", dn, "all", "sibling_false_removal_Ours") if dn.startswith("without") else \
            key_of("A1", "ownership_variants", dn, "all", "sibling_false_removal_Ours")
        a_, b_ = jrate(kb + "|data", "data", dm, "byj_Ours"), jrate(kb + "|simulation_w", "simulation", dm, "byj_Ours", True)
        rr = jratio(kb, dm, "byj_Ours")
        print(f"| {dn} | {fmt(a_)} | {fmt(b_)} | {fr(rr, 2)} |")
        for nm, r in (("data", a_), ("simulation_w", b_)):
            out("A1", "ownership_variants", nm, dn, "all", "sibling_false_removal_Ours", r[3], r[4], r[0], r[1], r[2])
        out("A1", "ownership_variants", "ratio", dn, "all", "sibling_false_removal_Ours_ratio", "", "", rr[0], rr[1], rr[2], rr[3])
    print()
    print("Nominal ownership, by |eta_DSA| and the distance of i and j at their first common station (station_dist):\n")
    print("| |eta_DSA| | station_dist [cm] | method | data | simulation | data / simulation |")
    print("|---|---|---|---|---|---|")
    for el, em in (("<= 1.2", lambda j: j.dsa_eta.abs() <= 1.2), ("> 1.2", lambda j: j.dsa_eta.abs() > 1.2)):
        for sl, sm in (("< 30", lambda j: j.station_dist < 30), ("30-100", lambda j: (j.station_dist >= 30) & (j.station_dist < 100)),
                       ("> 100", lambda j: j.station_dist >= 100)):
            m = (lambda em, sm: lambda j: defs["nominal (a, b, c)"](j) & em(j) & sm(j))(em, sm)
            for v in ("Ours", "Wcms", "D1"):
                f = f"byj_{v}"
                kb = key_of("A1", "eta_x_dist", "nominal (a, b, c)", f"eta {el}, dist {sl}", f"sibling_false_removal_{v}")
                a_, b_ = jrate(kb + "|data", "data", m, f), jrate(kb + "|simulation_w", "simulation", m, f, True)
                rr = jratio(kb, m, f)
                print(f"| {el} | {sl} | {v} | {fmt(a_)} | {fmt(b_)} | {fr(rr, 2)} |")
                for nm, r in (("data", a_), ("simulation_w", b_)):
                    out("A1", "eta_x_dist", nm, "nominal (a, b, c)", f"eta {el}, dist {sl}", f"sibling_false_removal_{v}", r[3], r[4], r[0], r[1], r[2])
                out("A1", "eta_x_dist", "ratio", "nominal (a, b, c)", f"eta {el}, dist {sl}", f"sibling_false_removal_{v}_ratio", "", "", rr[0], rr[1], rr[2], rr[3])
    print()

    # ================================================================== A2
    print("## A2. J/psi against signal: distance to the other muon\n")
    sd = J["data"][near(J["data"])].station_dist
    out("A2", "station_dist_summary", "jpsi_data", S_, "", "fraction_below_30cm", int((sd < 30).sum()), int(sd.notna().sum()), (sd < 30).sum() / sd.notna().sum())
    out("A2", "station_dist_summary", "jpsi_data", S_, "", "entries_below_11cm", int((sd < 11).sum()), int(sd.notna().sum()), int((sd < 11).sum()))
    out("A2", "station_dist_summary", "jpsi_data", S_, "", "median_cm", "", int(sd.notna().sum()), sd.median())
    print(f"J/psi data ({S_}): distance of i and j at their first common station below 30 cm for {100 * (sd < 30).sum() / sd.notna().sum():.1f}% "
          f"of the entries, below 11 cm for {int((sd < 11).sum())}, median {sd.median():.0f} cm.\n")
    sib = load(os.path.join(A_, "*_sib5.parquet"))
    sig = {}
    for k_, tags in (("signal5", SIGNAL), ("T1000", ["T1000"])):
        s = sib[sib.tag.isin(tags) & (sib.truth == 1)].copy()
        s = vjoin(s.rename(columns={"idx": "dsa"}), sorted(set(s.tag)))
        s["byj_Ours"] = False
        for k in range(5):
            s["byj_Ours"] |= (s[f"slotidx_Ours_{k}"].values == s.j.values) & s[f"slotfail_Ours_{k}"].astype(bool).values
        sig[k_] = s.merge(pd.concat([mt[t][["tag", "run", "lumi", "event", "dsa", "keep_ref", "keep_D1", "keep_D2pp_0.1"]] for t in tags]),
                          on=["tag", "run", "lumi", "event", "dsa"], how="left", validate="many_to_one")
    DE = [0, 5, 10, 20, 30, 50, 100, 200, np.inf]
    nomJ = defs["nominal (a, b, c)"]
    print("Distance at the first station both cross between the propagated DSA track and PF muon j's segment (same definition for "
          "all samples). J/psi: nominal ownership (a, b, c), simulation weighted, bootstrap intervals; signal: truth-distinct "
          "selected DSA muons and the good PF muon of their generated sibling, Clopper-Pearson. Entries and removed-by-j rate of "
          "ours (%):\n")
    print("| distance [cm] | J/psi data | J/psi simulation | signal, five collimated files | T1000 |")
    print("|---|---|---|---|---|")
    overlap = []
    for lo, hi in zip(DE[:-1], DE[1:]):
        m = (lambda lo, hi: lambda j: nomJ(j) & (j.dist_dsa_j >= lo) & (j.dist_dsa_j < hi))(lo, hi)
        cells, ns = [], []
        for n in ("data", "simulation"):
            kb = key_of("A2", "distance_bins", f"J/psi {n}", "", f"{lo}-{hi}", "removed_by_j_Ours") if (lo, hi) != (0, 5) else \
                key_of("A1", "ownership_variants", "(a), (b), (c), 0-5 cm", "all", "sibling_false_removal_Ours") + ("|data" if n == "data" else "|simulation_w")
            r = jrate(kb, n, m, "byj_Ours", n == "simulation")
            ns.append(r[4])
            cells.append(f"{r[4]:,}: {100 * r[0]:.1f}% [{100 * r[1]:.1f}, {100 * r[2]:.1f}]" if r[4] else "0")
            out("A2", "distance_bins", f"J/psi {n}", "", f"{lo}-{hi}", "removed_by_j_Ours", r[3], r[4], r[0], r[1], r[2])
        for n in ("signal5", "T1000"):
            df = sig[n]
            mm = (df.dist_dsa_j >= lo) & (df.dist_dsa_j < hi)
            k, nn = int(df.byj_Ours[mm].sum()), int(mm.sum())
            ns.append(nn)
            p, l_, h_ = cp(k, nn)
            cells.append(f"{nn:,}: {100 * p:.1f}% [{100 * l_:.1f}, {100 * h_:.1f}]" if nn else "0")
            out("A2", "distance_bins", n, "", f"{lo}-{hi}", "removed_by_j_Ours", k, nn, p, l_, h_)
        if ns[0] >= 10 and (ns[2] >= 10 or ns[3] >= 10):
            overlap.append(f"{lo:g}-{hi:g}")
        print(f"| {lo:g}-{hi:g} | " + " | ".join(cells) + " |")
    print(f"\nBins with at least 10 J/psi data entries and 10 signal entries: {', '.join(overlap) if overlap else 'none'}.\n")
    print("Truth-distinct signal DSA muons at 0-5 cm from their sibling's PF muon: removed by the reference, by ours, by both:\n")
    print("| sample | entries | reference only | ours only | both | neither |")
    print("|---|---|---|---|---|---|")
    for n in ("signal5", "T1000"):
        df = sig[n][sig[n].dist_dsa_j < 5].drop_duplicates(["tag", "run", "lumi", "event", "dsa"])
        rr_, ro_ = ~df.keep_ref.astype(bool), ~df.keep_Ours.astype(bool)
        c_ = {"reference_only": int((rr_ & ~ro_).sum()), "ours_only": int((~rr_ & ro_).sum()), "both": int((rr_ & ro_).sum()), "neither": int((~rr_ & ~ro_).sum())}
        for q, v in c_.items():
            out("A2", "distinct_0_5cm_removal", n, "", "0-5", q, v, len(df), v / max(len(df), 1))
        print(f"| {n} | {len(df)} | {c_['reference_only']} | {c_['ours_only']} | {c_['both']} | {c_['neither']} |")
    print()

    # ================================================================== A3
    print("## A3. Z: probes without a segment match, and the surviving-duplicate rate\n")
    tot = {n: (int(z.keep_Ours.sum()), int((z.keep_Ours & (z.probe_has_segmatch == 0)).sum()), int((z.probe_has_segmatch == 0).sum()), len(z)) for n, z in zp.items()}
    hm = {n: zrate(n, lambda z: z.probe_has_segmatch == 1, "rem_Ours", n == "simulation") for n in zp}
    print("| quantity | data | simulation |")
    print("|---|---|---|")
    print(f"| probe DSA muons kept by ours; of them, probe PF muon without any DT/CSC segment match | {tot['data'][1]} of {tot['data'][0]} | {tot['simulation'][1]} of {tot['simulation'][0]} |")
    print(f"| probes without a segment match / probes | {100 * tot['data'][2] / tot['data'][3]:.2f}% | {100 * tot['simulation'][2] / tot['simulation'][3]:.2f}% |")
    print(f"| removal by ours, probes with at least one match (simulation weighted) | {fmt(hm['data'])} | {fmt(hm['simulation'])} |")
    for n in zp:
        out("A3", "classes", n, "unweighted", "", "failures", tot[n][0], tot[n][3], tot[n][0] / tot[n][3])
        out("A3", "classes", n, "unweighted", "", "failures_no_segmatch", tot[n][1], tot[n][0], tot[n][1] / max(tot[n][0], 1))
        out("A3", "classes", n, "unweighted", "", "no_segmatch_probes", tot[n][2], tot[n][3], tot[n][2] / tot[n][3])
        r = hm[n]
        out("A3", "classes", n + ("_w" if n == "simulation" else ""), "at least one match", "", "removal_Ours", r[3], r[4], r[0], r[1], r[2])
    print()
    sv = {n: zrate(n, None, "keep_Ours", n == "simulation") for n in zp}
    svu = zrate("simulation", None, "keep_Ours", False)
    ratio = zratio(key_of("A3", "surviving", "ratio", "", "", "surviving_rate_ratio"), "keep_Ours")
    print(f"Surviving-duplicate rate (probe DSA muon kept by ours): data {fmt(sv['data'])}, simulation weighted {fmt(sv['simulation'])}, "
          f"unweighted {fmt(svu)}; data / simulation {fr(ratio, 2)}.\n")
    out("A3", "surviving", "data", "", "", "surviving_rate", sv["data"][3], sv["data"][4], sv["data"][0], sv["data"][1], sv["data"][2])
    out("A3", "surviving", "simulation_w", "", "", "surviving_rate", sv["simulation"][3], sv["simulation"][4], sv["simulation"][0], sv["simulation"][1], sv["simulation"][2])
    out("A3", "surviving", "simulation_unw", "", "", "surviving_rate", svu[3], svu[4], svu[0], svu[1], svu[2])
    out("A3", "surviving", "ratio", "", "", "surviving_rate_ratio", "", "", ratio[0], ratio[1], ratio[2], ratio[3])
    print("Removal efficiency by class and DSA pT (%), simulation weighted:\n")
    print("| class | DSA pT [GeV] | data | simulation | data / simulation |")
    print("|---|---|---|---|---|")
    for cl, cm in (("no segment match", lambda z: z.probe_has_segmatch == 0), ("at least one match", lambda z: z.probe_has_segmatch == 1)):
        for lo, hi in list(zip(PT[:-1], PT[1:])) + [(10, np.inf)]:
            m = (lambda cm, lo, hi: lambda z: cm(z) & (z.dsa_pt >= lo) & (z.dsa_pt < hi))(cm, lo, hi)
            lab = "all" if (lo, hi) == (10, np.inf) else (f"{lo:g}-{hi:g}" if np.isfinite(hi) else f"> {lo:g}")
            a_, b_ = zrate("data", m, "rem_Ours", False), zrate("simulation", m, "rem_Ours", True)
            r_ = zratio(key_of("A3", "eff_by_class", "ratio", cl, lab, "removal_Ours_ratio"), "rem_Ours", m)
            print(f"| {cl} | {lab} | {fmt(a_)} | {fmt(b_)} | {fr(r_)} |")
            for nm, r in (("data", a_), ("simulation_w", b_)):
                out("A3", "eff_by_class", nm, cl, lab, "removal_Ours", r[3], r[4], r[0], r[1], r[2])
            out("A3", "eff_by_class", "ratio", cl, lab, "removal_Ours_ratio", "", "", r_[0], r_[1], r_[2], r_[3])
    print()
    print("Signal: fraction of truth duplicates whose good PF muon has no DT/CSC segment match, by generated Lxy [cm]:\n")
    print("| Lxy | five collimated files | T1000 |")
    print("|---|---|---|")
    for lo, hi in zip(LXY[:-1], LXY[1:]):
        cells = []
        for k_, tags in (("signal5", SIGNAL), ("T1000", ["T1000"])):
            s = sib[sib.tag.isin(tags) & (sib.truth == 0) & sib.j_has_segmatch.notna()]
            mm = (s.gen_lxy >= lo) & (s.gen_lxy < hi)
            k, nn = int((s.j_has_segmatch[mm] == 0).sum()), int(mm.sum())
            p, l_, h_ = cp(k, nn)
            cells.append(f"{k}/{nn} = {100 * p:.1f}%" if nn else "—")
            out("A3", "signal_no_match_vs_lxy", k_, "", f"{lo}-{hi}", "no_segmatch_fraction", k, nn, p, l_, h_)
        print(f"| {lo:g}-{hi:g} | " + " | ".join(cells) + " |")
    print()

    # ================================================================== A4
    print("## A4. Z: the DSA muon's distance and pT relative to the probe\n")
    d_, s_ = zp["data"], zp["simulation"]
    q = {"dr_median_data": d_.dsa_dr.median(), "dr_median_sim": s_.dsa_dr.median(), "dr_above_0.1_pct_data": 100 * (d_.dsa_dr > 0.1).mean(),
         "dr_above_0.1_pct_sim": 100 * (s_.dsa_dr > 0.1).mean(), "ptratio_q16_data": d_.dsa_ptratio.quantile(0.16), "ptratio_q84_data": d_.dsa_ptratio.quantile(0.84),
         "ptratio_q16_sim": s_.dsa_ptratio.quantile(0.16), "ptratio_q84_sim": s_.dsa_ptratio.quantile(0.84)}
    print(f"dR(DSA, probe) median {q['dr_median_data']:.4f} (data) vs {q['dr_median_sim']:.4f} (simulation), above 0.1: "
          f"{q['dr_above_0.1_pct_data']:.1f}% vs {q['dr_above_0.1_pct_sim']:.1f}%; pT(DSA)/pT(probe) 16-84%: [{q['ptratio_q16_data']:.2f}, "
          f"{q['ptratio_q84_data']:.2f}] vs [{q['ptratio_q16_sim']:.2f}, {q['ptratio_q84_sim']:.2f}] (simulation unweighted).\n")
    for nm, v in q.items():
        out("A4", "dsa_quality_summary", "", "", "", nm, "", "", v)
    print("| variable | bin | data | simulation | data / simulation |")
    print("|---|---|---|---|---|")
    for var, edges in (("dsa_dr", [0, 0.01, 0.02, 0.05, 0.1, 0.2]), ("dsa_ptratio", [0, 0.66, 0.8, 0.9, 1.1, 1.2, 1.4, np.inf])):
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (lambda var, lo, hi: lambda z: (z[var] >= lo) & (z[var] < hi))(var, lo, hi)
            a_, b_ = zrate("data", m, "rem_Ours", False), zrate("simulation", m, "rem_Ours", True)
            r_ = zratio(key_of("A4", "eff_bins", "ratio", var, f"{lo}-{hi}", "removal_Ours_ratio"), "rem_Ours", m)
            print(f"| {var} | {lo:g}-{hi:g} | {fmt(a_)} | {fmt(b_)} | {fr(r_)} |")
            for nm, r in (("data", a_), ("simulation_w", b_)):
                out("A4", "eff_bins", nm, var, f"{lo}-{hi}", "removal_Ours", r[3], r[4], r[0], r[1], r[2])
            out("A4", "eff_bins", "ratio", var, f"{lo}-{hi}", "removal_Ours_ratio", "", "", r_[0], r_[1], r_[2], r_[3])
    e = [0, 0.01, 0.02, 0.05, 0.1, 0.2]
    hd = np.histogram(d_.dsa_dr, e)[0] / len(d_)
    hs = np.histogram(s_.dsa_dr, e, weights=s_.w)[0] / s_.w.sum()
    rw = np.where(hd > 0, hs / np.where(hd > 0, hd, 1), 0)[np.clip(np.digitize(d_.dsa_dr, e) - 1, 0, len(e) - 2)]
    effd_rw, effs = np.average(d_.rem_Ours, weights=rw), np.average(s_.rem_Ours, weights=s_.w)
    r0 = d_.rem_Ours.mean() / effs
    print(f"\nData reweighted to the simulation's dR(DSA, probe) shape: efficiency {100 * effd_rw:.2f}% (unreweighted "
          f"{100 * d_.rem_Ours.mean():.2f}%), ratio {effd_rw / effs:.4f} (unreweighted {r0:.4f}).\n")
    out("A4", "reweighted", "", "", "", "ratio_unreweighted", "", "", r0)
    out("A4", "reweighted", "", "", "", "ratio_data_reweighted_to_sim_dr", "", "", effd_rw / effs)

    # ================================================================== A5
    print("## A5. Window variants: W-cms pull widths and calibration, DT segments with a z projection only\n")
    print("Pull width (1.4826 MAD) of segments passing our windows on Z duplicates, and the calibration (pull_calib.py):\n")
    print(open(args.pull).read())
    vinfo = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(args.vrows, "*_vinfo.json")))]
    zl, zc = sum(v["zonly_rows_live"] for v in vinfo), sum(v["zonly_rows_counted_by_Wnoy_not_by_Ours"] for v in vinfo)
    sr = sum(v["segment_rows"] for v in vinfo)
    print(f"DT segment rows with a z projection only, all {len(vinfo)} files: live {zl:,} of {sr:,} segment rows; counted by W-noy "
          f"and failing our y cut: {zc:,}.\n")
    out("A5", "zonly", "all_files", "", "", "zonly_rows_live", zl, sr, zl / sr)
    out("A5", "zonly", "all_files", "", "", "zonly_rows_counted_by_Wnoy_not_by_Ours", zc, sr, zc / sr)
    print("| variant | signal 5: dup. removed / distinct kept | T1000: dup. removed / distinct kept | background: dup. removed / distinct kept / surviving | data 3: agreement, kept near (reference 699) | Z removal data / sim (w) | J/psi sibling removal data / sim (w), nominal ownership |")
    print("|---|---|---|---|---|---|---|")
    for v in [x for x in ("Ours", "Wnoy", "Wcms", "Wcms_cal", "Wnoy_noz", "Wcms_noz") if x in variants]:
        cells = []
        for g in ("signal5", "T1000", "background"):
            m = pops[g]; kv = m["keep_" + v].astype(bool)
            dup, dist = m.truth == 0, m.truth == 1
            c_ = [int((dup & ~kv).sum()), int(dup.sum()), int((dist & kv).sum()), int(dist.sum()), int((dup & kv).sum())]
            cells.append(f"{c_[0]:,}/{c_[1]:,}, {c_[2]:,}/{c_[3]:,}" + (f", {c_[4]:,}" if g == "background" else ""))
            out("A5", "variants", g, v, "", "duplicates_removed", c_[0], c_[1], c_[0] / max(c_[1], 1))
            out("A5", "variants", g, v, "", "distinct_kept", c_[2], c_[3], c_[2] / max(c_[3], 1))
        m = pops["data3"]; kv = m["keep_" + v].astype(bool)
        ag, kn = int((kv == m.keep_ref).sum()), int((kv & m.near_Ours).sum())
        cells.append(f"{100 * ag / len(m):.2f}%, {kn}")
        out("A5", "variants", "data3", v, "", "agreement", ag, len(m), ag / len(m))
        out("A5", "variants", "data3", v, "", "kept_near", kn, "", kn)
        out("A5", "variants", "data3", v, "", "kept_near_reference", int((m.keep_ref & m.near_ref).sum()), "", int((m.keep_ref & m.near_ref).sum()))
        a_, b_ = zrate("data", None, "rem_" + v, False), zrate("simulation", None, "rem_" + v, True)
        cells.append(f"{100 * a_[0]:.2f} / {100 * b_[0]:.2f}")
        out("A5", "variants", "Z_data", v, "", "removal", a_[3], a_[4], a_[0], a_[1], a_[2])
        out("A5", "variants", "Z_simulation_w", v, "", "removal", b_[3], b_[4], b_[0], b_[1], b_[2])
        if f"byj_{v}" in J["data"].columns:
            kb = key_of("A1", "ownership", "nominal (a, b, c)", "all", f"sibling_false_removal_{v}")
            a_, b_ = jrate(kb + "|data", "data", nomJ, f"byj_{v}"), jrate(kb + "|simulation_w", "simulation", nomJ, f"byj_{v}", True)
            cells.append(f"{100 * a_[0]:.2f} ({a_[3]}/{a_[4]}) / {100 * b_[0]:.2f} ({b_[3]}/{b_[4]})")
        else:
            cells.append("—")
        print(f"| {v} | " + " | ".join(cells) + " |")
    print()

    # ================================================================== A6
    print("## A6. Statistics and weights\n")
    ss = {n: z[~z.os & win(z)] for n, z in (("data", zD), ("simulation", zS))}
    for n in ("data", "simulation"):
        nos, nss = len(zw[n]), len(ss[n])
        print(f"- Z {n}: opposite-charge window pairs {nos:,}, same-charge {nss:,} ({100 * nss / max(nos, 1):.2f}%)")
        out("A6", "same_sign", n, "81-101", "", "same_charge_over_opposite", nss, nos, nss / max(nos, 1))
    print()
    print("| quantity | data | simulation, weighted | simulation, unweighted | data / simulation (weighted) |")
    print("|---|---|---|---|---|")
    for lab, m in (("Z removal, all", None), ("Z removal, DSA pT 10-20 GeV", lambda z: (z.dsa_pt >= 10) & (z.dsa_pt < 20))):
        a_, b_, c_ = zrate("data", m, "rem_Ours", False), zrate("simulation", m, "rem_Ours", True), zrate("simulation", m, "rem_Ours", False)
        r_ = zratio(key_of("A6", "weights", "ratio", lab, "", "removal_Ours_ratio"), "rem_Ours", m)
        print(f"| {lab} | {fmt(a_)} | {fmt(b_)} | {fmt(c_)} | {fr(r_)} |")
        for nm, r in (("data", a_), ("simulation_w", b_), ("simulation_unw", c_)):
            out("A6", "weights", nm, lab, "", "removal_Ours", r[3], r[4], r[0], r[1], r[2])
        out("A6", "weights", "ratio", lab, "", "removal_Ours_ratio", "", "", r_[0], r_[1], r_[2], r_[3])
    for lab, m in (("J/psi sibling removal, all", nomJ), ("J/psi sibling removal, station_dist 10-30 cm", lambda j: nomJ(j) & (j.station_dist >= 10) & (j.station_dist < 30))):
        kb = key_of("A1", "ownership", "nominal (a, b, c)", "all", "sibling_false_removal_Ours") if lab == "J/psi sibling removal, all" else \
            key_of("A6", "weights", lab, "", "sibling_false_removal_Ours")
        a_, b_, c_ = jrate(kb + "|data", "data", m, "byj_Ours"), jrate(kb + "|simulation_w", "simulation", m, "byj_Ours", True), jrate(kb + "|simulation_unw", "simulation", m, "byj_Ours", False)
        rr = jratio(kb, m, "byj_Ours")
        print(f"| {lab} | {fmt(a_)} | {fmt(b_)} | {fmt(c_)} | {fr(rr, 2)} |")
        for nm, r in (("data", a_), ("simulation_w", b_), ("simulation_unw", c_)):
            out("A6", "weights", nm, lab, "", "sibling_false_removal_Ours", r[3], r[4], r[0], r[1], r[2])
        out("A6", "weights", "ratio", lab, "", "sibling_false_removal_Ours_ratio", "", "", rr[0], rr[1], rr[2], rr[3])
    print()

    # ================================================================== A7
    print("## A7. Generator truth against the candidates of the arbitrated-identity links\n")
    td = load(os.path.join(A_, "*_truthd1.parquet"))
    print("'Distinct' defined against good PF muons and against D1's candidates present in the Muon table (truth_d1set). "
          "Duplicates removed / duplicates, distinct kept / distinct:\n")
    print("| sample | method | good-PF definition | D1-candidate definition |")
    print("|---|---|---|---|")
    for g, tags in (("signal5", SIGNAL), ("T1000", ["T1000"]), ("background", sorted(set(td.tag) - set(SIGNAL) - {"T1000"}))):
        m = td[td.tag.isin(tags)]
        for v in ("Ours", "D1", "D2pp_0.1"):
            kv = m["keep_" + v].astype(bool)
            cells = []
            for tc in ("truth", "truth_d1set"):
                dup, dist = m[tc] == 0, m[tc] == 1
                c_ = (int((dup & ~kv).sum()), int(dup.sum()), int((dist & kv).sum()), int(dist.sum()))
                cells.append(f"{c_[0]:,}/{c_[1]:,}, {c_[2]:,}/{c_[3]:,}")
                out("A7", "truth_d1set", g, v, tc, "duplicates_removed", c_[0], c_[1], c_[0] / max(c_[1], 1))
                out("A7", "truth_d1set", g, v, tc, "distinct_kept", c_[2], c_[3], c_[2] / max(c_[3], 1))
            print(f"| {g} | {v} | {cells[0]} | {cells[1]} |")
    print()

    # ================================================================== B
    availability(args, A_, zw, out, ss)

    # ================================================================== N1
    print("## N1. Calibrated W-cms per data era\n")
    print("| era | variant | agreement with the hit-based method | kept near a good PF muon (reference) |")
    print("|---|---|---|---|")
    for t in DATA3:
        m = pops["data3"][pops["data3"].tag == t]
        for v in [x for x in ("Ours", "Wcms", "Wcms_cal") if x in variants]:
            kv = m["keep_" + v].astype(bool)
            ag, kn, kr = int((kv == m.keep_ref).sum()), int((kv & m.near_Ours).sum()), int((m.keep_ref & m.near_ref).sum())
            p_, lo, hi = cp(ag, len(m))
            print(f"| {t} | {v} | {100 * p_:.2f} [{100 * lo:.2f}, {100 * hi:.2f}] ({ag:,}/{len(m):,}) | {kn:,} ({kr:,}) |")
            out("N1", "per_era", t, v, "", "agreement", ag, len(m), p_, lo, hi)
            out("N1", "per_era", t, v, "", "kept_near", kn, "", kn)
            out("N1", "per_era", t, v, "", "kept_near_reference", kr, "", kr)
    print()

    # ================================================================== N2
    print("## N2. Window-size scan on the Z and J/psi control samples (J/psi with the nominal ownership)\n")

    def sjoin(df, suffix, keys):
        parts = []
        for n in sorted(set(df["sample"])):
            v = pd.read_parquet(os.path.join(args.scan, f"{n}{suffix}"))
            cols = keys + [c for c in v.columns if c.startswith(("keep_", "removed_by_j_")) and c[-1].isdigit()]
            parts.append(df[df["sample"] == n].merge(v[cols].drop_duplicates(keys), on=keys, how="left", validate="many_to_one"))
        o = pd.concat(parts, ignore_index=True)
        if len(o) != len(df):
            sys.exit("sjoin: rows lost or duplicated")
        return o

    zs = {n: sjoin(z, "_rows.parquet", ["run", "lumi", "event", "dsa"]) for n, z in zp.items()}
    js = {n: sjoin(j, "_jpsi_k.parquet", ["run", "lumi", "event", "i", "j"]) for n, j in J.items()}
    print("| family | k | Z data | Z simulation (w) | Z data / sim | Z 10-20 GeV data / sim | J/psi data | J/psi simulation (w) | J/psi data / sim |")
    print("|---|---|---|---|---|---|---|---|---|")
    for fam in FAMILIES:
        for k in KS:
            c = f"{fam}_{k:g}"
            cells = []
            for lab, msk in (("all", lambda z: np.ones(len(z), bool)), ("dsa_pt_10_20", lambda z: (z.dsa_pt >= 10) & (z.dsa_pt < 20))):
                rr = {}
                for n, z in zs.items():
                    zz = z[msk(z)]
                    rr[n] = wrate(~zz[f"keep_{c}"].astype(bool).values, zz.w.values if n == "simulation" else np.ones(len(zz)))
                    out("N2", "window_scan_Z", f"Z_{n}" + ("_w" if n == "simulation" else ""), c, lab, "removal", rr[n][3], rr[n][4], rr[n][0], rr[n][1], rr[n][2])
                a_, b_ = zs["data"][msk(zs["data"])], zs["simulation"][msk(zs["simulation"])]
                fa, fb = ~a_[f"keep_{c}"].astype(bool).values, ~b_[f"keep_{c}"].astype(bool).values
                if c == "scaled_1":   # ours: the A6 quantity, same bootstrap
                    kb = key_of("A6", "weights", "ratio", {"all": "Z removal, all", "dsa_pt_10_20": "Z removal, DSA pT 10-20 GeV"}[lab], "", "removal_Ours_ratio")
                    kd, ks = kb + "|data", kb + "|simulation"
                else:
                    kb = key_of("N2", "window_scan_Z", "Z_ratio", c, lab, "removal_ratio")
                    kd, ks = kb + "|data", kb + "|simulation_w"
                zr = bratio(kd, ks, a_.ev, fa, b_.ev, fb, b_.w.values)
                out("N2", "window_scan_Z", "Z_ratio", c, lab, "removal_ratio", "", "", *zr)
                cells += ([f"{100 * rr['data'][0]:.2f}", f"{100 * rr['simulation'][0]:.2f}"] if lab == "all" else []) + [fr(zr)]
            f = f"removed_by_j_{c}"
            rj, kj = {}, {}
            for n, j in js.items():
                nn = f"Jpsi_{n}" + ("_w" if n == "simulation" else "")
                # ours (scaled_1): the A1 nominal-ownership quantity, same bootstrap
                kj[n] = key_of("A1", "ownership", "nominal (a, b, c)", "all", "sibling_false_removal_Ours") + ("|data" if n == "data" else "|simulation_w") \
                    if c == "scaled_1" else key_of("N2", "window_scan_Jpsi", nn, c, "nominal ownership", "sibling_false_removal")
                jj = j[nomJ(j)]
                w_ = jj.w.values if n == "simulation" else np.ones(len(jj))
                fj = jj[f].astype(bool).values
                p_ = (w_ * fj).sum() / w_.sum()
                if fj.any():
                    b = boot(kj[n], jj.ev, fj, w_)
                    rj[n] = (p_, np.nanpercentile(b, 16), np.nanpercentile(b, 84), int(fj.sum()), len(jj), jj.ev, fj, w_)
                else:
                    rj[n] = (0.0, 0.0, upper1(len(jj), CL), 0, len(jj), jj.ev, fj, w_)
                out("N2", "window_scan_Jpsi", nn, c, "nominal ownership", "sibling_false_removal", rj[n][3], rj[n][4], p_, rj[n][1], rj[n][2])
            jr = bratio(kj["data"], kj["simulation"], rj["data"][5], rj["data"][6], rj["simulation"][5], rj["simulation"][6], rj["simulation"][7])
            out("N2", "window_scan_Jpsi", "Jpsi_ratio", c, "nominal ownership", "sibling_false_removal_ratio", "", "", *jr)
            cells += [f"{100 * rj['data'][0]:.2f} ({rj['data'][3]}/{rj['data'][4]})", f"{100 * rj['simulation'][0]:.2f} ({rj['simulation'][3]}/{rj['simulation'][4]})",
                      fr(jr, 2)]
            print(f"| {fam} | {k:g} | " + " | ".join(cells) + " |")
    for n in zs:
        if not (zs[n]["keep_scaled_1"].astype(bool).values == zp[n]["keep_Ours"].values).all():
            sys.exit("N2: scaled k = 1 differs from ours on Z probes")
    for n in js:
        if not (js[n]["removed_by_j_scaled_1"].astype(bool).values == J[n]["byj_Ours"].values).all():
            sys.exit("N2: scaled k = 1 differs from ours on J/psi entries")
    print("\nCheck: the scaled family at k = 1 equals our stored decisions on every Z probe and J/psi entry.\n")

    # ================================================================== N3
    print("## N3. The no-match class of truth duplicates\n")
    print("A truth duplicate is in the no-match class when every good PF muon matched to its generated muon (its partners) is "
          "among the first five Muon rows and has no DT/CSC segment match. Left out: partners with and without a match (mixed), "
          "and a partner beyond the first five.\n")
    s0 = sib[sib.truth == 0]
    cls = s0.groupby(["tag", "run", "lumi", "event", "idx"]).apply(
        lambda x: 3 if (~x.j_in_first5.astype(bool)).any() else (1 if (x.j_has_segmatch == 0).all() else (0 if (x.j_has_segmatch == 1).all() else 2)),
        include_groups=False).rename("nomatch_class").reset_index()
    rem_methods = ["ref", "Ours", "D0", "D1", "D2pp_0.1", "D3"]
    print("| sample | duplicates | no-match | all matched | mixed | beyond the first five | no-match removed by: " + ", ".join(MNAME[x] for x in rem_methods) +
          " | surviving ours: all / no-match (share) |")
    print("|---|---|---|---|---|---|---|---|")
    for gname in ("signal5", "T1000", "background"):
        m = pops[gname].merge(cls.rename(columns={"idx": "dsa"}), on=["tag", "run", "lumi", "event", "dsa"], how="left", validate="one_to_one")
        dup = m.truth == 0
        if int((dup & m.nomatch_class.isna()).sum()):
            sys.exit(f"N3 {gname}: truth duplicates without a partner row")
        c_ = {k: int((dup & (m.nomatch_class == k)).sum()) for k in NOMATCH}
        nm = dup & (m.nomatch_class == 1)
        rem = {x: int((nm & ~(m.keep_ref if x == "ref" else m["keep_" + x]).astype(bool)).sum()) for x in rem_methods}
        kv = m.keep_Ours.astype(bool)
        sv_all, sv_nm = int((dup & kv).sum()), int((nm & kv).sum())
        print(f"| {gname} | {int(dup.sum()):,} | {c_[1]:,} | {c_[0]:,} | {c_[2]:,} | {c_[3]:,} | " + ", ".join(f"{rem[x]:,}" for x in rem_methods) +
              f" of {c_[1]:,} | {sv_all:,} / {sv_nm:,} ({100 * sv_nm / max(sv_all, 1):.1f}%) |")
        for k, lab in NOMATCH.items():
            out("N3", "nomatch_class", gname, lab, "", "duplicates", c_[k], int(dup.sum()), c_[k] / max(int(dup.sum()), 1))
        names = {"ref": "removed_by_hit_based", "Ours": "removed_by_ours"}
        for x in rem_methods:
            out("N3", "nomatch_class", gname, "no-match", "", names.get(x, f"removed_by_{x}"), rem[x], c_[1], rem[x] / max(c_[1], 1))
        out("N3", "nomatch_class", gname, "no-match", "", "share_of_surviving_ours", sv_nm, sv_all, sv_nm / max(sv_all, 1))
        if args.muons_out:
            os.makedirs(args.muons_out, exist_ok=True)
            for tg, mm in m.groupby("tag"):
                mm = mm.drop(columns=[c for c in mm.columns if c.startswith(("slot", "keep_")) and not c.startswith("keep_ref")])
                mm = mm.rename(columns={c: c[2:] for c in mm.columns if c.startswith("e_keep_")}).rename(columns={"dsa": "idx"})
                mm["nomatch_class"] = mm.nomatch_class.where(mm.truth == 0, -1).fillna(-1).astype(int)
                mm.to_parquet(os.path.join(args.muons_out, f"{tg}_muons_final.parquet"), index=False)
    print()


def availability(args, A_, zw, out, ss):
    print("## B. DSA muon availability on Z probes\n")
    zb = {n: z.copy() for n, z in zw.items()}
    for n, z in zb.items():
        z["avail"] = z.sel02_dsa >= 0
    puw = lambda n, z: z.w.values if n == "simulation" else np.ones(len(z))

    def av(n, mask=None, weighted=True, flag="avail"):
        z = zb[n] if mask is None else zb[n][mask(zb[n])]
        return wrate(z[flag].values, puw(n, z) if weighted else np.ones(len(z)))

    print("Availability (selected DSA muon within 0.2 of the probe) in probe |eta| and pT bins (simulation weighted):\n")
    print("| bin | data | simulation |")
    print("|---|---|---|")
    for lab, m in (("probe |eta| 0-0.9", lambda z: z.probe_eta.abs() < 0.9), ("probe |eta| 1.2-2.1", lambda z: (z.probe_eta.abs() >= 1.2) & (z.probe_eta.abs() < 2.1)),
                   ("probe |eta| 2.1-2.4", lambda z: z.probe_eta.abs() >= 2.1), ("probe pT 20-30 GeV", lambda z: z.probe_pt < 30), ("probe pT > 70 GeV", lambda z: z.probe_pt > 70)):
        a_, b_ = av("data", m, False), av("simulation", m, True)
        print(f"| {lab} | {fmt(a_)} | {fmt(b_)} |")
        for nm, x in (("data", a_), ("simulation_w", b_)):
            out("B", "B_eta_pt_bins", nm, lab, "", "availability", x[3], x[4], x[0], x[1], x[2])
    print()
    print("Per run (data):\n")
    print("| run | availability |")
    print("|---|---|")
    for r_ in sorted(set(zb["data"].run)):
        x = av("data", (lambda r_: lambda z: z.run == r_)(r_), False)
        print(f"| {r_} | {fmt(x)} |")
        out("B", "B_runs", "data", "", str(r_), "availability", x[3], x[4], x[0], x[1], x[2])
    print()
    print("### B1. Reconstruction against selection\n")
    print("| class | data | simulation (w) | simulation (unw) |")
    print("|---|---|---|---|")
    for n, z in zb.items():
        nr = z.any_dr < 0.2
        z["c_none"] = ~z.avail & ~nr
        z["c_pt"] = ~z.avail & nr & (z.any_pt <= 10)
        z["c_eta"] = ~z.avail & nr & (z.any_pt > 10) & (z.any_eta.abs() >= 2.4)
        z["c_id"] = ~z.avail & nr & (z.any_pt > 10) & (z.any_eta.abs() < 2.4) & (z.any_displacedID <= 0)
        z["c_other"] = ~z.avail & ~z.c_none & ~z.c_pt & ~z.c_eta & ~z.c_id
    for c, lab in (("avail", "selected DSA muon within 0.2"), ("c_none", "no DSA muon within 0.2"), ("c_pt", "nearest DSA muon pT <= 10 GeV"),
                   ("c_eta", "nearest |eta| >= 2.4"), ("c_id", "nearest fails the displaced ID"), ("c_other", "other")):
        r = [av("data", None, False, c), av("simulation", None, True, c), av("simulation", None, False, c)]
        print(f"| {lab} | {fmt(r[0])} | {fmt(r[1])} | {fmt(r[2])} |")
        for nm, x in zip(("data", "simulation_w", "simulation_unw"), r):
            out("B", "B1_classes", nm, "", "", c, x[3], x[4], x[0], x[1], x[2])
    print()
    print("Displaced ID requirement by requirement, probes whose nearest DSA muon within 0.2 has pT > 10 GeV and |eta| < 2.4 "
          "(pass rate alone; N-1: among those passing the other three):\n")
    reqs = [("any_req_hits", "DT+CSC valid hits > 12"), ("any_req_dtonly", "DT-only: DT hits > 18"), ("any_req_chi2", "normalized chi2 < 2.5"), ("any_req_pterr", "ptError/pt < 1")]
    print("| requirement | alone, data | alone, simulation (w) | N-1, data | N-1, simulation (w) |")
    print("|---|---|---|---|---|")
    for n, z in zb.items():
        z["den_id"] = (z.any_dr < 0.2) & (z.any_pt > 10) & (z.any_eta.abs() < 2.4)
        allr = z[[r for r, _ in reqs]].astype(bool).all(axis=1)
        z["id_recomputed_differs"] = z.den_id & (allr != (z.any_displacedID > 0))
    for r, lab in reqs:
        cells = []
        for kind in ("alone", "n1"):
            for n in ("data", "simulation"):
                z = zb[n]
                m = z.den_id.copy()
                if kind == "n1":
                    for r2, _ in reqs:
                        if r2 != r:
                            m &= z[r2].astype(bool)
                x = wrate(z[r][m].astype(bool).values, puw(n, z[m]))
                cells.append(fmt(x))
                out("B", f"B1_requirement_{kind}", n, lab, "", r, x[3], x[4], x[0], x[1], x[2])
        print(f"| {lab} | {cells[0]} | {cells[1]} | {cells[2]} | {cells[3]} |")
    for n in zb:
        x = wrate((zb[n].c_id & ~zb[n].any_req_pterr.astype(bool)).values[zb[n].c_id.values], puw(n, zb[n][zb[n].c_id]))
        out("B", "B1_pterr_share_of_id_failures", n, "", "", "fails_pterr", x[3], x[4], x[0], x[1], x[2])
    print(f"\nRecomputed displaced ID (NanoAOD columns) against the stored one: differs on {int(zb['data'].id_recomputed_differs.sum())} "
          f"data and {int(zb['simulation'].id_recomputed_differs.sum())} simulation probes. Share of the displaced-ID failures that fail "
          f"ptError/pt < 1 (CSV item B1_pterr_share_of_id_failures).\n")
    for n, z in zb.items():
        m = z.den_id
        for var, edges in (("any_normChi2", np.arange(0, 10.25, 0.25)), ("any_dt", np.arange(0, 61)), ("any_csc", np.arange(0, 61))):
            h = np.histogram(z[var][m], edges, weights=puw(n, z[m]))[0]
            h = h / max(h.sum(), 1e-12)
            for lo, x in zip(edges[:-1], h):
                out("B", "B1_distribution", n, var, f"{lo:g}", "normalized_fraction", "", "", x)
    print("### B2. Matching\n")
    print("| matching | data | simulation (w) | data - simulation |")
    print("|---|---|---|---|")
    for col_, cut, lab in (("sel02_dsa", None, "vertex dR < 0.2"), ("sel03_dsa", None, "vertex dR < 0.3"), ("sel05_dsa", None, "vertex dR < 0.5"),
                           ("selout_dro", 0.1, "outer dR < 0.1"), ("selout_dro", 0.2, "outer dR < 0.2")):
        for n, z in zb.items():
            z["_m"] = (z[col_] >= 0) if cut is None else (z[col_] < cut)
        a_, b_ = av("data", None, False, "_m"), av("simulation", None, True, "_m")
        print(f"| {lab} | {fmt(a_)} | {fmt(b_)} | {100 * (a_[0] - b_[0]):.2f} |")
        for nm, x in (("data", a_), ("simulation_w", b_)):
            out("B", "B2_matching", nm, lab, "", "availability", x[3], x[4], x[0], x[1], x[2])
    print()
    print("### B3. Where (availability, %; simulation pileup-reweighted, unweighted in the CSV)\n")

    def scan(title, var, edges, mask=None, fmtbin=lambda lo, hi: f"{lo:g}-{hi:g}"):
        print(f"{title}:\n")
        print("| bin | data | simulation (w) | simulation (unw) |")
        print("|---|---|---|---|")
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (lambda lo, hi: lambda z: (z[var] >= lo) & (z[var] < hi) & (mask(z) if mask else True))(lo, hi)
            r = [av("data", m, False), av("simulation", m, True), av("simulation", m, False)]
            print(f"| {fmtbin(lo, hi)} | {fmt(r[0])} | {fmt(r[1])} | {fmt(r[2])} |")
            for nm, x in zip(("data", "simulation_w", "simulation_unw"), r):
                out("B", f"B3_{var}", nm, title, fmtbin(lo, hi), "availability", x[3], x[4], x[0], x[1], x[2])
        print()

    for n, z in zb.items():
        z["abs_eta"] = z.probe_eta.abs()
        z["region"] = np.where(z.abs_eta < 0.9, 0, np.where(z.abs_eta < 1.2, 1, 2))
    scan("Probe eta, 0.1 bins", "probe_eta", np.round(np.arange(-2.4, 2.41, 0.1), 2))
    for rl, rm in (("barrel |eta| < 1.2", lambda z: z.abs_eta < 1.2), ("endcap eta > 1.2", lambda z: z.probe_eta > 1.2), ("endcap eta < -1.2", lambda z: z.probe_eta < -1.2)):
        scan(f"Probe phi, {rl}", "probe_phi", np.round(np.linspace(-np.pi, np.pi, 13), 3), rm)
    scan("Probe pT [GeV]", "probe_pt", [20, 30, 40, 50, 60, 70, 100, 1000])
    scan("Number of primary vertices", "npv", [0, 20, 30, 40, 50, 60, 100])
    scan("Region of the probe |eta|", "region", [0, 1, 2, 3], fmtbin=lambda lo, hi: ["probe |eta| < 0.9", "probe |eta| 0.9-1.2", "probe |eta| > 1.2"][int(lo)])
    print("### B4. Era (frozen-test data files)\n")
    print("| file | opposite-charge window pairs | availability |")
    print("|---|---|---|")
    era = {}
    for t in DATA3:
        z = load(os.path.join(A_, f"{t}_z5.parquet"))
        z = z[z.os & (z.mass > 81) & (z.mass < 101)] if len(z) else z
        era[t] = z
        x = wrate((z.sel02_dsa >= 0).values, np.ones(len(z))) if len(z) else (np.nan, np.nan, np.nan, 0, 0)
        print(f"| {t} | {len(z):,} | {fmt(x)} |")
        out("B", "B4_era", t, "", "", "availability", x[3], x[4], x[0], x[1], x[2])
    print()
    print("### B5. The reference LLPNanoAOD of T22F, same probes\n")
    z = era["T22F"]
    rp = pd.read_parquet(os.path.join(A_, "T22F_refprobe.parquet"))
    rp = rp[rp.os & (rp.mass > 81) & (rp.mass < 101)]
    if len(rp) != len(z):
        sys.exit("B5: the stored reference probes do not cover the T22F probes")
    missing = int((~rp.event_in_ref).sum())
    same = int((rp.event_in_ref & (rp.ref_sel02_dsa == rp.sel02_dsa)).sum())
    diff = len(rp) - same - missing
    print(f"T22F probes {len(z):,}: the reference's selected DSA muon within 0.2 (its stored columns) is the same row as ours for "
          f"{same:,}, differs for {diff}, event missing in the reference for {missing}.\n")
    out("B", "B5_reference", "T22F", "", "", "probes_same_dsa", same, len(z), same / max(len(z), 1))
    out("B", "B5_reference", "T22F", "", "", "probes_differ", diff, len(z), diff / max(len(z), 1))


if __name__ == "__main__":
    main()
