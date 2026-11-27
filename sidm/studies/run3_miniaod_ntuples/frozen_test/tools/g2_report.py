#!/usr/bin/env python
"""Read-out of the successor ("G2") and of frozen G against the reference, per sample by the letter of the gates and
pooled per group, from the files run_g2.sh and run_g2_follow.sh wrote in g2/.

The decisions of the reference, of frozen G and of the successor are recomputed here on the same muons with the
functions of g_vs_ref.py (a three-way table); the two-way counts must equal those g_vs_ref.py wrote, and the last
column says so. Object-level counts only on data (no event selection); processor yields exist for simulation only.

Gates as registered in D1_design.md: G3a agreement of cut "all" >= 99% per signal sample (fail < 95%; information on
data); G3b >= 99% of the reference-removed muons also removed; G3f N(def)/N(ref) <= 1.10 pass, > 1.5 fail, between =
reported as a change of the background composition, not evaluated when N(ref) < 100 (N = selected DSA muons kept with
a good PF muon within dR < 0.4); G3d P(removed | duplicate) and P(kept | distinct) not lower than the reference's by
more than 1.0 point, per sample and in every generated-Lxy bin where the class has more than 500 muons; G4 processor
yields of the 4mu and 2mu2e channels within 2% of the reference's ("no events" when both are zero).
Intervals: Clopper-Pearson, two-sided 95%.

usage: python -I g2_report.py --group NAME KIND TAG [TAG ...] [--group ...]
KIND: sim | data | data99 (data whose agreement is read against 99%: the 2024 AOD+MiniAOD pair of G3e)
"""
import argparse, json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, awkward as ak
from scipy.stats import beta
import g_vs_ref as gv

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "g2")
DEFS = (("G", "G_", ("gOuterEta", "gOuterPhi")), ("G2", "G2_", ("g2OuterEta", "g2OuterPhi")))
NAMES = {"G": "frozen G", "G2": "successor"}


def cp(k, n, cl=0.95):
    a = (1 - cl) / 2
    lo = 0.0 if k == 0 else float(beta.ppf(a, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k))
    return k / n, lo, hi


def pct(k, n):
    if n == 0:
        return "0/0"
    p, lo, hi = cp(k, n)
    return "%d/%d = %.2f%% [%.2f, %.2f]" % (k, n, 100 * p, 100 * lo, 100 * hi)


def refargs(tag):
    lines = [l.split() for l in open(os.path.join(D, "refs.txt")) if l.split() and l.split()[0] == tag]
    if not lines:
        sys.exit(f"{tag}: no line in g2/refs.txt")
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", nargs="+", required=True)
    ap.add_argument("--ref-dsa-table", default="DSAMuon")
    ap.add_argument("--ref-prefix", default="")
    ap.add_argument("--ref-mu-table", default="Muon")
    ap.add_argument("--ref-mu-outer", nargs=2, default=["outerEta", "outerPhi"])
    ap.add_argument("--ref-nseg-ceil6", action="store_true")
    return ap.parse_args(lines[-1][1:])


def three(tag):
    """Kept and near flags (no eta-phi veto) of the reference, frozen G and the successor for the selected DSA muons
    common to the reference files and the g2 file; same joins as g_vs_ref.py."""
    a = refargs(tag)
    R = gv.load(a.ref, a.ref_dsa_table, a.ref_prefix, a.ref_mu_table, a.ref_mu_outer, a.ref_nseg_ceil6)
    f = [os.path.join(D, tag + "_g2.root")]
    X = {name: gv.load(f, "DSAMuon", pre, "Muon", outer) for name, pre, outer in DEFS}
    nref, ng = len(R), len(X["G"])
    _, iR, iG = np.intersect1d(gv.keyrec(R), gv.keyrec(X["G"]), return_indices=True)
    R, X = R[iR], {k: v[iG] for k, v in X.items()}
    same = ak.to_numpy(ak.num(R.DSAMuon_pt) == ak.num(X["G"].DSAMuon_pt))
    R, X = R[same], {k: v[same] for k, v in X.items()}
    g = X["G"]
    close = ((abs(R.DSAMuon_pt - g.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - g.DSAMuon_eta) < 1e-3)
             & (abs(gv.dphi(R.DSAMuon_phi, g.DSAMuon_phi)) < 1e-3))
    dR, dX = gv.decide(R), {k: gv.decide(v) for k, v in X.items()}
    base = dR["sel"] & dX["G"]["sel"] & close
    fl = lambda x: ak.to_numpy(ak.flatten(x[base])).astype(bool)
    out = {"events_ref": nref, "events_g": ng, "events_common": int(len(iR)), "events_used": int(same.sum()),
           "kr": fl(dR["keep_nv"]), "nr": fl(dR["near_nv"])}
    for k in X:
        out["k" + k], out["n" + k] = fl(dX[k]["keep_nv"]), fl(dX[k]["near_nv"])
    return out


def counts(t, x):
    kr, kx = t["kr"], t["k" + x]
    inR, inX = kr & t["nr"], kx & t["n" + x]
    c = lambda m: int(m.sum())
    return dict(n=len(kr), kk=c(kr & kx), a=c(kr & ~kx), b=c(~kr & kx), rr=c(~kr & ~kx), Nref=c(inR), NX=c(inX),
                an=c(inR & ~inX), bn=c(inX & ~inR))


def g3a(c, kind):
    ok = c["kk"] + c["rr"]
    if kind == "data":
        return "information"
    return "pass" if 100 * ok >= 99 * c["n"] else ("FAIL" if 100 * ok < 95 * c["n"] else "between 95 and 99")


def g3b(c):
    rem = c["b"] + c["rr"]
    if rem == 0:
        return "no muon removed by the reference"
    return pct(c["rr"], rem) + ("  pass" if 100 * c["rr"] >= 99 * rem else "  BELOW 99")


def g3f(c):
    Nref, NX = c["Nref"], c["NX"]
    if Nref == 0:
        return "%d/0" % NX
    s = "%d/%d = %.3f +- %.3f" % (NX, Nref, NX / Nref, np.sqrt(c["an"] + c["bn"]) / Nref)
    if Nref < 100:
        return s + "  not evaluated (N(ref) < 100)"
    if 10 * NX <= 11 * Nref:
        return s + "  pass (<= %d)" % (11 * Nref // 10)
    if 2 * NX > 3 * Nref:
        return s + "  FAIL (> %d)" % (3 * Nref // 2)
    return s + "  band (pass <= %d, fail > %d)" % (11 * Nref // 10, 3 * Nref // 2)


def vsjson(tag, x, c):
    p = os.path.join(D, f"g_vs_ref_{tag}_{x}.json")
    if not os.path.exists(p):
        return "no json"
    j = json.load(open(p))["noveto_all_selected"]
    mine = (c["n"], c["kk"], c["a"], c["b"], c["rr"], c["Nref"], c["NX"])
    theirs = (j["n"], j["kept_both"], j["kept_ref_removed_g"], j["removed_ref_kept_g"], j["removed_both"], j["kept_near_ref"], j["kept_near_g"])
    return "same" if mine == theirs else "DIFFERS %s" % (theirs,)


def gg2(t):
    kA, kB, near = t["kG"], t["kG2"], t["nG"]
    if not np.array_equal(t["nG"], t["nG2"]):
        sys.exit("near flags of G and G2 differ: not the same PF muons")
    c = lambda m: int(m.sum())
    return dict(gk=c(kA & ~kB), g2k=c(~kA & kB), c1=c(kA & near & ~kB), c2=c(kB & near & ~kA))


def gg2line(d):
    delta, sig = d["c1"] - d["c2"], float(np.sqrt(d["c1"] + d["c2"]))
    return ("G kept, successor removed %d | G removed, successor kept %d | of these with a good PF muon within 0.4: %d and %d | "
            "N(G) - N(successor) = %d, uncertainty sqrt(%d) = %.1f, more than twice the uncertainty: %s"
            % (d["gk"], d["g2k"], d["c1"], d["c2"], delta, d["c1"] + d["c2"], sig, "yes" if delta > 2 * sig else "no"))


def truthrows(tag):
    out = {}
    for x in ("G", "G2"):
        p = os.path.join(D, f"truth_g3d_{tag}_{x}.json")
        if not os.path.exists(p):
            return None
        out[x] = json.load(open(p))
    rows = {}
    for bG, bB in zip(out["G"]["bins"], out["G2"]["bins"]):
        lab = "all" if bG["lxy"] == "all" else "%g-%g" % tuple(bG["lxy"])
        for k in ("dup_n", "dup_removed_ref", "dist_n", "dist_kept_ref"):
            if bG[k] != bB[k]:
                sys.exit(f"{tag}: truth files of G and G2 differ in {k} of bin {lab}")
        rows[lab] = np.array([bG["dup_n"], bG["dup_removed_ref"], bG["dup_removed_g"], bB["dup_removed_g"],
                              bG["dist_n"], bG["dist_kept_ref"], bG["dist_kept_g"], bB["dist_kept_g"]])
    mult = {"ref": out["G"]["reco_muons_per_generated_pair_0..5+"]["ref"], "G": out["G"]["reco_muons_per_generated_pair_0..5+"]["g"],
            "G2": out["G2"]["reco_muons_per_generated_pair_0..5+"]["g"]}
    um = {x: out[x]["unmatched_2x2_[refkept][gkept]"] for x in out}
    return rows, mult, um


def g3d(rows):
    """By the letter: 'all' always, a bin only where the class has more than 500 muons. Returns text per definition."""
    res = {}
    for x, (i, j) in (("G", (2, 6)), ("G2", (3, 7))):
        bad, used = [], []
        for lab, r in rows.items():
            for cls, n, ref, val in (("duplicates", r[0], r[1], r[i]), ("distinct", r[4], r[5], r[j])):
                if lab != "all" and n <= 500:
                    continue
                if n == 0:
                    continue
                used.append(f"{cls} {lab}")
                if 100 * val < 100 * ref - n:
                    bad.append("%s %s: %d/%d against the reference's %d/%d" % (cls, lab, val, n, ref, n))
        res[x] = ("met (%d tests: %s)" % (len(used), ", ".join(used))) if not bad else "NOT MET: " + "; ".join(bad)
    return res


def truthprint(lab, r):
    f = lambda k, n: "%d (%.2f%%)" % (k, 100 * k / n) if n else "0"
    print("  %-10s | duplicates %5d: removed by reference %s, frozen G %s, successor %s | distinct %5d: kept by reference %s, frozen G %s, successor %s"
          % (lab, r[0], f(r[1], r[0]), f(r[2], r[0]), f(r[3], r[0]), r[4], f(r[5], r[4]), f(r[6], r[4]), f(r[7], r[4])))


def cutflow(path):
    if not os.path.exists(path):
        return None
    out, ch = {}, None
    for l in open(path):
        if l.startswith("== "):
            ch = l[3:].strip()
            out[ch] = []
        elif " raw " in l and ch is not None:
            name, val = l.rsplit(" raw ", 1)
            out[ch].append((name.strip(), int(float(val))))
    return out


def g4word(r, x):
    if r == 0 and x == 0:
        return "no events"
    return "within 2%" if r > 0 and 50 * abs(x - r) <= r else "OUTSIDE 2%"


def main():
    argv, groups = sys.argv[1:], []
    while argv:
        if argv[0] != "--group" or len(argv) < 4 or argv[2] not in ("sim", "data", "data99"):
            sys.exit(__doc__)
        j = next((i for i in range(1, len(argv)) if argv[i] == "--group"), len(argv))
        groups.append((argv[1], argv[2], argv[3:j]))
        argv = argv[j:]
    for name, kind, tags in groups:
        print(f"===== group {name} ({kind}): {' '.join(tags)}")
        T = {t: three(t) for t in tags}
        pooled = {k: np.concatenate([T[t][k] for t in tags]) for k in ("kr", "nr", "kG", "nG", "kG2", "nG2")}
        print("--- decisions of cut 'all' against the reference, selected DSA muons, no eta-phi veto")
        print("sample | events (reference file, g2 file, used) | definition | selected | ref kept, def removed | ref removed, def kept | agreement | G3a | G3b: reference-removed also removed | G3f: N(def)/N(ref) | counts vs g_vs_ref.py")
        for t in tags + ["POOLED"]:
            src = pooled if t == "POOLED" else T[t]
            ev = "" if t == "POOLED" else "%d, %d, %d" % (T[t]["events_ref"], T[t]["events_g"], T[t]["events_used"])
            for x in ("G", "G2"):
                c = counts(src, x)
                print("%s | %s | %s | %d | %d | %d | %s | %s | %s | %s | %s" % (
                    t, ev, NAMES[x], c["n"], c["a"], c["b"], pct(c["kk"] + c["rr"], c["n"]), g3a(c, kind), g3b(c), g3f(c),
                    "" if t == "POOLED" else vsjson(t, x, c)))
        print("--- frozen G against the successor on the same muons")
        for t in tags + ["POOLED"]:
            print("%s | %s" % (t, gg2line(gg2(pooled if t == "POOLED" else T[t]))))
        if kind != "sim":
            continue
        TR = {t: truthrows(t) for t in tags}
        if all(TR[t] is not None for t in tags):
            print("--- truth (G3d): duplicates = selected DSA muons matched to the generated muon of a good PF muon; rows by generated Lxy [cm]")
            sums = {}
            for t in tags:
                rows, mult, um = TR[t]
                print(t)
                for lab, r in rows.items():
                    if r[0] + r[4]:
                        truthprint(lab, r)
                    sums[lab] = sums.get(lab, 0) + r
                d = g3d(rows)
                print("  G3d by the letter: frozen G %s | successor %s" % (d["G"], d["G2"]))
                print("  reconstructed muons per generated pair (0..5+): reference %s | frozen G %s | successor %s | unmatched 2x2 [ref kept][def kept]: G %s, successor %s"
                      % (mult["ref"], mult["G"], mult["G2"], um["G"], um["G2"]))
            if len(tags) > 1:
                print("POOLED")
                for lab, r in sums.items():
                    if r[0] + r[4]:
                        truthprint(lab, r)
                d = g3d(sums)
                print("  G3d on the pooled sample: frozen G %s | successor %s" % (d["G"], d["G2"]))
                a = sums["all"]
                print("  pooled, with intervals: P(removed | duplicate) reference %s, frozen G %s, successor %s" % (pct(a[1], a[0]), pct(a[2], a[0]), pct(a[3], a[0])))
                print("  pooled, with intervals: P(kept | distinct) reference %s, frozen G %s, successor %s" % (pct(a[5], a[4]), pct(a[6], a[4]), pct(a[7], a[4])))
        else:
            print("--- truth: files missing for", [t for t in tags if TR[t] is None])
        CF = {t: {k: cutflow(os.path.join(D, "proc", f"{t}_{k}_cutflow.txt")) for k in ("ref", "G", "G2")} for t in tags}
        have = [t for t in tags if all(CF[t][k] is not None for k in ("ref", "G", "G2"))]
        if have:
            print("--- processor yields (G4), raw events: reference with the corrected segment count | frozen G | successor")
            tot = {}
            for t in have:
                cells = []
                for ch, lab in (("base", ">=2 LJs"), ("4mu", "4mu"), ("2mu2e", "2mu2e")):
                    r, g, b = (CF[t][k][ch][-1][1] for k in ("ref", "G", "G2"))
                    tot[lab] = tot.get(lab, np.zeros(3, dtype=int)) + np.array([r, g, b])
                    cells.append("%s %d | %d | %d%s" % (lab, r, g, b, "" if ch == "base" else " (G %s, successor %s)" % (g4word(r, g), g4word(r, b))))
                steps = [i for i, (n, v) in enumerate(CF[t]["ref"]["base"]) if not (v == CF[t]["G"]["base"][i][1] == CF[t]["G2"]["base"][i][1])]
                cells.append("base cutflow steps that differ: %s" % ([CF[t]["ref"]["base"][i][0] + " %d|%d|%d" % (CF[t]["ref"]["base"][i][1], CF[t]["G"]["base"][i][1], CF[t]["G2"]["base"][i][1]) for i in steps] or "none"))
                print("%s: %s" % (t, "; ".join(cells)))
            if len(have) > 1:
                print("POOLED over %d files: %s" % (len(have), "; ".join(
                    "%s %d | %d | %d%s" % (lab, v[0], v[1], v[2], "" if lab == ">=2 LJs" else " (G %s, successor %s)" % (g4word(v[0], v[1]), g4word(v[0], v[2])))
                    for lab, v in tot.items())))
        missing = [t for t in tags if t not in have]
        if missing:
            print("--- processor yields: not available for", missing)


if __name__ == "__main__":
    main()
