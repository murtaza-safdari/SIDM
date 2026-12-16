#!/usr/bin/env python
"""Read-out of the short-decay-length comparison of one era: requirements A to D per group (decay length x channel,
all masses of a group summed), the controls, the bookkeeping, and the points listed one by one for information.

Inputs: the job list of pair_check.py (NAME LABEL JOB ...) and a directory holding the NAME/ directories that
run_point.sh wrote. Requirements, fixed before any file was read (README of this directory):
  A  cut 'all' takes the same decision as the reference for >= 99% of the selected DSA muons of a group, and >= 98%
     in every generated-Lxy bin holding more than 500 muons (bins and matching of frozen_test/tools/truth_g3d.py;
     Lxy from the generated primary vertex, truth_g3d_genvtx.py)
  B  >= 99% of the muons the reference removes are also removed
  C  P(removed | duplicate) and P(kept | distinct) not more than 1.0 point below the reference, per group and per
     Lxy bin where the class holds more than 500 muons
  D  processor yields of the 4mu and 2mu2e channels within 2% of the reference ("no events" when both are 0)
Intervals: Clopper-Pearson, two-sided 95%. Selected DSA muons, no eta-phi veto (the 'noveto_all_selected' table of
g_vs_ref.py), as in the frozen test.

usage: python report.py ERA JOBLIST RESULTS_DIR
"""
import json
import os
import sys

import numpy as np
from scipy.stats import beta

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grid

LXY_MIN_N = 500


def cp(k, n, cl=0.95):
    a = (1 - cl) / 2
    lo = 0.0 if k == 0 else float(beta.ppf(a, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k))
    return lo, hi


def pct(k, n):
    if n == 0:
        return "0/0"
    lo, hi = cp(k, n)
    return "%d/%d = %.2f%% [%.2f, %.2f]" % (k, n, 100 * k / n, 100 * lo, 100 * hi)


def lab(lxy):
    return "all" if lxy == "all" else ("%g-%g" % tuple(lxy) if lxy[1] < 1e6 else "%g+" % lxy[0])


def cutflow_last(path):
    out, ch = {}, None
    for l in open(path):
        if l.startswith("== "):
            ch = l[3:].strip()
        elif " raw " in l and ch is not None:
            out[ch] = int(float(l.rsplit(" raw ", 1)[1]))
    return out


T2 = ("n", "kept_both", "kept_ref_removed_g", "removed_ref_kept_g", "removed_both", "kept_near_ref", "kept_near_g")
TB = ("dup_n", "dup_removed_ref", "dup_removed_g", "dup_refrem_gkept", "dup_refkept_grem",
      "dist_n", "dist_kept_ref", "dist_kept_g", "dist_refkept_grem", "dist_refrem_gkept")


def read_point(d, name, jobs):
    """Sums over the jobs of one point; problems are returned as text."""
    P = {k: {c: 0 for c in T2} for k in ("corr", "uncorr", "self")}
    P["bins"], P["unmatched_disc"], P["problems"], P["events"], P["selftest"] = {}, 0, [], 0, [0, 0]
    pd = os.path.join(d, name)
    ex = dict(l.split() for l in open(os.path.join(pd, "exit.txt")))
    bad = {k: v for k, v in ex.items() if v != "0"}
    if bad:
        P["problems"].append(f"non-zero exit: {bad}")
    for j in jobs:
        tag = f"{name}_{j}"
        for k in ("corr", "uncorr", "self"):
            g = json.load(open(os.path.join(pd, f"g_vs_ref_{tag}_{k}.json")))
            if k == "corr":
                n = g["events_ref"]
                P["events"] += n
                book = (g["events_g"] == n and g["events_common"] == n and g["dup_keys_ref"] == 0 and g["dup_keys_g"] == 0
                        and g["events_dsa_count_differs"] == 0 and g["dsa_rows_close_1e-3"] == g["dsa_rows"]
                        and g["selection_differs_rows"] == 0)
                if not book:
                    P["problems"].append(f"{j}: join " + str({x: g[x] for x in ("events_ref", "events_g", "events_common", "dup_keys_ref", "dup_keys_g", "events_dsa_count_differs", "dsa_rows", "dsa_rows_close_1e-3", "selection_differs_rows")}))
            for c in T2:
                P[k][c] += g["noveto_all_selected"][c]
        st = json.load(open(os.path.join(pd, f"g_vs_ref_{tag}_selftest.json")))["noveto_all_selected"]
        P["selftest"][0] += json.load(open(os.path.join(pd, f"g_vs_ref_{tag}_selftest.json")))["selftest_flipped"]
        P["selftest"][1] += st["kept_ref_removed_g"] + st["removed_ref_kept_g"]
        t = json.load(open(os.path.join(pd, f"truth_g3d_{tag}_corr.json")))
        g = json.load(open(os.path.join(pd, f"g_vs_ref_{tag}_corr.json")))["noveto_all_selected"]
        tot = t["total_2x2_[refkept][gkept]"]
        if [[g["removed_both"], g["removed_ref_kept_g"]], [g["kept_ref_removed_g"], g["kept_both"]]] != tot:
            P["problems"].append(f"{j}: truth table total {tot} differs from g_vs_ref")
        um = t["unmatched_2x2_[refkept][gkept]"]
        P["unmatched_disc"] += um[0][1] + um[1][0]
        P.setdefault("unmatched_n", 0)
        P["unmatched_n"] += sum(map(sum, um))
        for b in t["bins"]:
            key = "all" if b["lxy"] == "all" else tuple(b["lxy"])
            acc = P["bins"].setdefault(key, {c: 0 for c in TB})
            for c in TB:
                acc[c] += b[c]
    P["yield"] = {s: cutflow_last(os.path.join(pd, f"proc_{s}_cutflow.txt")) for s in ("ref", "ours")}
    for s in ("ref", "ours"):
        e = json.load(open(os.path.join(pd, f"proc_{s}_columns.json")))["entries"]
        if e != P["events"]:
            P["problems"].append(f"processor {s} read {e} events, the jobs hold {P['events']}")
    return P


def add(A, B):
    for k in ("corr", "uncorr", "self"):
        for c in T2:
            A[k][c] += B[k][c]
    for key, b in B["bins"].items():
        acc = A["bins"].setdefault(key, {c: 0 for c in TB})
        for c in TB:
            acc[c] += b[c]
    for k in ("unmatched_disc", "unmatched_n", "events"):
        A[k] += B[k]
    A["selftest"] = [A["selftest"][0] + B["selftest"][0], A["selftest"][1] + B["selftest"][1]]
    for s in ("ref", "ours"):
        for ch, v in B["yield"][s].items():
            A["yield"][s][ch] = A["yield"][s].get(ch, 0) + v
    A["problems"] += B["problems"]


def empty():
    return {"corr": {c: 0 for c in T2}, "uncorr": {c: 0 for c in T2}, "self": {c: 0 for c in T2}, "bins": {},
            "unmatched_disc": 0, "unmatched_n": 0, "events": 0, "selftest": [0, 0], "yield": {"ref": {}, "ours": {}}, "problems": []}


def same(t):
    return t["kept_both"] + t["removed_both"]


def row(name, t):
    return "| %s | %d | %s | %d | %d | %d / %d |" % (name, t["n"], pct(same(t), t["n"]), t["removed_ref_kept_g"],
                                                    t["kept_ref_removed_g"], t["kept_near_g"], t["kept_near_ref"])


def req_a(G):
    t = G["corr"]
    ok = 100 * same(t) >= 99 * t["n"]
    lines, okb = [], True
    for key in sorted(k for k in G["bins"] if k != "all"):
        b = G["bins"][key]
        n = b["dup_n"] + b["dist_n"]
        dis = b["dup_refrem_gkept"] + b["dup_refkept_grem"] + b["dist_refrem_gkept"] + b["dist_refkept_grem"]
        if n == 0:
            continue
        flag = ""
        if n > LXY_MIN_N:
            m = 100 * (n - dis) >= 98 * n
            okb &= m
            flag = " (n > 500: %s)" % ("met" if m else "NOT MET")
        lines.append("    Lxy %s cm: %s%s" % (lab(key), pct(n - dis, n), flag))
    lines.append("    no generated match: %d muons, %d with different decisions" % (G["unmatched_n"], G["unmatched_disc"]))
    return ok and okb, "%s; Lxy bins with more than 500 muons: %s" % (pct(same(t), t["n"]), "all met" if okb else "NOT all met"), lines


def req_b(t):
    rem = t["removed_ref_kept_g"] + t["removed_both"]
    if rem == 0:
        return None, "no muon removed by the reference"
    return 100 * t["removed_both"] >= 99 * rem, pct(t["removed_both"], rem)


def req_c(G):
    ok, lines = True, []
    for key in ["all"] + sorted(k for k in G["bins"] if k != "all"):
        b = G["bins"][key]
        for cls, n, r, g in (("P(removed | duplicate)", b["dup_n"], b["dup_removed_ref"], b["dup_removed_g"]),
                             ("P(kept | distinct)", b["dist_n"], b["dist_kept_ref"], b["dist_kept_g"])):
            if n == 0 or (key != "all" and n <= LXY_MIN_N):
                continue
            m = 100 * g >= 100 * r - n
            ok &= m
            lines.append("    Lxy %s cm, %s: reference %s | ours %s | %s" % (lab(key), cls, pct(r, n), pct(g, n), "met" if m else "NOT MET"))
    return ok, lines


def req_d(y):
    ok, parts = True, []
    for ch in ("4mu", "2mu2e"):
        r, g = y["ref"].get(ch, 0), y["ours"].get(ch, 0)
        if r == 0 and g == 0:
            parts.append(f"{ch} 0 / 0 (no events)")
            continue
        m = r > 0 and 50 * abs(g - r) <= r
        ok &= m
        parts.append("%s ours %d / reference %d%s" % (ch, g, r, "" if not r else " (%+.2f%%)" % (100.0 * (g - r) / r)) + ("" if m else " OUTSIDE 2%"))
    return ok, "; ".join(parts)


def word(ok):
    return "not applicable" if ok is None else ("met" if ok else "FAILED")


def main():
    era, joblist, d = sys.argv[1:4]
    pts = [l.split() for l in open(joblist) if l.strip()]
    groups, per_point = {}, []
    for name, label, *jobs in pts:
        p = grid.parse(name)
        P = read_point(d, name, jobs)
        per_point.append((label, p, len(jobs), P))
        add(groups.setdefault((label, p["channel"]), empty()), P)
    order = sorted(groups, key=lambda k: (float(k[0][:-2]), k[1]))
    print(f"# era {era}: {len(pts)} points, {sum(len(j) for _, _, *j in pts)} jobs, {sum(P['events'] for *_, P in per_point)} events")
    probs = [(p["name"], x) for _, p, _, P in per_point for x in P["problems"]]
    print("\n## Bookkeeping and controls")
    print("problems (joins, exit codes, processor entries, truth totals):", "none" if not probs else "")
    for n, x in probs:
        print("  ", n, x)
    tot = empty()
    for k in groups:
        add(tot, groups[k])
    print("reference corrected vs itself (must be 100%%): %s" % pct(same(tot["self"]), tot["self"]["n"]))
    print("selftest (every 50th selected muon flipped): flipped %d, reported %d -> %s" % (tot["selftest"][0], tot["selftest"][1], "PASS" if tot["selftest"][0] == tot["selftest"][1] else "FAIL"))
    print("\nnegative control: reference with its stored nSegments (2 x nDTSegments, no CSC) against ours, per group")
    print("| group | selected DSA muons | same decision | reference removes, ours keeps | reference keeps, ours removes | kept next to a PF muon: ours / reference |")
    print("|---|---|---|---|---|---|")
    for k in order:
        print(row(f"{k[0]} {k[1]}", groups[k]["uncorr"]))
    print(row("all", tot["uncorr"]))
    print("\n## Results per group (reference: nSegments = nDTSegments + ceil(trkNumCSCHits / 6))")
    print("| group | selected DSA muons | same decision | reference removes, ours keeps | reference keeps, ours removes | kept next to a PF muon: ours / reference |")
    print("|---|---|---|---|---|---|")
    for k in order:
        print(row(f"{k[0]} {k[1]}", groups[k]["corr"]))
    print(row("all", tot["corr"]))
    print("\n## Requirements per group")
    for k in order:
        G = groups[k]
        okA, txtA, linesA = req_a(G)
        okB, txtB = req_b(G["corr"])
        okC, linesC = req_c(G)
        okD, txtD = req_d(G["yield"])
        print(f"\n### {k[0]} {k[1]} ({G['events']} events)")
        print(f"A {word(okA)}: {txtA}")
        for l in linesA:
            print(l)
        print(f"B {word(okB)}: reference-removed also removed {txtB}")
        print(f"C {word(okC)}:")
        for l in linesC:
            print(l)
        print(f"D {word(okD)}: {txtD}")
    print("\n## Per point (information only)")
    print("| decay length | channel | m(Bs) | m(Zd) | ctau label | jobs | selected | same decision | ref removes, ours keeps | ref keeps, ours removes | kept near PF: ours / ref | B | 4mu ours / ref | 2mu2e ours / ref |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for label, p, nj, P in sorted(per_point, key=lambda x: (float(x[0][:-2]), x[1]["channel"], x[1]["mbs"], x[1]["mzd"])):
        t = P["corr"]
        okB, txtB = req_b(t)
        y = P["yield"]
        print("| %s | %s | %d | %g | %g | %d | %d | %s | %d | %d | %d / %d | %s | %d / %d | %d / %d |" % (
            label, p["channel"], p["mbs"], p["mzd"], p["ctau_label"], nj, t["n"], pct(same(t), t["n"]), t["removed_ref_kept_g"],
            t["kept_ref_removed_g"], t["kept_near_g"], t["kept_near_ref"], txtB, y["ours"].get("4mu", 0), y["ref"].get("4mu", 0),
            y["ours"].get("2mu2e", 0), y["ref"].get("2mu2e", 0)))


if __name__ == "__main__":
    main()
