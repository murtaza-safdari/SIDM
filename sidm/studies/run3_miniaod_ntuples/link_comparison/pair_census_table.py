#!/usr/bin/env python
"""Tables of the census per generated dark photon (pair_census.py): classes (n_pf, n_dsa) with the distribution of the kept
DSA muons per method, by dark-photon mass and generated Lxy; every DSA muon on which the reference and ours differ, with its
class and whether our decision moves its pair toward or away from the ideal outcome; the charge-based labels against the
classes; the good PF muons that remove each differing DSA muon; a disagreement is undetermined when its class has no ideal
outcome or when a removing PF muon is assigned to no dark photon. Intervals: Clopper-Pearson 68%
(one-sided upper bound for 0 of n).

With --events (census_events.py): the signal events of the 52 chunks whose 4mu or 4mu_sr decision differs between the two
sets of columns, per package, with the DSA muons whose decision differs, and the net change sorted by cause.

usage: python -I pair_census_table.py CENSUS_DIR --csv OUT.csv --md OUT.md [--events census_events.parquet]
"""
import argparse, io, json, os, sys

import numpy as np, pandas as pd
from scipy.stats import beta

CL = 0.6827
LXY = [0, 1, 10, 30, 60, 110, 1e9]
CSV = []


def cp(k, n):
    if n <= 0:
        return np.nan, np.nan, np.nan
    if k == 0:
        return 0.0, 0.0, 1 - (1 - CL) ** (1 / n)
    a = (1 - CL) / 2
    return k / n, beta.ppf(a, k, n - k + 1), (1.0 if k >= n else beta.ppf(1 - a, k + 1, n - k))


def out(item, sample, sel, bin_, quantity, num, den, value, lo=np.nan, hi=np.nan):
    up95 = (1 - 0.05 ** (1 / den)) if (num == 0 and isinstance(den, (int, np.integer)) and den > 0 and value == 0) else np.nan
    CSV.append(dict(part="census", item=item, sample=sample, selection=sel, bin=str(bin_), quantity=quantity, numerator=num,
                    denominator=den, value=value, low=lo, high=hi, upper95=up95))


def cls(r):
    if r.n_dsa == 0:
        return "(any, 0)"
    if r.n_pf == 2:
        return "(2, k>=1)"
    if r.n_pf == 1 and r.n_dsa == 2:
        return "(1, 2)"
    if r.n_pf == 0:
        return "(0, k>=1)"
    if r.n_pf == 1 and r.n_dsa == 1:
        return "(1, 1)"
    return "other"


def ideal(r):
    return {"(2, k>=1)": 0, "(1, 2)": 1, "(0, k>=1)": r.n_dsa}.get(r["class"], np.nan)


# 4mu yields of the earlier runs of the same chunks (ref, ours = G2): frozen_test/out_of_sample/report_oos_pooled.txt with
# the package of the frozen test, selection_on_main/README.md with the package of selection_on_main
STORED_4MU = {"frozen": (865, 858), "main": (686, 677)}
PKG_LABEL = {"frozen": "package of the frozen test", "main": "package of selection_on_main"}


def muon_cause(m):
    """the cause category of one DSA muon whose decision differs"""
    lab = {0: "duplicate", 1: "distinct", -1: "unmatched"}[m["charge_label"]]
    if m["cls"] == "(1, 1)":
        return f"class (1, 1), charge label {lab}"
    if m["direction"] == "toward":
        return "duplicate the reference keeps" if m["ours_decision"].startswith("ours removes") else "ours keeps a muon the reference wrongly removes"
    if m["direction"] == "away":
        return "sibling ours removes" if m["ours_decision"].startswith("ours removes") else "ours keeps a duplicate the reference removes"
    if m["cls"] == "no dark photon in acceptance":
        return "undetermined: no dark photon in acceptance"
    return f"undetermined: removing PF muon ({m['trigger_case']}), count only {m['count_direction']}"


def sample_of():
    """chunk tag -> signal sample (the SAMPLE column of frozen_test/out_of_sample/oos_follow_{1,2}.txt)"""
    d = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "frozen_test", "out_of_sample")
    m = {}
    for f in ("oos_follow_1.txt", "oos_follow_2.txt"):
        for l in open(os.path.join(d, f)):
            t = l.split()
            if len(t) >= 2:
                m[t[0]] = t[1]
    return m


def event_section(path):
    E = pd.read_parquet(path)
    SM = sample_of()
    if set(E.tag) - set(SM):
        sys.exit(f"chunks without a sample name: {sorted(set(E.tag) - set(SM))}")
    E["sample"] = E.tag.map(SM)
    T = pd.read_parquet(path.replace(".parquet", "_totals.parquet"))
    print("## Signal events whose 4mu decision differs (event level)\n")
    print("The 52 chunks of frozen_test/out_of_sample (22,400 events) through the processor again, reference (ref: "
          "run_proc_alias.py --flavour asprod --nseg-correction on the EXONanoAOD of the chunk) and ours (G2: run_proc_g2.py "
          "--prefix G2_ on our diagnostic NANO with the scaled-window friend), with the package of the frozen test and with "
          "the package of selection_on_main, as in those runs (tools unchanged, channel list extended by base_sr, 4mu_sr, "
          "2mu2e_sr), the selected events recorded (jobs/oos_events/). The two runs of a chunk read different files (the "
          "EXONanoAOD and our NANO), so objects other than the DSA cross-cleaning columns can differ too. DSA muons whose "
          "decision differs: those of the census (selected on both sides). Raw events.\n")
    print("| package | channel | events, reference | events, ours | ours loses | ours gains | net (reference - ours) |")
    print("|---|---|---|---|---|---|---|")
    for pkg in sorted(set(T.package)):
        for ch in ("4mu", "4mu_sr"):
            r = int(T[(T.package == pkg) & (T.channel == ch) & (T.flavour == "ref")].events.sum())
            g = int(T[(T.package == pkg) & (T.channel == ch) & (T.flavour == "G2")].events.sum())
            q = E[(E.package == pkg) & (E.channel == ch)]
            lo, ga = int((q.move == "ours loses it").sum()), int((q.move == "ours gains it").sum())
            if r - g != lo - ga:
                sys.exit(f"{pkg} {ch}: net {r - g} differs from the listed events {lo} - {ga}")
            if ch == "4mu" and (r, g) != STORED_4MU[pkg]:
                sys.exit(f"{pkg}: 4mu {r} / {g}, the earlier runs gave {STORED_4MU[pkg]}")
            print(f"| {PKG_LABEL[pkg]} | {ch} | {r:,} | {g:,} | {lo} | {ga} | {r - g} |")
            for k, v in (("events_reference", r), ("events_ours", g), ("ours_loses", lo), ("ours_gains", ga), ("net", r - g)):
                out("events_4mu", pkg, ch, "", k, v, 22400 if k.startswith("events") else "", v)
    print(f"\nCheck: the 4mu yields equal those of the earlier runs ({', '.join(f'{PKG_LABEL[k]} {v[0]} / {v[1]}' for k, v in STORED_4MU.items())}); "
          "in every run the listed events equal the last cutflow row of each channel.\n")
    print("Every event whose decision differs. DSA muons: index, our decision, census class, direction (and the count-only "
          "direction where it differs), "
          "removing PF muons (Muon index : shared segments : assigned dark photon : dR to the nearest generated muon : its dark "
          "photon), charge label, generated pT [GeV] and Lxy [cm]. Lepton jets: [PF muons, DSA muons, electrons, photons] per "
          "lepton jet (— not selected). Truth of the DSA muon (from the EXONanoAOD of the chunk): its pT [GeV], pT error and "
          "charge; the good PF muons assigned to its dark photon (pT, charge); the dark photon's two generated muons (pT, charge, "
          "dR to the DSA muon at the vertex, the direction truth_g3d.py matches on); pT ratio = pT(DSA) / pT of the generated "
          "muon the charge label assigns it (nearest of its charge within dR < 0.3; * when that muon is not of this dark "
          "photon); dR diff = dR to the generated muon of the other charge minus dR to the one of the same charge.\n")
    print("Sample: channel, m(Bs), m(Zd), ctau of the chunk's signal point (frozen_test/out_of_sample/oos_follow_{1,2}.txt).\n")
    print("| package | channel | sample | chunk:event | ours | DSA muons whose decision differs | truth of the DSA muon | pT ratio | dR diff | "
          "lepton jets, reference | lepton jets, ours |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    win = {}
    lab = {0: "duplicate", 1: "distinct", -1: "unmatched"}
    cause, csm = {}, {}
    for _, r in E.sort_values(["package", "channel", "tag", "event"]).iterrows():
        ms = json.loads(r.dsa)
        cells = []
        for m in ms:
            rm = ", ".join(f"{x['pf']}:{x['nshared']}:{x['zd']}:{x['gen_dr']:.2f}:{x['gen_zd']}" for x in m["removing"])
            dr = m["direction"] + (f" (count only: {m['count_direction']})" if m["count_direction"] != m["direction"] else "")
            cells.append(f"{m['idx']}: {m['ours_decision']}, {m['cls']}, {dr}, [{rm}], "
                         f"{lab[m['charge_label']]}, {m['gen_pt']:.1f}, {m['gen_lxy']:.2f}")
        c = "; ".join(cells) if cells else "none"
        tr, rat, dd = [], [], []
        for m in ms:
            t = m["truth"]
            pf = ", ".join(f"{x['pt']:.1f} ({x['charge']:+d})" for x in t["pf_same_zd"]) or "none"
            gn = ", ".join(f"{x['pt']:.1f} ({x['charge']:+d}, dR {x['dR']:.3f})" for x in t["gen"])
            tr.append(f"DSA {t['dsa_pt']:.1f} +- {t['dsa_ptErr']:.1f} ({t['dsa_charge']:+d}); PF {pf}; generated {gn}")
            rat.append("—" if t["pt_ratio"] is None else f"{t['pt_ratio']:.2f}" + ("" if t["label_gen_in_zd"] else "*"))
            dd.append("—" if t["dR_diff"] is None else f"{t['dR_diff']:+.3f}")
            inw = t["pt_ratio"] is not None and 0.67 < t["pt_ratio"] < 1.5
            win.setdefault((r.package, r.channel), {}).setdefault((r.move, inw), 0)
            win[(r.package, r.channel)][(r.move, inw)] += 1
        if ms:
            k = " + ".join(sorted({muon_cause(m) for m in ms}))
        else:
            k = "no DSA decision differs: lepton jets " + ("differ" if r.lj_ref != r.lj_ours else "equal") + " in content"
        sign = 1 if r.move == "ours loses it" else -1
        cause.setdefault((r.package, r.channel, k), [0, 0])[0 if sign > 0 else 1] += 1
        csm.setdefault((r.package, r.channel, k), {}).setdefault(r["sample"], [0, 0])[0 if sign > 0 else 1] += 1
        ljr = r.lj_ref.replace(" ", "") if r.lj_ref else "—"
        ljg = r.lj_ours.replace(" ", "") if r.lj_ours else "—"
        print(f"| {r.package} | {r.channel} | {r['sample']} | {r.tag}:{r.event} | {r.move} | {c} | {'; '.join(tr) or '—'} | "
              f"{'; '.join(rat) or '—'} | {'; '.join(dd) or '—'} | {ljr} | {ljg} |")
    print()
    print("pT(DSA) / pT of the charge label's generated muon inside 0.67-1.5 (the J/psi ownership window on pT(DSA)/pT(i)), "
          "per DSA muon whose decision differs:\n")
    print("| package | channel | ours loses: inside / outside | ours gains: inside / outside |")
    print("|---|---|---|---|")
    for (pkg, ch), w in sorted(win.items()):
        g = lambda mv, i: w.get((mv, i), 0)
        print(f"| {pkg} | {ch} | {g('ours loses it', True)} / {g('ours loses it', False)} | {g('ours gains it', True)} / {g('ours gains it', False)} |")
        for mv, lab_ in (("ours loses it", "loses"), ("ours gains it", "gains")):
            for i, il in ((True, "inside"), (False, "outside")):
                out("events_4mu_ptratio_window", pkg, ch, lab_, il, g(mv, i), "", g(mv, i))
    print()
    for pkg in sorted(set(E.package)):
        ts = [m["truth"] for _, r in E[(E.package == pkg) & (E.channel == "4mu")].iterrows() for m in json.loads(r.dsa)]
        dd = [abs(t["dR_diff"]) for t in ts if t["dR_diff"] is not None]
        rr = [t["pt_ratio"] for t in ts if t["pt_ratio"] is not None]
        rel = [t["dsa_ptErr"] / t["dsa_pt"] for t in ts]
        print(f"- {PKG_LABEL[pkg]}, 4mu: of {len(ts)} DSA muons whose decision differs, {sum(x < 0.02 for x in dd)} lie within 0.02 in dR "
              f"of both generated muons of their dark photon (largest |dR diff| {max(dd):.3f}); {sum(x < 0.67 for x in rr)} carry less "
              f"than 0.67 of the pT of the generated muon the charge label assigns them (median ratio {np.median(rr):.2f}); the median "
              f"pT error / pT of the DSA muon is {np.median(rel):.2f}.")
        out("events_4mu_truth", pkg, "4mu", "", "dR_diff_below_0.02", sum(x < 0.02 for x in dd), len(dd), sum(x < 0.02 for x in dd))
        out("events_4mu_truth", pkg, "4mu", "", "pt_ratio_below_0.67", sum(x < 0.67 for x in rr), len(rr), sum(x < 0.67 for x in rr))
        out("events_4mu_truth", pkg, "4mu", "", "median_pt_ratio", "", len(rr), float(np.median(rr)))
        out("events_4mu_truth", pkg, "4mu", "", "median_rel_pt_error", "", len(rel), float(np.median(rel)))
    print()
    print("Events lost and gained by ours, per signal sample:\n")
    print("| package | channel | sample | ours loses | ours gains | net |")
    print("|---|---|---|---|---|---|")
    for (pkg, ch, sm), q in E.groupby(["package", "channel", "sample"]):
        lo, ga = int((q.move == "ours loses it").sum()), int((q.move == "ours gains it").sum())
        print(f"| {pkg} | {ch} | {sm} | {lo} | {ga} | {lo - ga} |")
        for k, v in (("ours_loses", lo), ("ours_gains", ga), ("net", lo - ga)):
            out("events_4mu_sample", pkg, ch, sm, k, v, "", v)
    print()
    print("Sum-up: the net change (reference - ours) by cause. The cause of an event is that of its DSA muons whose decision "
          "differs (by the census class, the direction of the census section above, and for the class (1, 1) the charge "
          "label); 'count only' gives the direction the kept count alone would assign.\n")
    print("| package | channel | cause | ours loses | ours gains | net | samples (loses / gains) |")
    print("|---|---|---|---|---|---|---|")
    for (pkg, ch, k), (lo, ga) in sorted(cause.items()):
        sms = ", ".join(f"{sm} {a}/{b}" for sm, (a, b) in sorted(csm[(pkg, ch, k)].items()))
        print(f"| {pkg} | {ch} | {k} | {lo} | {ga} | {lo - ga} | {sms} |")
        out("events_4mu_cause", pkg, ch, k, "net", lo - ga, "", lo - ga)
        out("events_4mu_cause", pkg, ch, k, "ours_loses", lo, "", lo)
        out("events_4mu_cause", pkg, ch, k, "ours_gains", ga, "", ga)
    print()

    def group(k):
        if k == "duplicate the reference keeps":
            return "duplicates the reference keeps"
        if k == "sibling ours removes":
            return "siblings ours removes"
        if k == "ours keeps a duplicate the reference removes":
            return "duplicates ours keeps (the reference removes them)"
        if k == "ours keeps a muon the reference wrongly removes":
            return "muons the reference wrongly removes (ours keeps them)"
        if k.startswith("class (1, 1), charge label ") and "+" not in k:
            return "class (1, 1), labelled " + k.rsplit(" ", 1)[1]
        if k.startswith("undetermined") and "+" not in k:
            return "undetermined"
        return "anything else"
    G = ["duplicates the reference keeps", "siblings ours removes", "duplicates ours keeps (the reference removes them)",
         "muons the reference wrongly removes (ours keeps them)", "class (1, 1), labelled distinct", "class (1, 1), labelled duplicate",
         "class (1, 1), labelled unmatched", "undetermined", "anything else"]
    for pkg in sorted({k[0] for k in cause}):
        for ch in ("4mu", "4mu_sr"):
            net = {g: 0 for g in G}
            for (p_, c_, k), (lo, ga) in cause.items():
                if p_ == pkg and c_ == ch:
                    net[group(k)] += lo - ga
            tot = sum(net.values())
            print(f"- {PKG_LABEL[pkg]}, {ch}: net {tot} = " + ", ".join(f"{net[g]} {g}" for g in G) + ".")
            for g in G:
                out("events_4mu_net_by_group", pkg, ch, g, "net", net[g], tot, net[g])
    print("\nThe classes and directions are those of the census: a class (1, 1) muon has no ideal outcome, so whether ours "
          "removes a duplicate the reference keeps or the sibling of the PF muon is not decided by the census; the charge "
          "label (truth_g3d.py: the generated muon nearest to the DSA muon among those of its reconstructed charge, within dR < "
          "0.3; duplicate when a good PF muon is matched to the same one) is the only truth information on it here, and it "
          "relies on the DSA muon's charge, which the census leaves out.\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("census")
    ap.add_argument("--csv", required=True)
    ap.add_argument("--md", required=True)
    ap.add_argument("--events")
    args = ap.parse_args()
    P = pd.read_parquet(os.path.join(args.census, "census_pairs.parquet"))
    D = pd.read_parquet(os.path.join(args.census, "census_dsa.parquet"))
    info = json.load(open(os.path.join(args.census, "census_info.json")))
    P["class"] = P.apply(cls, axis=1)
    P["ideal"] = P.apply(ideal, axis=1)
    methods = [m for m in ("ref", "ours", "D0", "D1", "D2pp", "D3") if f"n_kept_{m}" in P.columns]
    buf = io.StringIO(); so, sys.stdout = sys.stdout, buf
    print("# Census per generated dark photon, without the DSA charge\n")
    print("Dark photons with two final-state muons, both |eta| < 2.4 and pT > 5 GeV. Reconstructed muons are assigned to the "
          "nearest dark photon (dR < 0.3 at the vertex to either generated muon, no charge requirement). n_pf: good PF muons; "
          "n_dsa: selected DSA muons before the cross-cleaning; n_kept: those a method keeps. Ideal n_kept: (2, k>=1) -> 0, "
          "(1, 2) -> 1, (0, k>=1) -> k; (1, 1) undetermined. Methods: hit-based reference (ref), ours (scaled windows), D0 "
          "(stored segment matches); D1, D2pp, D3 on the five files only. Intervals 68% Clopper-Pearson.\n")
    # oracle
    fives = [i for i in info if not i["tag"].startswith("O")]; chunks = [i for i in info if i["tag"].startswith("O")]
    nd5, nd52 = sum(i["ref_ours_differ"] for i in fives), sum(i["ref_ours_differ"] for i in chunks)
    for i in info:
        n = int((P.tag == i["tag"]).sum())
        if n != i["dark_photons_in_acceptance"]:
            sys.exit(f"{i['tag']}: class counts {n} differ from the dark photons in acceptance")
    print(f"Checks: on every file the class counts sum to the dark photons in acceptance (five files {sum(i['dark_photons_in_acceptance'] for i in fives):,}, "
          f"52 chunks {sum(i['dark_photons_in_acceptance'] for i in chunks):,}); DSA muons on which the reference and ours differ: {nd5} on the "
          f"five files, {nd52} on the 52 chunks.\n")
    for g, ii, nd in (("five files", fives, nd5), ("52 chunks", chunks, nd52)):
        den = sum(i["selected_dsa"] for i in ii)
        out("checks", g, "", "", "ref_ours_differ", nd, den, nd / den)
    if (nd5, nd52) != (10, 83):
        sys.exit(f"disagreements {nd5}, {nd52}: expected 10 and 83")

    def class_table(title, groups):
        print(f"## {title}\n")
        print("At the ideal outcome: Clopper-Pearson, 68% (one-sided upper bound for 0 of n).\n")
        print("| group | class | dark photons | method | at the ideal outcome | n_kept = 0 / 1 / 2 / >2 |")
        print("|---|---|---|---|---|---|")
        for g, sel in groups:
            Q = P[sel]
            for c in ("(2, k>=1)", "(1, 2)", "(0, k>=1)", "(1, 1)", "(any, 0)", "other"):
                q = Q[Q["class"] == c]
                out("classes", g, c, title, "dark_photons", len(q), len(Q), len(q) / max(len(Q), 1))
                if c in ("(any, 0)", "other") or len(q) == 0:
                    print(f"| {g} | {c} | {len(q):,} | | | |")
                    continue
                for m in methods:
                    qm = q[q[f"n_kept_{m}"].notna()]   # D1, D2pp, D3 exist on the five files only
                    if len(qm) == 0:
                        continue
                    nk = qm[f"n_kept_{m}"]
                    lab = "" if len(qm) == len(q) else f" (of {len(qm):,} with the column)"
                    dist = [int((nk == 0).sum()), int((nk == 1).sum()), int((nk == 2).sum()), int((nk > 2).sum())]
                    for v, cnt in zip(("0", "1", "2", ">2"), dist):
                        out("classes", g, c, title, f"n_kept_{m}={v}", cnt, len(qm), cnt / len(qm))
                    if c == "(1, 1)":
                        print(f"| {g} | {c} | {len(q):,} | {m}{lab} | undetermined | {' / '.join(map(str, dist))} |")
                        continue
                    k = int((nk == qm.ideal).sum())
                    p, lo, hi = cp(k, len(qm))
                    out("classes", g, c, title, f"ideal_{m}", k, len(qm), p, lo, hi)
                    print(f"| {g} | {c} | {len(q):,} | {m}{lab} | {100 * p:.2f}% [{100 * lo:.2f}, {100 * hi:.2f}] ({k:,}) | {' / '.join(map(str, dist))} |")
        print()

    allsel = np.ones(len(P), bool)
    class_table("Classes, summed and per set", [("all", allsel), ("five files", (P.set == "five files").values), ("52 chunks", (P.set == "52 chunks").values)])
    class_table("Classes by dark-photon mass", [(f"m(Zd) {m} GeV", (P.mzd == m).values) for m in sorted(set(P.mzd), key=float)])
    class_table("Classes by generated Lxy [cm]", [(f"Lxy {lo:g}-{hi:g}", ((P.lxy >= lo) & (P.lxy < hi)).values) for lo, hi in zip(LXY[:-1], LXY[1:])])

    # disagreements
    print("## DSA muons on which the reference and ours differ\n")
    d = D[D.keep_ref != D.keep_ours].merge(P[["tag", "event", "zd", "class", "ideal", "n_pf", "n_dsa", "n_kept_ref", "n_kept_ours", "set"]].rename(columns={"set": "pset"}),
                                            on=["tag", "event", "zd"], how="left")
    d["class"] = d["class"].fillna("no dark photon in acceptance")
    dev = d.n_kept_ref - d.ideal

    def trigger_case(r):
        """the good PF muons whose slot removes the DSA muon, for the method that removes it: 'unassigned' when one of them
        is assigned to no dark photon (the disagreement is then undetermined), 'same dark photon' when one is assigned to the
        DSA muon's own (the normal case: the class counts it), else ''"""
        t = json.loads(r.trig_ours if not r.keep_ours else r.trig_ref)
        if not t:
            sys.exit(f"{r.tag} {r.event} {r.idx}: a removal without a removing slot")
        if any(x["zd"] < 0 for x in t):
            return "unassigned"
        if any(x["zd"] == r.zd for x in t):
            return "same dark photon"
        return ""

    def direction(r, dv):
        if r["class"] not in ("(2, k>=1)", "(1, 2)", "(0, k>=1)"):
            return "undetermined (class)"
        if r.trigger_case == "unassigned":
            return "undetermined (removing PF muon)"
        if not r.keep_ours:   # ours removes, the reference keeps
            return "toward" if dv > 0 else "away"
        return "toward" if dv < 0 else "away"   # ours keeps, the reference removes

    def count_direction(r, dv):
        """the direction from the kept count alone, without the removing PF muon (the rule before it was considered)"""
        if r["class"] not in ("(2, k>=1)", "(1, 2)", "(0, k>=1)"):
            return "undetermined (class)"
        return ("toward" if dv > 0 else "away") if not r.keep_ours else ("toward" if dv < 0 else "away")

    d["trigger_case"] = [trigger_case(r) for _, r in d.iterrows()]
    d["direction"] = [direction(r, dv) for (_, r), dv in zip(d.iterrows(), dev)]
    d["count_direction"] = [count_direction(r, dv) for (_, r), dv in zip(d.iterrows(), dev)]
    d["ours_decision"] = np.where(d.keep_ours, "ours keeps, reference removes", "ours removes, reference keeps")
    DIRS = ("toward", "away", "undetermined (class)", "undetermined (removing PF muon)")
    LAB = {0: "duplicate", 1: "distinct", -1: "unmatched"}
    print("Direction: whether our decision moves the pair's kept count toward or away from the ideal outcome. Undetermined "
          "(class): the class has no ideal outcome ((1, 1), or no dark photon in acceptance). Undetermined (removing PF muon): "
          "a good PF muon whose slot removes the DSA muon, under the method that removes it, is assigned to no dark photon "
          "(the class may then miss it). A removing PF muon of the DSA muon's own dark photon is the normal case: the class "
          "counts it and the direction stands. Charge label: the charge-based truth label of truth_g3d.py "
          "(duplicate / distinct / unmatched).\n")
    print("| set | our decision | class | toward the ideal | away | undetermined (class) | undetermined (removing PF muon) | charge label duplicate / distinct / unmatched |")
    print("|---|---|---|---|---|---|---|---|")
    for s_ in ("five files", "52 chunks"):
        for od in ("ours removes, reference keeps", "ours keeps, reference removes"):
            for c in sorted(set(d["class"])):
                q = d[(d.set == s_) & (d.ours_decision == od) & (d["class"] == c)]
                if len(q) == 0:
                    continue
                cnt = {x: int((q.direction == x).sum()) for x in DIRS}
                lab = {LAB[k]: int((q.charge_label == k).sum()) for k in LAB}
                print(f"| {s_} | {od} | {c} | " + " | ".join(str(cnt[x]) for x in DIRS) + f" | {lab['duplicate']} / {lab['distinct']} / {lab['unmatched']} |")
                for x, v in cnt.items():
                    out("disagreements", s_, od, c, x, v, len(q), v / len(q))
                for x, v in lab.items():
                    out("disagreements_charge_label", s_, od, c, x, v, len(q), v / len(q))
    print()
    for s_ in ("five files", "52 chunks"):
        q = d[d.set == s_]
        cnt = {}
        for od, tag_ in (("ours removes, reference keeps", "ours_removes"), ("ours keeps, reference removes", "ours_keeps")):
            for x in DIRS:
                cnt[f"{tag_}_{x}"] = int(((q.ours_decision == od) & (q.direction == x)).sum())
        tw = cnt["ours_removes_toward"] + cnt["ours_keeps_toward"]
        aw = cnt["ours_removes_away"] + cnt["ours_keeps_away"]
        nr, nk = int((q.ours_decision == "ours removes, reference keeps").sum()), int((q.ours_decision == "ours keeps, reference removes").sum())
        print(f"- {s_}: {len(q)} disagreements, {tw} toward the ideal and {aw} away. Ours removes a DSA muon the reference keeps in {nr}: "
              f"{cnt['ours_removes_toward']} toward, {cnt['ours_removes_away']} away, {cnt['ours_removes_undetermined (class)']} undetermined by "
              f"class, {cnt['ours_removes_undetermined (removing PF muon)']} undetermined by the removing PF muon. Ours keeps one the "
              f"reference removes in {nk}: {cnt['ours_keeps_toward']} toward, {cnt['ours_keeps_away']} away, "
              f"{cnt['ours_keeps_undetermined (class)']} undetermined by class, {cnt['ours_keeps_undetermined (removing PF muon)']} "
              "undetermined by the removing PF muon.")
        for x, v in cnt.items():
            out("disagreements_summary", s_, "", "", x.replace(" (class)", "_class").replace(" (removing PF muon)", "_removing_pf").replace(" ", "_"),
                v, len(q), v / max(len(q), 1))
    for s_ in ("five files", "52 chunks"):
        q = d[(d.set == s_) & d["class"].isin(["(2, k>=1)", "(1, 2)", "(0, k>=1)"])]
        if len(q) == 0:
            continue
        tc = {x: int((q.trigger_case == x).sum()) for x in ("unassigned", "same dark photon", "")}
        cd = {x: int((q.count_direction == x).sum()) for x in ("toward", "away")}
        print(f"- {s_}, the {len(q)} disagreements in a class with an ideal outcome: the removing PF muon is assigned to no dark photon "
              f"in {tc['unassigned']}, to the DSA muon's own in {tc['same dark photon']}, to the other dark photon in {tc['']}. From the "
              f"kept count alone, without the removing PF muon (column 'count only' below), they would read {cd['toward']} toward "
              f"and {cd['away']} away.")
        for x, v in tc.items():
            out("disagreements_removing_pf", s_, "", "", x or "other dark photon", v, len(q), v / len(q))
        for x, v in cd.items():
            out("disagreements_count_only", s_, "", "", x, v, len(q), v / len(q))
    q = d[(d.set == "52 chunks") & (d.ours_decision == "ours removes, reference keeps")]
    q11 = q[q["class"] == "(1, 1)"]
    print(f"\nWhat the census does not decide. On the 52 chunks ours removes {len(q)} DSA muons that the reference keeps; {len(q11)} of "
          f"them are in the class (1, 1), which has no ideal outcome, and the charge label calls {int((q11.charge_label == 1).sum())} of those "
          f"distinct and {int((q11.charge_label == 0).sum())} duplicate. The census therefore does not decide whether the lower 4mu "
          "yield of ours comes from duplicates the reference keeps or from siblings ours removes. The event-level section below "
          "does not decide it either: it narrows the question to the class (1, 1) DSA muons of the 4mu events whose decision "
          "differs, where only the charge label speaks, and that label rests on the DSA muon's reconstructed charge.\n")
    print("Every disagreement. Removing PF muons (of the method that removes): Muon index : shared segments : assigned dark photon "
          "(-1 none) : dR to the nearest generated muon : that muon's dark photon. Generated pT and Lxy: of the DSA muon's nearest "
          "generated muon.\n")
    print("| set | file | event | DSA index | our decision | class (n_pf, n_dsa) | kept by ref / ours in the pair | direction | count only | "
          "charge label | dark photon | removing PF muons | generated pT [GeV] | generated Lxy [cm] |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for _, r in d.sort_values(["set", "tag", "event", "idx"], ascending=[False, True, True, True]).iterrows():
        nk = "" if pd.isna(r.n_kept_ref) else f"{int(r.n_kept_ref)} / {int(r.n_kept_ours)}"
        cl = r["class"] if pd.isna(r.n_pf) else f"{r['class']} = ({int(r.n_pf)}, {int(r.n_dsa)})"
        t = json.loads(r.trig_ours if not r.keep_ours else r.trig_ref)
        ts = ", ".join(f"{x['pf']}:{x['nshared']}:{x['zd']}:{x['gen_dr']:.2f}:{x['gen_zd']}" for x in t)
        print(f"| {r.set} | {r.tag} | {r.event} | {r.idx} | {r.ours_decision} | {cl} | {nk} | {r.direction} | {r.count_direction} | {LAB[int(r.charge_label)]} | "
              f"{int(r.zd)} | {ts} | {r.gen_pt:.1f} | {r.gen_lxy:.2f} |")
    print()
    d.to_parquet(os.path.join(args.census, "census_disagreements.parquet"), index=False)

    # charge-based labels against the classes
    print("## Charge-based truth labels against the classes (selected DSA muons of dark photons in acceptance)\n")
    x = D[D.in_acc].merge(P[["tag", "event", "zd", "class"]], on=["tag", "event", "zd"], how="left")
    lab = {0: "duplicate", 1: "distinct", -1: "unmatched"}
    print("| class | duplicate | distinct | unmatched |")
    print("|---|---|---|---|")
    for c in ("(2, k>=1)", "(1, 2)", "(0, k>=1)", "(1, 1)", "other"):
        q = x[x["class"] == c]
        cnt = {lab[k]: int((q.charge_label == k).sum()) for k in lab}
        print(f"| {c} | {cnt['duplicate']:,} | {cnt['distinct']:,} | {cnt['unmatched']:,} |")
        for k, v in cnt.items():
            out("charge_labels", "all", c, "", k, v, len(q), v / max(len(q), 1))
    q = x[x["class"] == "(2, k>=1)"]
    print(f"\nIn the class (2, k>=1) the charge-based label is duplicate for {int((q.charge_label == 0).sum()):,} of {len(q):,} DSA muons.\n")
    if args.events:
        event_section(args.events)
    sys.stdout = so
    open(args.md, "w").write(buf.getvalue())
    pd.DataFrame(CSV).to_csv(args.csv, index=False)


if __name__ == "__main__":
    main()
