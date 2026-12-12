#!/usr/bin/env python
"""Tables of the Z and J/psi control samples from the parquet files of control_samples.py: Z -> mumu duplicate removal and J/psi -> mumu sibling false
removal, data against simulation, with Clopper-Pearson 68% intervals and the data/simulation ratio; the oracle (our
scaled-window decision against the producer's production columns on every Z data probe DSA muon).

Sidebands: subtracted only when they hold more than 1% of the window (the Z sideband probes
are prompt muons as well, so a subtracted removal rate can exceed 100%, and the all-probe rate is also given unsubtracted) (Z: 70-81 and 101-111 GeV, scaled by the width
ratio 20/21; J/psi: 2.6-2.8 and 3.4-3.6 GeV, width ratio 1). A subtracted rate is (k_w - a k_sb) / (n_w - a n_sb); its
interval is the Clopper-Pearson interval of the window counts shifted to that central value (the subtraction's own
uncertainty is not included); the ratio's uncertainty adds the two half-widths in quadrature, relative.

usage: python -I control_samples_table.py ANA_DIR > results_control_samples.md   (exit 1 if the oracle fails)
"""
import glob, os, sys

import numpy as np, pandas as pd
from scipy.stats import beta

PT = [10, 20, 30, 45, 60, np.inf]
ETA = [0, 0.9, 1.2, 2.4]
DRV = [0, 0.1, 0.2, 0.3, 0.5, np.inf]
SDIST = [0, 10, 30, 60, 100, np.inf]
ZM = (81, 101); ZSB = ((70, 81), (101, 111)); ZA = 20 / 21
JM = (2.9, 3.3); JSB = ((2.6, 2.8), (3.4, 3.6)); JA = 1.0
Z_METHODS = [("Ours", "ours, scaled windows"), ("Wnoy", "W-noy"), ("Wcms", "W-cms"), ("D1", "arbitrated D1")]
J_METHODS = [("Ours", "ours, scaled windows"), ("Wnoy", "W-noy"), ("Wcms", "W-cms"), ("D1", "arbitrated D1")]


def cp(k, n, cl=0.6827):
    if n <= 0:
        return np.nan, np.nan, np.nan
    a = (1 - cl) / 2
    lo = 0.0 if k == 0 else beta.ppf(a, k, n - k + 1)
    hi = 1.0 if k >= n else beta.ppf(1 - a, k + 1, n - k)
    return k / n, lo, hi


def load(d, pat):
    fs = sorted(glob.glob(os.path.join(d, pat)))
    return pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True) if fs else pd.DataFrame()


def inm(df, lo_hi):
    return (df.mass > lo_hi[0]) & (df.mass < lo_hi[1])


def rate(df, flag, sel_win, sel_sb, a, subtract):
    kw, nw = int(df[flag][sel_win].sum()), int(sel_win.sum())
    ks, ns = int(df[flag][sel_sb].sum()), int(sel_sb.sum())
    p, lo, hi = cp(kw, nw)
    if subtract and nw - a * ns > 0:
        c = (kw - a * ks) / (nw - a * ns)
        lo, hi, p = c - (p - lo), c + (hi - p), c
    return p, lo, hi, kw, nw


def fmt(r):
    p, lo, hi, k, n = r
    return "—" if n == 0 else f"{100 * p:.2f} [{100 * lo:.2f}, {100 * hi:.2f}] ({k:,}/{n:,})"


def ratio(rd, rs):
    if rd[4] == 0 or rs[4] == 0 or rs[0] == 0:
        return "—"
    if rd[0] == 0:
        return "0 (no removal in data)"
    r = rd[0] / rs[0]
    ed = max(rd[0] - rd[1], rd[2] - rd[0]) / rd[0] if rd[0] > 0 else np.inf
    es = max(rs[0] - rs[1], rs[2] - rs[0]) / rs[0]
    return f"{r:.4f} ± {r * np.hypot(ed, es):.4f}"


def binned(df, var, edges, flags, win, sb, a, sub):
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        b = (df[var] >= lo) & (df[var] < hi)
        out.append(((lo, hi), {f: rate(df, f, win & b, sb & b, a, sub) for f in flags}))
    return out


def main():
    d = sys.argv[1]
    fails = []
    zD, zS = load(d, "Data_*_z.parquet"), load(d, "DY_*_z.parquet")
    sD, sS = load(d, "Data_*_zseg.parquet"), load(d, "DY_*_zseg.parquet")
    jD, jS = load(d, "Data_*_jpsi.parquet"), load(d, "Jpsi_*_jpsi.parquet")
    print("# The cross-cleaning cut on Z -> mumu and J/psi -> mumu, 2022 postEE data against simulation\n")
    print("Data: /Muon/Run2022F-22Sep2023-v2/MINIAOD, golden JSON. Simulation: DYto2Mu_MLL-50to120 powheg and "
          "Jpsito2Mu_JpsiPT8 pythia8, Run3Summer22EE MiniAODv4. Intervals: Clopper-Pearson 68%. Object level, control "
          "samples only.\n")

    # ---------------------------------------------------------------- Z
    print("## Z -> mumu: duplicate removal\n")
    zsub = {}
    for name, z in (("data", zD), ("simulation", zS)):
        w, sb = inm(z, ZM), inm(z, ZSB[0]) | inm(z, ZSB[1])
        frac = ZA * sb.sum() / max(w.sum(), 1)
        zsub[name] = frac > 0.01
        m = z.dsa >= 0
        print(f"- {name}: (tag, probe) pairs {int(w.sum()):,} in 81-101 GeV, {int(sb.sum()):,} in the sidebands "
              f"(scaled {ZA * sb.sum():.1f} = {100 * frac:.2f}% of the window: {'subtracted' if zsub[name] else 'not subtracted'}); "
              f"probes with a selected DSA muon within 0.2: {int((w & m).sum()):,} ({100 * (w & m).sum() / max(w.sum(), 1):.1f}%); "
              f"probe among the first five PF muons: {int((w & m & z.probe_in_first5).sum()):,}")
    print()
    flags = [f"removed_{n}" for n, _ in Z_METHODS]
    for title, var, edges in (("DSA pT [GeV]", "dsa_pt", PT), ("|eta| of the DSA muon", "abs_eta", ETA), ("all", None, None)):
        print(f"### Removal efficiency of the probe DSA muon, by {title}\n" if var else "### Removal efficiency, all probes\n")
        print("| bin | method | data | simulation | data / simulation |")
        print("|---|---|---|---|---|")
        res = {}
        for name, z in (("data", zD), ("simulation", zS)):
            z = z[z.dsa >= 0].copy()
            z["abs_eta"] = z.dsa_eta.abs()
            w, sb = inm(z, ZM), inm(z, ZSB[0]) | inm(z, ZSB[1])
            if var is None:
                res[name] = [(("all", ""), {f: rate(z, f, w, sb, ZA, zsub[name]) for f in flags}),
                             (("all, sidebands not subtracted", ""), {f: rate(z, f, w, sb, ZA, False) for f in flags})]
            else:
                res[name] = binned(z, var, edges, flags, w, sb, ZA, zsub[name])
        for (b, rd), (_, rs) in zip(res["data"], res["simulation"]):
            lab = b[0] if isinstance(b[0], str) else (f"{b[0]:g}-{b[1]:g}" if np.isfinite(b[1]) else f"> {b[0]:g}")
            for n, nm in Z_METHODS:
                f = f"removed_{n}"
                print(f"| {lab} | {nm} | {fmt(rd[f])} | {fmt(rs[f])} | {ratio(rd[f], rs[f])} |")
        print()

    # oracle
    zd = zD[zD.dsa >= 0]
    nd = int((zd.removed_Ours != zd.removed_prod).sum())
    ns = int((zS[zS.dsa >= 0].removed_Ours != zS[zS.dsa >= 0].removed_prod).sum())
    print(f"**Oracle**: our scaled-window decision (frozen g2_make.py record, g_vs_ref.decide) against the production "
          f"columns DSAMuonProd_muonMatch*, nSegments, outer directions (cut all): differs on {nd} of {len(zd):,} Z data probe "
          f"DSA muons (all (tag, probe) pairs, 70-111 GeV) and on {ns} of {int((zS.dsa >= 0).sum()):,} in simulation.\n")
    if nd:
        fails.append(f"oracle: {nd} Z data probe DSA muons differ")

    # segments
    print("### Segment matches of the probe PF muon against the propagated probe DSA track\n")
    print("Rows: segment matches of the probe in stations where the DSA track has valid hits and the propagation reached the "
          "chamber; dx over segments with an x measurement (DT with a phi projection, all CSC), dy over those with a y one. "
          "Inside: |dx| < 3 cm x s (ours, s = max(1, 20 GeV / pT)); W-cms: |dx| < 3 cm or pull < 3; |dy| < 5 cm x s.\n")
    print("| subdet | station | segments data / sim | median abs(dx) data / sim [cm] | 95% quantile abs(dx) | inside ours, x | inside W-cms, x | median abs(dy) | inside ours, y |")
    print("|---|---|---|---|---|---|---|---|---|")
    for sub in (1, 2):
        for st in (1, 2, 3, 4):
            cells = []
            pr = {}
            for name, s in (("d", sD), ("s", sS)):
                s = s[(s.subdet == sub) & (s.station == st) & (s.hitStation > 0) & (s.propOk > 0)]
                if (s.mass > ZM[0]).any():
                    s = s[(s.mass > ZM[0]) & (s.mass < ZM[1])]
                xt = (s.subdet == 2) | (s.hasPhi > 0)
                yt = (s.subdet == 2) | (s.hasZed > 0)
                sc = np.maximum(1, 20 / s.dsa_pt)
                ax, ay = s.dx.abs()[xt], s.dy.abs()[yt]
                pr[name] = dict(n=len(s), mx=ax.median(), qx=ax.quantile(0.95), ix=(ax < 3 * sc[xt]).mean(),
                                ic=s.passWcms[xt].mean(), my=ay.median(), iy=(ay < 5 * sc[yt]).mean())
            f2 = lambda k, p: f"{pr['d'][k]:.{p}f} / {pr['s'][k]:.{p}f}"
            print(f"| {'DT' if sub == 1 else 'CSC'} | {st} | {pr['d']['n']:,} / {pr['s']['n']:,} | {f2('mx', 3)} | {f2('qx', 2)} | "
                  f"{f2('ix', 4)} | {f2('ic', 4)} | {f2('my', 3)} | {f2('iy', 4)} |")
    print()
    for name, z in (("data", zD), ("simulation", zS)):
        z = z[(z.dsa >= 0) & inm(z, ZM)]
        o = z.dr_outer.dropna()
        print(f"- dR_outer (probe DSA muon against probe PF muon, propagated outer directions), {name}: {len(o):,} probes, median "
              f"{o.median():.4f}, 95% quantile {o.quantile(0.95):.4f}, fraction below 0.1: {100 * (o < 0.1).mean():.2f}%; "
              f"no outer direction: {int(z.dr_outer.isna().sum())}")
    print()

    # ---------------------------------------------------------------- J/psi
    print("## J/psi -> mumu: sibling false removal\n")
    print("Path HLT_Dimuon25_Jpsi (in data and simulation). Rows: ordered muon pairs (i, j) of a J/psi candidate; rate = "
          "fraction of DSA muons of i that cut all removes because of PF muon j alone (the match slot holding j fails); "
          "for D1, a segment link of i's displaced PAT muon to j. The DSA muon of i must be nearer to i than to j. PF muon j "
          "beyond the first five Muon rows cannot be in a match slot (counted, never removed by ours).\n")
    variants = [("nominal (analysis selection): both PF muons pT > 10 GeV, DSA muon pT > 10 GeV", 10, 10)]
    jd_nom = None
    for label, ptpf, ptd in variants + [("relaxed, OUTSIDE the analysis selection: PF muons pT > 5 GeV, DSA muon pT > 5 GeV", 5, 5)]:
        sel = {}
        for name, j in (("data", jD), ("simulation", jS)):
            j = j[(j.pt_i > ptpf) & (j.pt_j > ptpf) & (j.dsa >= 0)].copy()
            j = j[(j.dsa_pt > ptd) & (j.dr_dsa_i < j.dr_dsa_j)]
            sel[name] = j
        w = {n: inm(j, JM) for n, j in sel.items()}
        sb = {n: inm(j, JSB[0]) | inm(j, JSB[1]) for n, j in sel.items()}
        if ptpf == 10:
            jd_nom = int(w["data"].sum())
        elif jd_nom is not None and jd_nom >= 200:
            print(f"(The relaxed selection is not needed: {jd_nom} nominal entries in data. Shown for information.)\n")
        print(f"### {label}\n")
        sub = {}
        for n, j in sel.items():
            frac = JA * sb[n].sum() / max(w[n].sum(), 1)
            sub[n] = frac > 0.01
            jw = j[w[n]]
            print(f"- {n}: entries (muon i of a candidate) {int(w[n].sum()):,} in 2.9-3.3 GeV from {jw[['run', 'lumi', 'event']].drop_duplicates().shape[0]:,} "
                  f"events; sidebands {int(sb[n].sum()):,} ({100 * frac:.1f}% of the window: {'subtracted' if sub[n] else 'not subtracted'}); "
                  f"j beyond the first five PF muons: {int((~jw.j_in_first5).sum())}; smallest dR(i, j) at the vertex {jw.dr_vtx.min():.4f}, "
                  f"smallest distance at the first common station {jw.station_dist.min():.2f} cm "
                  f"(no common station: {int(jw.station_dist.isna().sum())})")
        print()
        fl = [f"removed_by_j_{n}" for n, _ in J_METHODS]
        for title, var, edges in (("dR(i, j) at the vertex", "dr_vtx", DRV), ("distance at the first common station [cm]", "station_dist", SDIST), ("all", None, None)):
            print(f"#### Sibling false-removal rate, by {title}\n" if var else "#### Sibling false-removal rate, all entries\n")
            print("| bin | method | data | simulation | data / simulation |")
            print("|---|---|---|---|---|")
            res = {}
            for n, j in sel.items():
                if var is None:
                    res[n] = [(("all", ""), {f: rate(j, f, w[n], sb[n], JA, sub[n]) for f in fl})]
                else:
                    res[n] = binned(j, var, edges, fl, w[n], sb[n], JA, sub[n])
            for (b, rd), (_, rs) in zip(res["data"], res["simulation"]):
                lab = "all" if b[0] == "all" else (f"{b[0]:g}-{b[1]:g}" if np.isfinite(b[1]) else f"> {b[0]:g}")
                for n, nm in J_METHODS:
                    f = f"removed_by_j_{n}"
                    print(f"| {lab} | {nm} | {fmt(rd[f])} | {fmt(rs[f])} | {ratio(rd[f], rs[f])} |")
            print()
    if fails:
        print("ORACLE FAILED: " + "; ".join(fails))
        sys.exit(1)


if __name__ == "__main__":
    main()
