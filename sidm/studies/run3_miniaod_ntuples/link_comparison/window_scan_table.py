#!/usr/bin/env python
"""Tables and CSV of the window-size scan (window_scan.py), per family and k.

Populations are those of the method comparison and the control samples, read from their tables and joined to the scan's decisions on
(run, lumi, event, DSA index):
  frozen-test samples: export_segments.py muon tables (selected DSA muons of methods_eval.py, the reference decision, the near
    flags, the truth class); signal = TP1 TA1 TB1 TP2 TA2; TTALP = T1000; data = T22F T23D T24I;
  background pairs: the same tables of the 18 pairs, pooled;
  Z: control_samples.py tag-probe rows with a probe DSA muon (Data_*, DY_*); removal rate with the sideband rule of control_samples_table.py
    (control_samples_table.rate, subtraction when the sidebands hold more than 1% of the window);
  J/psi: control_samples.py rows with the scan's removed_by_j columns (window_scan.py --jpsi), nominal selection of control_samples_table.py.
At k = 1 every quantity of the scaled and x-only families is recomputed from the stored decisions (keep_Ours, keep_Wnoy,
removed_Ours, removed_Wnoy, removed_by_j_Ours, removed_by_j_Wnoy) and must be equal (exit 1 otherwise).

usage: python -I window_scan_table.py --rows DIR --export DIR --ana DIR --csv window_scan.csv > results_window_scan.md
"""
import argparse, glob, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np, pandas as pd
import control_samples_table as r3
from window_scan import KS, FAMILIES

SIGNAL = ["TP1", "TA1", "TB1", "TP2", "TA2"]
DATA = ["T22F", "T23D", "T24I"]
BG = ["DY22", "DY23", "TT22", "QCD22"]
STORED = {"scaled": "Ours", "xonly": "Wnoy"}


def col(fam, k):
    return f"{fam}_{k:g}"


def main():
    ap = argparse.ArgumentParser()
    for a in ("--rows", "--export", "--ana", "--csv"):
        ap.add_argument(a, required=True)
    args = ap.parse_args()
    rows = {os.path.basename(f)[:-len("_rows.parquet")]: pd.read_parquet(f) for f in glob.glob(os.path.join(args.rows, "*_rows.parquet"))}

    def joined(names, table):
        out = []
        for n in names:
            m = pd.read_parquet(table(n)) if isinstance(table, type(lambda: 0)) else table[n]
            r = rows[n].rename(columns={"dsa": "idx"})
            j = m.merge(r, on=["run", "lumi", "event", "idx"], how="left", validate="one_to_one")
            if j[f"keep_{col('scaled', 1)}"].isna().any():
                sys.exit(f"{n}: rows of the population without a scan row")
            out.append(j)
        return pd.concat(out, ignore_index=True)

    exp = lambda n: os.path.join(args.export, f"{n}_muons.parquet")
    bg_names = sorted({os.path.basename(f)[:-len("_muons.parquet")] for f in glob.glob(os.path.join(args.export, "*_muons.parquet"))}
                      - set(SIGNAL + DATA + ["T1000"]))
    pops = {"signal5": joined(SIGNAL, exp), "TTALP_T1000": joined(["T1000"], exp), "background": joined(bg_names, exp),
            "data3": joined(DATA, exp)}
    rec, fails = [], []

    def add(fam, k, group, q, num, den, value):
        rec.append(dict(family=fam, k=k, group=group, quantity=q, numerator=num, denominator=den, value=value))

    def muon_quantities(fam, k, keepcol):
        out = {}
        for g, m in pops.items():
            kv = m[keepcol].astype(bool).values
            kr = m.keep_ref.values
            out[(g, "agreement")] = (int((kv == kr).sum()), len(m))
            if g == "data3":
                out[(g, "kept_near")] = (int((kv & m.near_Ours.values).sum()), int((kr & m.near_ref.values).sum()))
            else:
                dup, dist = m.truth.values == 0, m.truth.values == 1
                out[(g, "duplicates_removed")] = (int((dup & ~kv).sum()), int(dup.sum()))
                out[(g, "distinct_kept")] = (int((dist & kv).sum()), int(dist.sum()))
                out[(g, "surviving_duplicates")] = (int((dup & kv).sum()), int(dup.sum()))
        return out

    # Z
    zD = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(os.path.join(args.ana, "Data_*_z.parquet")))], ignore_index=True)
    zS = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(os.path.join(args.ana, "DY_*_z.parquet")))], ignore_index=True)
    zpop = {}
    for name, z in (("data", zD), ("simulation", zS)):
        w, sb = r3.inm(z, r3.ZM), r3.inm(z, r3.ZSB[0]) | r3.inm(z, r3.ZSB[1])
        sub = r3.ZA * sb.sum() / max(w.sum(), 1) > 0.01
        z = z[z.dsa >= 0].copy()
        prefix = "Data_" if name == "data" else "DY_"
        z = z.merge(pd.concat([rows[n].assign(_s=n) for n in rows if n.startswith(prefix)]).drop(columns="_s"),
                    on=["run", "lumi", "event", "dsa"], how="left", validate="many_to_one")
        if z[f"keep_{col('scaled', 1)}"].isna().any():
            sys.exit(f"Z {name}: probe DSA muons without a scan row")
        zpop[name] = (z, sub)
    # J/psi
    jpop = {}
    for name, pat in (("data", "Data_*_jpsi_k.parquet"), ("simulation", "Jpsi_*_jpsi_k.parquet")):
        j = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(os.path.join(args.rows, pat)))], ignore_index=True)
        j = j[(j.pt_i > 10) & (j.pt_j > 10) & (j.dsa >= 0)]
        j = j[(j.dsa_pt > 10) & (j.dr_dsa_i < j.dr_dsa_j)].copy()
        w, sb = r3.inm(j, r3.JM), r3.inm(j, r3.JSB[0]) | r3.inm(j, r3.JSB[1])
        jpop[name] = (j, r3.JA * sb.sum() / max(w.sum(), 1) > 0.01)

    def zq(flag):
        out = {}
        for name, (z, sub) in zpop.items():
            z = z.assign(_f=flag(z))
            w, sb = r3.inm(z, r3.ZM), r3.inm(z, r3.ZSB[0]) | r3.inm(z, r3.ZSB[1])
            for lab, b in (("all", np.ones(len(z), bool)), ("dsa_pt_10_20", (z.dsa_pt >= 10) & (z.dsa_pt < 20))):
                out[(name, lab)] = r3.rate(z, "_f", w & b, sb & b, r3.ZA, sub)
        return out

    def jq(flag):
        out = {}
        for name, (j, sub) in jpop.items():
            j = j.assign(_f=flag(j))
            w, sb = r3.inm(j, r3.JM), r3.inm(j, r3.JSB[0]) | r3.inm(j, r3.JSB[1])
            for lab, b in (("all", np.ones(len(j), bool)), ("station_dist_10_30", (j.station_dist >= 10) & (j.station_dist < 30))):
                out[(name, lab)] = r3.rate(j, "_f", w & b, sb & b, r3.JA, sub)
        return out

    results = {}
    for fam in FAMILIES:
        for k in KS:
            c = col(fam, k)
            mq = muon_quantities(fam, k, f"keep_{c}")
            z = zq(lambda d: ~d[f"keep_{c}"].astype(bool))
            jj = jq(lambda d: d[f"removed_by_j_{c}"].astype(bool))
            results[(fam, k)] = (mq, z, jj)
            if k == 1 and fam in STORED:
                s = STORED[fam]
                mq0 = muon_quantities(fam, k, f"keep_{s}")
                z0 = zq(lambda d: d[f"removed_{s}"].astype(bool))
                j0 = jq(lambda d: d[f"removed_by_j_{s}"].astype(bool))
                if mq0 != mq or z0 != z or j0 != jj:
                    fails.append(f"{fam} k=1 does not reproduce the stored {s} numbers")
            for (g, q), (n, d) in mq.items():
                add(fam, k, g, q, n, d, n / d if d else np.nan)
            for (name, lab), r in z.items():
                add(fam, k, f"Z_{name}", f"removal_{lab}", r[3], r[4], r[0])
            for lab in ("all", "dsa_pt_10_20"):
                rd, rs = z[("data", lab)], z[("simulation", lab)]
                add(fam, k, "Z_ratio", f"removal_{lab}", "", "", rd[0] / rs[0] if rs[0] else np.nan)
            for (name, lab), r in jj.items():
                add(fam, k, f"Jpsi_{name}", f"sibling_false_removal_{lab}", r[3], r[4], r[0])
    pd.DataFrame(rec).to_csv(args.csv, index=False)

    # tables
    print("# Window-size scan of cut all\n")
    print("k scales both half-widths of the window (x only for the x-only family). k = 1: scaled = ours, x-only = W-noy, "
          "fixed = definition G; at k = 1 each family reproduces the stored decisions on every DSA row (oracle) and the "
          "numbers of the method comparison and the control samples. Counts n / N; Z and J/psi rates in %, as in control_samples_table.py (Z sidebands subtracted, J/psi not). "
          "TTALP: T1000 (four lumi sections).\n")
    for fam, title in (("scaled", "scaled windows (3k s x 5k s)"), ("xonly", "scaled, x only (3k s, no y cut)"), ("fixed", "fixed windows (3k x 5k cm)")):
        print(f"## Family: {title}\n")
        print("| k | signal 5 files: agreement | dup. removed / 998 | distinct kept / 524 | T1000: agreement | dup. removed | distinct kept "
              "| background: agreement | dup. removed / 62,786 | distinct kept / 624 | surviving dup. | data 3: agreement | kept near (ref 699) "
              "| Z data | Z sim | Z ratio | Z 10-20 GeV ratio | J/psi data | J/psi sim | J/psi 10-30 cm data | J/psi 10-30 cm sim |")
        print("|" + "---|" * 21)
        for k in KS:
            mq, z, jj = results[(fam, k)]
            a = lambda g: f"{100 * mq[(g, 'agreement')][0] / mq[(g, 'agreement')][1]:.2f}%"
            n = lambda g, q: f"{mq[(g, q)][0]:,}"
            zr = lambda lab: (f"{z[('data', lab)][0] / z[('simulation', lab)][0]:.4f}" if z[('simulation', lab)][0] else "—")
            pc = lambda r: f"{100 * r[0]:.2f}" if r[4] else "—"
            pj = lambda r: f"{100 * r[0]:.2f} ({r[3]}/{r[4]})" if r[4] else "—"
            print(f"| {k:g} | {a('signal5')} | {n('signal5', 'duplicates_removed')} | {n('signal5', 'distinct_kept')} | {a('TTALP_T1000')} | "
                  f"{n('TTALP_T1000', 'duplicates_removed')} / {mq[('TTALP_T1000', 'duplicates_removed')][1]:,} | "
                  f"{n('TTALP_T1000', 'distinct_kept')} / {mq[('TTALP_T1000', 'distinct_kept')][1]:,} | {a('background')} | "
                  f"{n('background', 'duplicates_removed')} | {n('background', 'distinct_kept')} | {n('background', 'surviving_duplicates')} | "
                  f"{a('data3')} | {n('data3', 'kept_near')} | {pc(z[('data', 'all')])} | {pc(z[('simulation', 'all')])} | {zr('all')} | "
                  f"{zr('dsa_pt_10_20')} | {pj(jj[('data', 'all')])} | {pj(jj[('simulation', 'all')])} | "
                  f"{pj(jj[('data', 'station_dist_10_30')])} | {pj(jj[('simulation', 'station_dist_10_30')])} |")
        print()
    if fails:
        print("CHECKS FAILED: " + "; ".join(fails))
        sys.exit(1)
    print("Checks: at k = 1 the scaled and x-only families reproduce every number computed from the stored decisions "
          "(ours, W-noy); the row-level oracle of window_scan.py held on every file (slots and decisions of all three families).")


if __name__ == "__main__":
    main()
