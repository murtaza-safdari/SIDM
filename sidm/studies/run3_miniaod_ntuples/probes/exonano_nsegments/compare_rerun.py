"""Compare the DSAMuon table of the central EXONanoAOD with the rerun of the same AOD events, as is and fixed.

Inputs: the central flat EXONanoAOD holding the events of the input AODSIM file, and the flat nano of the condor
reruns (fix/run_rerun.sh), nano_asis_<lumi>.root and nano_fixed_<lumi>.root, with their stat_*.txt.
DSA muons are matched by (run, luminosityBlock, event, idx), idx being the position in the event; every
DSAMuon_* column is compared, the table's own DSAMuon_idx under the name column_idx. Every other branch both files
have is compared too, value by value on the events matched by (run, luminosityBlock, event): as is against central
(check 1), fixed against as is and fixed against central (check 2).

Writes
  OUTDIR/results/rerun_checks.json, OUTDIR/results/rerun_checks.md
  OUTDIR/rerun/dsamuon_central_asis_fixed.parquet: one row per DSA muon, the three versions of nSegments,
      nDTSegments and nCSCSegments (suffixes _central, _asis, _fixed) and the shared columns once

usage: python compare_rerun.py --central CENTRAL.root --rerun-dir DIR [--outdir OUTDIR]
OUTDIR defaults to $OUT, then to the probe output area.
"""

import argparse
import glob
import json
import os
import re
import sys

import awkward as ak
import numpy as np
import pandas as pd
import uproot

DEFAULT_OUT = "/uscms_data/d3/murtazas/miniaod_probe/probe_outputs/exonano_nsegments"
KEYS = ["run", "luminosityBlock", "event"]
SEG = ["nSegments", "nDTSegments", "nCSCSegments"]
SHARED = ["pt", "eta", "phi", "trkNumDTHits", "trkNumCSCHits", "muonMatch1", "muonDTMatch1", "muonCSCMatch1",
          "displacedID"]
INT_COLUMNS = SEG + ["trkNumDTHits", "trkNumCSCHits", "muonMatch1", "muonDTMatch1", "muonCSCMatch1", "displacedID"]


def read(paths, lumis=None):
    """Every DSAMuon_* column, one row per DSA muon, plus the per-event DSA muon count."""
    muons, events = [], []
    for path in paths:
        tree = uproot.open(path)["Events"]
        cols = sorted(k for k in tree.keys() if k.startswith("DSAMuon_"))
        a = tree.arrays(KEYS + ["nDSAMuon"] + cols)
        if lumis is not None:
            a = a[np.isin(ak.to_numpy(a.luminosityBlock), lumis)]
        n = ak.to_numpy(a.nDSAMuon)
        ev = pd.DataFrame({k: ak.to_numpy(a[k]) for k in KEYS})
        ev["nDSAMuon"] = n
        events.append(ev)
        d = {k: np.repeat(ak.to_numpy(a[k]), n) for k in KEYS}
        d["idx"] = ak.to_numpy(ak.flatten(ak.local_index(a.DSAMuon_pt)))
        for c in cols:
            # the table has its own DSAMuon_idx column: compared as "column_idx", so that it cannot replace
            # the matching key idx (the position in the event)
            name = c[len("DSAMuon_"):]
            d["column_idx" if name == "idx" else name] = ak.to_numpy(ak.flatten(a[c]))
        muons.append(pd.DataFrame(d))
    return pd.concat(muons, ignore_index=True), pd.concat(events, ignore_index=True)


def same(a, b):
    """Elementwise equality, NaN equal to NaN."""
    a, b = np.asarray(a), np.asarray(b)
    return (a == b) | (np.isnan(a) & np.isnan(b))


def unequal(x, y):
    """Elementwise difference of two flat arrays, NaN equal to NaN."""
    if x.dtype.kind == "f" or y.dtype.kind == "f":
        x, y = x.astype(float), y.astype(float)
        return ~((x == y) | (np.isnan(x) & np.isnan(y)))
    return x != y


def other_branches(left_paths, right_paths, right_lumis=None, batch=100):
    """Every branch outside the DSAMuon table that all files have, compared value by value on the events both sides
    hold (matched by run, luminosityBlock, event). Per branch that differs: the values and the events that differ,
    the events with a different number of values, the largest absolute difference and the first three events that
    differ (run:luminosityBlock:event)."""
    def side(paths, lumis):
        trees, keys = [], []
        for i, p in enumerate(paths):
            t = uproot.open(p)["Events"]
            k = pd.DataFrame({c: t[c].array(library="np") for c in KEYS})
            k["entry"] = np.arange(len(k))
            if lumis is not None:
                k = k[np.isin(k.luminosityBlock, lumis)]
            k["file"] = i
            trees.append(t)
            keys.append(k)
        return trees, pd.concat(keys, ignore_index=True)

    lt, lk = side(left_paths, None)
    rt, rk = side(right_paths, right_lumis)
    m = lk.merge(rk, on=KEYS, suffixes=("_l", "_r"))
    names = sorted(set.intersection(*(set(t.keys()) for t in lt + rt)))
    names = [b for b in names if b not in KEYS + ["nDSAMuon"] and not b.startswith("DSAMuon_")]

    def load(trees, s, branches):
        # the branches for the matched events, in the order of m
        rows, parts = [], []
        for i, t in enumerate(trees):
            sel = m[m["file_" + s] == i]
            if len(sel):
                e = sel["entry_" + s].to_numpy()
                a = t.arrays(branches, entry_start=int(e.min()), entry_stop=int(e.max()) + 1)
                rows.append(sel.index.to_numpy())
                parts.append(a[e - e.min()])
        return ak.concatenate(parts)[np.argsort(np.concatenate(rows))]

    diffs = {}
    for s in range(0, len(names), batch):
        branches = names[s:s + batch]
        A, B = load(lt, "l", branches), load(rt, "r", branches)
        for b in branches:
            x, y = A[b], B[b]
            if x.ndim > 1:
                nx, ny = ak.to_numpy(ak.num(x)), ak.to_numpy(ak.num(y))
                ok = nx == ny
                fx, fy = ak.to_numpy(ak.flatten(x[ok])), ak.to_numpy(ak.flatten(y[ok]))
                d = unequal(fx, fy)
                event_of = np.repeat(np.nonzero(ok)[0], nx[ok])
                rows_differing = sorted(set(event_of[d]) | set(np.nonzero(~ok)[0]))
                lengths = int((~ok).sum())
            else:
                fx, fy = ak.to_numpy(x), ak.to_numpy(y)
                d = unequal(fx, fy)
                rows_differing, lengths = list(np.nonzero(d)[0]), 0
            if d.any() or lengths:
                big = float(np.nanmax(np.abs(fx[d].astype(float) - fy[d].astype(float)))) if d.any() else None
                first = m.iloc[[int(r) for r in rows_differing[:3]]][KEYS].astype(int).to_numpy().tolist()
                diffs[b] = {"values": int(d.sum()), "events": len(rows_differing),
                            "events_with_different_length": lengths, "max_abs_difference": big,
                            "first_events": [":".join(map(str, r)) for r in first]}
    return {"events_matched": len(m), "branches_compared": len(names), "branches_with_differences": diffs}


def compare(left, right, lname, rname):
    """Per column: number of matched muons that differ."""
    m = left.merge(right, on=KEYS + ["idx"], how="inner", suffixes=("_l", "_r"))
    cols = sorted(set(left.columns) & set(right.columns) - set(KEYS + ["idx"]))
    diff = {c: int((~same(m[c + "_l"], m[c + "_r"])).sum()) for c in cols}
    return m, {"matched_muons": len(m), f"muons_{lname}": len(left), f"muons_{rname}": len(right),
               "columns_compared": len(cols), "columns_with_differences": {c: n for c, n in diff.items() if n}}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--central", required=True)
    ap.add_argument("--rerun-dir", required=True)
    ap.add_argument("--outdir", default=os.environ.get("OUT", DEFAULT_OUT))
    args = ap.parse_args()
    for d in ("results", "rerun"):
        os.makedirs(os.path.join(args.outdir, d), exist_ok=True)

    asis_files = sorted(glob.glob(os.path.join(args.rerun_dir, "nano_asis_*.root")))
    fixed_files = sorted(glob.glob(os.path.join(args.rerun_dir, "nano_fixed_*.root")))
    lumis = sorted(int(re.search(r"_(\d+)\.root$", f).group(1)) for f in asis_files)
    assert lumis == sorted(int(re.search(r"_(\d+)\.root$", f).group(1)) for f in fixed_files)
    asis, ev_asis = read(asis_files)
    fixed, ev_fixed = read(fixed_files)
    central, ev_central = read([args.central], lumis=lumis)

    out = {"inputs": {"central": os.path.basename(args.central), "lumis": lumis,
                      "asis_files": [os.path.basename(f) for f in asis_files],
                      "fixed_files": [os.path.basename(f) for f in fixed_files]}}

    # check 1: as is vs central, every DSAMuon column, and the DSA muon count per event
    evm = ev_asis.merge(ev_central, on=KEYS, how="outer", suffixes=("_asis", "_central"), indicator=True)
    both = evm[evm._merge == "both"]
    _, c1 = compare(asis, central, "asis", "central")
    c1.update(events_asis=len(ev_asis), events_central=len(ev_central), events_matched=len(both),
              events_only_asis=int((evm._merge == "left_only").sum()),
              events_only_central=int((evm._merge == "right_only").sum()),
              events_with_different_nDSAMuon=int((both.nDSAMuon_asis != both.nDSAMuon_central).sum()))
    c1["pass"] = (not c1["columns_with_differences"] and c1["events_with_different_nDSAMuon"] == 0
                  and c1["events_only_asis"] == 0 and c1["events_only_central"] == 0
                  and c1["matched_muons"] == c1["muons_asis"] == c1["muons_central"])
    c1["other_branches"] = other_branches(asis_files, [args.central], right_lumis=lumis)
    out["check1_asis_vs_central"] = c1

    # check 2: fixed vs as is, every DSAMuon column with any difference
    evf = ev_fixed.merge(ev_asis, on=KEYS, how="outer", indicator=True)
    _, c2 = compare(fixed, asis, "fixed", "asis")
    c2.update(events_fixed=len(ev_fixed), events_asis=len(ev_asis),
              events_matched=int((evf._merge == "both").sum()))
    c2["pass"] = sorted(c2["columns_with_differences"]) == ["nCSCSegments", "nSegments"]
    c2["other_branches"] = other_branches(fixed_files, asis_files)
    c2["other_branches_fixed_vs_central"] = other_branches(fixed_files, [args.central], right_lumis=lumis)
    out["check2_fixed_vs_asis"] = c2

    f = fixed
    c3 = {"dsa_muons": len(f),
          "muonMatch1_gt_nSegments": int((f.muonMatch1 > f.nSegments).sum()),
          "muonDTMatch1_gt_nDTSegments": int((f.muonDTMatch1 > f.nDTSegments).sum()),
          "muonCSCMatch1_gt_nCSCSegments": int((f.muonCSCMatch1 > f.nCSCSegments).sum())}
    c3["pass"] = c3["muonMatch1_gt_nSegments"] == c3["muonDTMatch1_gt_nDTSegments"] == \
        c3["muonCSCMatch1_gt_nCSCSegments"] == 0
    # the same counts as is, for reference
    a = asis
    c3["asis_for_reference"] = {
        "muonMatch1_gt_nSegments": int((a.muonMatch1 > a.nSegments).sum()),
        "muonDTMatch1_gt_nDTSegments": int((a.muonDTMatch1 > a.nDTSegments).sum()),
        "muonCSCMatch1_gt_nCSCSegments": int((a.muonCSCMatch1 > a.nCSCSegments).sum())}
    out["check3_fixed_match_le_segments"] = c3

    ceil6 = np.ceil(f.trkNumCSCHits / 6)
    out["check4_fixed_nCSCSegments_vs_ceil_trkNumCSCHits_over_6"] = {
        "dsa_muons": len(f), "equal": int((f.nCSCSegments == ceil6).sum()),
        "fixed_larger": int((f.nCSCSegments > ceil6).sum()), "fixed_smaller": int((f.nCSCSegments < ceil6).sum())}

    work = f.nDTSegments + ceil6
    d = (work - f.nSegments).astype(int)
    out["check5_workaround_vs_fixed_nSegments"] = {
        "workaround": "nDTSegments + ceil(trkNumCSCHits / 6)", "dsa_muons": len(f),
        "equal": int((d == 0).sum()), "different": int((d != 0).sum()),
        "difference_workaround_minus_fixed": {str(k): int(v) for k, v in d.value_counts().sort_index().items()}}

    stats = []
    for s in sorted(glob.glob(os.path.join(args.rerun_dir, "stat_*.txt"))):
        stats.append(dict(kv.split("=") for kv in open(s).read().split()))
    tot = {}
    for b in ("asis", "fixed"):
        ss = [x for x in stats if x["build"] == b]
        nev = sum(int(x["events"]) for x in ss)
        t = sum(float(x["fjr_TotalJobTime_s"]) for x in ss)
        cpu = sum(float(x["fjr_TotalJobCPU_s"]) for x in ss)
        tot[b] = {"jobs": len(ss), "events": nev, "wall_s": round(t, 1), "cpu_s": round(cpu, 1),
                  "wall_s_per_event": round(t / nev, 3) if nev else None,
                  "cpu_s_per_event": round(cpu / nev, 3) if nev else None}
    out["timing_PAT_NANO_EXO_step_4_threads"] = {"per_build": tot, "per_job": stats}

    # per-DSA-muon parquet: the three versions of the segment counts, the shared columns once (from as is,
    # equal to central by check 1 and to fixed by check 2)
    p = asis[KEYS + ["idx"] + SHARED + SEG].rename(columns={c: c + "_asis" for c in SEG})
    p = p.merge(central[KEYS + ["idx"] + SEG].rename(columns={c: c + "_central" for c in SEG}),
                on=KEYS + ["idx"], how="outer")
    p = p.merge(fixed[KEYS + ["idx"] + SEG].rename(columns={c: c + "_fixed" for c in SEG}),
                on=KEYS + ["idx"], how="outer")
    for c in p.columns:
        base = c.rsplit("_", 1)[0] if c.endswith(("_asis", "_central", "_fixed")) else c
        if (base in INT_COLUMNS or c == "idx") and not p[c].isna().any():
            p[c] = p[c].astype(np.int32)
    p = p[KEYS + ["idx"] + SHARED + [c + s for c in SEG for s in ("_central", "_asis", "_fixed")]]
    p.sort_values(KEYS + ["idx"]).to_parquet(
        os.path.join(args.outdir, "rerun", "dsamuon_central_asis_fixed.parquet"), index=False)

    with open(os.path.join(args.outdir, "results", "rerun_checks.json"), "w") as fo:
        json.dump(out, fo, indent=1)
    with open(os.path.join(args.outdir, "results", "rerun_checks.md"), "w") as fo:
        fo.write(markdown(out))
    print(markdown(out))
    return 0


def markdown(o):
    c1, c2, c3 = o["check1_asis_vs_central"], o["check2_fixed_vs_asis"], o["check3_fixed_match_le_segments"]
    c4 = o["check4_fixed_nCSCSegments_vs_ceil_trkNumCSCHits_over_6"]
    c5 = o["check5_workaround_vs_fixed_nSegments"]
    t = o["timing_PAT_NANO_EXO_step_4_threads"]["per_build"]
    L = ["# Rerun checks", "",
         f"Lumi sections {', '.join(map(str, o['inputs']['lumis']))} of run 1; DSA muons matched by "
         "(run, luminosityBlock, event, idx).", "",
         "| check | result |", "|---|---|",
         f"| 1. as is vs central | {'pass' if c1['pass'] else 'FAIL'}: {c1['events_matched']} events matched "
         f"({c1['events_only_asis']} only as is, {c1['events_only_central']} only central), "
         f"{c1['events_with_different_nDSAMuon']} with a different DSA muon count; {c1['matched_muons']} DSA muons "
         f"matched of {c1['muons_asis']} / {c1['muons_central']}; {c1['columns_compared']} columns compared, "
         f"columns with differences: {c1['columns_with_differences'] or 'none'} |",
         f"| 2. fixed vs as is | {'pass' if c2['pass'] else 'FAIL'}: {c2['matched_muons']} DSA muons matched; "
         f"{c2['columns_compared']} columns compared; columns with differences (muons): "
         f"{', '.join(f'{k} ({v})' for k, v in c2['columns_with_differences'].items()) or 'none'} |",
         f"| 3. fixed: matches above segments | {'pass' if c3['pass'] else 'FAIL'}: muonMatch1 > nSegments "
         f"{c3['muonMatch1_gt_nSegments']}, muonDTMatch1 > nDTSegments {c3['muonDTMatch1_gt_nDTSegments']}, "
         f"muonCSCMatch1 > nCSCSegments {c3['muonCSCMatch1_gt_nCSCSegments']} (as is: "
         f"{c3['asis_for_reference']['muonMatch1_gt_nSegments']}, "
         f"{c3['asis_for_reference']['muonDTMatch1_gt_nDTSegments']}, "
         f"{c3['asis_for_reference']['muonCSCMatch1_gt_nCSCSegments']}) |",
         f"| 4. fixed nCSCSegments vs ceil(trkNumCSCHits / 6) | equal {c4['equal']}, fixed larger "
         f"{c4['fixed_larger']}, fixed smaller {c4['fixed_smaller']} of {c4['dsa_muons']} |",
         f"| 5. nDTSegments + ceil(trkNumCSCHits / 6) vs fixed nSegments | equal {c5['equal']}, different "
         f"{c5['different']} of {c5['dsa_muons']}; workaround minus fixed: "
         f"{', '.join(f'{k}: {v}' for k, v in c5['difference_workaround_minus_fixed'].items())} |", "",
         "Time of the PAT,NANO:@EXO step (framework job report; cmsRun with 4 threads ran in one-core condor slots, "
         "so these are not the times of a 4-core job):", "",
         "| build | jobs | events | wall [s] | wall per event [s] | CPU per event [s] |", "|---|---|---|---|---|---|"]
    for b, x in t.items():
        L.append(f"| {b} | {x['jobs']} | {x['events']} | {x['wall_s']} | {x['wall_s_per_event']} | "
                 f"{x['cpu_s_per_event']} |")
    for name, ob in (("as is vs central", c1["other_branches"]), ("fixed vs as is", c2["other_branches"]),
                     ("fixed vs central", c2["other_branches_fixed_vs_central"])):
        L += ["", f"Branches outside the DSAMuon table, {name}: {ob['branches_compared']} compared on "
              f"{ob['events_matched']} events, {len(ob['branches_with_differences'])} with differences.", ""]
        if ob["branches_with_differences"]:
            L += ["| branch | values that differ | events | events with a different length | largest difference "
                  "| first events (run:lumi:event) |", "|---|---|---|---|---|---|"]
            for b, x in ob["branches_with_differences"].items():
                big = "" if x["max_abs_difference"] is None else f"{x['max_abs_difference']:.3g}"
                L.append(f"| {b} | {x['values']} | {x['events']} | {x['events_with_different_length']} | {big} "
                         f"| {', '.join(x['first_events'])} |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    sys.exit(main())
