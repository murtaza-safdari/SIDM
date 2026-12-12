#!/usr/bin/env python
"""Window-size scan of cut all: the shared-segment counts rebuilt from the per-segment rows of the jobs (table
DSAArbSeg of ArbitratedLinkTableProducer: every segment match of the first five Muon-table muons, per DSA row, with dx,
dy, the hit-station and propagation flags and the DT projections) for windows scaled by k, then g_vs_ref.decide
unchanged on the scaled-window record of the job (frozen g2_make.py output: nSegments, DSA and PF outer directions)
with only the match slots replaced.

Families (half-widths in local x, y; s = max(1, 20 GeV / pT of the DSA muon)):
  scaled  3k s, 5k s       (k = 1: ours, the successor)
  xonly   3k s, no y cut   (k = 1: W-noy)
  fixed   3k,   5k         (k = 1: the fixed window, definition G)
Counting as the producer counts (GeometricMatchTools.h, g2lib.Diag.counts): a segment row is live when the DSA track has
valid hits in that station (hitStation) and the propagation reached the chamber (propOk); a DT segment without a phi (z)
projection is not tested in x (y); one count per chamber with a passing row; slots ordered by (count, index) downwards,
(-1, -1) for absent PF muons. The comparison is strict, in double precision, with the half-widths computed as the
producer computes them (3 x k x s, with s from the float pT).

Oracle (k = 1, every DSA row of every file): scaled == the record's own slots and decisions (ours); xonly == the stored
DSAArb_Wnoy slots; fixed == the stored DSAArb_WcmsY slots (the fixed-window control, equal to G_). Stops on a difference.

Per file writes OUT/<NAME>_rows.parquet: one row per DSA row (run, lumi, event, dsa) with keep_<family>_<k>, and, when
--jpsi is given, OUT/<NAME>_jpsi_k.parquet: the J/psi rows of control_samples.py with removed_by_j_<family>_<k>.

usage: python -I window_scan.py --name NAME --job JOB.root --g2 G2.root --out DIR [--jpsi JPSI.parquet]
"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "frozen_test", "tools"))
import numpy as np, awkward as ak, uproot, pandas as pd
import g_vs_ref as gv
from control_samples import slot_fail

KS = [0.33, 0.5, 0.67, 0.83, 1, 1.33, 1.67, 2, 3, 5]
FAMILIES = ["scaled", "xonly", "fixed"]
SEG = ["dsaIdx", "muIdx", "rawId", "subdet", "hasPhi", "hasZed", "hitStation", "propOk", "dx", "dy"]
NPAT = 5


def index_of(keys, common):
    o = np.argsort(keys)
    return o[np.searchsorted(keys[o], common)]


def half_widths(family, k, pt32):
    s = np.maximum(1.0, 20.0 / pt32.astype(np.float64))   # windowScale(20, float pt), in double
    if family == "scaled":
        return 3.0 * k * s, 5.0 * k * s
    if family == "xonly":
        return 3.0 * k * s, np.full(pt32.shape, np.inf)
    return np.full(pt32.shape, 3.0 * k), np.full(pt32.shape, 5.0 * k)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--job", required=True)
    ap.add_argument("--g2", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--jpsi")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    t = uproot.open(args.job)["Events"]
    X = t.arrays(["run", "luminosityBlock", "event", "DSAMuon_pt", "Muon_pt"] + [f"DSAArbSeg_{c}" for c in SEG]
                 + [f"DSAArb_{s}_muonMatch{k}{x}" for s in ("Wnoy", "WcmsY") for k in range(1, 6) for x in ("", "idx")])
    O = gv.load([args.g2], "DSAMuon", "G2_", "Muon", ("g2OuterEta", "g2OuterPhi"))
    kx, ko = gv.keyrec(X), gv.keyrec(O)
    if len(np.setdiff1d(kx, ko)) or len(np.setdiff1d(ko, kx)):
        sys.exit(f"{args.name}: events of the job file and the g2 file differ")
    O = O[index_of(ko, kx)]
    if not ak.all(ak.num(O.DSAMuon_pt) == ak.num(X.DSAMuon_pt)) or not ak.all(O.DSAMuon_pt == X.DSAMuon_pt):
        sys.exit(f"{args.name}: DSA rows of the job file and the g2 file differ")
    nd = ak.to_numpy(ak.num(X.DSAMuon_pt)); nm = ak.to_numpy(ak.num(X.Muon_pt)); nD = int(nd.sum())
    doff = np.concatenate([[0], np.cumsum(nd)[:-1]]).astype(np.int64)
    ns = ak.to_numpy(ak.num(X.DSAArbSeg_dsaIdx))
    g = lambda c: ak.to_numpy(ak.flatten(X[f"DSAArbSeg_{c}"]))
    rd = np.repeat(doff, ns) + g("dsaIdx").astype(np.int64)
    rmu = g("muIdx").astype(np.int64)
    slot = rd * NPAT + rmu
    raw = g("rawId").astype(np.int64) & 0xffffffff
    isdt = g("subdet") == 1
    live = (g("hitStation") > 0) & (g("propOk") > 0)
    xt, yt = ~isdt | (g("hasPhi") > 0), ~isdt | (g("hasZed") > 0)
    adx, ady = np.abs(g("dx").astype(np.float64)), np.abs(g("dy").astype(np.float64))
    pt32 = ak.to_numpy(ak.flatten(X.DSAMuon_pt)).astype(np.float32)[rd]
    nm_dsa = np.repeat(nm, nd)
    ud = lambda x: ak.unflatten(x, nd)

    def slots(family, k):
        wx, wy = half_widths(family, k, pt32)
        p = live & (~xt | (adx < wx)) & (~yt | (ady < wy))
        u = np.unique(slot[p] * (1 << 32) + raw[p])
        n = np.zeros(nD * NPAT, np.int32)
        np.add.at(n, u >> 32, 1)
        cnt = n.reshape(nD, NPAT).astype(np.float32)
        idx = np.tile(np.arange(NPAT, dtype=np.float32), (nD, 1))
        absent = idx >= nm_dsa[:, None]
        cnt[absent] = -1; idx[absent] = -1
        order = np.argsort(-(cnt * 16 + idx), axis=1, kind="stable")
        return np.take_along_axis(cnt, order, 1), np.take_along_axis(idx, order, 1)

    def record(cnt, idx):
        r = O
        for k in range(5):
            r = ak.with_field(r, ud(cnt[:, k]), f"DSAMuon_muonMatch{k + 1}")
            r = ak.with_field(r, ud(idx[:, k]), f"DSAMuon_muonMatch{k + 1}idx")
        return r

    fl = lambda x: ak.to_numpy(ak.flatten(x))
    info = {"name": args.name, "events": len(X), "dsa_rows": nD, "segment_rows": int(len(rd))}
    # oracle at k = 1
    refs = {"scaled": (np.stack([fl(O[f"DSAMuon_muonMatch{k}"]) for k in range(1, 6)], 1),
                       np.stack([fl(O[f"DSAMuon_muonMatch{k}idx"]) for k in range(1, 6)], 1)),
            "xonly": (np.stack([fl(X[f"DSAArb_Wnoy_muonMatch{k}"]) for k in range(1, 6)], 1),
                      np.stack([fl(X[f"DSAArb_Wnoy_muonMatch{k}idx"]) for k in range(1, 6)], 1)),
            "fixed": (np.stack([fl(X[f"DSAArb_WcmsY_muonMatch{k}"]) for k in range(1, 6)], 1),
                      np.stack([fl(X[f"DSAArb_WcmsY_muonMatch{k}idx"]) for k in range(1, 6)], 1))}
    keep, sf = {}, {}
    for fam in FAMILIES:
        for k in KS:
            cnt, idx = slots(fam, k)
            rec = record(cnt, idx)
            keep[(fam, k)] = fl(gv.decide(rec)["keep_nv"])
            if args.jpsi:
                sf[(fam, k)] = slot_fail(rec)
            if k == 1:
                c0, i0 = refs[fam]
                info[f"oracle_{fam}_slot_values_differ"] = int((cnt != c0).sum() + (idx != i0).sum())
                stored = fl(gv.decide(record(c0, i0))["keep_nv"])
                info[f"oracle_{fam}_decisions_differ"] = int((keep[(fam, k)] != stored).sum())
                if fam == "scaled":
                    info["oracle_scaled_vs_record_decisions_differ"] = int((keep[(fam, k)] != fl(gv.decide(O)["keep_nv"])).sum())
    bad = {k: v for k, v in info.items() if k.startswith("oracle") and v}
    info["oracle_pass"] = not bad
    json.dump(info, open(os.path.join(args.out, f"{args.name}_scaninfo.json"), "w"), indent=1)
    if bad:
        print(json.dumps(info)); sys.exit(f"{args.name}: ORACLE FAILED {bad}")
    bc = lambda x: np.repeat(ak.to_numpy(x), nd)
    rows = pd.DataFrame({"run": bc(X.run), "lumi": bc(X.luminosityBlock), "event": bc(X.event),
                         "dsa": np.concatenate([np.arange(n) for n in nd]) if nD else np.zeros(0, int)})
    for (fam, k), v in keep.items():
        rows[f"keep_{fam}_{k:g}"] = v
    rows.to_parquet(os.path.join(args.out, f"{args.name}_rows.parquet"), index=False)
    if args.jpsi:
        J = pd.read_parquet(args.jpsi)
        rowid = {(r, l, e, d): i for i, (r, l, e, d) in enumerate(zip(rows.run, rows.lumi, rows.event, rows.dsa))}
        ids = np.array([rowid.get((r, l, e, d), -1) for r, l, e, d in zip(J.run, J.lumi, J.event, J.dsa)])
        has = (J.dsa.values >= 0)
        if (ids[has] < 0).any():
            sys.exit(f"{args.name}: J/psi rows without a DSA row")
        for (fam, k), (si, fa) in sf.items():
            col = np.zeros(len(J), bool)
            h = np.flatnonzero(has)
            col[h] = (fa[ids[h]] & (si[ids[h]] == J.j.values[h][:, None])).any(1)
            J[f"removed_by_j_{fam}_{k:g}"] = col
        # k = 1 against control_samples.py's own column (same rule, same slots)
        for fam, ref in (("scaled", "Ours"), ("xonly", "Wnoy")):
            d = int((J[f"removed_by_j_{fam}_1"][has] != J[f"removed_by_j_{ref}"][has].astype(bool)).sum())
            info[f"oracle_jpsi_{fam}_vs_{ref}_differ"] = d
            if d:
                json.dump(info, open(os.path.join(args.out, f"{args.name}_scaninfo.json"), "w"), indent=1)
                sys.exit(f"{args.name}: ORACLE FAILED J/psi {fam}")
        json.dump(info, open(os.path.join(args.out, f"{args.name}_scaninfo.json"), "w"), indent=1)
        J.to_parquet(os.path.join(args.out, f"{args.name}_jpsi_k.parquet"), index=False)
    print(json.dumps(info))


if __name__ == "__main__":
    main()
