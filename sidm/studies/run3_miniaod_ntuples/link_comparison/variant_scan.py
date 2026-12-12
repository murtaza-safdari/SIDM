#!/usr/bin/env python
"""Window variants of cut all recounted from the stored per-segment rows (table DSAArbSeg), as window_scan.py does:
same live condition (hit station, propagation reached the chamber), one count per chamber, the producer's slot order,
then g_vs_ref.decide unchanged on the job's scaled-window record with only the match slots replaced.

Variants (DT segment without a phi projection: x not tested; without a z projection: y not tested):
  Ours      |dx| < 3 s, |dy| < 5 s                          (oracle: the record's own slots)
  Wnoy      |dx| < 3 s                                       (oracle: stored DSAArb_Wnoy slots)
  Wcms      |dx| < 3 or dx^2 < 9 (segXErr^2 + trkXErr^2)    (oracle: stored DSAArb_Wcms slots)
  Wnoy_noz, Wcms_noz   the same, with DT segments that have no phi projection (z-only) not counted
  Wcms_cal  Wcms with trkXErr scaled by a factor per (subdetector, station) (--cal JSON {"1_1": c, ...}), if given
s = max(1, 20 GeV / pT of the DSA muon); trkXErr < 0 (no error) counts as 0, as in the producer.
Also counts the z-only DT rows that are live, pass Wnoy and fail our y cut (zonly_rows_counted_by_Wnoy_not_by_Ours).

Writes OUT/<NAME>_vrows.parquet (run, lumi, event, dsa, keep_<variant>, and per variant the five slot PF indices and
failures as slotidx_<v>_<k>, slotfail_<v>_<k> when --slots is given) and OUT/<NAME>_vinfo.json.

usage: python -I variant_scan.py --name NAME --job JOB.root --g2 G2.root --out DIR [--cal CAL.json] [--slots]
"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "frozen_test", "tools"))
import numpy as np, awkward as ak, uproot, pandas as pd
import g_vs_ref as gv
from control_samples import slot_fail
from window_scan import index_of

SEG = ["dsaIdx", "muIdx", "rawId", "subdet", "station", "hasPhi", "hasZed", "hitStation", "propOk", "dx", "dy", "segXErr",
       "trkXErr", "passWnoy", "passWcms", "passWnoyY"]
NPAT = 5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--job", required=True)
    ap.add_argument("--g2", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cal")
    ap.add_argument("--slots", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    t = uproot.open(args.job)["Events"]
    X = t.arrays(["run", "luminosityBlock", "event", "DSAMuon_pt", "Muon_pt"] + [f"DSAArbSeg_{c}" for c in SEG]
                 + [f"DSAArb_{s}_muonMatch{k}{x}" for s in ("Wnoy", "Wcms") for k in range(1, 6) for x in ("", "idx")])
    O = gv.load([args.g2], "DSAMuon", "G2_", "Muon", ("g2OuterEta", "g2OuterPhi"))
    kx, ko = gv.keyrec(X), gv.keyrec(O)
    if len(np.setdiff1d(kx, ko)) or len(np.setdiff1d(ko, kx)):
        sys.exit(f"{args.name}: events of the job file and the g2 file differ")
    O = O[index_of(ko, kx)]
    if not ak.all(ak.num(O.DSAMuon_pt) == ak.num(X.DSAMuon_pt)) or not ak.all(O.DSAMuon_pt == X.DSAMuon_pt):
        sys.exit(f"{args.name}: DSA rows differ")
    nd = ak.to_numpy(ak.num(X.DSAMuon_pt)); nm = ak.to_numpy(ak.num(X.Muon_pt)); nD = int(nd.sum())
    doff = np.concatenate([[0], np.cumsum(nd)[:-1]]).astype(np.int64)
    ns = ak.to_numpy(ak.num(X.DSAArbSeg_dsaIdx))
    g = lambda c: ak.to_numpy(ak.flatten(X[f"DSAArbSeg_{c}"]))
    rd = np.repeat(doff, ns) + g("dsaIdx").astype(np.int64)
    slot = rd * NPAT + g("muIdx").astype(np.int64)
    raw = g("rawId").astype(np.int64) & 0xffffffff
    sub, st = g("subdet").astype(int), g("station").astype(int)
    isdt = sub == 1
    live = (g("hitStation") > 0) & (g("propOk") > 0)
    xt, yt = ~isdt | (g("hasPhi") > 0), ~isdt | (g("hasZed") > 0)
    zonly = isdt & (g("hasPhi") == 0)
    dx, dy = g("dx").astype(np.float32), g("dy").astype(np.float32)
    adx, ady = np.abs(dx.astype(np.float64)), np.abs(dy.astype(np.float64))
    sx = g("segXErr").astype(np.float32).astype(np.float64)
    tx = g("trkXErr").astype(np.float32).astype(np.float64)
    tx0 = np.where(tx > 0, tx, 0.0)
    s = np.maximum(1.0, 20.0 / ak.to_numpy(ak.flatten(X.DSAMuon_pt)).astype(np.float32).astype(np.float64))[rd]
    dx2 = dx.astype(np.float64) * dx.astype(np.float64)
    passes = {
        "Ours": live & (~xt | (adx < 3.0 * s)) & (~yt | (ady < 5.0 * s)),
        "Wnoy": live & (~xt | (adx < 3.0 * s)),
        "Wcms": live & (~xt | (adx < 3.0) | (xt & (dx2 < 9.0 * (sx * sx + tx0 * tx0)))),
    }
    passes["Wnoy_noz"] = passes["Wnoy"] & ~zonly
    passes["Wcms_noz"] = passes["Wcms"] & ~zonly
    if args.cal:
        cal = json.load(open(args.cal))
        c = np.array([cal[f"{a}_{b}"] for a, b in zip(sub, st)])
        txc = tx0 * c
        passes["Wcms_cal"] = live & (~xt | (adx < 3.0) | (xt & (dx2 < 9.0 * (sx * sx + txc * txc))))
    info = {"name": args.name, "events": len(X), "dsa_rows": nD, "segment_rows": int(len(rd)),
            "row_flag_differs_Ours_vs_stored_passWnoyY": int((passes["Ours"] != (g("passWnoyY") > 0)).sum()),
            "row_flag_differs_Wnoy_vs_stored": int((passes["Wnoy"] != (g("passWnoy") > 0)).sum()),
            "row_flag_differs_Wcms_vs_stored": int((passes["Wcms"] != (g("passWcms") > 0)).sum()),
            "zonly_rows_live": int((zonly & live).sum()),
            "zonly_rows_counted_by_Wnoy_not_by_Ours": int((zonly & passes["Wnoy"] & ~passes["Ours"]).sum())}
    nm_dsa = np.repeat(nm, nd)
    ud = lambda x: ak.unflatten(x, nd)
    fl = lambda x: ak.to_numpy(ak.flatten(x))

    def slots(p):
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

    stored = {"Ours": (np.stack([fl(O[f"DSAMuon_muonMatch{k}"]) for k in range(1, 6)], 1), np.stack([fl(O[f"DSAMuon_muonMatch{k}idx"]) for k in range(1, 6)], 1))}
    for v in ("Wnoy", "Wcms"):
        stored[v] = (np.stack([fl(X[f"DSAArb_{v}_muonMatch{k}"]) for k in range(1, 6)], 1), np.stack([fl(X[f"DSAArb_{v}_muonMatch{k}idx"]) for k in range(1, 6)], 1))
    bc = lambda x: np.repeat(ak.to_numpy(x), nd)
    rows = pd.DataFrame({"run": bc(X.run), "lumi": bc(X.luminosityBlock), "event": bc(X.event),
                         "dsa": np.concatenate([np.arange(n) for n in nd]) if nD else np.zeros(0, int)})
    for v, p in passes.items():
        cnt, idx = slots(p)
        rec = record(cnt, idx)
        rows[f"keep_{v}"] = fl(gv.decide(rec)["keep_nv"])
        if v in stored:
            c0, i0 = stored[v]
            info[f"oracle_{v}_slot_values_differ"] = int((cnt != c0).sum() + (idx != i0).sum())
            info[f"oracle_{v}_decisions_differ"] = int((rows[f"keep_{v}"].values != fl(gv.decide(record(c0, i0))["keep_nv"])).sum())
        if args.slots:
            si, sf = slot_fail(rec)
            for k in range(5):
                rows[f"slotidx_{v}_{k}"] = si[:, k].astype(np.int16)
                rows[f"slotfail_{v}_{k}"] = sf[:, k]
                rows[f"slotn_{v}_{k}"] = cnt[:, k].astype(np.int16)
    bad = {k: v for k, v in info.items() if (k.startswith("oracle") or k.startswith("row_flag")) and v}
    info["oracle_pass"] = not bad
    json.dump(info, open(os.path.join(args.out, f"{args.name}_vinfo.json"), "w"), indent=1)
    if bad:
        print(json.dumps(info)); sys.exit(f"{args.name}: ORACLE FAILED {bad}")
    rows.to_parquet(os.path.join(args.out, f"{args.name}_vrows.parquet"), index=False)
    print(json.dumps(info))


if __name__ == "__main__":
    main()
