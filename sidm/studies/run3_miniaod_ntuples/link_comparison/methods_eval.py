#!/usr/bin/env python
"""Link comparison: the hit-based reference, our windows (scaled windows "Ours", and the development
windows W-noy and W-cms) and the arbitrated-identity links, per pair of files, on the frozen-test samples and on Run 3
background simulation (private LLPNanoAOD paired with the central MiniAODv4 of the same events).

Inputs per pair TAG:
  this job    JOB_DIR/TAG.root: NANO from MiniAOD with the producer in the full layout (window scale 0, auxiliary table)
              and the tables of ArbitratedLinkTableProducer (DSAArb, DSAArbPair, DSAArbSeg);
  reference   frozen-test tags: the last line of frozen_test/samples/refs.txt; background tags: the LLPNanoAOD copy of
              pairs.json, read from its stored columns (nSegments = DT + CSC there, no correction);
  Ours        frozen-test tags: the scaled-window file of the frozen test (g_frozen/g2/TAG_g2.root); background tags:
              G2_DIR/TAG_g2.root, written by frozen_test/tools/g2_make.py (unchanged) from this job, the way the frozen
              test made its own.

Decisions (True = kept), all from g_vs_ref.decide on the scaled-window record of the pair with only the match slots
replaced (same nSegments, same DSA and PF outer directions):
  Ours, Wnoy, Wcms; controls WnoyY (must equal Ours) and WcmsY (must equal the job's stored fixed-window G_ columns,
  decided with the G_ record); D0, D1, D1dx, D2_X, D2pp_0.1, D3 as in frozen_test_eval.py.

Background pairs pass the same-event identity check first (assertions of probes/llpnano_2022_2023/same_event/compare_rc.py
on the DSA and Muon rows, applied to this job's NANO instead of a FWLite dump); a pair failing it is reported and not
evaluated.

usage: python -I methods_eval.py --job-dir DIR --g2-dir DIR --pairs pairs.json --out DIR TAG [TAG ...]
"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np, awkward as ak, uproot, pandas as pd
import frozen_test_eval as le
from frozen_test_eval import gv, D2_X, ARB, RB3, with_rb3, index_of, truth_tables, ref_args

WSETS = ["Wnoy", "Wcms", "WnoyY", "WcmsY"]
WCOLS = [f"DSAArb_{s}_muonMatch{k}{x}" for s in WSETS for k in range(1, 6) for x in ("", "idx")]
PAIR = ["dsaIdx", "muIdx", "nShared"]
MU_BITS = ["looseId", "mediumId", "tightId", "softId", "isGlobal", "isTracker", "isStandalone", "isPFcand"]
TOL, MANT = 1e-4, 2.0 ** -11


def swap(rec, X, s):
    for k in range(1, 6):
        for x in ("", "idx"):
            rec = ak.with_field(rec, X[f"DSAArb_{s}_muonMatch{k}{x}"], f"DSAMuon_muonMatch{k}{x}")
    return rec


def identity(J, N):
    """compare_rc.py assertions A2-A10, A12 between this job (J) and the LLPNanoAOD (N), events joined; returns dict."""
    kJ, kN = gv.keyrec(J), gv.keyrec(N)
    out = {"A2_events_only_job": int(len(np.setdiff1d(kJ, kN))), "A2_events_only_nano": int(len(np.setdiff1d(kN, kJ)))}
    common = np.intersect1d(kJ, kN)
    J, N = J[index_of(kJ, common)], N[index_of(kN, common)]
    out["events"] = int(len(common))
    sameD = ak.to_numpy(ak.num(J.DSAMuon_pt) == ak.num(N.DSAMuon_pt))
    out["A3_events_dsa_count_differs"] = int((~sameD).sum())
    j, n = J[sameD], N[sameD]
    out["dsa_rows"] = int(ak.sum(ak.num(j.DSAMuon_pt)))
    fl = lambda x: ak.to_numpy(ak.flatten(x))
    a4 = ((fl(j.DSAMuon_charge) != fl(n.DSAMuon_charge)) | (abs(fl(j.DSAMuon_pt) / fl(n.DSAMuon_pt) - 1) > TOL)
          | (abs(fl(j.DSAMuon_eta) - fl(n.DSAMuon_eta)) > TOL) | (abs(gv.dphi(fl(j.DSAMuon_phi), fl(n.DSAMuon_phi))) > TOL))
    out["A4_dsa_rows_kinematics_differ"] = int(a4.sum())
    out["A5_dsa_rows_hits_differ"] = int(sum((fl(j[f"DSAMuon_{c}"]) != fl(n[f"DSAMuon_{c}"])) for c in ("trkNumDTHits", "trkNumCSCHits", "trkNumPlanes")).astype(bool).sum())
    out["A6_dsa_rows_displacedID_differ"] = int((fl(j.DSAMuon_displacedID) != fl(n.DSAMuon_displacedID)).sum())
    sameM = ak.to_numpy(ak.num(J.Muon_pt) == ak.num(N.Muon_pt))
    out["A7_events_muon_count_differs"] = int((~sameM).sum())
    j, n = J[sameM], N[sameM]
    out["muon_rows"] = int(ak.sum(ak.num(j.Muon_pt)))
    te = lambda x: np.maximum(TOL, MANT * abs(x))
    eJ, eN, pJ, pN = fl(j.Muon_eta), fl(n.Muon_eta), fl(j.Muon_phi), fl(n.Muon_phi)
    a8 = ((fl(j.Muon_charge) != fl(n.Muon_charge)) | (abs(fl(j.Muon_pt) / fl(n.Muon_pt) - 1) > TOL)
          | (abs(eJ - eN) > te(eN)) | (abs(gv.dphi(pJ, pN)) > te(pN)))
    out["A8_muon_rows_kinematics_differ"] = int(a8.sum())
    out["A9_muon_rows_id_bits_differ"] = int(sum((fl(j[f"Muon_{c}"]) != fl(n[f"Muon_{c}"])) for c in MU_BITS).astype(bool).sum())
    out["A10_muon_rows_hits_differ"] = int(sum((fl(j[f"Muon_{c}"]) != fl(n[f"Muon_{c}"])) for c in ("trkNumDTHits", "trkNumCSCHits")).astype(bool).sum())
    selJ = (fl(J[sameD].DSAMuon_pt) > 10) & (abs(fl(J[sameD].DSAMuon_eta)) < 2.4) & (fl(J[sameD].DSAMuon_displacedID) > 0)
    selN = (fl(N[sameD].DSAMuon_pt) > 10) & (abs(fl(N[sameD].DSAMuon_eta)) < 2.4) & (fl(N[sameD].DSAMuon_displacedID) > 0)
    out["A12_dsa_selection_differs"] = int((selJ != selN).sum())
    # A12 is reported only: compare_rc.py allows threshold crossers there
    out["pass"] = all(v == 0 for k, v in out.items() if k.split("_")[0] in ("A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9", "A10"))
    return out


ID_DSA = ["DSAMuon_" + c for c in ("pt", "eta", "phi", "charge", "trkNumDTHits", "trkNumCSCHits", "trkNumPlanes", "displacedID")]
ID_MU = ["Muon_" + c for c in ["pt", "eta", "phi", "charge", "trkNumDTHits", "trkNumCSCHits"] + MU_BITS]


def read(files, cols):
    return ak.concatenate([uproot.open(f)["Events"].arrays(cols) for f in files])


def evaluate(tag, job_dir, g2_dir, pairs):
    jfile = f"{job_dir}/{tag}.root"
    res = {"tag": tag, "info": {}}
    bg = tag.rsplit("_", 1)[0] in pairs
    if bg:
        sample, i = tag.rsplit("_", 1)
        reff = [os.path.join(os.path.dirname(os.path.abspath(pairs["__path__"])), "..", pairs[sample]["files"][int(i)]["local"])]
        reff = [os.path.normpath(f) for f in reff]
        a = {"ref": reff, "dsa_table": "DSAMuon", "prefix": "", "mu_table": "Muon", "mu_outer": ("outerEta", "outerPhi"), "nseg_ceil6": False}
        keys = ["run", "luminosityBlock", "event"]
        res["identity"] = identity(read([jfile], keys + ID_DSA + ID_MU), read(reff, keys + ID_DSA + ID_MU))
        if not res["identity"]["pass"]:
            res["dropped"] = True
            return res, None
        g2file = f"{g2_dir}/{tag}_g2.root"
    else:
        a = ref_args(tag)
        g2file = f"{le.G2_DIR}/{tag}_g2.root"
    R = gv.load(a["ref"], a["dsa_table"], a["prefix"], a["mu_table"], a["mu_outer"], a["nseg_ceil6"])
    Gj = gv.load([jfile], "DSAMuon", "G_", "Muon", ("gOuterEta", "gOuterPhi"))
    G2 = gv.load([g2file], "DSAMuon", "G2_", "Muon", ("g2OuterEta", "g2OuterPhi"))
    Xj = uproot.open(jfile)["Events"].arrays(RB3 + WCOLS + [f"DSAArb_{c}" for c in ARB] + [f"DSAArbPair_{c}" for c in PAIR])
    keys = {n: gv.keyrec(x) for n, x in (("R", R), ("Gj", Gj), ("G2", G2))}
    info = res["info"]
    info.update({f"events_{n}": int(len(k)) for n, k in keys.items()})
    common = np.intersect1d(np.intersect1d(keys["R"], keys["Gj"]), keys["G2"])
    info["events_common"] = int(len(common))
    ix = {n: index_of(k, common) for n, k in keys.items()}
    R, Gj, G2, Xj = R[ix["R"]], Gj[ix["Gj"]], G2[ix["G2"]], Xj[ix["Gj"]]
    nd = ak.num(Gj.DSAMuon_pt)
    same = ak.to_numpy((ak.num(R.DSAMuon_pt) == nd) & (ak.num(G2.DSAMuon_pt) == nd))
    info["events_dsa_count_differs"] = int((~same).sum())
    R, Gj, G2, Xj = R[same], Gj[same], G2[same], Xj[same]
    info["dsa_rows"] = int(ak.sum(ak.num(Gj.DSAMuon_pt)))
    info["job_vs_ours_kinematics_not_identical"] = int(ak.sum((Gj.DSAMuon_pt != G2.DSAMuon_pt) | (Gj.DSAMuon_eta != G2.DSAMuon_eta)))

    dR_, dO = gv.decide(R), gv.decide(G2)
    W = {s: gv.decide(swap(G2, Xj, s)) for s in ("Wnoy", "Wcms", "WnoyY")}
    W["WcmsY"] = gv.decide(swap(Gj, Xj, "WcmsY"))
    dG = gv.decide(Gj)
    # controls, over every DSA row: slots and decisions
    fl = lambda x: ak.to_numpy(ak.flatten(x))
    slots = lambda X, rec, s: int(sum((fl(X[f"DSAArb_{s}_muonMatch{k}{x}"]) != fl(rec[f"DSAMuon_muonMatch{k}{x}"])).sum() for k in range(1, 6) for x in ("", "idx")))
    info["control_WnoyY_vs_Ours_slot_values_differ"] = slots(Xj, G2, "WnoyY")
    info["control_WnoyY_vs_Ours_decisions_differ"] = int(ak.sum(W["WnoyY"]["keep_nv"] != dO["keep_nv"]))
    info["control_WcmsY_vs_G_slot_values_differ"] = slots(Xj, Gj, "WcmsY")
    info["control_WcmsY_vs_G_decisions_differ"] = int(ak.sum(W["WcmsY"]["keep_nv"] != dG["keep_nv"]))
    D0 = gv.decide(with_rb3(Gj, Xj))

    close = ((abs(R.DSAMuon_pt - G2.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - G2.DSAMuon_eta) < 1e-3)
             & (abs(gv.dphi(R.DSAMuon_phi, G2.DSAMuon_phi)) < 1e-3))
    base = dR_["sel"] & dO["sel"] & close
    info["selected_ref_not_rebuilt"] = int(ak.sum(dR_["sel"] & ~(dO["sel"] & close)))
    info["selected_rebuilt_not_ref"] = int(ak.sum(dO["sel"] & ~(dR_["sel"] & close)))

    A = {c: Xj[f"DSAArb_{c}"] for c in ARB}
    rem = {"D1": A["maxF"] > 0.49, "D1dx": A["maxFDX"] > 0.49, "D2pp_0.1": (A["maxF"] > 0.49) | (A["minDRpp"] < 0.1)}
    for x in D2_X:
        rem[f"D2_{x}"] = rem["D1"] | (A["minDRpd"] < x)
    nmu = ak.num(Gj.Muon_pt)
    goodj = ((Gj.Muon_looseId > 0) & (Gj.Muon_pt > 5) & (abs(Gj.Muon_eta) < 2.4) & (Gj.Muon_trkNumDTHits + Gj.Muon_trkNumCSCHits > 3))
    pdsa, pmu, psh = Xj.DSAArbPair_dsaIdx, Xj.DSAArbPair_muIdx, Xj.DSAArbPair_nShared
    narb_p = A["nArb"][pdsa]
    pad = lambda x: ak.fill_none(ak.pad_none(x, 1, clip=False), False)
    inset = (pmu >= 0) & (pmu < 5) & (pmu < nmu)
    good_p = ak.where(inset, pad(goodj)[ak.where(inset, pmu, 0)], False)
    link_p = inset & good_p & (narb_p > 0) & (psh / ak.where(narb_p > 0, narb_p, 1) > 0.49)
    lp = ak.cartesian({"d": ak.local_index(A["maxF"]), "p": ak.zip({"i": pdsa, "l": link_p})}, nested=True)
    rem["D3"] = ak.any(lp.p.l & (lp.p.i == lp.d), axis=2)

    near_mini = dO["near_nv"]
    keeps = {"ref": dR_["keep_nv"], "Ours": dO["keep_nv"], "Wnoy": W["Wnoy"]["keep_nv"], "Wcms": W["Wcms"]["keep_nv"],
             "D0": D0["keep_nv"]}
    keeps.update({k: ~v for k, v in rem.items()})
    near = {k: near_mini for k in keeps}
    near["ref"] = dR_["near_nv"]

    flb = lambda x: ak.to_numpy(ak.flatten(x[base]))
    bc = lambda x: ak.broadcast_arrays(x, R.DSAMuon_pt)[0]
    df = pd.DataFrame({"tag": tag, "run": flb(bc(R.run)), "lumi": flb(bc(R.luminosityBlock)), "event": flb(bc(R.event)),
                       "idx": flb(ak.local_index(R.DSAMuon_pt)), "pt": flb(R.DSAMuon_pt), "eta": flb(R.DSAMuon_eta)})
    for k in keeps:
        df["keep_" + k] = flb(keeps[k]); df["near_" + k] = flb(near[k])
    for c in ARB:
        df[c] = flb(A[c])
    res["n"] = int(len(df))
    res["rows"] = {}
    kr, nr = df.keep_ref.values, df.near_ref.values
    for k in keeps:
        if k == "ref":
            continue
        kv, nv = df["keep_" + k].values, df["near_" + k].values
        res["rows"][k] = {"same": int((kr == kv).sum()), "ref_rem_var_keeps": int((~kr & kv).sum()),
                          "ref_keeps_var_rem": int((kr & ~kv).sum()), "kept_near_var": int((kv & nv).sum()),
                          "kept_near_ref": int((kr & nr).sum())}
    res["rows"]["ref"] = {"same": res["n"], "ref_rem_var_keeps": 0, "ref_keeps_var_rem": 0,
                          "kept_near_var": int((kr & nr).sum()), "kept_near_ref": int((kr & nr).sum())}
    ko = df.keep_Ours.values
    res["overlap_with_Ours"] = {}
    for k in keeps:
        if k == "Ours":
            continue
        kv = df["keep_" + k].values
        res["overlap_with_Ours"][k] = {"both_remove": int((~ko & ~kv).sum()), "only_Ours_removes": int((~ko & kv).sum()),
                                       "only_variant_removes": int((ko & ~kv).sum()), "neither": int((ko & kv).sum())}
    res["no_displaced_muon"] = int((df.dispIdx < 0).sum())
    res["ref_rung"] = {str(r): int((df.refRung == r).sum()) for r in (-1, 0, 1, 2)}
    res["nArb_zero_with_displaced"] = int(((df.dispIdx >= 0) & (df.nArb == 0)).sum())
    if tag not in ("T22F", "T23D", "T24I"):   # simulation (the data tags have no generator record)
        kx = gv.keyrec(read(a["ref"], ["run", "luminosityBlock", "event"]))
        Xg = read(a["ref"], le.truth_g3d.GEN)[index_of(kx, gv.keyrec(R))]
        res["truth"] = truth_tables(R, Xg, base, keeps)
    return res, df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--job-dir", required=True)
    ap.add_argument("--g2-dir", required=True)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("tags", nargs="+")
    args = ap.parse_args()
    pairs = json.load(open(args.pairs))
    pairs["__path__"] = args.pairs
    os.makedirs(args.out, exist_ok=True)
    for tag in args.tags:
        res, df = evaluate(tag, args.job_dir, args.g2_dir, pairs)
        json.dump(res, open(os.path.join(args.out, f"{tag}_eval2.json"), "w"), indent=1)
        if df is not None:
            df.to_parquet(os.path.join(args.out, f"{tag}_muons2.parquet"), index=False)
        if "identity" in res:
            print(tag, "identity", "PASS" if res["identity"]["pass"] else "FAIL", res["identity"])
        if res.get("dropped"):
            continue
        i = res["info"]
        print(tag, {k: v for k, v in i.items()})
        print(tag, "selected", res["n"], {k: res["rows"][k]["same"] for k in ("Ours", "Wnoy", "Wcms", "D1", "D2_0.05", "D3")})


if __name__ == "__main__":
    main()
