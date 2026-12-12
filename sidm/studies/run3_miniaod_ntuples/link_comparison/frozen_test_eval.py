#!/usr/bin/env python
"""Arbitrated-identity links (DSAArb tables of cmssw/SIDMNano/MiniAODDSA/plugins/ArbitratedLinkTableProducer.cc)
against the rebuilt cross-cleaning cut, on the test samples of frozen_test/, measured as the frozen test measures it.

Inputs per sample TAG:
  reference      the last line of frozen_test/samples/refs.txt for TAG (as g2_report.py reads it);
  frozen diag    <G5_OUT>/TAG_diag.root: the diagnostic build of the producer (d8734740) used in the test;
  ours           <G2_DIR>/TAG_g2.root, the scaled-window columns (G2_) the test read;
  this job       <JOB_OUT>/TAG.root: the current producer in the full layout (rb3_, rb_outer*, G_) and the DSAArb tables,
                 made from the same MiniAOD with the settings of the frozen job line.
Events are joined on (run, lumi, event) over the four files, DSA rows by position after checking equal counts and,
between this job and the frozen diag, identical pt, eta, phi. The muon population is that of g2_report.py: selected
on both the reference and the rebuilt side, kinematics within 1e-3.

Decisions (True = DSA muon kept):
  ref   cut all on the reference columns (g_vs_ref.decide, no eta-phi veto);
  Ours  cut all on the scaled-window columns;
  D0    cut all on the G_ record of a file with the matches rb3_muonMatch1..5(idx), the count rb3_nSegments and the
        outer directions rb_outerEta/Phi (DSA), rbOuterEta/Phi (PF) put in: notebook 08's first version of the
        stored-matches route ("rb3own" in nb_lib.build_segmatch). D0_job from this job, D0_frozen from the frozen diag;
  D1    removed when a prompt candidate shares more than 0.49 of the displaced PAT muon's arbitrated segments
        (DSAArb_maxF > 0.49); D1dx the same with the DX mask;
  D2_X  D1 or DSAArb_minDRpd < X; D2pp_0.1: D1 or minDRpp < 0.1; D2alt_X: D1 or minDRpdAlt < X (alternative reference);
  D3    D1 counting only prompt candidates that are among the first five Muon-table entries and good PF muons.
A DSA muon without a displaced PAT muon has no link and is kept by every D variant.

Generator truth: the classification of frozen_test/tools/truth_g3d.py (copied into truth_tables below, unchanged
apart from taking several decisions at once), generator columns from the reference files.

usage: python -I frozen_test_eval.py --job-out DIR --out DIR TAG [TAG ...]
Writes DIR/<TAG>_eval.json and DIR/<TAG>_muons.parquet; prints the oracle checks.
"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
FROZEN = os.path.join(os.path.dirname(HERE), "frozen_test")
sys.path.insert(0, os.path.join(FROZEN, "tools"))
import numpy as np, awkward as ak, uproot, pandas as pd
import g_vs_ref as gv
import truth_g3d



def required_env(name, what):
    v = os.environ.get(name)
    if not v:
        sys.exit(f"set the environment variable {name}: {what}")
    return v


G5_OUT = required_env("FROZEN_DIAG_DIR", "directory of the frozen test's diagnostic files <TAG>_diag.root")
G2_DIR = required_env("FROZEN_G2_DIR", "directory of the frozen test's scaled-window files <TAG>_g2.root")
DATA_TAGS = {"T22F", "T23D", "T24I"}
D2_X = (0.05, 0.1, 0.2, 0.3)
RB3 = [f"DSAMuon_rb3_muonMatch{k}{s}" for k in range(1, 6) for s in ("", "idx")] + [
    "DSAMuon_rb3_nSegments", "DSAMuon_rb_outerEta", "DSAMuon_rb_outerPhi", "Muon_rbOuterEta", "Muon_rbOuterPhi"]
ARB = ["dispIdx", "nArb", "nArbDX", "nTms", "refRung", "refRungAlt", "maxF", "maxFDX", "minDRpd", "minDRpp",
       "minDRstd", "minDRpdAlt", "minDRppAlt"]
PAIR = ["dsaIdx", "muIdx", "nShared"]


def ref_args(tag):
    lines = [l.split() for l in open(os.path.join(FROZEN, "samples", "refs.txt")) if l.split() and l.split()[0] == tag]
    toks = lines[-1][1:]
    out = {"ref": [], "dsa_table": "DSAMuon", "prefix": "", "mu_table": "Muon", "mu_outer": ("outerEta", "outerPhi"),
           "nseg_ceil6": False}
    i = 0
    while i < len(toks):
        t = toks[i]
        if t == "--ref":
            i += 1
            while i < len(toks) and not toks[i].startswith("--"):
                out["ref"].append(toks[i]); i += 1
        elif t == "--ref-dsa-table":
            out["dsa_table"] = toks[i + 1]; i += 2
        elif t == "--ref-prefix":
            out["prefix"] = toks[i + 1]; i += 2
        elif t == "--ref-mu-table":
            out["mu_table"] = toks[i + 1]; i += 2
        elif t == "--ref-nseg-ceil6":
            out["nseg_ceil6"] = True; i += 1
        else:
            raise ValueError(f"{tag}: unknown token {t}")
    return out


def with_rb3(G, X):
    """D0 record: the G_ record with the stored-matches route's inputs put in (nb_lib.build_segmatch, rb3own)."""
    RO = G
    for k in range(1, 6):
        for s in ("", "idx"):
            RO = ak.with_field(RO, X[f"DSAMuon_rb3_muonMatch{k}{s}"], f"DSAMuon_muonMatch{k}{s}")
    RO = ak.with_field(RO, ak.values_astype(X.DSAMuon_rb3_nSegments, np.float32), "DSAMuon_nSegments")
    RO = ak.with_field(RO, X.DSAMuon_rb_outerEta, "DSAMuon_outerEta")
    RO = ak.with_field(RO, X.DSAMuon_rb_outerPhi, "DSAMuon_outerPhi")
    RO = ak.with_field(RO, X.Muon_rbOuterEta, "Muon_outerEta")
    return ak.with_field(RO, X.Muon_rbOuterPhi, "Muon_outerPhi")


def index_of(keys, common):
    o = np.argsort(keys)
    return o[np.searchsorted(keys[o], common)]


def truth_tables(R, X, base, keeps, dr_max=0.3):
    """The classification of truth_g3d.main (duplicate / distinct, generated Lxy of the matched muon) for several
    decisions: returns {name: {"dup_n", "dup_removed", "dist_n", "dist_kept"}} over all Lxy, plus the counts of the
    reference ("ref" must be one of keeps)."""
    good = (R.Muon_looseId > 0) & (R.Muon_pt > 5) & (abs(R.Muon_eta) < 2.4) & (R.Muon_trkNumDTHits + R.Muon_trkNumCSCHits > 3)
    L = ak.to_list
    pdgA, stA, getaA, gphiA = L(X.GenPart_pdgId), L(X.GenPart_status), L(X.GenPart_eta), L(X.GenPart_phi)
    detaA, dphiA, dqA, baseA = L(R.DSAMuon_eta), L(R.DSAMuon_phi), L(X.DSAMuon_charge), L(base)
    metaA, mphiA, mqA, goodA = L(R.Muon_eta), L(R.Muon_phi), L(X.Muon_charge), L(good)
    kA = {n: L(k) for n, k in keeps.items()}
    out = {n: {"dup_n": 0, "dup_removed": 0, "dist_n": 0, "dist_kept": 0, "unmatched": 0} for n in keeps}
    for ie in range(len(R)):
        pdg = np.array(pdgA[ie]); st = np.array(stA[ie])
        gi = np.flatnonzero((abs(pdg) == 13) & (st == 1))
        if len(gi) == 0:
            for i, b in enumerate(baseA[ie]):
                if b:
                    for n in keeps:
                        out[n]["unmatched"] += 1
            continue
        geta = np.array(getaA[ie])[gi]; gphi = np.array(gphiA[ie])[gi]
        gq = -np.sign(pdg[gi])

        def match(eta, phi, q):
            dr = np.hypot(eta - geta, gv.dphi(phi, gphi))
            dr = np.where(gq == q, dr, np.inf)
            j = int(np.argmin(dr))
            return j if dr[j] < dr_max else -1

        pf = [match(e, p, q) for e, p, q, ok in zip(metaA[ie], mphiA[ie], mqA[ie], goodA[ie]) if ok]
        for i, b in enumerate(baseA[ie]):
            if not b:
                continue
            j = match(detaA[ie][i], dphiA[ie][i], dqA[ie][i])
            for n in keeps:
                k = bool(kA[n][ie][i])
                if j < 0:
                    out[n]["unmatched"] += 1
                elif j in pf:
                    out[n]["dup_n"] += 1; out[n]["dup_removed"] += (not k)
                else:
                    out[n]["dist_n"] += 1; out[n]["dist_kept"] += k
    return out


def evaluate(tag, job_out):
    a = ref_args(tag)
    R = gv.load(a["ref"], a["dsa_table"], a["prefix"], a["mu_table"], a["mu_outer"], a["nseg_ceil6"])
    dfile, jfile, g2file = f"{G5_OUT}/{tag}_diag.root", f"{job_out}/{tag}.root", f"{G2_DIR}/{tag}_g2.root"
    Gd = gv.load([dfile], "DSAMuon", "G_", "Muon", ("gOuterEta", "gOuterPhi"))
    Gj = gv.load([jfile], "DSAMuon", "G_", "Muon", ("gOuterEta", "gOuterPhi"))
    G2 = gv.load([g2file], "DSAMuon", "G2_", "Muon", ("g2OuterEta", "g2OuterPhi"))
    Xd = uproot.open(dfile)["Events"].arrays(RB3)
    tj = uproot.open(jfile)["Events"]
    Xj = tj.arrays(RB3 + [f"DSAArb_{c}" for c in ARB] + [f"DSAArbPair_{c}" for c in PAIR])
    keys = {n: gv.keyrec(x) for n, x in (("R", R), ("Gd", Gd), ("Gj", Gj), ("G2", G2))}
    info = {f"events_{n}": int(len(k)) for n, k in keys.items()}
    info.update({f"dup_keys_{n}": int(len(k) - len(np.unique(k))) for n, k in keys.items()})
    common = keys["R"]
    for n in ("Gd", "Gj", "G2"):
        common = np.intersect1d(common, keys[n])
    info["events_common"] = int(len(common))
    info["events_diag_not_in_job"] = int(len(np.setdiff1d(keys["Gd"], keys["Gj"])))
    ix = {n: index_of(k, common) for n, k in keys.items()}
    R, Gd, Gj, G2 = R[ix["R"]], Gd[ix["Gd"]], Gj[ix["Gj"]], G2[ix["G2"]]
    Xd, Xj = Xd[ix["Gd"]], Xj[ix["Gj"]]
    nd = ak.num(Gd.DSAMuon_pt)
    same = ak.to_numpy((ak.num(R.DSAMuon_pt) == nd) & (ak.num(Gj.DSAMuon_pt) == nd) & (ak.num(G2.DSAMuon_pt) == nd)
                       & (ak.num(Xj.DSAArb_dispIdx) == nd))
    info["events_dsa_count_differs"] = int((~same).sum())
    R, Gd, Gj, G2, Xd, Xj = R[same], Gd[same], Gj[same], G2[same], Xd[same], Xj[same]
    ident = (Gj.DSAMuon_pt == Gd.DSAMuon_pt) & (Gj.DSAMuon_eta == Gd.DSAMuon_eta) & (Gj.DSAMuon_phi == Gd.DSAMuon_phi)
    info["dsa_rows"] = int(ak.sum(nd[same]))
    info["dsa_rows_job_vs_diag_not_identical"] = int(ak.sum(~ident))
    # rb3 inputs, column by column, over every DSA row (and every PF row for the PF columns)
    info["rb3_column_rows_differing"] = {c: int(ak.sum(~((Xd[c] == Xj[c]) | (np.isnan(Xd[c]) & np.isnan(Xj[c])))))
                                         for c in RB3}

    D0f, D0j = gv.decide(with_rb3(Gd, Xd)), gv.decide(with_rb3(Gj, Xj))
    dR_, dO = gv.decide(R), gv.decide(G2)
    info["D0_keep_differs_all_rows"] = int(ak.sum(D0f["keep_nv"] != D0j["keep_nv"]))
    close = ((abs(R.DSAMuon_pt - Gd.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - Gd.DSAMuon_eta) < 1e-3)
             & (abs(gv.dphi(R.DSAMuon_phi, Gd.DSAMuon_phi)) < 1e-3))
    # g2_report.py: selected on the reference and on the rebuilt side (the g2 file), kinematics close
    base = dR_["sel"] & dO["sel"] & close
    info["base_differs_with_diag_selection"] = int(ak.sum(base != (dR_["sel"] & gv.decide(Gd)["sel"] & close)))
    info["D0_keep_differs_selected"] = int(ak.sum(base & (D0f["keep_nv"] != D0j["keep_nv"])))

    # link variants
    A = {c: Xj[f"DSAArb_{c}"] for c in ARB}
    rem = {"D1": A["maxF"] > 0.49, "D1dx": A["maxFDX"] > 0.49}
    for x in D2_X:
        rem[f"D2_{x}"] = rem["D1"] | (A["minDRpd"] < x)
        rem[f"D2alt_{x}"] = rem["D1"] | (A["minDRpdAlt"] < x)
    rem["D2pp_0.1"] = rem["D1"] | (A["minDRpp"] < 0.1)
    # D3: segment link to a candidate among the first five Muon-table entries that is a good PF muon
    nmu = ak.num(Gj.Muon_pt)
    goodj = ((Gj.Muon_looseId > 0) & (Gj.Muon_pt > 5) & (abs(Gj.Muon_eta) < 2.4) & (Gj.Muon_trkNumDTHits + Gj.Muon_trkNumCSCHits > 3))
    pdsa, pmu, psh = Xj.DSAArbPair_dsaIdx, Xj.DSAArbPair_muIdx, Xj.DSAArbPair_nShared
    narb_p = A["nArb"][pdsa]
    pad = lambda x: ak.fill_none(ak.pad_none(x, 1, clip=False), False)
    inset = (pmu >= 0) & (pmu < 5) & (pmu < nmu)
    good_p = ak.where(inset, pad(goodj)[ak.where(inset, pmu, 0)], False)
    link_p = inset & good_p & (narb_p > 0) & (psh / ak.where(narb_p > 0, narb_p, 1) > 0.49)
    # per DSA row: any linked pair with that dsaIdx
    lp = ak.cartesian({"d": ak.local_index(A["maxF"]), "p": ak.zip({"i": pdsa, "l": link_p})}, nested=True)
    rem["D3"] = ak.any(lp.p.l & (lp.p.i == lp.d), axis=2)
    keeps = {"ref": dR_["keep_nv"], "Ours": dO["keep_nv"], "D0": D0j["keep_nv"]}
    keeps.update({k: ~v for k, v in rem.items()})
    near = {"ref": dR_["near_nv"], "Ours": dO["near_nv"], "D0": D0j["near_nv"]}
    near_mini = gv.decide(Gj)["near_nv"]
    for k in rem:
        near[k] = near_mini

    fl = lambda x: ak.to_numpy(ak.flatten(x[base]))
    bc = lambda x: ak.broadcast_arrays(x, R.DSAMuon_pt)[0]
    df = pd.DataFrame({"tag": tag, "run": fl(bc(R.run)), "lumi": fl(bc(R.luminosityBlock)), "event": fl(bc(R.event)),
                       "idx": fl(ak.local_index(R.DSAMuon_pt)), "pt": fl(R.DSAMuon_pt), "eta": fl(R.DSAMuon_eta)})
    for k in keeps:
        df["keep_" + k] = fl(keeps[k]); df["near_" + k] = fl(near[k])
    df["keep_D0_frozen"] = fl(D0f["keep_nv"])
    for c in ARB:
        df[c] = fl(A[c])
    res = {"tag": tag, "info": info, "n": int(len(df)), "rows": {}}
    kr, nr = df.keep_ref.values, df.near_ref.values
    for k in keeps:
        if k == "ref":
            continue
        kv, nv = df["keep_" + k].values, df["near_" + k].values
        res["rows"][k] = {"same": int((kr == kv).sum()), "ref_rem_var_keeps": int((~kr & kv).sum()),
                          "ref_keeps_var_rem": int((kr & ~kv).sum()), "kept_near_var": int((kv & nv).sum()),
                          "kept_near_ref": int((kr & nr).sum())}
    res["overlap_with_Ours"] = {}
    ko = df.keep_Ours.values
    for k in ["D0", "D1", "D1dx", "D3", "D2pp_0.1"] + [f"D2_{x}" for x in D2_X]:
        kv = df["keep_" + k].values
        res["overlap_with_Ours"][k] = {"both_remove": int((~ko & ~kv).sum()), "only_Ours_removes": int((~ko & kv).sum()),
                                       "only_variant_removes": int((ko & ~kv).sum()), "neither": int((ko & kv).sum())}
    res["no_displaced_muon"] = int((df.dispIdx < 0).sum())
    res["ref_rung"] = {str(r): int((df.refRung == r).sum()) for r in (-1, 0, 1, 2)}
    res["ref_rung_alt"] = {str(r): int((df.refRungAlt == r).sum()) for r in (-1, 0, 1, 2, 3)}
    res["nArb_zero_with_displaced"] = int(((df.dispIdx >= 0) & (df.nArb == 0)).sum())
    if tag not in DATA_TAGS:
        kx = gv.keyrec(ak.concatenate([uproot.open(f)["Events"].arrays(["run", "luminosityBlock", "event"]) for f in a["ref"]]))
        Xg = ak.concatenate([uproot.open(f)["Events"].arrays(truth_g3d.GEN) for f in a["ref"]])[index_of(kx, gv.keyrec(R))]
        res["truth"] = truth_tables(R, Xg, base, keeps)
    return res, df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--job-out", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("tags", nargs="+")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    for tag in args.tags:
        res, df = evaluate(tag, args.job_out)
        json.dump(res, open(os.path.join(args.out, f"{tag}_eval.json"), "w"), indent=1)
        df.to_parquet(os.path.join(args.out, f"{tag}_muons.parquet"), index=False)
        i = res["info"]
        print(tag, "events common", i["events_common"], "diag events not in job", i["events_diag_not_in_job"],
              "dsa count differs", i["events_dsa_count_differs"], "dsa rows", i["dsa_rows"],
              "job/diag kinematics not identical", i["dsa_rows_job_vs_diag_not_identical"])
        print(tag, "rb3 columns differing:", {k: v for k, v in i["rb3_column_rows_differing"].items() if v} or "none",
              "| D0 job vs frozen, all rows:", i["D0_keep_differs_all_rows"], "selected:", i["D0_keep_differs_selected"],
              "| base differs with diag selection:", i["base_differs_with_diag_selection"])
        print(tag, "selected", res["n"], {k: res["rows"][k]["same"] for k in ("Ours", "D0", "D1")})


if __name__ == "__main__":
    main()
