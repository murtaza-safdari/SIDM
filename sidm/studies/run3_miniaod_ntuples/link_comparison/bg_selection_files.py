#!/usr/bin/env python
"""Processor-readable files of the 18 background pairs for the event selection with two sets of cross-cleaning columns.

Per pair, a copy of the Events tree of our ntuple (every branch unchanged) with two added collections on the same rows:
  DSAMuonMA_ref_<c>   the reference's columns (the LLPNanoAOD file of the pair), in our DSA muon order
  DSAMuonMA_G_<c>     ours: the scaled-window columns (DSAMuon_G2_<c> of the g2 file; called G2 or successor elsewhere)
  MuonMA_refOuterEta, MuonMA_refOuterPhi   the reference's PF-muon outer directions
  MuonMA_gOuterEta, MuonMA_gOuterPhi       ours (Muon_g2OuterEta/Phi of the g2 file)
  MuonMA_trkNumDTHits, MuonMA_trkNumCSCHits  of the g2 file (checked equal to the ntuple's and the reference's)
with <c> in nSegments, outerEta, outerPhi, muonMatch1..5, muonMatch1idx..5idx. The runner's presets ref_pix and g_pix alias
these onto the standard names.

Matching. Events are joined on run:lumi:event. A DSA muon of ours is matched to the reference's DSA muon of the same event
with |pT ratio - 1| <= 1e-3, |delta eta| < 1e-3 and |delta phi| < 1e-3 (the closest if several); a DSA muon without a
match gets the columns of a muon with no segment match (muonMatch 0, index -1, outer direction -5), which the cut keeps.
The reference's muonMatch indices point into its Muon table, so every event's PF muons are checked to be the same rows
(count, pT, eta, phi) in both files; an event where they differ is counted and its reference indices are set to -1.

Checks (the script exits with status 1 if one fails):
  - every original branch reads back unchanged from the written file;
  - the per-muon decisions of cut 'all' (g_vs_ref.decide) computed from the written columns equal those of the per-muon
    tables (keep_ref, keep_Ours of <MUONS_DIR>/<pair>_muons_final.parquet) on every muon of those tables, and the truth
    duplicates removed are 62,247 (ours) and 62,266 (reference) of 62,786 over the 18 pairs.

Environment (all required): BG_JOBS_DIR (our ntuples <pair>.root), BG_PAIRS_JSON (pairs.json of pick_bg_pairs.py; its
"local" paths are relative to the directory above it), BG_G2_DIR (<pair>_g2.root), MUONS_DIR (<pair>_muons_final.parquet),
OUT_DIR (output: <pair>.root, build_info.json).
usage: python -I bg_selection_files.py [PAIR ...]          (default: all 18)
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "frozen_test", "tools"))
import numpy as np, awkward as ak, uproot, pandas as pd
import g_vs_ref as gv

NEED = ["BG_JOBS_DIR", "BG_PAIRS_JSON", "BG_G2_DIR", "MUONS_DIR", "OUT_DIR"]
miss = [v for v in NEED if not os.environ.get(v)]
if miss:
    sys.exit("set the environment variables " + ", ".join(miss))
E = {v: os.environ[v] for v in NEED}
DEC = gv.DEC
TOL = 1e-3
KEYS = ["run", "luminosityBlock", "event"]
EXPECT = {"duplicates": 62786, "removed_ours": 62247, "removed_ref": 62266}


def key_list(a):
    return list(zip(ak.to_list(a.run), ak.to_list(a.luminosityBlock), ak.to_list(a.event)))


def match_event(op, oe, oph, rp, re_, rph):
    """for each DSA row of ours, the matched reference row (-1 none) and whether more than one candidate passed"""
    out, amb, used = [], 0, set()
    for i in range(len(op)):
        best, bd, nc = -1, np.inf, 0
        for j in range(len(rp)):
            dp, de, dph = abs(op[i] / rp[j] - 1) if rp[j] else np.inf, abs(oe[i] - re_[j]), abs(gv.dphi(oph[i], rph[j]))
            if dp <= TOL and de < TOL and dph < TOL and j not in used:
                nc += 1
                d = dp + de + dph
                if d < bd:
                    best, bd = j, d
        amb += nc > 1
        if best >= 0:
            used.add(best)
        out.append(best)
    return out, amb


def build(pair, pairs):
    s, _, i = pair.rpartition("_")
    reff = os.path.normpath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(E["BG_PAIRS_JSON"]))), pairs[s]["files"][int(i)]["local"]))
    ourf, g2f, outf = os.path.join(E["BG_JOBS_DIR"], f"{pair}.root"), os.path.join(E["BG_G2_DIR"], f"{pair}_g2.root"), os.path.join(E["OUT_DIR"], f"{pair}.root")
    T = uproot.open(ourf)["Events"]
    O = T.arrays()
    R = uproot.open(reff)["Events"].arrays(KEYS + ["DSAMuon_pt", "DSAMuon_eta", "DSAMuon_phi", "Muon_pt", "Muon_eta", "Muon_phi", "Muon_outerEta",
                                                   "Muon_outerPhi", "Muon_trkNumDTHits", "Muon_trkNumCSCHits", "Muon_looseId"]
                                                  + [f"DSAMuon_{c}" for c in DEC])
    G = uproot.open(g2f)["Events"].arrays(KEYS + ["nDSAMuon", "nMuon", "Muon_g2OuterEta", "Muon_g2OuterPhi", "Muon_trkNumDTHits", "Muon_trkNumCSCHits"]
                                          + [f"DSAMuon_G2_{c}" for c in DEC])
    info = {"pair": pair, "ours": ourf, "reference": reff, "g2": g2f, "events": len(O)}
    ko, kg = key_list(O), key_list(G)
    if ko != kg or not ak.all(G.nDSAMuon == ak.num(O.DSAMuon_pt)) or not ak.all(G.nMuon == ak.num(O.Muon_pt)):
        sys.exit(f"{pair}: the g2 file is not row for row our ntuple")
    for c in ("trkNumDTHits", "trkNumCSCHits"):
        if not ak.all(ak.flatten(G[f"Muon_{c}"]) == ak.flatten(O[f"Muon_{c}"])):
            sys.exit(f"{pair}: Muon_{c} of the g2 file differs from the ntuple's")
    rix = {k: n for n, k in enumerate(key_list(R))}
    ri = [rix.get(k, -1) for k in ko]
    info["events_not_in_reference"] = int(sum(x < 0 for x in ri))
    L = lambda a: ak.to_list(a)
    o_pt, o_eta, o_phi = L(O.DSAMuon_pt), L(O.DSAMuon_eta), L(O.DSAMuon_phi)
    om_pt, om_eta, om_phi = L(O.Muon_pt), L(O.Muon_eta), L(O.Muon_phi)
    om_dt, om_csc, om_loose = L(O.Muon_trkNumDTHits), L(O.Muon_trkNumCSCHits), L(O.Muon_looseId)
    r = {c: L(R[c]) for c in R.fields if c not in KEYS}
    ref_cols = {c: [] for c in DEC}
    ref_mo = {"refOuterEta": [], "refOuterPhi": []}
    n_unmatched = n_amb = n_mu_ev_bad = n_mu_hits_differ = 0
    dtype = {c: R[f"DSAMuon_{c}"].layout.content.dtype if hasattr(R[f"DSAMuon_{c}"].layout, "content") else np.float32 for c in DEC}
    for e, j in enumerate(ri):
        nd, nm = len(o_pt[e]), len(om_pt[e])
        if j < 0:
            m, amb, mu_ok = [-1] * nd, 0, False
        else:
            m, amb = match_event(o_pt[e], o_eta[e], o_phi[e], r["DSAMuon_pt"][j], r["DSAMuon_eta"][j], r["DSAMuon_phi"][j])
            rp, re_, rph = r["Muon_pt"][j], r["Muon_eta"][j], r["Muon_phi"][j]
            mu_ok = len(rp) == nm and all(abs(om_pt[e][k] / rp[k] - 1) <= TOL and abs(om_eta[e][k] - re_[k]) < TOL and abs(gv.dphi(om_phi[e][k], rph[k])) < TOL
                                          for k in range(nm))
            if mu_ok and (r["Muon_trkNumDTHits"][j] != om_dt[e] or r["Muon_trkNumCSCHits"][j] != om_csc[e] or r["Muon_looseId"][j] != om_loose[e]):
                n_mu_hits_differ += 1
        n_unmatched += sum(x < 0 for x in m)
        n_amb += amb
        n_mu_ev_bad += (j >= 0 and not mu_ok)
        for c in DEC:
            if c.startswith("muonMatch") and c.endswith("idx"):
                ref_cols[c].append([(r[f"DSAMuon_{c}"][j][x] if mu_ok else -1) if x >= 0 else -1 for x in m])
            elif c.startswith("muonMatch"):
                ref_cols[c].append([r[f"DSAMuon_{c}"][j][x] if x >= 0 else 0 for x in m])
            elif c in ("outerEta", "outerPhi"):
                ref_cols[c].append([r[f"DSAMuon_{c}"][j][x] if x >= 0 else -5.0 for x in m])
            else:   # nSegments
                ref_cols[c].append([r[f"DSAMuon_{c}"][j][x] if x >= 0 else 0 for x in m])
        ref_mo["refOuterEta"].append(r["Muon_outerEta"][j] if (j >= 0 and mu_ok) else [-5.0] * nm)
        ref_mo["refOuterPhi"].append(r["Muon_outerPhi"][j] if (j >= 0 and mu_ok) else [-5.0] * nm)
    info.update(dsa_rows=int(ak.sum(ak.num(O.DSAMuon_pt))), dsa_unmatched=int(n_unmatched), dsa_ambiguous=int(n_amb),
                events_pf_rows_differ=int(n_mu_ev_bad), events_pf_hits_or_looseid_differ=int(n_mu_hits_differ))
    nd = ak.num(O.DSAMuon_pt)
    dsa_ma = {}
    for c in DEC:
        dsa_ma[f"ref_{c}"] = ak.values_astype(ak.Array(ref_cols[c]), dtype[c]) if len(O) else ak.Array(ref_cols[c])
        dsa_ma[f"G_{c}"] = G[f"DSAMuon_G2_{c}"]
    mu_ma = {"refOuterEta": ak.values_astype(ak.Array(ref_mo["refOuterEta"]), np.float32), "refOuterPhi": ak.values_astype(ak.Array(ref_mo["refOuterPhi"]), np.float32),
             "gOuterEta": G.Muon_g2OuterEta, "gOuterPhi": G.Muon_g2OuterPhi, "trkNumDTHits": G.Muon_trkNumDTHits, "trkNumCSCHits": G.Muon_trkNumCSCHits}
    for v in dsa_ma.values():
        if not ak.all(ak.num(v) == nd):
            sys.exit(f"{pair}: a DSAMuonMA column is not on our DSA rows")
    # the tree as written: our branches grouped by their counter, plus the two collections
    groups, scal = {}, {}
    counters = {b.count_branch.name for b in T.branches if b.count_branch is not None}
    for b in T.branches:
        if b.count_branch is not None:
            groups.setdefault(b.count_branch.name[1:], {})[b.name] = O[b.name]
        elif b.name not in counters:
            scal[b.name] = O[b.name]
    tree = dict(scal)
    for coll, br in groups.items():
        if list(br) == [coll]:
            tree[coll] = br[coll]
        else:
            if not all(k.startswith(coll + "_") for k in br):
                sys.exit(f"{pair}: branches of n{coll} without the prefix {coll}_")
            tree[coll] = ak.zip({k[len(coll) + 1:]: v for k, v in br.items()})
    tree["DSAMuonMA"] = ak.zip(dsa_ma)
    tree["MuonMA"] = ak.zip(mu_ma)
    os.makedirs(E["OUT_DIR"], exist_ok=True)
    with uproot.recreate(outf) as f:
        f.mktree("Events", {k: v.type for k, v in tree.items()}, counter_name=lambda c: "n" + c, field_name=lambda o, i: o + "_" + i)
        f["Events"].extend(tree)
    # read back
    W = uproot.open(outf)["Events"]
    bad = [b.name for b in T.branches if b.name not in W.keys()]
    if bad:
        sys.exit(f"{pair}: branches not written {bad[:5]}")
    for b in T.branches:
        x, y = W[b.name].array(), O[b.name]
        if x.ndim > 1 and not ak.all(ak.num(x) == ak.num(y)):
            sys.exit(f"{pair}: {b.name} row counts differ after writing")
        fx, fy = ak.to_numpy(ak.ravel(x)), ak.to_numpy(ak.ravel(y))
        if fx.dtype != fy.dtype or not np.array_equal(fx, fy, equal_nan=fx.dtype.kind == "f"):
            sys.exit(f"{pair}: {b.name} differs after writing ({fx.dtype} against {fy.dtype})")
    info["branches_checked"] = len(T.branches)
    info["branches_written"] = len(W.keys())
    info["branches_added"] = sorted(set(W.keys()) - {b.name for b in T.branches})
    return info


def decisions(pair):
    """per-muon decisions from the written file against the per-muon tables"""
    f = os.path.join(E["OUT_DIR"], f"{pair}.root")
    side = {"ref": gv.load([f], "DSAMuonMA", "ref_", "MuonMA", ("refOuterEta", "refOuterPhi")),
            "Ours": gv.load([f], "DSAMuonMA", "G_", "MuonMA", ("gOuterEta", "gOuterPhi"))}
    a = side["ref"]
    bc = lambda x: ak.broadcast_arrays(x, a.DSAMuon_pt)[0]
    fl = lambda x: ak.to_numpy(ak.flatten(x))
    df = pd.DataFrame({"run": fl(bc(a.run)).astype(np.int64), "lumi": fl(bc(a.luminosityBlock)).astype(np.int64),
                       "event": fl(bc(a.event)).astype(np.int64), "idx": fl(ak.local_index(a.DSAMuon_pt))})
    for m, x in side.items():
        df[f"file_keep_{m}"] = fl(gv.decide(x)["keep_nv"])
    mt = pd.read_parquet(os.path.join(E["MUONS_DIR"], f"{pair}_muons_final.parquet"))
    j = mt.merge(df, on=["run", "lumi", "event", "idx"], how="left", validate="one_to_one")
    if j.file_keep_ref.isna().any():
        sys.exit(f"{pair}: muons of the per-muon table not in the written file")
    res = {"muons": len(j)}
    for m in ("ref", "Ours"):
        res[f"differ_{m}"] = int((j[f"file_keep_{m}"].astype(bool) != j[f"keep_{m}"].astype(bool)).sum())
        dup = j.truth == 0
        res[f"dup_removed_{m}_file"] = int((dup & ~j[f"file_keep_{m}"].astype(bool)).sum())
        res[f"dup_removed_{m}_table"] = int((dup & ~j[f"keep_{m}"].astype(bool)).sum())
    res["duplicates"] = int((j.truth == 0).sum())
    return res


def main():
    pairs = json.load(open(E["BG_PAIRS_JSON"]))
    tags = sys.argv[1:] or [f"{s}_{i}" for s in pairs for i in range(len(pairs[s]["files"]))]
    infos = []
    for t in tags:
        info = build(t, pairs)
        info["check"] = decisions(t)
        print(json.dumps(info), flush=True)
        infos.append(info)
    tot = {k: sum(i["check"][k] for i in infos) for k in infos[0]["check"]}
    summary = {"pairs": len(infos), "totals": tot,
               "match": {k: sum(i[k] for i in infos) for k in ("dsa_rows", "dsa_unmatched", "dsa_ambiguous", "events_not_in_reference",
                                                               "events_pf_rows_differ", "events_pf_hits_or_looseid_differ")}}
    print(json.dumps(summary), flush=True)
    json.dump({"files": infos, "summary": summary}, open(os.path.join(E["OUT_DIR"], "build_info.json"), "w"), indent=1)
    ok = tot["differ_ref"] == 0 and tot["differ_Ours"] == 0
    if len(infos) == 18:
        ok &= (tot["duplicates"], tot["dup_removed_Ours_file"], tot["dup_removed_ref_file"]) == (EXPECT["duplicates"], EXPECT["removed_ours"], EXPECT["removed_ref"])
    print("CHECK:", "OK" if ok else "FAILED", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
