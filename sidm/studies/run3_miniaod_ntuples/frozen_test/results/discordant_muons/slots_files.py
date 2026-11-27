#!/usr/bin/env python3
"""Information only: slot-by-slot decomposition of cut "all" for the discordant selected DSA muons of a sample, read
from the files themselves through the frozen g_vs_ref.load / decide (imported and called unchanged).
usage: python -I slots_files.py TAG G|G2
  reference side: the arguments of the last line of g2/refs.txt for TAG; definition side: g2/<TAG>_g2.root.
For each discordant muon: every valid slot on both sides (shared count, PF muon index, good flag, PF muon pT, PF
outer direction, shared fraction, dR_outer, ok) and the definition's decision recomputed with inputs replaced by the
reference's (pf = PF outer directions, dsa = DSA outer direction, cnt = slots and segment count).
Controls: the per-slot recomputation equals decide()'s decision for every selected muon on both sides; the Muon
tables of the two sides are aligned (same number of muons per event, same pT)."""
import sys, math, argparse, itertools, numpy as np, awkward as ak
F = "/uscms_data/d3/murtazas/miniaod_probe/verify/g_frozen"
sys.path.insert(0, F)
import g_vs_ref as GV

tag, which = sys.argv[1], sys.argv[2]
pre, mo = {"G": ("G_", ("gOuterEta", "gOuterPhi")), "G2": ("G2_", ("g2OuterEta", "g2OuterPhi"))}[which]
line = [l for l in open(f"{F}/g2/refs.txt") if l.startswith(tag + " ")][-1].split()[1:]
ap = argparse.ArgumentParser()
ap.add_argument("--ref", nargs="+"); ap.add_argument("--ref-dsa-table", default="DSAMuon"); ap.add_argument("--ref-prefix", default="")
ap.add_argument("--ref-mu-table", default="Muon"); ap.add_argument("--ref-mu-outer", nargs=2, default=["outerEta", "outerPhi"])
ap.add_argument("--ref-nseg-ceil6", action="store_true")
a = ap.parse_args(line)
R = GV.load(a.ref, a.ref_dsa_table, a.ref_prefix, a.ref_mu_table, a.ref_mu_outer, a.ref_nseg_ceil6)
D = GV.load([f"{F}/g2/{tag}_g2.root"], "DSAMuon", pre, "Muon", mo)
_, iR, iD = np.intersect1d(GV.keyrec(R), GV.keyrec(D), return_indices=True)
R, D = R[iR], D[iD]
assert bool(ak.all(ak.num(R.DSAMuon_pt) == ak.num(D.DSAMuon_pt))), "DSA multiplicity differs"
decR, decD = GV.decide(R), GV.decide(D)
print(f"{tag} definition {which}: events {len(R)}; reference files {len(a.ref)}; nseg_ceil6 {a.ref_nseg_ceil6}")
same_nmu = ak.to_numpy(ak.num(R.Muon_pt) == ak.num(D.Muon_pt))
ptdiff = int(ak.sum(abs(R.Muon_pt[same_nmu] - D.Muon_pt[same_nmu]) > 1e-3 * abs(R.Muon_pt[same_nmu])))
print(f"control, Muon tables: events with a different number of muons {int((~same_nmu).sum())}; muons with pT differing by more than 1e-3 {ptdiff}")

def tolist(A, dec):
    f = {k: ak.to_list(A[k]) for k in A.fields}
    f["sel"] = ak.to_list(dec["sel"]); f["keep"] = ak.to_list(dec["keep_nv"]); f["near"] = ak.to_list(dec["near_nv"])
    return f
LR, LD = tolist(R, decR), tolist(D, decD)

def dphi(x, y):
    return (x - y + math.pi) % (2 * math.pi) - math.pi

def inputs(L, i, d):
    nmu = len(L["Muon_pt"][i])
    good = [bool(L["Muon_looseId"][i][m] > 0 and L["Muon_pt"][i][m] > 5 and abs(L["Muon_eta"][i][m]) < 2.4
                 and L["Muon_trkNumDTHits"][i][m] + L["Muon_trkNumCSCHits"][i][m] > 3) for m in range(nmu)]
    return dict(nmu=nmu, good=good, mo=[(L["Muon_outerEta"][i][m], L["Muon_outerPhi"][i][m]) for m in range(nmu)],
                mpt=L["Muon_pt"][i], slots=[(L[f"DSAMuon_muonMatch{k}"][i][d], int(L[f"DSAMuon_muonMatch{k}idx"][i][d])) for k in range(1, 6)],
                nseg=L["DSAMuon_nSegments"][i][d], do=(L["DSAMuon_outerEta"][i][d], L["DSAMuon_outerPhi"][i][d]))

def decision(inp):
    keep, rows = True, []
    for k, (n, idx) in enumerate(inp["slots"], 1):
        if not (0 <= idx < inp["nmu"]):
            continue
        moe, mop = inp["mo"][idx]; doe, dop = inp["do"]
        miss = (doe == -5 and dop == -5) or (moe == -5 and mop == -5)
        dro = math.inf if miss else math.hypot(doe - moe, dphi(dop, mop))
        nseg = inp["nseg"]
        fr = n / nseg if nseg > 0 else (math.inf if n > 0 else math.nan)
        ok = ((n < 1) or (dro > 0.1) or (fr < 0.34)) and ((n < 1) or (fr < 1))
        rows.append(dict(k=k, n=n, idx=idx, good=inp["good"][idx], pt=inp["mpt"][idx], mo=(moe, mop), fr=fr, dro=dro, ok=ok))
        if inp["good"][idx] and not ok:
            keep = False
    return keep, rows

def swapped(inp, ref, what):
    x = dict(inp)
    if "pf" in what: x["mo"] = ref["mo"]
    if "dsa" in what: x["do"] = ref["do"]
    if "cnt" in what: x["slots"], x["nseg"] = ref["slots"], ref["nseg"]
    return decision(x)[0]

nsel = bad = 0; disc = []
for i in range(len(LR["event"])):
    for d in range(len(LR["DSAMuon_pt"][i])):
        if not (LR["sel"][i][d] and LD["sel"][i][d]):
            continue
        nsel += 1
        ir, idf = inputs(LR, i, d), inputs(LD, i, d)
        kr, kd = decision(ir)[0], decision(idf)[0]
        if kr != bool(LR["keep"][i][d]) or kd != bool(LD["keep"][i][d]):
            bad += 1
        if LR["keep"][i][d] != LD["keep"][i][d]:
            disc.append((i, d))
print(f"control, decisions: selected {nsel}; muons where the per-slot recomputation differs from decide() on either side: {bad}; discordant {len(disc)}")

ORDER = [("pf",), ("dsa",), ("cnt",), ("pf", "dsa"), ("pf", "cnt"), ("dsa", "cnt"), ("pf", "dsa", "cnt")]
NAME = {"pf": "PF outer direction", "dsa": "DSA outer direction", "cnt": "counts"}
tally = {}
for i, d in disc:
    ir, idf = inputs(LR, i, d), inputs(LD, i, d)
    kr, rr = decision(ir); kd, rd = decision(idf)
    aligned = ir["nmu"] == idf["nmu"] and all(abs(x - y) <= 1e-3 * abs(x) for x, y in zip(ir["mpt"], idf["mpt"]))
    print(f"===== {LR['run'][i]}:{LR['luminosityBlock'][i]}:{LR['event'][i]} DSA {d}: pt {LR['DSAMuon_pt'][i][d]:.2f} eta {LR['DSAMuon_eta'][i][d]:.3f} phi {LR['DSAMuon_phi'][i][d]:.3f} | kept by reference {int(kr)}, by definition {int(kd)} | good PF muon within 0.4: {int(LR['near'][i][d])} | Muon tables aligned {int(aligned)}")
    for lab, inp, rows in (("ref", ir, rr), ("def", idf, rd)):
        print(f"  {lab}: nSeg {inp['nseg']:.0f} DSA outer ({inp['do'][0]:.3f},{inp['do'][1]:.3f})")
        for r in rows:
            print(f"       slot {r['k']}: shared {r['n']:.0f} PF muon {r['idx']} good {int(r['good'])} pT {r['pt']:.2f} outer ({r['mo'][0]:.3f},{r['mo'][1]:.3f}) fraction {r['fr']:.2f} dR_outer {r['dro']:.3f} ok {int(r['ok'])}{'' if r['good'] else '  (not a good PF muon: ignored)'}")
    if not aligned:
        print("  substitutions not made: Muon tables differ in this event"); tally["not aligned"] = tally.get("not aligned", 0) + 1; continue
    res = {w: swapped(idf, ir, w) for w in ORDER}
    print("  definition's decision with the reference's: " + " | ".join(f"{'+'.join(w)} -> {int(res[w])}" for w in ORDER))
    cause = next((w for w in ORDER if res[w] == kr), None)
    cname = " + ".join(NAME[x] for x in cause) if cause else "none"
    print(f"  smallest substitution that gives the reference's decision: {cname}")
    tally[cname] = tally.get(cname, 0) + 1
print("===== summary:", ", ".join(f"{k}: {v}" for k, v in sorted(tally.items(), key=lambda kv: -kv[1])))
