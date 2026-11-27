#!/usr/bin/env python3
"""Compare branch lists (CSV from dump_branches.py) as sets, grouped by collection.

usage: python3 compare_branches.py --ref v2.csv --test exo_mc.csv [--std std_mc.csv] [--label mc] --out out_prefix
Collection of a branch: the text before the first '_' (HLT_*, Flag_*, L1_* grouped as HLT, Flag, L1);
the counter nX belongs to collection X. Writes <out>.json and <out>.md.
"""
import argparse, csv, json, re
from collections import defaultdict

DSA_COLS = ["pt", "eta", "phi", "charge", "dxy", "dz", "dxyPVSignedErr", "ptErr", "normChi2", "trkNumPlanes",
            "trkNumHits", "trkNumDTHits", "trkNumCSCHits", "trkNumPixelHits", "nSegments", "nDTSegments",
            "nCSCSegments", "displacedID"] + [f"muonMatch{i}" for i in range(1, 6)] + [f"muonMatch{i}idx" for i in range(1, 6)]
GEN_VTX = ["GenPart_vx", "GenPart_vy", "GenPart_vz"]
SIDM_HLT = ["HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed", "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4",
            "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4", "HLT_DoubleL2Mu23NoVtx_2Cha_NoL2Matched",
            "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed_NoL2Matched"]

def load(p):
    """branch name -> row; a name that occurs twice (Muon_jetIdx in EXO outputs: Short_t and Int_t) counts once."""
    with open(p) as f:
        return {r["branch"]: r for r in csv.DictReader(f)}

def coll(b, known=frozenset()):
    if b.startswith(("HLT_", "HLTriggerF")): return "HLT"
    if b.startswith("Flag_"): return "Flag"
    if b.startswith("L1_"): return "L1"
    if b.startswith("n") and b[1:] in known: return b[1:]
    m = re.match(r"^n([A-Z][A-Za-z0-9]*)$", b)
    if m: return m.group(1)
    return b.split("_", 1)[0] if "_" in b else "(event-level)"

def group(bs):
    known = frozenset(b.split("_", 1)[0] for b in bs if "_" in b)
    g = defaultdict(set)
    for b in bs: g[coll(b, known)].add(b)
    return g

ap = argparse.ArgumentParser()
ap.add_argument("--ref", required=True); ap.add_argument("--test", required=True); ap.add_argument("--std")
ap.add_argument("--label", default=""); ap.add_argument("--out", required=True)
a = ap.parse_args()
ref, test = load(a.ref), load(a.test)
R, T = set(ref), set(test)
gR, gT = group(R), group(T)
res = {"ref": a.ref, "test": a.test, "n_ref": len(R), "n_test": len(T), "n_common": len(R & T),
       "missing_collections": {}, "missing_columns_in_present_collections": {}, "extra_collections": {},
       "extra_columns_in_present_collections": {}}
for c in sorted(gR):
    miss = sorted(gR[c] - T)
    if not miss: continue
    if c not in gT: res["missing_collections"][c] = miss
    else: res["missing_columns_in_present_collections"][c] = miss
for c in sorted(gT):
    extra = sorted(gT[c] - R)
    if not extra: continue
    if c not in gR: res["extra_collections"][c] = extra
    else: res["extra_columns_in_present_collections"][c] = extra
# checklist
chk = {}
chk["DSAMuon"] = {c: (f"DSAMuon_{c}" in T, f"DSAMuon_{c}" in R) for c in DSA_COLS}
for c in ["Muon", "Electron", "Photon", "PV", "BeamSpot", "Flag", "HLT"]:
    chk[c] = {"test_n_branches": len(gT.get(c, ())), "ref_n_branches": len(gR.get(c, ())),
              "ref_branches_missing_in_test": sorted(gR.get(c, set()) - T)}
chk["GenPart_vtx"] = {b: (b in T, b in R) for b in GEN_VTX}
chk["SIDM_HLT_paths"] = {b: (b in T, b in R) for b in SIDM_HLT}
res["checklist"] = chk
if a.std:
    std = set(load(a.std))
    res["exo_added_vs_std"] = {c: sorted(v) for c, v in group(T - std).items()}
    res["std_not_in_test"] = sorted(std - T)
json.dump(res, open(a.out + ".json", "w"), indent=1)

L = [f"# Branch comparison {a.label}", "", f"- reference: `{a.ref}` ({len(R)} branches)",
     f"- test: `{a.test}` ({len(T)} branches); common {len(R & T)}", ""]
L += ["## Collections of the reference absent from the test", ""]
for c, v in res["missing_collections"].items():
    L.append(f"- **{c}** ({len(v)} branches): " + ", ".join(x for x in v[:12]) + (" ..." if len(v) > 12 else ""))
L += ["", "## Columns absent from collections that are present", ""]
for c, v in res["missing_columns_in_present_collections"].items():
    if c in ("HLT", "L1"):
        L.append(f"- **{c}**: {len(v)} names absent (trigger-menu dependent; full list in the JSON)")
    else:
        L.append(f"- **{c}** ({len(v)}): " + ", ".join(v))
L += ["", "## Collections in the test absent from the reference", ""]
for c, v in res["extra_collections"].items():
    L.append(f"- **{c}** ({len(v)} branches)")
L += ["", "## Columns in the test absent from the reference (collections present in both)", ""]
for c, v in res["extra_columns_in_present_collections"].items():
    if c in ("HLT", "L1"):
        L.append(f"- **{c}**: {len(v)} names (trigger-menu dependent)")
    else:
        L.append(f"- **{c}** ({len(v)}): " + ", ".join(v))
L += ["", "## Checklist (present in test / present in reference)", "", "| item | test | reference |", "|---|---|---|"]
for c, (t, r) in chk["DSAMuon"].items(): L.append(f"| DSAMuon_{c} | {t} | {r} |")
for b, (t, r) in chk["GenPart_vtx"].items(): L.append(f"| {b} | {t} | {r} |")
for b, (t, r) in chk["SIDM_HLT_paths"].items(): L.append(f"| {b} | {t} | {r} |")
for c in ["Muon", "Electron", "Photon", "PV", "BeamSpot", "Flag", "HLT"]:
    d = chk[c]
    L.append(f"| {c}: number of branches | {d['test_n_branches']} | {d['ref_n_branches']} |")
    if d["ref_branches_missing_in_test"] and c not in ("HLT",):
        L.append(f"| {c}: reference branches absent from test | {', '.join(d['ref_branches_missing_in_test'])} | |")
if a.std:
    L += ["", "## Collections added by the EXO customisation (in test, not in the standard nano of the same input)", ""]
    for c, v in res["exo_added_vs_std"].items():
        L.append(f"- **{c}** ({len(v)})")
    L.append(f"\nStandard-nano branches absent from the test: {len(res['std_not_in_test'])} " + ", ".join(res['std_not_in_test'][:20]))
open(a.out + ".md", "w").write("\n".join(L) + "\n")
print("\n".join(L[:6]))
