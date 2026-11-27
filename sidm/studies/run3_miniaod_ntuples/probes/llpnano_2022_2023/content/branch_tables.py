"""Tables from branches.json (branches.py): presence checks, era differences, differences to the 2018 reference and to
the EXONanoAOD signal file. Usage: python -I branch_tables.py branches.json OUTDIR  -> prints the tables, writes the
full lists to OUTDIR/*.txt"""
import json, os, re, sys
from collections import defaultdict

B = json.load(open(sys.argv[1])); od = sys.argv[2]; os.makedirs(od, exist_ok=True)
data = [t for t in B if t.startswith("d")]
sim = [t for t in B if t[0] in "qt"]
r3 = data + sim
def ev(t): return B[t]["events"]
def coll(b):
    if b.startswith(("HLT_", "Flag_", "L1_")): return b.split("_")[0] + "_*"
    if b.startswith("n") and b[1:2].isupper(): return b[1:] + " (counter)"
    return b.split("_")[0] if "_" in b else b

print("## files")
for t in B:
    print("%-8s events %7d  Events branches %5d  Runs branches %s" % (t, B[t]["n_events"], len(ev(t)), sorted(B[t].get("Runs", {}))))

TRIG = ["HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed", "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4",
        "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4"]
print("\n## trigger bits, PV, MET, rho, Flag_*")
for t in B:
    e = ev(t)
    pv = sorted(b for b in e if b.startswith("PV_"))
    fl = sorted(b for b in e if b.startswith("Flag_"))
    print("%-8s trig %s  PV_* %d %s  Flag_* %d  MET_pt %s PFMET_pt %s  fixedGridRhoFastjetAll %s Rho_fixedGridRhoFastjetAll %s  BS_x %s BeamSpot_z %s" % (
        t, "".join("1" if p in e else "0" for p in TRIG), len(pv), "npvsGood" if "PV_npvsGood" in e else "NO-npvsGood", len(fl),
        "MET_pt" in e, "PFMET_pt" in e, "fixedGridRhoFastjetAll" in e, "Rho_fixedGridRhoFastjetAll" in e, "BS_x" in e, "BeamSpot_z" in e))
allflags = sorted({b for t in B for b in ev(t) if b.startswith("Flag_")})
with open(od + "/flags_presence.txt", "w") as o:
    o.write("%-55s %s\n" % ("flag", " ".join("%-7s" % t for t in B)))
    for f in allflags:
        o.write("%-55s %s\n" % (f, " ".join("%-7s" % ("x" if f in ev(t) else "-") for t in B)))
flag_diff = [f for f in allflags if len({f in ev(t) for t in B}) > 1]
print("Flag_* in some files only:")
for f in flag_diff:
    print("   %-50s %s" % (f, " ".join(t for t in B if f in ev(t))))

print("\n## simulation: generator and pileup branches")
for t in sim + [x for x in B if x in ("exosig",)]:
    e = ev(t)
    print("%-8s genWeight %s  Pileup_* %s  GenPart_vx/vy/vz %s  GenVtx_* %s  Runs %s" % (
        t, "genWeight" in e, sorted(b for b in e if b.startswith("Pileup_")),
        [x in e for x in ("GenPart_vx", "GenPart_vy", "GenPart_vz")], sorted(b for b in e if b.startswith("GenVtx_")),
        {k: (v if not isinstance(v, list) else (v[:3] + ["..."] if len(v) > 3 else v)) for k, v in B[t].get("Runs_values", {}).items()}))

def diff_table(tags, name):
    allb = sorted(set().union(*[set(ev(t)) for t in tags]))
    common = set.intersection(*[set(ev(t)) for t in tags])
    varying = [b for b in allb if b not in common]
    typediff = [b for b in common if len({ev(t)[b] for t in tags}) > 1]
    with open(od + "/%s_presence.txt" % name, "w") as o:
        o.write("%-60s %s\n" % ("branch", " ".join("%-6s" % t for t in tags)))
        for b in varying:
            o.write("%-60s %s\n" % (b, " ".join("%-6s" % ("x" if b in ev(t) else "-") for t in tags)))
        for b in sorted(typediff):
            o.write("TYPE %-55s %s\n" % (b, " | ".join("%s:%s" % (t, ev(t)[b]) for t in tags)))
    print("\n## %s: %d branches in the union, %d in every file, %d in some only, %d common with differing types" % (
        name, len(allb), len(common), len(varying), len(typediff)))
    pattern = defaultdict(list)
    for b in varying:
        pattern[tuple(t for t in tags if b in ev(t))].append(b)
    for pat, bs in sorted(pattern.items(), key=lambda x: -len(x[1])):
        groups = defaultdict(int)
        for b in bs: groups[coll(b)] += 1
        print("  present in [%s] only: %d branches: %s" % (",".join(pat), len(bs), ", ".join("%s %d" % kv for kv in sorted(groups.items()))))
    for b in sorted(typediff):
        print("  TYPE %s: %s" % (b, " | ".join("%s:%s" % (t, ev(t)[b]) for t in tags)))
    return common

cd = diff_table(data, "data_eras")
cs = diff_table(sim, "sim_campaigns")

def pair_diff(a_tags, btag, name):
    a = set.intersection(*[set(ev(t)) for t in a_tags]); b = set(ev(btag))
    onlya, onlyb = sorted(a - b), sorted(b - a)
    tdiff = sorted(x for x in a & b if len({ev(t)[x] for t in a_tags} | {ev(btag)[x]}) > 1)
    with open(od + "/%s.txt" % name, "w") as o:
        o.write("# in every file of %s, not in %s\n" % (a_tags, btag)); o.write("\n".join(onlya) + "\n")
        o.write("# in %s, not in every file of %s\n" % (btag, a_tags)); o.write("\n".join(onlyb) + "\n")
        o.write("# common, differing types\n")
        for x in tdiff: o.write("%s %s %s\n" % (x, sorted({ev(t)[x] for t in a_tags}), ev(btag)[x]))
    def grp(bs):
        g = defaultdict(int)
        for x in bs: g[coll(x)] += 1
        return ", ".join("%s %d" % kv for kv in sorted(g.items()))
    print("\n## %s: %d only in the Run 3 set, %d only in %s, %d common with differing types" % (name, len(onlya), len(onlyb), btag, len(tdiff)))
    print("  only Run 3 set: " + grp(onlya)); print("  only %s: " % btag + grp(onlyb))
    tg = defaultdict(list)
    for x in tdiff: tg[(tuple(sorted({ev(t)[x] for t in a_tags})), ev(btag)[x])].append(x)
    for k, v in sorted(tg.items(), key=lambda x: -len(x[1])):
        print("  types %s -> %s: %d: %s" % (k[0], k[1], len(v), " ".join(v[:12]) + (" ..." if len(v) > 12 else "")))
    return onlya, onlyb, tdiff

if "ref2018" in B: pair_diff(data, "ref2018", "data_vs_ref2018")
if "exosig" in B: pair_diff(sim, "exosig", "sim_vs_exonano_signal")
dsa = {t: sorted(b for b in ev(t) if b.startswith("DSAMuon_")) for t in B}
print("\n## DSAMuon_* branch count:", {t: len(v) for t, v in dsa.items()})
ref = dsa.get("ref2018", [])
for t in B:
    if dsa[t] != ref:
        print("  %s vs ref2018: only here %s; only ref %s" % (t, sorted(set(dsa[t]) - set(ref)), sorted(set(ref) - set(dsa[t]))))
    td = [b for b in set(dsa[t]) & set(ref) if ev(t)[b] != B["ref2018"]["events"][b]]
    if td: print("  %s DSAMuon type differences vs ref2018: %s" % (t, td))
