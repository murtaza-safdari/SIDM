"""Pick a set of lumi sections held by exactly one EXONano file, one MiniAOD file and few AOD files.
Usage: python3 pick_files.py lumis/<sample>  (prefers files held at T1_US_FNAL_Disk in all three tiers)"""
import sys, json, re
d = sys.argv[1]; nl = int(sys.argv[2]) if len(sys.argv) > 2 else 4
def load(t):
    m = {}
    for l in open(f"{d}/{t}.txt"):
        f, run, lum = l.split(None, 2)
        m[f] = set(int(x) for x in re.findall(r"\d+", lum))
    return m
def nev(t):
    return {l.split()[0]: int(l.split()[1]) for l in open(f"{d}/{t}_nev.txt")}
nano, mini, aod = load("nano"), load("mini"), load("aod")
nn, nm, na = nev("nano"), nev("mini"), nev("aod")
tot_l = len(set().union(*aod.values()))
print("lumis: aod", tot_l, "mini", len(set().union(*mini.values())), "nano", len(set().union(*nano.values())))
print("events/lumi ~", sum(na.values()) / tot_l)
inv = {}
for t, m in (("nano", nano), ("mini", mini), ("aod", aod)):
    for f, ls in m.items():
        for l in ls: inv.setdefault(l, {}).setdefault(t, []).append(f)
dup = [l for l, v in inv.items() if any(len(x) > 1 for x in v.values())]
print("lumis in >1 file of a tier:", len(dup))
# choose the AOD file whose lumis all sit in one nano and one mini file, then take lumis
best = []
for fa, ls in aod.items():
    nf = {inv[l]["nano"][0] for l in ls if "nano" in inv[l]}
    mf = {inv[l]["mini"][0] for l in ls if "mini" in inv[l]}
    if len(nf) == 1 and len(mf) == 1 and all("nano" in inv[l] and "mini" in inv[l] for l in ls):
        best.append((na[fa], fa, nf.pop(), mf.pop(), sorted(ls)))
import os
fn = {t: set(l.strip() for l in open(f"{d}/{t}_fnal.txt")) if os.path.exists(f"{d}/{t}_fnal.txt") else set() for t in ("aod", "mini", "nano")}
best = [b + ((b[1] in fn["aod"]) + (b[2] in fn["nano"]) + (b[3] in fn["mini"]),) for b in best]
best.sort(key=lambda x: (-x[5], -x[0]))
print("AOD files fully contained in one nano + one mini file:", len(best))
for b in best[:3]:
    print(json.dumps({"n_tiers_on_FNAL_disk": b[5], "aod": b[1], "aod_nevents": b[0], "nano": b[2], "mini": b[3], "lumis": b[4]}))
