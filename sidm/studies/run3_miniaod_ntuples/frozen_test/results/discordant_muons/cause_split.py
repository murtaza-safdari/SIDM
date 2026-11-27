#!/usr/bin/env python3
"""Information only: split the discordant muons of slots_<TAG>_<DEF>.txt (output of slots_files.py) by which of the
reference's inputs restores the reference's decision when given to the definition.
usage: python3 -I cause_split.py slots_<TAG>_<DEF>.txt [...]
Classes for each direction of disagreement (exclusive):
  count only      the reference's slots and segment count restore it, its outer directions (PF and DSA) do not
  direction only  the reference's outer directions (PF and DSA together) restore it, its counts do not
  either          each of the two restores it
  both needed     neither alone restores it, the two together do
  none            not restored by all three substitutions
The 'PF direction alone' column counts the muons restored by the PF muon's outer direction without the DSA one."""
import re, sys
HEAD = re.compile(r"^===== (\d+:\d+:\d+) DSA (\d+): .*kept by reference (\d), by definition (\d)")
SUB = re.compile(r"definition's decision with the reference's: (.*)")
PFPT = re.compile(r"slot \d+: shared (\S+) PF muon (\d+) good (\d) pT (\S+) outer .* ok (\d)")
for path in sys.argv[1:]:
    cur = None; rows = []; nal = 0; side = None
    for l in open(path):
        m = HEAD.match(l)
        if m:
            cur = dict(key=m.group(1), kr=int(m.group(3)), kd=int(m.group(4)), res=None, refpt=[]); rows.append(cur); continue
        if cur is None: continue
        s = l.strip()
        if s.startswith("ref:"): side = "ref"
        elif s.startswith("def:"): side = "def"
        m = PFPT.search(l)
        if m and side == "ref" and m.group(3) == "1" and m.group(5) == "0": cur["refpt"].append(float(m.group(4)))
        m = SUB.search(l)
        if m: cur["res"] = {a.strip().split(" -> ")[0]: int(a.strip().split(" -> ")[1]) for a in m.group(1).split("|")}
        if "substitutions not made" in l: nal += 1
    print(f"== {path.split('/')[-1]}: discordant muons {len(rows)}; without substitutions (Muon tables differ) {nal}")
    for kr, kd, lab in ((0, 1, "reference removes, definition keeps"), (1, 0, "reference keeps, definition removes")):
        sel = [r for r in rows if r["kr"] == kr and r["kd"] == kd and r["res"]]
        t = dict.fromkeys(["count only", "direction only", "either", "both needed", "none"], 0); pfalone = 0; low = [0, 0]
        for r in sel:
            c = r["res"]["cnt"] == kr; d = r["res"]["pf+dsa"] == kr; a = r["res"]["pf+dsa+cnt"] == kr
            k = "either" if (c and d) else "count only" if c else "direction only" if d else "both needed" if a else "none"
            t[k] += 1; pfalone += r["res"]["pf"] == kr
            if k == "direction only" and kr == 0 and r["refpt"]:
                low[1] += 1; low[0] += min(r["refpt"]) < 10
        print(f"   {lab}: {len(sel)} | " + ", ".join(f"{k} {v}" for k, v in t.items()) + f" | PF direction alone restores {pfalone}")
        if kr == 0 and low[1]:
            print(f"      direction only: the reference's removing good PF muon (lowest pT if several) is below 10 GeV in {low[0]} of {low[1]}")
