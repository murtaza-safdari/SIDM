"""Per-slot decomposition of cut "all" for the discordant DSA muons of the five collimated test files.
Information only. Input: the text dumps of look_evt.py (frozen-test files, already read with the frozen tools).
Convention as in g_vs_ref.py::decide: a slot counts only if its PF muon is good; ok = (n<1 | dR>0.1 | f<0.34) & (n<1 | f<1).
Reference nSeg = corrected count (from the <TAG>_discordant.txt dumps of the frozen report), not the stored value.
"""
import re, math, sys, os
D = os.path.dirname(os.path.abspath(__file__))
# (tag, event) -> (DSA pt string, corrected reference nSeg, recorded keep ref, recorded keep G)
CASES = {("TP1", 2): ("115.35", 2, 0, 1),
         ("TA1", 68): ("13.00", 3, 1, 0), ("TA1", 137): ("57.38", 3, 0, 1), ("TA1", 176): ("139.27", 3, 1, 0),
         ("TB1", 36): ("12.43", 3, 0, 1), ("TB1", 189): ("67.16", 4, 1, 0),
         ("TP2", 123): ("186.91", 4, 1, 0), ("TP2", 143): ("168.67", 2, 0, 1),
         ("TA2", 43): ("26.36", 4, 1, 0), ("TA2", 131): ("13.42", 4, 1, 0), ("TA2", 190): ("20.79", 3, 1, 0)}
num = r"(-?[0-9.]+)"
def dr(a, b):
    if a[0] <= -4.99 or b[0] <= -4.99 or a[0] < -900 or b[0] < -900: return float("inf")
    dphi = (a[1] - b[1] + math.pi) % (2 * math.pi) - math.pi
    return math.hypot(a[0] - b[0], dphi)
def parse(path):
    ev = {}; cur = None; dsa = None
    for line in open(path):
        m = re.match(r"===== event (\d+):", line)
        if m: cur = ev.setdefault(int(m.group(1)), {"mu": {}, "dsa": [], "gen": []}); dsa = None; continue
        m = re.match(r"  gen mu (\d+): pt\s+" + num + r" eta\s+" + num + r" phi\s+" + num + r" Lxy\s+" + num, line)
        if m:
            g = m.groups(); cur["gen"].append(dict(pt=float(g[1]), eta=float(g[2]), phi=float(g[3]), lxy=float(g[4]))); continue
        m = re.match(r"  Muon (\d+): pt\s+%s eta\s+%s phi\s+%s good (\d) DT/CSC hits %s/%s gOuter \(%s,%s\) refOuter \(%s,%s\)" % (num,)*1 if False else
                     r"  Muon (\d+): pt\s+" + num + r" eta\s+" + num + r" phi\s+" + num + r" good (\d) DT/CSC hits " + num + "/" + num +
                     r" gOuter \(" + num + "," + num + r"\) refOuter \(" + num + "," + num + r"\)", line)
        if m:
            g = m.groups()
            cur["mu"][int(g[0])] = dict(pt=float(g[1]), eta=float(g[2]), phi=float(g[3]), good=int(g[4]), dt=float(g[5]), csc=float(g[6]),
                                        g=(float(g[7]), float(g[8])), r=(float(g[9]), float(g[10])))
            continue
        m = re.match(r"  DSA (\d+): pt\s+" + num + r" eta\s+" + num + r" phi\s+" + num + r" selected (\d) \| G nSeg " + num +
                     r" slots \[(.*)\] outer \(" + num + "," + num + r"\)", line)
        if m:
            g = m.groups()
            dsa = dict(i=int(g[0]), pts=g[1], pt=float(g[1]), eta=float(g[2]), phi=float(g[3]), sel=int(g[4]), gn=float(g[5]),
                       gs=[(float(a), int(float(b))) for a, b in re.findall(r"\(" + num + ", " + num + r"\)", g[6])],
                       go=(float(g[7]), float(g[8])), segs=[])
            cur["dsa"].append(dsa); continue
        m = re.match(r"\s+ref: nSeg stored " + num + " DT " + num + " CSC " + num + r" slots \[(.*)\] outer \(" + num + "," + num + r"\)", line)
        if m and dsa is not None:
            g = m.groups()
            dsa["rstored"] = float(g[0]); dsa["rs"] = [(float(a), int(float(b))) for a, b in re.findall(r"\(" + num + ", " + num + r"\)", g[3])]
            dsa["ro"] = (float(g[4]), float(g[5])); continue
        m = re.match(r"\s+seg: muIdx (\d+) rawId (\d+) subdet (\d) station (\d) hitStation (\d) propOk (\d) shared (\d) dx " + num + " dy " + num +
                     " sigX " + num + " sigY " + num + r" hasPhi (\d) hasZed (\d)", line)
        if m and dsa is not None:
            g = m.groups()
            dsa["segs"].append(dict(mu=int(g[0]), raw=g[1], sub=int(g[2]), st=int(g[3]), hit=int(g[4]), ok=int(g[5]), sh=int(g[6]),
                                    dx=float(g[7]), dy=float(g[8]), sx=float(g[9]), sy=float(g[10]), hphi=int(g[11]), hzed=int(g[12])))
    return ev
def decide(slots, nseg, dsa_o, mus, key):
    keep = True; rows = []
    for n, idx in slots:
        if idx < 0 or idx not in mus: continue
        mu = mus[idx]
        f = (n / nseg) if nseg > 0 else (float("inf") if n > 0 else 0.0)
        d = dr(dsa_o, mu[key])
        ok = ((n < 1) or (d > 0.1) or (f < 0.34)) and ((n < 1) or (f < 1))
        used = bool(mu["good"])
        if used: keep = keep and ok
        rows.append((idx, mu["pt"], mu["good"], n, f, d, ok, used))
    return keep, rows
out = []; bad = 0
for (tag, evn), (pts, rnseg, kr, kg) in CASES.items():
    ev = parse(os.path.join(D, "look_%s.txt" % tag))[evn]
    cand = [d for d in ev["dsa"] if d["pts"] == pts]
    assert len(cand) == 1, (tag, evn, pts, [d["pts"] for d in ev["dsa"]])
    d = cand[0]
    kR, rr = decide(d["rs"], rnseg, d["ro"], ev["mu"], "r")
    kG, rg = decide(d["gs"], d["gn"], d["go"], ev["mu"], "g")
    flag = "" if (int(kR), int(kG)) == (kr, kg) else "  <-- NOT the recorded decisions"
    bad += bool(flag)
    near = [g for g in ev["gen"] if dr((d["eta"], d["phi"]), (g["eta"], g["phi"])) < 0.5]
    gtxt = "; ".join("pT %.1f (%.3f, %.3f) Lxy %.1f cm, dR %.2f" % (g["pt"], g["eta"], g["phi"], g["lxy"], dr((d["eta"], d["phi"]), (g["eta"], g["phi"]))) for g in near) or "none"
    out.append("%s event %d, DSA %d: pT %.2f, (eta, phi) (%.3f, %.3f)%s" % (tag, evn, d["i"], d["pt"], d["eta"], d["phi"], flag))
    out.append("  generated muons within 0.5 of the DSA direction: " + gtxt)
    for side, k, rows, ns in (("reference", kR, rr, rnseg), ("G", kG, rg, d["gn"])):
        out.append("  %-9s nSeg %g -> %s" % (side, ns, "kept" if k else "removed"))
        for idx, pt, good, n, f, dd, ok, used in rows:
            out.append("      PF muon %d (pT %7.2f, good %d): shared %g, fraction %.2f, dR_outer %.3f -> %s%s" %
                       (idx, pt, good, n, f, dd, "passes" if ok else "fails", "" if used else " (ignored: PF muon not good)"))
    # segments of PF muons that have a shared count on either side, in stations with DSA hits
    for idx in sorted({i for n, i in d["gs"] + d["rs"] if n > 0}):
        ss = [s for s in d["segs"] if s["mu"] == idx and s["hit"] == 1 and s["ok"] == 1]
        txt = "; ".join("%s%d %s(%.2f, %.2f)%s" % ("DT" if s["sub"] == 1 else "CSC", s["st"], "", s["dx"], s["dy"] if not (s["sub"] == 1 and s["hzed"] == 0) else float("nan"), "*" if s["sh"] else "") for s in ss)
        out.append("      segments of PF muon %d in DSA hit stations, (dx, dy) cm, * = inside G's window: %s" % (idx, txt))
print("\n".join(out))
print("\ncontrol: %d of %d muons reproduce the recorded reference and G decisions" % (len(CASES) - bad, len(CASES)))
