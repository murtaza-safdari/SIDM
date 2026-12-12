"""Raw event counts of the last cutflow row per channel, four configurations per signal point.
usage: OUT=<output directory of run_variants.sh> python -I summarise.py [SAMPLE]   (SAMPLE: print its signal-region cutflows)
Configurations: pix-stored = Muon_trkNumPixelHits as stored (-1), pix-valid = Muon_numberOfValidPixelHits in its place;
pho-2018 / pho-run3 = bit positions used to read the photon bitmap."""
import glob, os, re, sys, collections
OUT = os.environ.get("OUT", os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"))
CF = ["pix-stored_pho-2018", "pix-valid_pho-2018", "pix-stored_pho-run3", "pix-valid_pho-run3"]
CH = ["4mu", "4mu_sr", "2mu2e", "2mu2e_sr", "base", "base_sr"]
def read(p):
    out, ch = collections.OrderedDict(), None
    for l in open(p):
        if l.startswith("== "):
            ch = l[3:].strip(); out[ch] = []
        elif ch and "raw" in l:
            name, raw = l.rsplit("raw", 1); out[ch].append((name.strip(), int(float(raw))))
    return out
samples = sorted({os.path.basename(f).split("_pix-")[0] for f in glob.glob(OUT + "/*_pix-*_cutflow.txt")})
tot = {c: collections.Counter() for c in CF}
print("%-30s %-22s " % ("sample", "config") + " ".join("%9s" % c for c in CH) + "   events")
for s in samples:
    for c in CF:
        p = f"{OUT}/{s}_{c}_cutflow.txt"
        if not os.path.exists(p): print(s, c, "MISSING"); continue
        cf = read(p)
        last = {ch: cf[ch][-1][1] for ch in CH if ch in cf}
        n0 = cf["base"][0][1]
        for ch, v in last.items(): tot[c][ch] += v
        tot[c]["n"] += n0
        print("%-30s %-22s " % (s, c) + " ".join("%9d" % last.get(ch, -1) for ch in CH) + "   %d" % n0)
print()
for c in CF:
    print("%-30s %-22s " % ("ALL", c) + " ".join("%9d" % tot[c][ch] for ch in CH) + "   %d" % tot[c]["n"])
if len(sys.argv) > 1:
    s = sys.argv[1]
    for c in CF:
        cf = read(f"{OUT}/{s}_{c}_cutflow.txt")
        for ch in ("4mu_sr", "2mu2e_sr"):
            print("--", s, c, ch); [print("   %-58s %d" % r) for r in cf[ch]]
