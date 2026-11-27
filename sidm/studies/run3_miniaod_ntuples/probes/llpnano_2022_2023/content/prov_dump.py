"""Dump the provenance of an EDM/NanoAOD file: ProcessHistory (process, release, process PSet ID) and every
ParameterSet blob (ID, compact form with hex strings decoded). Needs a CMSSW environment (FWCore dictionaries).
Usage: python3 prov_dump.py FILE OUT_PREFIX  -> OUT_PREFIX_history.txt, OUT_PREFIX_psets.txt (strings decoded, for
grep), OUT_PREFIX_psets_raw.txt (compact form as stored, for prov_parse.py)"""
import re, sys
import ROOT
path, prefix = sys.argv[1], sys.argv[2]
pat = re.compile(r"([+-])([SsZz])\(([0-9A-Fa-f]*)\)")
def dec(m):
    try:
        return m.group(1) + m.group(2) + "(\"" + bytes.fromhex(m.group(3)).decode("utf-8", "replace") + "\")"
    except Exception:
        return m.group(0)
f = ROOT.TFile.Open(path)
with open(prefix + "_history.txt", "w") as o:
    for e in f.Get("MetaData"):
        for h in e.ProcessHistory:
            for pc in h:
                s = ROOT.std.string(); pc.parameterSetID().toString(s)
                o.write("%s\t%s\t%s\n" % (pc.processName(), pc.releaseVersion(), str(s)))
            o.write("--\n")
n = 0
with open(prefix + "_psets.txt", "w") as o, open(prefix + "_psets_raw.txt", "w") as r:
    for e in f.Get("ParameterSets"):
        p = e.IdToParameterSetsBlobs
        s = ROOT.std.string(); p.first.toString(s)
        blob = str(p.second.pset())
        o.write(str(s) + "\t" + pat.sub(dec, blob) + "\n"); n += 1
        r.write(str(s) + "\t" + blob + "\n")
print(path, "psets", n)
