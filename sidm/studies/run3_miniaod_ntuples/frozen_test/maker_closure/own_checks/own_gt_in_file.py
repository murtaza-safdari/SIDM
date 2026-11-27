import re
import sys

import ROOT

for fn in sys.argv[1:]:
    f = ROOT.TFile.Open(fn)
    found = set()
    for e in f.Get("ParameterSets"):
        s = str(e.IdToParameterSetsBlobs.second.pset())
        for m in re.finditer(r"globaltag=[^;]{0,60}", s):
            found.add(m.group(0).replace("\x00", ""))
    print(fn.split("/")[-1], sorted(found))
