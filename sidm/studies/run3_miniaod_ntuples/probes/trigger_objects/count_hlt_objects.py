"""Per event, the HLT objects in slimmedPatTrigger that passed the last filter of each path of the trigger selection,
and whether the path fired. usage: count_hlt_objects.py MINIAOD_FILE NMAX OUT.json"""
import sys, json
import ROOT
from DataFormats.FWLite import Events, Handle

from trigger_paths import PATHS
fname, nmax, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
hT = Handle("std::vector<pat::TriggerObjectStandAlone>")
hR = Handle("edm::TriggerResults")
counts = {}
for i, e in enumerate(Events(fname)):
    if i >= nmax:
        break
    e.getByLabel("slimmedPatTrigger", hT)
    e.getByLabel(("TriggerResults", "", "HLT"), hR)
    res = hR.product()
    names = e.object().triggerNames(res)
    fired = {names.triggerName(j).rsplit("_v", 1)[0][4:] for j in range(res.size()) if res.accept(j)}
    objs = []
    for o in hT.product():
        o.unpackPathNames(names)
        objs.append(o)
    a = e.eventAuxiliary()
    counts["%d:%d:%d" % (a.run(), a.luminosityBlock(), a.event())] = {
        p: [p in fired, sum(o.hasPathName("HLT_%s_v*" % p, True, False) for o in objs)] for p in PATHS}
json.dump(counts, open(out, "w"))
print(fname, "events", len(counts))
