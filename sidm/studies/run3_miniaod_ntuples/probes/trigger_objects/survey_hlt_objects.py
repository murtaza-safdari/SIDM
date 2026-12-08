"""The HLT objects MiniAOD keeps for the muon paths without vertex constraint (or, given name prefixes, for those
paths): per path, the events that fired it, and the collections, types and filter labels of the objects that passed
its last filter, and how many of them are in a collection that the muon selection of TrigObj takes.
usage: survey_hlt_objects.py MINIAOD_FILE NMAX [PATH_PREFIX ...]"""
import sys
from collections import Counter, defaultdict
import ROOT
from DataFormats.FWLite import Events, Handle

fname, nmax, prefixes = sys.argv[1], int(sys.argv[2]), tuple(sys.argv[3:])
STD = ("hltIterL3MuonCandidates", "hltHighPtTkMuonCands", "hltOldL3MuonCandidates")
ev = Events(fname)
hT = Handle("std::vector<pat::TriggerObjectStandAlone>")
hR = Handle("edm::TriggerResults")
fired = Counter(); twoleg = Counter(); coll = defaultdict(Counter); filt = defaultdict(Counter)
types = defaultdict(Counter); instd = Counter(); nobj = Counter(); n = 0
for e in ev:
    if n >= nmax: break
    n += 1
    e.getByLabel("slimmedPatTrigger", hT)
    e.getByLabel(("TriggerResults", "", "HLT"), hR)
    res = hR.product(); names = e.object().triggerNames(res)
    paths = [names.triggerName(j) for j in range(res.size()) if res.accept(j)]
    paths = [p for p in paths if (p.startswith(prefixes) if prefixes else ("NoVtx" in p and "Mu" in p))]
    if not paths: continue
    objs = []
    for o in hT.product():
        o.unpackPathNames(names)
        o.unpackFilterLabels(e.object(), res)
        objs.append(o)
    for p in paths:
        base = p.rsplit("_v", 1)[0]
        fired[base] += 1
        legs = [o for o in objs if o.hasPathName(p, True, False)]
        if len(legs) >= 2: twoleg[base] += 1
        for o in legs:
            nobj[base] += 1
            c = str(o.collection()); coll[base][c] += 1
            instd[base] += any(c.startswith(s + "::") or c == s for s in STD)
            types[base][tuple(int(t) for t in o.triggerObjectTypes())] += 1
            for f in o.filterLabels():
                filt[base][str(f)] += 1
print("file", fname, "events read", n)
for b in sorted(fired):
    print("\n== %s: fired %d, events with >= 2 last-filter objects %d, objects %d, in a TrigObj muon collection %d"
          % (b, fired[b], twoleg[b], nobj[b], instd[b]))
    print("  collections:", dict(coll[b].most_common(4)))
    print("  types:", dict(types[b].most_common(3)))
    print("  filter labels:", dict(filt[b].most_common(6)))
