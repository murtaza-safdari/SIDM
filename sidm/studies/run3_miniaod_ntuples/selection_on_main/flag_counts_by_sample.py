#!/usr/bin/env python3
"""Counts of the ten MET-filter flags of the cut "pass flags" (sidm/definitions/cuts.py) per signal sample, over
all events and over the events that pass the trigger cut "pass triggers" (OR of four HLT paths).
usage: flag_counts_by_sample.py FILELIST [NTHREADS]   FILELIST lines: SAMPLE FILE (local path or root:// URL)
Signal simulation only."""
import sys, collections, concurrent.futures as cf
import uproot, numpy as np
FL = ["goodVertices", "globalSuperTightHalo2016Filter", "HBHENoiseFilter", "HBHENoiseIsoFilter",
      "EcalDeadCellTriggerPrimitiveFilter", "BadPFMuonFilter", "BadPFMuonDzFilter", "eeBadScFilter",
      "ecalBadCalibFilter", "hfNoisyHitsFilter"]
HLT = ["DoubleL2Mu23NoVtx_2Cha", "DoubleL2Mu23NoVtx_2Cha_CosmicSeed", "DoubleL2Mu25NoVtx_2Cha_Eta2p4",
       "DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4"]
IDZ, IBAD = FL.index("BadPFMuonDzFilter"), FL.index("BadPFMuonFilter")

def one(item):
    sample, path = item
    t = uproot.open(path)["Events"]
    need = ["Flag_" + f for f in FL] + ["HLT_" + h for h in HLT]
    keys = set(t.keys())
    miss = [n for n in need if n not in keys]
    if miss:   # a file without the branches is listed, never counted
        return sample, (path, t.num_entries, len(keys), miss)
    a = t.arrays(need, library="np")
    m = np.array([a["Flag_" + f].astype(bool) for f in FL])
    trig = np.any([a["HLT_" + h].astype(bool) for h in HLT], axis=0)
    out = {}
    for pop, sel in (("all", np.ones(m.shape[1], bool)), ("trig", trig)):
        mm = m[:, sel]
        nfail = (~mm).sum(axis=0)
        out[pop] = np.array([mm.shape[1], int((nfail > 0).sum()), int((~mm[IDZ]).sum()),
                             int(((~mm[IDZ]) & (nfail == 1)).sum()), int((~mm[IBAD]).sum()),
                             int(((nfail > 0) & mm[IDZ] & mm[IBAD]).sum())] + [int(x) for x in (~mm).sum(axis=1)])
    return sample, out

items = [tuple(l.split()[:2]) for l in open(sys.argv[1]) if len(l.split()) >= 2 and not l.startswith("#")]
nthr = int(sys.argv[2]) if len(sys.argv) > 2 else 8
tot = collections.OrderedDict(); nfiles = collections.Counter()
skipped = []
with cf.ThreadPoolExecutor(nthr) as ex:
    for sample, out in ex.map(one, items):
        if isinstance(out, tuple):
            skipped.append((sample,) + out); continue
        nfiles[sample] += 1
        for pop, v in out.items():
            tot.setdefault(sample, {}).setdefault(pop, np.zeros(6 + len(FL), int)); tot[sample][pop] += v
print("files %d, counted %d, not counted %d, samples %d" % (len(items), sum(nfiles.values()), len(skipped), len(tot)))
for sample, path, n, nk, miss in skipped:
    print("  not counted: %s %s entries %d branches %d, absent %d of the %d needed (first: %s)"
          % (sample, path.split("/")[-1], n, nk, len(miss), len(FL) + len(HLT), miss[0]))
for pop, title in (("all", "all events"), ("trig", "events passing the trigger cut")):
    print("== %s: events | fail any of ten | fail BadPFMuonDz | (that flag alone) | fail BadPFMuon | fail only other flags" % title)
    s = np.zeros(6 + len(FL), int)
    for sample in sorted(tot):
        v = tot[sample][pop]; s += v
        print("  %-30s files %3d  %7d | %6d (%5.2f%%) | %6d (%5.2f%%) | %6d | %6d | %5d"
              % (sample, nfiles[sample], v[0], v[1], 100.0 * v[1] / max(v[0], 1), v[2], 100.0 * v[2] / max(v[0], 1), v[3], v[4], v[5]))
    print("  %-30s files %3d  %7d | %6d (%5.2f%%) | %6d (%5.2f%%) | %6d | %6d | %5d"
          % ("sum", sum(nfiles.values()), s[0], s[1], 100.0 * s[1] / max(s[0], 1), s[2], 100.0 * s[2] / max(s[0], 1), s[3], s[4], s[5]))
    print("== %s, events failing each flag, in the order: %s" % (title, " ".join(FL)))
    for sample in sorted(tot):
        print("  %-30s %s" % (sample, " ".join("%6d" % x for x in tot[sample][pop][6:])))
    print("  %-30s %s" % ("sum", " ".join("%6d" % x for x in s[6:])))
