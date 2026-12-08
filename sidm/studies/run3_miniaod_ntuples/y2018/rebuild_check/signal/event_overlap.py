#!/usr/bin/env python
"""Which LLPNanoAOD events are the events of the signal AOD files, and is it one to one.

usage: python -I event_overlap.py --aod-keys aod_keys.txt --aod-files aod_files.txt --nano NANO.root [...]
                                  [--choose N --subset-out aod_subset.txt --parts-out nano_parts.txt]

The private signal production numbers the events of every job from 1 (run 1, luminosity blocks 1 and 2), so
run:lumi:event repeats across jobs. An event is therefore identified by (run, lumi, event, the list of DSA track pt
rounded to 1e-4 GeV after conversion to float32): the AOD side from the momentum of displacedStandAloneMuons (read
with uproot, the event keys from aod_keys.sh, joined on the TTree entry), the LLPNanoAOD side from DSAMuon_pt.
/store/... paths are read from root://cmseos.fnal.gov.

Prints: AOD events matched to no, exactly one, or several LLPNanoAOD events; how many of those have no DSA track;
LLPNanoAOD events claimed by more than one AOD event; for each AOD file, the number of LLPNanoAOD files its events land
in. With --choose N: the first N AOD files (in name order) whose events all match exactly one LLPNanoAOD event are
written to --subset-out, and the LLPNanoAOD files holding their events to --parts-out.
"""
import argparse
import collections

import numpy as np
import uproot

P = ("recoTracks_displacedStandAloneMuons__RECO./recoTracks_displacedStandAloneMuons__RECO.obj/"
     "recoTracks_displacedStandAloneMuons__RECO.obj.momentum_.fCoordinates.")


def url(f):
    return "root://cmseos.fnal.gov/" + f if f.startswith("/store/") else f


def fp(pts):
    return tuple(round(float(np.float32(x)), 4) for x in pts)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--aod-keys", required=True)
    ap.add_argument("--aod-files", required=True)
    ap.add_argument("--nano", nargs="+", required=True)
    ap.add_argument("--choose", type=int, default=0)
    ap.add_argument("--subset-out", default="aod_subset.txt")
    ap.add_argument("--parts-out", default="nano_parts.txt")
    a = ap.parse_args()

    keys = collections.defaultdict(dict)
    for line in open(a.aod_keys):
        b, r, ls, ev, en = line.split()
        keys[b][int(en)] = (int(r), int(ls), int(ev))
    aod_files = open(a.aod_files).read().split()
    aod = []  # (stem, run, lumi, event, fingerprint)
    for f in aod_files:
        b = f.split("/")[-1][:-len(".root")]
        t = uproot.open(url(f))["Events"]
        m = t.arrays([P + "fX", P + "fY"])
        px, py = m[P + "fX"].tolist(), m[P + "fY"].tolist()
        if len(px) != len(keys[b]):
            raise SystemExit(f"{b}: {len(px)} entries, {len(keys[b])} keys")
        for i in range(len(px)):
            aod.append((b,) + keys[b][i] + (fp(np.hypot(px[i], py[i])),))
    nano = collections.defaultdict(list)
    n_nano = 0
    for f in a.nano:
        t = uproot.open(url(f))["Events"]
        m = t.arrays(["run", "luminosityBlock", "event", "DSAMuon_pt"])
        for r, ls, ev, pt in zip(m.run.tolist(), m.luminosityBlock.tolist(), m.event.tolist(), m.DSAMuon_pt.tolist()):
            nano[(r, ls, ev, fp(pt))].append(f)
            n_nano += 1
    print("AOD files %d, events %d; LLPNanoAOD files %d, events %d" % (len(aod_files), len(aod), len(a.nano), n_nano))
    print("distinct run:lumi:event: AOD %d, LLPNanoAOD %d" % (len({r[1:4] for r in aod}), len({k[:3] for k in nano})))
    cat, nodsa, claimed = collections.Counter(), collections.Counter(), collections.Counter()
    lands = collections.defaultdict(set)
    ok_file = collections.defaultdict(lambda: True)
    for r in aod:
        hit = nano.get(r[1:], [])
        c = "none" if not hit else ("exactly one" if len(hit) == 1 else "several")
        cat[c] += 1
        if not r[4]:
            nodsa[c] += 1
        if len(hit) == 1:
            claimed[r[1:]] += 1
            lands[r[0]].add(hit[0])
        else:
            ok_file[r[0]] = False
    print("AOD events matched to LLPNanoAOD events:", dict(cat))
    print("  of which without DSA tracks:", dict(nodsa))
    print("LLPNanoAOD events claimed by more than one AOD event:", sum(1 for v in claimed.values() if v > 1))
    print("AOD files by the number of LLPNanoAOD files their uniquely matched events land in:",
          dict(collections.Counter(len(v) for v in lands.values())))
    good = [b for b in sorted({r[0] for r in aod}) if ok_file[b]]
    print("AOD files whose events all match exactly one LLPNanoAOD event:", len(good))
    if a.choose:
        sel = good[:a.choose]
        path = {f.split("/")[-1][:-len(".root")]: f for f in aod_files}
        open(a.subset_out, "w").write("".join(path[b] + "\n" for b in sel))
        parts = sorted(set().union(*(lands[b] for b in sel)))
        open(a.parts_out, "w").write("".join(p + "\n" for p in parts))
        print("chose %d AOD files (%d events) -> %s; their LLPNanoAOD files (%d) -> %s" %
              (len(sel), sum(1 for r in aod if r[0] in sel), a.subset_out, len(parts), a.parts_out))


if __name__ == "__main__":
    main()
