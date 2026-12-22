#!/usr/bin/env python
"""Chunks of this production generated again from the gridpack, against their stored events.

The MINIAODSIM of a chunk keeps the header of its LHE file, with the seed of the MadEvent run (iseed) and the number of
events. `seeds` reads both for the named chunks and takes from the ntuple the parton momentum fractions and the initial
state of the stored events, and whether their four leptons of the LHE record pass the cuts of lhe_cuts.py.
`regen_gridpack.sh` runs the gridpack's own script with that seed and number of events, as the job does. `compare` pairs
the events of the new LHE files with the stored ones and writes results/regen_check.md. v2 keeps the ntuples only, so
its seeds are not known and its chunks cannot be generated again.

    python grid_scan/regen_check.py seeds $W/regen.json <era>:<sample>:<chunk> ...        # prints the commands for the next line
    bash grid_scan/regen_gridpack.sh <gridpack.tar.xz> <events> <seed> $W/<era>_<sample>_j<chunk>
    python grid_scan/regen_check.py compare $W/regen.json $W [<chunk key>=<directory> ...]

A `<chunk key>=<directory>` (key: <era>:<sample>:<chunk>) names a run with the seed of that chunk and another number of
events; the report then counts how many of the chunk's events it holds.
"""
import json
import math
import os
import re
import sys

import numpy as np

from lhe_cuts import ETA, PT

HERE = os.path.dirname(os.path.abspath(__file__))
LENGTHS = (0.4, 4.0, 40.0, 200.0, 400.0)                     # nominal decay lengths of the grid [cm]
SEED_MAX = 900000000                                         # a job draws each seed uniformly from 1 to this (RandomNumberServiceHelper.populate)
QUARK = {1: "d", 2: "u", 3: "s", 4: "c", 5: "b"}
TOL = 1e-4          # largest distance of an event and its partner in the logarithm of the momentum fractions and of the summed lepton pT;
                    # the ntuple stores these with a reduced number of digits, and differences up to 3e-5 occur
DIGITS = 2.0 ** -15  # relative precision of a value stored in the ntuple: the largest rounding with 14 bits of mantissa
NAMES = {11: "electron", -11: "positron", 13: "muon", -13: "antimuon"}


def tag(r):
    return f"{r['era']}_{r['name']}_j{r['j']:03d}"


def sample(name):
    """Channel and nominal decay length [cm] of a sample: MBs / (2 MDp) × cτ, to the nearest value of the grid."""
    m = re.match(r"SIDM_BsTo2DpTo(\w+?)_MBs-(\d+)_MDp-([\dp]+)_ctau-([\dp]+)$", name)
    x = int(m[2]) / 2 / float(m[3].replace("p", ".")) * float(m[4].replace("p", ".")) / 10
    return m[1], min(LENGTHS, key=lambda v: abs(math.log(x / v)))


def seeds(out, wanted):
    import awkward as ak
    import uproot
    sys.path.insert(0, os.path.dirname(HERE))
    argv, sys.argv = sys.argv, sys.argv[:1]
    import run3_lj_eff as L
    sys.argv = argv
    rows = []
    for w in wanted:
        era, name, j = w.split(":")
        L.PRODUCTION, L.ERA = "miniaod", era
        url = [u for u in L.run3_files(name, 0) if int(re.search(r"_j(\d+)", u)[1]) == int(j)][0]
        ev = uproot.open(url)["Events"].arrays(["Generator_x1", "Generator_x2", "Generator_id1", "LHEPart_pt", "LHEPart_eta", "LHEPart_pdgId", "LHEPart_status"])
        lep = (ev.LHEPart_status == 1) & ((abs(ev.LHEPart_pdgId) == 11) | (abs(ev.LHEPart_pdgId) == 13))
        assert ak.all(ak.sum(lep, axis=1) == 4), f"{w}: an event without four outgoing leptons in the LHE record"
        cuts = ak.all((ev.LHEPart_pt[lep] > PT) & (abs(ev.LHEPart_eta[lep]) < ETA), axis=1)
        runs = uproot.open(url.replace("_SIDMNANO.root", "_MINIAODSIM.root"))["Runs"]
        raw = b""
        for key in runs.keys(recursive=True):                # the header is text inside the LHERunInfoProduct of the run
            b = runs[key]
            if "LHERunInfoProduct" in key and not b.branches and b.num_baskets:
                try:
                    raw += b"".join(bytes(b.basket(i).data) for i in range(b.num_baskets))
                except Exception:  # noqa: a branch that does not unpack holds no text
                    pass
        seed = re.findall(rb"(\d+)\s*=\s*iseed", raw)
        nev = re.findall(rb"Number of Events\s*:\s*(\d+)", raw)
        xsec = re.findall(rb"Integrated weight \(pb\)\s*:\s*([0-9.eE+-]+)", raw)
        assert len(set(seed)) == 1 and len(set(nev)) == 1 and len(set(xsec)) == 1, f"{w}: no single seed, count and cross section in the header"
        r = dict(era=era, name=name, j=int(j), n=len(ev), seed=int(seed[0]), nev=int(nev[0]), xsec=xsec[0].decode(),
                 x1=ak.to_list(ev.Generator_x1), x2=ak.to_list(ev.Generator_x2), id1=ak.to_list(ev.Generator_id1), cuts=ak.to_list(cuts),
                 lpt=ak.to_list(ak.sum(ev.LHEPart_pt[lep], axis=1)))
        rows.append(r)
        gridpack = re.match(r"(SIDM_BsTo2DpTo\w+?_MBs-\d+_MDp-[\dp]+)_ctau", name)[1] + "_gridpack.tar.xz"
        # runcmsgrid.sh uses its argument as the seed from 9,000,000 on and ten times the argument below
        arg = r["seed"] if r["seed"] >= 9000000 else r["seed"] // 10
        print(f"bash grid_scan/regen_gridpack.sh {gridpack} {r['nev']} {arg} $W/{tag(r)}", flush=True)
    json.dump(rows, open(out, "w"))


def read_lhe(path):
    """Per event: energy fractions of the two incoming partons, identity of the first, whether the four leptons pass the
    cuts, their summed pT, the four leptons as (pdgId, pT, |η|); and the header's cross section."""
    x1, x2, ids, cuts, lpt, leps, beam, xsec, left = [], [], [], [], [], [], None, None, 0
    with open(path, errors="replace") as f:
        for line in f:
            if left:
                c = line.split()
                left -= 1
                if c[1] == "-1":
                    inc.append((int(c[0]), float(c[9]) / beam))       # energy over beam energy, which is the fraction Pythia stores
                elif c[1] == "1" and abs(int(c[0])) in (11, 13):
                    pt = math.hypot(float(c[6]), float(c[7]))
                    lep.append((int(c[0]), pt, abs(math.asinh(float(c[8]) / pt))))
                if not left:
                    assert len(inc) == 2 and len(lep) == 4, f"{path}: an event without two incoming partons and four leptons"
                    x1.append(inc[0][1])
                    x2.append(inc[1][1])
                    ids.append(inc[0][0])
                    cuts.append(all(pt > PT and eta < ETA for _, pt, eta in lep))
                    lpt.append(sum(l[1] for l in lep))
                    leps.append(lep)
            elif line.startswith("<event"):
                left, inc, lep = int(next(f).split()[0]), [], []     # the line after <event> starts with the number of particles
            elif xsec is None and "Integrated weight (pb)" in line:
                xsec = line.split(":")[1].strip()
            elif beam is None and line.startswith("<init>"):
                beam = float(next(f).split()[2])
    return np.array(x1), np.array(x2), np.array(ids), np.array(cuts), np.array(lpt), leps, xsec


def flips(leps, passed):
    """The lepton cuts of an event whose result would have to change to give the event the opposite cut result: if it
    passes, each one within DIGITS of its cut (one of them suffices); if it fails, every cut that a lepton fails (all of
    them). Each as (pdgId, cut, cut value, value of the lepton, relative distance to the cut)."""
    tests = [(pid, name, cut, v, abs(v / cut - 1), ok) for pid, pt, eta in leps
             for name, cut, v, ok in (("pT", PT, pt, pt > PT), ("|η|", ETA, eta, eta < ETA))]
    return [t[:5] for t in tests if (t[4] < DIGITS if passed else not t[5])]


def partners(x1, x2, lpt, s1, s2, slpt):
    """For every new event the stored event nearest in (ln x1, ln x2) and the distance. The bound state is narrow, so
    the events of a sample lie on a thin band in (x1, x2) and one or two pairs of a chunk of 500 fall within TOL of each
    other by chance: among stored events within TOL the partner is the one nearest in the summed lepton pT. Third value:
    the distance of the partner in the logarithm of that pT."""
    d = np.maximum(np.abs(np.log(x1[:, None] / s1[None, :])), np.abs(np.log(x2[:, None] / s2[None, :])))
    dpt = np.abs(np.log(lpt[:, None] / slpt[None, :]))
    j = np.where((d < TOL).sum(axis=1) > 1, np.where(d < TOL, dpt, np.inf).argmin(axis=1), d.argmin(axis=1))
    k = np.arange(len(x1))
    return j, d[k, j], dpt[k, j]


def run_log(d):
    """Text of the run.log of a run directory; stops unless the last exit code written to it is 0."""
    log = open(os.path.join(d, "run.log"), errors="replace").read()
    codes = re.findall(r"^exit (\d+)", log, re.M)        # the line `exit <code>` that regen_gridpack.sh appends
    if not codes or codes[-1] != "0":
        sys.exit(f"{d}: run.log does not hold the line `exit 0` after the run ({'exit ' + codes[-1] if codes else 'no exit line'})")
    return log


def compare(store, work, others):
    from scipy import stats
    rows = json.load(open(store))
    out = ["# Chunks generated again from the gridpack", "",
           "Written by `regen_check.py compare`. For each chunk: the gridpack's script run with the seed and the number of events that the header of the chunk's "
           "LHE file holds (kept in the MINIAODSIM), and the new events paired with the stored ones of the ntuple by the momentum fractions of the two incoming "
           f"partons and the summed pT of the four leptons of the LHE record (equal if the fractions and the pT agree within {TOL:g} in the "
           "logarithm, which allows for the reduced number of digits that the ntuple is assumed to keep). A stored event is the partner of one new "
           "event at most. *Largest distance*: of the fractions, and in the next column of the summed lepton pT, over the pairs of the chunk. "
           "*Pass the cuts*: the four leptons of the LHE record have "
           f"pT > {PT:g} GeV and |η| < {ETA:g}, read from the ntuple for the stored events and from the new LHE file for the new ones.", "",
           "| era | sample | chunk | seed | events stored | events of the new run | MadEvent runs of the request | new events with an equal stored event | "
           "of these with the same initial state | largest distance | of the summed lepton pT | at another position in the ntuple | "
           "cross section of the header equal | stored events that pass the cuts | new events that pass the cuts |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    ok, total, edges = True, {}, []
    for r in rows:
        d = os.path.join(work, tag(r))
        x1, x2, ids, cuts, lpt, leps, xsec = read_lhe(os.path.join(d, "cmsgrid_final.lhe"))
        runs = re.findall(r"run (\d+) finished, total number of produced events: (\d+)/(\d+)", run_log(d))
        s1, s2, sid, scuts = np.array(r["x1"]), np.array(r["x2"]), np.array(r["id1"]), np.array(r["cuts"])
        j, dist, dpt = partners(x1, x2, lpt, s1, s2, np.array(r["lpt"]))
        same = (dist < TOL) & (dpt < TOL)
        one = len(set(j[same].tolist())) == int(same.sum())
        moved = int(np.sum(j[same] != np.arange(len(j))[same]))
        state = int(np.sum(ids[same] == sid[j[same]]))
        out.append(f"| {r['era']} | {r['name'].replace('SIDM_BsTo2DpTo', '')} | {r['j']} | {r['seed']} | {r['n']} | {len(x1)} | {len(runs)} | "
                   f"{int(same.sum())}{'' if one else ' (partners repeat)'} | {state} | {dist.max():.1e} | {dpt.max():.1e} | {moved} | "
                   f"{'yes' if xsec == r['xsec'] else 'no'} ({r['xsec']} pb) | {int(scuts.sum())} | {int(cuts.sum())} |")
        ok &= one and int(same.sum()) == state == r["n"] == len(x1) and xsec == r["xsec"] and len(runs) == 1
        for i in np.nonzero(same & (cuts != scuts[j]))[0]:      # a pair whose cut results differ counts as reproduced if every lepton cut
            f = flips(leps[i], bool(cuts[i]))                     # whose result would have to change lies within DIGITS of the cut
            ok &= bool(f) and all(t[4] < DIGITS for t in f)
            edges.append((r, int(i), int(j[i]), bool(cuts[i]), f))
        t = total.setdefault((r["era"],) + sample(r["name"]), [0, 0, 0, 0, 0, []])
        for i, v in enumerate((1, r["n"], int(scuts.sum()), int(cuts.sum()), int(np.sum(cuts[same] == scuts[j[same]])))):
            t[i] += v
        t[5].append(r["seed"])
    out += ["", f"All {len(rows)} chunks are reproduced event by event." if ok else "NOT every chunk is reproduced event by event.",
            "The ntuple holds the events in another order than the LHE file; the job running on four threads is assumed to cause this.", "",
            "## Totals per era, channel and nominal decay length", "",
            "| era | channel | decay length [cm] | chunks | events | stored events that pass the cuts | new events that pass the cuts | "
            "new events with the cut result of their stored partner | seeds: distinct values, smallest and largest | seeds against a uniform draw: p |",
            "|---|---|---|---|---|---|---|---|---|---|"]
    for (era, chan, length), t in sorted(total.items()):
        ks = f"{stats.kstest(np.array(t[5]) / SEED_MAX, 'uniform').pvalue:.2f}" if t[0] >= 20 else "-"
        out.append(f"| {era} | {chan} | {length:g} | {t[0]} | {t[1]:,} | {t[2]:,} ({100 * t[2] / t[1]:.2f}%) | {t[3]:,} ({100 * t[3] / t[1]:.2f}%) | {t[4]:,} | "
                   f"{len(set(t[5]))}, {min(t[5]):,} to {max(t[5]):,} | {ks} |")
    out += ["", f"According to RandomNumberServiceHelper.populate of CMSSW, a job draws the seed of a chunk uniformly from 1 to {SEED_MAX:,}. "
            "Last column: Kolmogorov-Smirnov test of the seeds of a group of 20 or more chunks against that.", "",
            f"The cut result of a new event and of its stored partner differs in {len(edges)} of the pairs"
            + (f". Such a pair counts as reproduced if every lepton cut whose result would have to change lies within {DIGITS:.1e} of the cut in relative terms, "
               "taken as the precision of the values stored in the ntuple; the stored record holds the cut result of an event, not the values of its leptons."
               if edges else ".")]
    for r, i, k, passed, f in edges:
        out.append(f"In {r['era']} {r['name'].replace('SIDM_BsTo2DpTo', '')} chunk {r['j']}, event {i} of the new LHE file {'passes' if passed else 'fails'} "
                   f"the cuts and its partner, event {k} of the ntuple (both counted from 0), does not: "
                   + (" or " if passed else " and ").join(
                       f"the {NAMES[pid]} of the new event has {name} = {v:.10g}{' GeV' if name == 'pT' else ''}, {dv:.1e} "
                       f"{'above' if v > cut else 'below'} the cut at {cut:g}{' GeV' if name == 'pT' else ''} in relative terms" for pid, name, cut, v, dv in f) + ".")
    for o in others:
        key, d = o.split("=")
        r = [x for x in rows if f"{x['era']}:{x['name']}:{x['j']}" == key][0]
        run_log(d)
        x1, x2, _, _, lpt, _, _ = read_lhe(os.path.join(d, "cmsgrid_final.lhe"))
        j, dist, dpt = partners(np.array(r["x1"]), np.array(r["x2"]), np.array(r["lpt"]), x1, x2, lpt)
        own = np.maximum(np.abs(np.log(x1[:, None] / x1[None, :])), np.abs(np.log(x2[:, None] / x2[None, :])))
        chance = (np.sum(own < TOL) - len(x1)) / (len(x1) * (len(x1) - 1)) * r["n"] * len(x1)   # from the pairs of the new run's own events within TOL
        own_pt = np.abs(np.log(lpt[:, None] / lpt[None, :])) < TOL
        both = int(np.sum((own < TOL) & own_pt) - len(x1))                                     # ordered own pairs within TOL in all three
        unit = 2 / (len(x1) * (len(x1) - 1)) * r["n"] * len(x1)                                 # expected pairs per unordered own pair
        share = (np.sum(own_pt) - len(x1)) / (len(x1) * (len(x1) - 1))                         # own pairs within TOL in the summed pT
        same = np.flatnonzero((dist < TOL) & (dpt < TOL))                                       # stored events with an equal new event
        equal = len(same)
        sid = np.abs(np.array(r["id1"]))
        states = ", ".join(f"{QUARK[q]} {QUARK[q]}bar ({100 * np.mean(sid == q):.1f}% of the stored events)" for q in sorted(set(sid[same].tolist())))
        out.append(f"\nSame seed, another request: with the seed of {r['era']} {r['name'].replace('SIDM_BsTo2DpTo', '')} chunk {r['j']} ({r['seed']}) and "
                   f"{len(x1):,} instead of {r['n']:,} events, the new run holds an equal event (momentum fractions and summed lepton pT within the tolerance) "
                   f"for {equal} of the {r['n']:,} stored events. {int(np.sum(dist < TOL))} stored events have a new event "
                   f"within the tolerance in the momentum fractions alone; {chance:.1f} such pairs are expected by chance from the density of the new run's "
                   f"own events in (x1, x2). For the fractions and the summed lepton pT together, the same estimate gives {both * unit / 2:.1f} against the "
                   f"{equal} observed" + (f": no pair of the new run's own events lies within the tolerance in all three quantities, and a single one would "
                                          f"give {unit:.1f}, so this estimate does not exclude chance." if both == 0 else ".")
                   + f" If the summed lepton pT is independent of the fractions, {chance * share:.1g} such pairs are expected, the {chance:.1f} times the "
                   f"share of the new run's own pairs within the tolerance in the summed pT ({share:.1e})."
                   + (f" Initial state of the equal event{'s' if equal > 1 else ''}: {states}." if equal else "")
                   + " The events of a run depend on the size of the request, not only on the seed.")
    path = os.path.join(HERE, "results", "regen_check.md")
    open(path, "w").write("\n".join(out) + "\n")
    print("wrote", path, "| all reproduced:", ok)


if __name__ == "__main__":
    if len(sys.argv) > 3 and sys.argv[1] == "seeds":
        seeds(sys.argv[2], sys.argv[3:])
    elif len(sys.argv) > 3 and sys.argv[1] == "compare":
        compare(sys.argv[2], sys.argv[3], sys.argv[4:])
    else:
        sys.exit(__doc__)
