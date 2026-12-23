#!/usr/bin/env python3
"""The passes of the MadEvent run behind each chunk of the 40 cm points, from the run record of its LHE file.
usage: lhe_passes.py scan OUT.json.gz COMMIT [WORKERS]   this production: the run record in the MINIAODSIM of every chunk of
                                                         the 24 points at 40 cm in the five eras (14,400 files over xrootd,
                                                         WORKERS processes, default 6); COMMIT names the code in the output
       lhe_passes.py events OUT.json.gz COMMIT [WORKERS] the same chunks, from their ntuples: the lepton cuts on the LHE
                                                         record and the rapidity of the bound state, per chunk, as
                                                         lhe_cuts.py reads them (14,400 files over xrootd)
       lhe_passes.py weights OUT.json.gz COMMIT [WORKERS] the same from the ntuples of v2's chunks of the 40 cm points, with the
                                                         weight of each chunk's events on the LHE record, and for
                                                         comparison this production's chunks of 2024 (17,280 files)
       lhe_passes.py report                               results/lhe_passes.md from results/lhe_passes.json.gz,
                                                         results/lhe_passes_events.json.gz,
                                                         results/lhe_passes_weights.json.gz, results/gen_scan.json.gz
                                                         and results/lhe_cuts.json.gz (numpy, no EOS access)
A gridpack serves a request of N events in passes over the phase space of its main channel: 4,000 points, and if the
events that pass 1 leaves are fewer than the request needs, 8,000 and 16,000 points more, the events of the last pass
being the ones kept (channel log of a run, gridpack code gen_ximprove.py). The run record of the LHE file holds the
cross section that the run estimated and its error, which is smaller after several passes, so the error tells whether
the job behind the record stopped after pass 1. A request of 500 events is met by pass 1; a request of 1,000 events is
met by pass 1 only if that pass happens to leave enough events, and a job that stops with fewer than the driver counts
on is run again, the record being that of the last job. This script splits the chunks of 1,000 events into those of
one pass and those of several and compares between the classes the lepton acceptance of the generator scan, the same
cuts on the LHE record and the rapidity of the bound state.
No criterion: added after the generator scan was read, to follow the difference between the chunks of 500 and of 1,000
events (README of the study, finding 6). v2 kept no MINIAODSIM, so the passes of its chunks are not known. Its
ntuples keep the weight of each event on the LHE record, the cross section of the run over the events of its file; the
report compares the scatter of these cross sections with this production's, which gives the share of v2's runs of
1,000 events that kept pass 1, and sets v2's difference between the chunk sizes beside the parts of this production's."""
import collections, gzip, json, os, re, struct, sys, time
import numpy as np

S = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(S, "results", "lhe_passes.json.gz")
GEN = os.path.join(S, "results", "gen_scan.json.gz")
ERAS = ("2022", "2022EE", "2023", "2023BPix", "2024")
CHANS = ("4Mu", "2Mu2E")
LCOL = ("j", "n", "seed", "xsec", "xerr", "unit")     # n: the number of events that the header gives
ECOL = ("j", "n", "pt", "eta", "kin", "y", "y2")      # the columns of lhe_cuts.py, per chunk of the event scan
WCOL = ECOL + ("w", "nw")                             # and the weight of the chunk's events on the LHE record, the number of distinct weights
ANCHOR = struct.pack(">d", 6800.0) * 2          # the two beam energies of the run record, 13.6 TeV in every era
EVENTS = os.path.join(S, "results", "lhe_passes_events.json.gz")
WEIGHTS = os.path.join(S, "results", "lhe_passes_weights.json.gz")
CUTS = os.path.join(S, "results", "lhe_cuts.json.gz")
EDGE = 0.92                                     # error ratio of a chunk at or above which its run is one pass
TAIL = (0.37, 0.40, 0.47, 0.55, 0.65, 0.80, 0.85, EDGE)      # intervals of the error ratio below EDGE
CLASSES = ("500 events", "1,000 events, one pass", "1,000 events, several passes", "1,000 events, two runs merged")
BLOCK = 20                                      # chunks per job
FAR = 0.8                                       # a cross section this many one-pass errors from the reference is far


def need(ok, *what):
    if not ok:
        raise SystemExit("lhe_passes: " + " ".join(map(str, what)))


def classes(files):
    """index into CLASSES of each chunk of a 40 cm sample, from the rows (columns LCOL) of its run records: chunks 0 to 39 are
    requests of 500 events; of the others, two runs merged if the header counts another number than 1,000 events, one pass if
    the relative error of the cross section is at least EDGE of the median of the sample's chunks of 500 events"""
    a = np.array(files, float)
    small, rel = a[:, 0] < 40, a[:, 4] / a[:, 3]
    return np.where(small, 0, np.where(a[:, 1] != 1000, 3, np.where(rel / np.median(rel[small]) >= EDGE, 1, 2)))


def record(raw, what):
    """(events, seed, cross section, error, largest weight) from the bytes of a LHERunInfoProduct: the text of the header,
    and the three numbers of the one process that follow the beam energies"""
    seed = set(re.findall(rb"(\d+)\s*=\s*iseed", raw))
    nev = set(re.findall(rb"Number of Events\s*:\s*(\d+)", raw))
    text = set(re.findall(rb"Integrated weight \(pb\)\s*:\s*([0-9.eE+-]+)", raw))
    need(len(seed) == 1 and len(nev) == 1 and len(text) == 1, what, "no single seed, count and cross section in the header")
    i = raw.find(ANCHOR)
    need(i >= 0 and raw.find(ANCHOR, i + 1) < 0, what, "the beam energies are not found once in the run record")
    seg = raw[i + 16:i + 16 + 98]
    nproc = struct.unpack(">i", seg[40:44])[0]
    xsec, xerr, unit = (struct.unpack(">d", seg[o:o + 8])[0] for o in (54, 72, 90))
    n = int(nev.pop())
    need(nproc == 1 and abs(xsec / float(text.pop()) - 1) < 1e-5 and 0 < xerr < 0.05 * xsec and unit > 0,
         what, "run record not as expected:", nproc, xsec, xerr, unit)
    return n, int(seed.pop()), xsec, xerr, unit


def one(job):
    import uproot
    production, era, name, urls = job
    rows = []
    for u in urls:
        u = u.replace("_SIDMNANO.root", "_MINIAODSIM.root")
        for attempt in range(3):
            try:
                runs = uproot.open(u)["Runs"]
                key = [k for k in runs.keys(recursive=True) if "LHERunInfoProduct" in k and k.endswith(".obj")]
                raw = b"".join(bytes(runs[key[0]].basket(i).data) for i in range(runs[key[0]].num_baskets)) if len(key) == 1 else b""
                break
            except Exception as e:  # pylint: disable=broad-except
                err = e
                time.sleep(20 * (attempt + 1))
        else:
            raise RuntimeError(f"{u}: {err}")
        try:
            need(len(key) == 1, u, "LHERunInfoProduct branches:", key)
            rows.append([int(re.search(r"_j(\d+)", u)[1]), *record(raw, u)])
        except SystemExit as e:                               # a worker reports, the parent stops
            raise RuntimeError(str(e)) from None
    return (production, era, name), rows


def events(job, weight=False):
    """the chunks of a job as lhe_cuts.py reads an ntuple: events, those whose four leptons of the LHE record pass the pT
    cut, the |η| cut and both, and the sums of |y| and y² of the bound state"""
    import lhe_cuts
    production, era, name, urls = job
    try:
        return (production, era, name), lhe_cuts.one((production, era, 0, 0.0, 40.0, urls), weight)["files"]
    except SystemExit as e:                                   # a worker reports, the parent stops
        raise RuntimeError(str(e)) from None


def weights(job):
    """events() with the weight of the chunk's events on the LHE record and the number of distinct weights among them"""
    return events(job, True)


def scan(out, commit, workers, read=one, columns=LCOL, sets=(("miniaod", ERAS),)):
    """the chunks of the 40 cm points of the eras of each production in sets, read by `read`; with more than one production the
    samples of the output name theirs"""
    from concurrent.futures import ProcessPoolExecutor
    sys.path.insert(0, os.path.join(S, ".."))
    import run3_lj_eff as L
    names = sorted({line.split()[6] for line in open(os.path.join(S, "..", "miniaod_census", "production", "rows.txt"))
                    if line.strip() and not line.startswith("#")})
    jobs, meta = [], {}
    for production, eras in sets:
        L.PRODUCTION = production
        for era in eras:
            L.ERA = era
            for name in names:
                m = re.match(r"SIDM_BsTo2DpTo(\w+?)_MBs-(\d+)_MDp-([\dp]+)_ctau-([\dp]+)$", name)
                mbs, mdp, ctau = int(m[2]), float(m[3].replace("p", ".")), float(m[4].replace("p", "."))
                if abs(mbs / (2 * mdp) * ctau / 10 / 40.0 - 1) < 0.05:
                    urls = sorted(L.run3_files(name, 0), key=lambda u: int(re.search(r"_j(\d+)", u)[1]))
                    need(len(urls) == 120, production, era, name, len(urls), "files")
                    meta[production, era, name] = dict(era=era, name=name, chan=m[1], mbs=mbs, mdp=mdp, files=[])
                    if len(sets) > 1:
                        meta[production, era, name]["production"] = production
                    jobs += [(production, era, name, urls[i:i + BLOCK]) for i in range(0, 120, BLOCK)]
    need(len(jobs) == sum(len(eras) for _, eras in sets) * 24 * 120 // BLOCK, len(jobs), "jobs")
    jobs.sort(key=lambda j: int(re.search(r"_j(\d+)", j[3][0])[1]) < 40)        # the chunks of 1,000 events first

    def dump(done):
        samples = [dict(s, files=sorted(s["files"])) for s in meta.values() if s["files"]]
        with gzip.open(out if done else out + ".part", "wt") as f:
            json.dump(dict(code_commit=commit, columns=columns, complete=done, samples=samples), f, separators=(",", ":"))

    t0 = time.time()
    with ProcessPoolExecutor(workers) as pool:
        for i, (key, rows) in enumerate(pool.map(read, jobs)):
            meta[key]["files"] += rows
            if (i + 1) % 30 == 0:
                dump(False)
                print(f"{i + 1} of {len(jobs)} jobs, {time.time() - t0:.0f} s", flush=True)
    need(all(len(s["files"]) == 120 for s in meta.values()), "a sample without 120 chunks")
    dump(True)
    print(f"wrote {out}: {sum(len(s['files']) for s in meta.values())} files, {time.time() - t0:.0f} s")


def strat(cells):
    """difference of two fractions over strata: cells = [(k1, n1, k0, n0), ...]; weights n1 n0 / (n1 + n0), the variance from
    the pooled fraction of each stratum. Returns (difference, error, events of the first class, of the second)."""
    num = den = var = t1 = t0 = 0.0
    for k1, n1, k0, n0 in cells:
        if n1 == 0 or n0 == 0:
            continue
        w, p = n1 * n0 / (n1 + n0), (k1 + k0) / (n1 + n0)
        num += w * (k1 / n1 - k0 / n0); den += w; var += w * w * p * (1 - p) * (1 / n1 + 1 / n0)
        t1 += n1; t0 += n0
    return num / den, np.sqrt(var) / den, t1, t0


def report():
    D, G, Y, E = (json.load(gzip.open(f)) for f in (PATH, GEN, CUTS, EVENTS))
    need(D.get("complete") and tuple(D["columns"]) == LCOL, "the scan is not complete, or its columns differ")
    need(E.get("complete") and tuple(E["columns"]) == ECOL == tuple(Y["columns"]), "the event scan is not complete, or its columns differ")
    gcol = {c: i for i, c in enumerate(G["columns"])}
    gen = {(s["era"], p["chan"], p["mbs"], p["mdp"]): np.array(p["files"], float)[:, [gcol[c] for c in ("j", "n", "kin", "eta", "pt")]]
           for s in G["sets"] if s["production"] == "miniaod" for p in s["points"] if p["length"] == 40.0}
    need(len(gen) == len(D["samples"]) == 120, len(gen), len(D["samples"]), "samples at 40 cm")
    ev = {(s["era"], s["name"]): np.array(s["files"], float) for s in E["samples"]}
    need(len(ev) == 120, len(ev), "samples in the event scan")
    cuts = {(s["era"], s["mbs"], s["mdp"]): np.array(s["files"], float)
            for s in Y["samples"] if s["production"] == "miniaod" and s["length"] == 40.0}
    common = 0

    # one row per chunk
    T = {k: [] for k in ("chan", "mbs", "mdp", "era", "req", "count", "ratio", "xs", "xe", "ref", "n", "kin", "eta", "pt", "lkin", "leta", "lpt",
                         "y", "y2", "seed", "sample", "zw", "m5")}
    for i, s in enumerate(D["samples"]):
        a, g = np.array(s["files"], float), gen[s["era"], s["chan"], s["mbs"], s["mdp"]]
        need(len(a) == 120 and (a[:, 0] == np.arange(120)).all() and (g[:, 0] == a[:, 0]).all(), s["name"], s["era"], "chunks")
        req = np.where(a[:, 0] < 40, 500, 1000)
        need((g[:, 1] == req).all() and (a[req == 500, 1] == 500).all() and (a[:, 1] >= req).all(), s["name"], s["era"], "events per chunk")
        rel, small = a[:, 4] / a[:, 3], req == 500
        e = ev[s["era"], s["name"]]
        need(e.shape == (120, len(ECOL)) and (e[:, 0] == a[:, 0]).all() and (e[:, 1] == req).all(), s["name"], s["era"], "chunks of the event scan")
        if s["chan"] == "2Mu2E" and (s["era"], s["mbs"], s["mdp"]) in cuts:     # the samples that the LHE-cuts scan read as well
            need(np.array_equal(e, cuts[s["era"], s["mbs"], s["mdp"]]), s["name"], s["era"], "the event scan differs from the LHE-cuts scan")
            common += 1
        for k, v in (("chan", [s["chan"]] * 120), ("mbs", [s["mbs"]] * 120), ("mdp", [s["mdp"]] * 120), ("era", [s["era"]] * 120), ("sample", [i] * 120),
                     ("req", req), ("count", a[:, 1]), ("ratio", rel / np.median(rel[small])), ("xs", a[:, 3] / a[small, 3].mean() - 1), ("xe", rel),
                     ("ref", [a[small, 3].std(ddof=1) / a[small, 3].mean() / np.sqrt(small.sum())] * 120), ("n", g[:, 1]), ("kin", g[:, 2]),
                     ("eta", g[:, 3]), ("pt", g[:, 4]), ("lpt", e[:, 2]), ("leta", e[:, 3]), ("lkin", e[:, 4]), ("y", e[:, 5]), ("y2", e[:, 6]),
                     ("seed", a[:, 2]), ("zw", a[:, 3] * req / a[:, 1] / a[small, 3].mean() - 1), ("m5", [a[small, 3].mean()] * 120)):
            T[k] += list(v)
    T = {k: np.array(v) for k, v in T.items()}
    need(common == len(cuts) == 12, common, len(cuts), "samples common to the event scan and the LHE-cuts scan")
    big = T["req"] == 1000
    merged = big & (T["count"] != 1000)
    cls = np.where(~big, 0, np.where(merged, 3, np.where(T["ratio"] >= EDGE, 1, 2)))
    need(np.array_equal(cls, np.concatenate([classes(s["files"]) for s in D["samples"]])), "classes() and the table disagree")
    N = len(cls)

    out = []
    w = out.append
    w("# Passes of the MadEvent runs behind the chunks of the 40 cm points\n")
    w(f"Written by `lhe_passes.py report` from `lhe_passes.json.gz` (the run records; code commit {D['code_commit']}), `lhe_passes_events.json.gz` "
      f"(the LHE record of the events of the same chunks, from their ntuples; code commit {E['code_commit']}) and `gen_scan.json.gz`: this "
      f"production, the {N:,} chunks of the 24 points at 40 cm in the five eras. No criterion; added after the generator scan was read, to follow "
      "the difference between the chunks of 500 and of 1,000 events (finding 6 of the README). v2 kept no MINIAODSIM, so the passes of its chunks "
      "are not known one by one; the weight of its events, read from `lhe_passes_weights.json.gz`, gives the cross section of each of its runs "
      f"(section on v2 below). The rows of the event scan equal those of `lhe_cuts.json.gz` in the {common} samples that both scans read.\n")
    w("A gridpack serves a request with a MadEvent job (*job* on this page, as distinct from the condor job that makes a chunk), which makes "
      "passes over the phase space of its main channel (c c̄, 98% of the cross section): 4,000 "
      "points in pass 1, and, if the events that pass 1 leaves are fewer than the request needs, 8,000 and 16,000 points in passes 2 and 3; the "
      "events of the last pass are the ones kept. This was read from the gridpack's `gen_ximprove.py` and from the channel logs of 12 runs of "
      "one gridpack made by hand (2Mu2E, MBs-500, MDp-1p2; six seeds, requests of 500 and of 1,000 events). Pass 1 keeps a point with the "
      "probability of its weight over a target weight, ten times the `twgt` stored in the gridpack; 0 to 4 of its events per run had a weight "
      "above the target (at "
      "most 0.08% of the cross section). After a failed pass 1 the target was 2.4 times higher, and no event of passes 2 and 3 lay above it. "
      "The number needed is the request times the cross section that the job has estimated for the channel so far, over the total cross "
      "section stored in the gridpack. Pass 1 does not depend on the request: with one seed it left the same number of events for both "
      "request sizes, 958 to 983. That met the six requests of 500 events. Of the six requests of 1,000 events, five needed 980 to 996 events "
      "and took three passes; in the sixth, pass 1 left 973 events against 970.56 needed, and the job stopped.\n")
    w("A job that has stopped is checked once more by the driver (`check_events` in `gen_ximprove.py`), against the number of events that the "
      "cross section stored for the channel gives for the request, 984.8 here. If the job wrote fewer, the driver runs the channel again with "
      "other random numbers and puts the events of the first job behind those of the second in the channel's file. This happened in the sixth "
      "run. Its second job, which by the code asks again for the number of events that the first one wrote, left 981 events in pass 1, less "
      "than one event short of its need, and took three passes. A run of 1,000 events therefore delivers from pass 1 alone only if pass 1 "
      "leaves at least both numbers; none of the 12 runs did. In the seven jobs of the six runs of 1,000 events pass 1 left 0.962 to 1.003 of "
      "the number needed.\n")
    w("The events that a run delivers are drawn from those that its jobs left in the main channel and in the minor channels (`unweight` in "
      "the gridpack's `lhe_parser.py`). The weights in a channel's file are scaled to the cross section of the channel. The next event is "
      "taken from a channel picked at random and, within a channel, in the order of its file; it is kept with the probability of its weight "
      "over the largest weight of all; and the first N kept are written, all with one weight. Only if fewer than N are kept is the largest "
      "weight lowered, which cuts the weights above it, by up to 1% of the cross section. The 12 runs were repeated with a copy of the "
      "gridpack that prints the summary of this step. No weight was cut in any of them: 737 to 974 events were kept of 1,191 to 1,498 for the "
      "requests of 500 events, and 1,646 to 1,699 of 1,943 to 3,068 for the requests of 1,000. The events that pass 1 leaves above its target "
      "weight reach this step with their full weight (the largest weight was up to 1.34 times the target), so a request of 500 events loses "
      "nothing of them. In a run of 500 events, and in a run of 1,000 events whose channel ran once and took several passes, this step "
      "therefore takes an unweighted sample of the events that the passes left. Those events are themselves not an exact unweighted sample "
      "of the phase space. A MadEvent job keeps a point of a pass if its weight exceeds the target weight times a number between 0 and 1, "
      "and it takes these numbers from a generator of their own (`xran1`, called by `unwgt` in the gridpack's `unwgt.f`) that starts from "
      "the same state in every run, while the seed of the run moves only the points. By the code, every run of a gridpack therefore tests "
      "its points against the same sequence of numbers, and the events kept against one stretch of the sequence have another spectrum of "
      "weights than an exact sample has (`unwgt_sequence.py` reproduces the sequence; `pos_scan.md` tests it on the stored events). In the "
      "run whose channel ran twice, the channel's file held the 1,629 events of the second "
      "job's last pass and behind them the 973 of the first job, each set with about half of the cross section, and 167 of the 1,000 events "
      "delivered are events of the first job, a job that the stopping rule had selected. In a run that delivers 1,000 events from pass 1 "
      "alone, the events of pass 1 barely cover the request, so where one of them lies above the target weight the largest weight is "
      "lowered, by the code, and the weights above it are cut; in the runs seen the weight above the target was at most 0.08% of the cross "
      "section. If the events kept still fall short of the request, the run delivers fewer.\n")
    w("The run record of a chunk's LHE file, kept in its MINIAODSIM, holds the cross section that the run estimated and its error. *Error "
      "ratio*: the relative error of the chunk's record over the median relative error of the 40 chunks of 500 events of its sample. In the six "
      "runs of three passes the error of the record was that of the three passes together, 0.38 of the error of one pass, times the square root "
      "of the χ² per degree of freedom of the three passes where that was above 1 (ratios 0.376 to 0.453). The error ratio of a run of several "
      "passes therefore starts at 0.38 and has a tail to larger values.\n")
    w(f"*One pass*: a chunk of 1,000 events with an error ratio of at least {EDGE}. *Several passes*: below {EDGE}. The record is that of the "
      "last job of the main channel. A chunk of one pass is therefore a run whose last job stopped after pass 1, and a chunk of several "
      "passes can also hold events of a first job that stopped after pass 1, as in the run made by hand; the record does not tell such a "
      "chunk from the others of its class. *Two runs merged*: the header of the LHE file counts more than 1,000 events; `runcmsgrid.sh` of "
      "the gridpack runs MadEvent again for the missing events when a run delivers fewer than requested, and `merge.pl` joins the two files "
      "and writes the sum of the two requests into the header, while the chunk holds 1,000 events. The first of the two runs is a run that "
      "delivered from pass 1 alone; these chunks are a class of their own.\n")

    w("## Classes of chunks\n")
    w("| channel | chunks | number | error ratio: smallest | 5% | median | 95% | largest | events in the header |")
    w("|---|---|---|---|---|---|---|---|---|")
    for c in CHANS:
        for k, name in enumerate(CLASSES):
            sel = (T["chan"] == c) & (cls == k)
            q = T["ratio"][sel]
            cnt = T["count"][sel]
            w(f"| {c} | {name} | {sel.sum():,} | {q.min():.3f} | " + " | ".join(f"{v:.3f}" for v in np.quantile(q, (0.05, 0.5, 0.95)))
              + f" | {q.max():.3f} | {int(cnt.min()):,}" + ("" if cnt.min() == cnt.max() else f" to {int(cnt.max()):,}") + " |")
    kept = big & (cls != 2)
    frac = [kept[(T["chan"] == c) & (T["mbs"] == m) & (T["mdp"] == d)].sum() / big[(T["chan"] == c) & (T["mbs"] == m) & (T["mdp"] == d)].sum()
            for c, m, d in sorted({(c, int(m), float(d)) for c, m, d in zip(T["chan"], T["mbs"], T["mdp"])})]
    w(f"\nOf the {big.sum():,} chunks of 1,000 events, {(cls == 1).sum():,} ({100 * (cls == 1).sum() / big.sum():.1f}%) are one pass, "
      f"{(cls == 3).sum():,} ({100 * (cls == 3).sum() / big.sum():.1f}%) are two runs merged and {(cls == 2).sum():,} "
      f"({100 * (cls == 2).sum() / big.sum():.1f}%) are several passes. Pass 1 was kept in {100 * kept.sum() / big.sum():.1f}% of them; per mass point "
      f"of a channel this share lies between {100 * min(frac):.1f}% and {100 * max(frac):.1f}%.")
    low = T["ratio"][cls == 2]
    edges = TAIL
    w(f"\nThe chunks of 500 events are one pass and none of the {(cls == 0).sum():,} has an error ratio below {T['ratio'][cls == 0].min():.3f}, "
      f"which places the edge at {EDGE}. Error ratio of the {len(low):,} chunks of several passes: "
      + ", ".join(f"{((low >= a) & (low < b)).sum():,} from {a} to {b}" for a, b in zip(edges[:-1], edges[1:]))
      + f". The smallest is {low.min():.3f}; four passes would give 0.26. The tail of the several-pass chunks does not end at {EDGE}: from the "
      f"numbers in its last two intervals, a few chunks of several passes lie above the edge and are counted as one pass.")
    seeds = T["seed"].astype(np.int64)
    w(f"\nThe {N:,} seeds in the headers are {'all distinct' if len(set(seeds.tolist())) == N else 'NOT all distinct'} (smallest {seeds.min():,}, "
      f"largest {seeds.max():,}).")

    w("\n## Cross section of the run record\n")
    w("The cross section of a chunk's record over the mean of the 40 chunks of 500 events of its sample, minus 1; the mean over the chunks of a "
      "class, in %. *Error*: from the scatter of the chunks of the class. *Of the reference*: the error of the sample means that the class is "
      "compared with, which the chunks of a sample share. *Error in the record*: the median relative error that the record itself gives for one "
      "chunk.\n")
    w("| chunks | number | mean [%] | error [%] | of the reference [%] | n σ | scatter of the chunks [%] | error in the record [%] |")
    w("|---|---|---|---|---|---|---|---|")
    for k, name in enumerate(CLASSES):
        sel = cls == k
        v = T["xs"][sel]
        share = np.bincount(T["sample"][sel], minlength=len(D["samples"])) / sel.sum()
        ref = np.sqrt((share ** 2 * np.array([T["ref"][T["sample"] == i][0] for i in range(len(D["samples"]))]) ** 2).sum())
        err = v.std(ddof=1) / np.sqrt(len(v))
        w(f"| {name} | {len(v):,} | " + ("0 (the reference) | - | - | - | " if k == 0 else
                                           f"{100 * v.mean():+.3f} | {100 * err:.3f} | {100 * ref:.3f} | {v.mean() / np.hypot(err, ref):+.1f} | ")
          + f"{100 * v.std(ddof=1):.2f} | {100 * np.median(T['xe'][sel]):.2f} |")

    def cells(sel1, sel0, col, base):
        """per stratum (channel, mass point, era) within base: passed and events of two classes of chunks"""
        res = []
        for key in sorted({(c, m, d, e) for c, m, d, e in zip(T["chan"][base], T["mbs"][base], T["mdp"][base], T["era"][base])}):
            st = base & (T["chan"] == key[0]) & (T["mbs"] == key[1]) & (T["mdp"] == key[2]) & (T["era"] == key[3])
            res.append((T[col][st & sel1].sum(), T["n"][st & sel1].sum(), T[col][st & sel0].sum(), T["n"][st & sel0].sum()))
        return res

    PAIRS = ((cls == 1, cls == 2, CLASSES[1], CLASSES[2]), (cls == 0, cls == 2, CLASSES[0], CLASSES[2]), (cls == 0, cls == 1, CLASSES[0], CLASSES[1]),
             (cls == 0, big, CLASSES[0], "1,000 events, all"), (cls == 3, cls == 2, CLASSES[3], CLASSES[2]))
    QUANT = (("kin", "kin"), ("\\|η\\| cut", "eta"), ("pT cut", "pt"))
    present = [len(set(T["sample"][(T["chan"] == c) & (cls == 3)].tolist())) for c in CHANS]
    need(all(len(set(T["sample"][(T["chan"] == c) & (cls == k)].tolist())) == 60 for c in CHANS for k in (0, 1, 2)), "a class is missing in a stratum")
    w("\n## Lepton acceptance by class of chunk\n")
    w("From the generator scan: the four leptons after the parton shower pass pT > 4 GeV (*pT cut*), \\|η\\| < 2.4 (*\\|η\\| cut*), both (*kin*). "
      "Difference of the fractions of two classes of chunks, taken within each mass point and era (60 strata per channel) and averaged with the "
      "weights n1 n0 / (n1 + n0); percentage points, in brackets n σ. A stratum without chunks of one of the two classes is left out: the "
      f"merged chunks are present in {present[0]} of the 60 strata of the 4Mu channel and in {present[1]} of the 2Mu2E channel, the other "
      "classes in all. The classes of chunks of 1,000 events are compared within the same samples and the same range of chunk numbers. The "
      "events of a job of several passes are those of its last pass and a request of 500 events is always met by pass 1, so the rule that "
      "stops a job does not select on the events of either class. The exception are the chunks of several passes that also hold events of a "
      "first job (introduction), which the record does not show.\n")
    ROWS = [(c, T["chan"] == c) for c in CHANS] + [("both", np.ones(N, bool))]

    def table(prefix):
        w("| channel | chunks | against | events | events | " + " | ".join(q for q, _ in QUANT) + " |")
        w("|---|---|---|---|---|" + "---|" * len(QUANT))
        for c, base in ROWS:
            for sel1, sel0, n1, n0 in PAIRS:
                res = [strat(cells(sel1, sel0, prefix + col, base)) for _, col in QUANT]
                w(f"| {c} | {n1} | {n0} | {res[0][2]:,.0f} | {res[0][3]:,.0f} | " + " | ".join(f"{100 * d:+.3f} ± {100 * e:.3f} ({d / e:+.1f})" for d, e, _, _ in res) + " |")

    table("")
    w("\n### The same cuts on the LHE record\n")
    w("The four leptons of the LHE record, before the parton shower, from the event scan; classes, strata and weights as above.\n")
    table("l")

    w("\n### The pT cut, one pass against several passes, by mass\n")
    w("Both channels. *Fail the cut*: the share of all events of the mass in which a lepton has pT < 4 GeV.\n")
    w("| mass | fail the cut [%] | one pass - several passes [percentage points] | n σ |")
    w("|---|---|---|---|")
    for lab, col, fmt in (("bound state", "mbs", "{:.0f} GeV"), ("dark photon", "mdp", "{:g} GeV")):
        for m in sorted(set(T[col].tolist())):
            base = T[col] == m
            d, e, _, _ = strat(cells(cls == 1, cls == 2, "pt", base))
            w(f"| {lab} {fmt.format(m)} | {100 * (1 - T['pt'][base].sum() / T['n'][base].sum()):.2f} | {100 * d:+.3f} ± {100 * e:.3f} | {d / e:+.1f} |")
    d, e, _, _ = strat(cells(cls == 1, cls == 2, "pt", np.ones(N, bool)))
    w(f"\nThe chunks of one pass are {100 * (cls == 1).sum() / big.sum():.1f}% of the chunks of 1,000 events, so the pT-cut fraction of all chunks of "
      f"1,000 events is shifted by about {100 * d * (cls == 1).sum() / big.sum():+.3f} percentage points against that of the several-pass chunks.")

    def rapidity(sel1, sel0, base):
        """difference of the mean |y| of two classes of chunks over the samples (a mass point of a channel in an era) within base, with
        the weights n1 n0 / (n1 + n0); the error from the spread over events. Returns (difference, error, events, events)."""
        num = den = var = t1 = t0 = 0.0
        for i in sorted(set(T["sample"][base].tolist())):
            a, b = base & (T["sample"] == i) & sel1, base & (T["sample"] == i) & sel0
            if a.any() and b.any():
                (na, ya, qa), (nb, yb, qb) = ((T["n"][x].sum(), T["y"][x].sum(), T["y2"][x].sum()) for x in (a, b))
                wt = na * nb / (na + nb)
                num += wt * (ya / na - yb / nb); den += wt; t1 += na; t0 += nb
                var += wt * wt * ((qa / na - (ya / na) ** 2) / na + (qb / nb - (yb / nb) ** 2) / nb)
        return num / den, np.sqrt(var) / den, t1, t0

    w("\n## Rapidity of the bound state by class of chunk\n")
    w("Mean \\|y\\| of the bound state on the LHE record, from the event scan. Difference of the means of two classes of chunks within each "
      "mass point and era, averaged with the weights n1 n0 / (n1 + n0); errors from the spread over events.\n")
    w("| channel | chunks | against | events | events | difference of the mean \\|y\\| | n σ |")
    w("|---|---|---|---|---|---|---|")
    for c, base in ROWS:
        for sel1, sel0, n1, n0 in PAIRS:
            d, e, t1, t0 = rapidity(sel1, sel0, base)
            w(f"| {c} | {n1} | {n0} | {t1:,.0f} | {t0:,.0f} | {d:+.4f} ± {e:.4f} | {d / e:+.1f} |")
    d, e, _, _ = rapidity(cls == 1, cls == 2, np.ones(N, bool))
    w(f"\nWith {100 * (cls == 1).sum() / big.sum():.1f}% of the chunks of 1,000 events one pass, the mean \\|y\\| of all chunks of 1,000 events is "
      f"shifted by about {d * (cls == 1).sum() / big.sum():+.4f} against that of the several-pass chunks.")

    w("\n## The chunks of 500 events against the chunks of several passes\n")
    FIRST = 167 / 1000      # events of the first job among those delivered by the run made by hand whose main channel ran twice
    lever = FIRST / (1 - FIRST)     # shift of the several-pass class in units of the measured difference (one pass - several passes)
    k1, k0 = (strat(cells(cls == k, cls == 2, "kin", np.ones(N, bool))) for k in (1, 0))
    y1, y0 = (rapidity(cls == k, cls == 2, T["chan"] == "2Mu2E") for k in (1, 0))
    w("The rule that stops a job selects on neither class, and the step that draws the delivered events cut no weight in the 12 runs made by "
      "hand. The two classes are still not expected to agree exactly, because their events were kept against different stretches of the "
      "fixed sequence of numbers (above): those of a chunk of 500 events against about the first 2,000 to 2,500 of the 4,000 values of pass "
      "1, those of a chunk of several passes against the values of its last pass, which start about 15,600 values into the sequence in a job "
      "of three passes. With the weights of the gridpack run by hand, `unwgt_sequence.py` gives the events of the two classes mean weights "
      "that differ by a few tenths of a percent at most (first table of `pos_scan.md`); what that does to kin and \\|y\\| the code does "
      "not say. `pos_scan.md` tests it between stretches whose mean weights differ by 8 to 24 times as much: the events depend on the "
      "stretch that accepted them, and the part of the dependence that is linear in the weight makes 5 to 28% of the difference between the "
      "two classes in kin, with the opposite sign. A further exception are the chunks of "
      "several passes that also hold events of a first job that stopped after pass 1: one of the six runs of 1,000 events made by hand, with "
      "167 of its 1,000 events. How many of the chunks are of this kind is not known. For scale: if every chunk of several passes held that "
      "share of events of a first job, and those events were like the events of the one-pass chunks, the difference (chunks of 500 events - "
      f"chunks of several passes) would be shifted by {-100 * lever * k1[0]:+.3f} percentage points in kin after the shower, where "
      f"{100 * k0[0]:+.3f} ± {100 * k0[1]:.3f} is seen, and by {-lever * y1[0]:+.4f} in \\|y\\| of the 2Mu2E channel, where {y0[0]:+.4f} ± {y0[1]:.4f} "
      "is seen. The points of both classes are drawn with the same grid: a gridpack run keeps the grid stored in the gridpack fixed "
      "(`gen_ximprove.py` starts each MadEvent job without grid adjustment, and each of the 32 channel logs of the 12 runs made by hand says "
      "that the grid is kept fixed), and the last pass of a longer run has 16,000 points where pass 1 has 4,000. "
      "The rows of the tables above, per era: n σ of the difference (chunks of 500 events - chunks of several passes) within the mass points.\n")
    w("| channel | quantity | " + " | ".join(ERAS) + " | five eras |")
    w("|---|---|" + "---|" * (len(ERAS) + 1))
    for c, base in ROWS:
        for lab, f in (("kin, after the shower", lambda b: strat(cells(cls == 0, cls == 2, "kin", b))),
                       ("kin, LHE record", lambda b: strat(cells(cls == 0, cls == 2, "lkin", b))),
                       ("bound state \\|y\\|", lambda b: rapidity(cls == 0, cls == 2, b))):
            res = [f(base & (T["era"] == era)) for era in ERAS] + [f(base)]
            w(f"| {c} | {lab} | " + " | ".join(f"{d / e:+.1f}" for d, e, _, _ in res) + " |")
    masses = sorted({(int(m), float(d)) for m, d in zip(T["mbs"], T["mdp"])})
    w("\nThe same per mass point (MBs / MDp [GeV]), five eras:\n")
    w("| channel | quantity | " + " | ".join(f"{m} / {d:g}" for m, d in masses) + " |")
    w("|---|---|" + "---|" * len(masses))
    for c, base in ROWS[:2]:
        for lab, f in (("kin, after the shower", lambda b: strat(cells(cls == 0, cls == 2, "kin", b))),
                       ("bound state \\|y\\|", lambda b: rapidity(cls == 0, cls == 2, b))):
            res = [f(base & (T["mbs"] == m) & (T["mdp"] == d)) for m, d in masses]
            w(f"| {c} | {lab} | " + " | ".join(f"{d / e:+.1f}" for d, e, _, _ in res) + " |")

    # ------------------------------------------------------------ the seed of a run
    need(len(set(T["seed"].tolist())) == N, "two chunks have the same seed")
    upper = T["seed"] > np.median(T["seed"])
    dev = {k: np.zeros(N) for k in ("lkin", "lpt", "y", "xs")}
    for i in range(len(D["samples"])):
        for size in (500, 1000):
            x = (T["sample"] == i) & (T["req"] == size)
            for k in dev:                                           # deviation from the sample's chunks of the same request size
                v = T[k][x] if k == "xs" else T[k][x] / T["n"][x]
                dev[k][x] = v - v.mean()
    w("\n## The seed of a run\n")
    w(f"The condor job of a chunk draws the seed of its MadEvent run at random. The {N:,} seeds of the run records are distinct and lie between "
      f"{int(T['seed'].min()):,} and {int(T['seed'].max()):,}. If the events of a run depended on the size of its seed, the two halves of that "
      "range would differ. Chunks with a seed above the median minus chunks with a seed below, each chunk taken against the chunks of its "
      "sample and request size: the lepton cuts on the LHE record in percentage points, the mean \\|y\\| of the bound state, and the cross "
      "section of the record in percent; in brackets n σ, the error from the scatter of the chunks. No criterion; added after the tables "
      "above were read.\n")
    w("| channel | events per chunk | chunks | kin | pT cut | bound state \\|y\\| | cross section of the record |")
    w("|---|---|---|---|---|---|---|")
    chi = []
    for c in CHANS:
        for size in (500, 1000):
            base = (T["chan"] == c) & (T["req"] == size)
            row = []
            for k, f, form in (("lkin", 100, "{:+.3f} ± {:.3f}"), ("lpt", 100, "{:+.3f} ± {:.3f}"), ("y", 1, "{:+.4f} ± {:.4f}"), ("xs", 100, "{:+.3f} ± {:.3f}")):
                a, b = f * dev[k][base & upper], f * dev[k][base & ~upper]
                d, e = a.mean() - b.mean(), np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
                chi.append((d / e) ** 2)
                row.append(form.format(d, e) + f" ({d / e:+.1f})")
            w(f"| {c} | {size:,} | {base.sum():,} | " + " | ".join(row) + " |")
    w(f"\nThe {len(chi)} values have χ² = {sum(chi):.1f} / {len(chi)}; the largest is {max(chi) ** 0.5:.1f}σ. The values of a row come from the same "
      "events (kin contains the pT cut), so they are not independent and the χ² is a rough measure. The errors of the rows of 500 events are of "
      "the size of the differences between the request sizes in the tables above: a dependence on the seed of that size would show at about "
      "1σ here, so the test is sensitive only to a dependence about twice as large.")

    # ------------------------------------------------------------ v2: the cross section of each run from the weight of its events
    Wt = json.load(gzip.open(WEIGHTS))
    need(Wt.get("complete") and tuple(Wt["columns"]) == WCOL, "the weight scan is not complete, or its columns differ")
    wsam = {(s["production"], s["era"], s["name"]): np.array(s["files"], float) for s in Wt["samples"]}
    need(len(wsam) == 144 and sum(k[0] == "v2" for k in wsam) == 120, len(wsam), "samples of the weight scan")
    dev = nctl = 0
    V = {k: [] for k in ("req", "n", "lkin", "leta", "lpt", "y", "y2", "zw", "m5", "ref")}
    for s in D["samples"]:
        if s["era"] == ERAS[-1]:                                   # the control: this production's chunks of 2024
            a, o = np.array(s["files"], float), wsam["miniaod", s["era"], s["name"]]
            need(np.array_equal(o[:, :len(ECOL)], ev[s["era"], s["name"]]) and (o[:, -1] == 1).all(), s["name"],
                 "the weight scan differs from the event scan, or a chunk has more than one weight")
            dev, nctl = max(dev, np.abs(o[:, -2] * a[:, 1] / a[:, 3] - 1).max()), nctl + len(a)
        o = wsam["v2", s["era"], s["name"]]
        req = np.where(o[:, 0] < 40, 500, 1000)
        need(o.shape == (120, len(WCOL)) and (o[:, 0] == np.arange(120)).all() and (o[:, 1] == req).all() and (o[:, -1] == 1).all(),
             "v2", s["name"], s["era"], "chunks, events per chunk or weights per chunk")
        sig = o[:, -2] * req
        five = sig[req == 500]
        for k, v in (("req", req), ("n", o[:, 1]), ("lpt", o[:, 2]), ("leta", o[:, 3]), ("lkin", o[:, 4]), ("y", o[:, 5]), ("y2", o[:, 6]),
                     ("zw", sig / five.mean() - 1), ("m5", [five.mean()] * 120), ("ref", [five.std(ddof=1) / five.mean() / np.sqrt(len(five))] * 120)):
            V[k] += list(v)
    V = {k: np.array(v) for k, v in V.items()}                     # one row per chunk, in the order of T
    need(nctl == 24 * 120 and dev < 1e-5, nctl, dev, "the weight times the events of the header is not the cross section of the record")

    w("\n## v2: the cross section of each run, from the weight of its events\n")
    w(f"v2 kept no run record. Its ntuples keep the weight of each event on the LHE record, and MadEvent gives every event of a file the "
      f"weight (cross section of the run) / (events in the file). `lhe_passes.py weights` read this weight and the LHE record of the events in "
      f"v2's {len(V['n']):,} chunks of the 40 cm points and, as a control, in this production's {nctl:,} chunks of {ERAS[-1]} "
      f"(`lhe_passes_weights.json.gz`, code commit {Wt['code_commit']}). No criterion; added after the classes of this production's chunks were "
      "read. This weight is twice as large in a chunk of 500 events as in a chunk of 1,000 of the same sample. The generator weight that "
      "the analysis reads, `genWeight`, is 1 for every event of the four chunks looked at by hand, one of each request size in each "
      "production, so the request size does not enter the weight of an event there.\n")
    w(f"Control, this production's chunks of {ERAS[-1]}: all events of a chunk carry one weight, in the merged chunks as well; the weight times "
      f"the events in the header equals the cross section of the run record within {dev:.0e}, the digits of the weight in the LHE file; and "
      "the counts and sums of the LHE record equal those of the event scan. *Cross section of a chunk* below: the weight times the request, "
      "500 events for chunks 0 to 39 and 1,000 for chunks 40 to 119; for this production, the cross section of the record times the request "
      "over the events in the header, which is the same number. For a merged chunk it is lower than the cross section of the record by the "
      f"{100 * (T['count'][cls == 3].min() / 1000 - 1):.1f}% to {100 * (T['count'][cls == 3].max() / 1000 - 1):.1f}% that the header counts "
      "above 1,000; v2's merged chunks cannot be told apart.\n")
    w("| production | channel | chunks | number | mean against the chunks of 500 events of the sample [%] | error [%] | scatter of the chunks [%] |")
    w("|---|---|---|---|---|---|---|")
    up = {}
    for name, A in (("this production", T), ("v2", V)):
        for c, cb in ROWS:
            for size in (500, 1000):
                v, refs = A["zw"][cb & (T["req"] == size)], A["ref"][cb][::120]
                err = np.hypot(v.std(ddof=1) / np.sqrt(len(v)), np.sqrt((refs ** 2).sum()) / len(refs))
                up[name, c, size] = (v.mean(), err)
                w(f"| {name} | {c} | {size:,} events | {len(v):,} | " + ("0 (the reference) | - | " if size == 500 else f"{100 * v.mean():+.3f} | {100 * err:.3f} | ")
                  + f"{100 * v.std(ddof=1):.3f} |")
    ratio, rerr = V["m5"][::120] / T["m5"][::120] - 1, np.hypot(V["ref"][::120], T["ref"][::120])
    over = []
    for c, base in ROWS:
        r, e = ratio[base[::120]], rerr[base[::120]]
        over.append(f"{c}: {100 * (r / e ** 2).sum() / (1 / e ** 2).sum():+.3f} ± {100 / np.sqrt((1 / e ** 2).sum()):.3f}%, χ² = {((r / e) ** 2).sum():.1f} / {len(r)}")
    w(f"\nA request other than 500 or 1,000 events in a range of v2's chunks would move the cross sections of that range by the ratio of the "
      f"two numbers. Cross section of v2 over that of this production, from the chunks of 500 events of each sample, the mean over the "
      f"samples and χ² of the samples against no difference: " + "; ".join(over) + ". The chunks that kept pass 1 have a higher cross section "
      f"(class table above). In this production the mean of all chunks of 1,000 events lies {100 * up['this production', 'both', 1000][0]:+.3f} ± "
      f"{100 * up['this production', 'both', 1000][1]:.3f}% above the chunks of 500 events, the two channels together: "
      f"{100 * T['zw'][kept].sum() / big.sum():+.3f}% from the chunks that kept pass 1 and {100 * T['zw'][cls == 2].sum() / big.sum():+.3f}% from the "
      f"chunks of several passes. v2 shows {100 * up['v2', 'both', 1000][0]:+.3f} ± {100 * up['v2', 'both', 1000][1]:.3f}%.\n")

    w("### Share of the runs of 1,000 events that kept pass 1\n")
    points = sorted({(c, int(m), float(d)) for c, m, d in zip(T["chan"], T["mbs"], T["mdp"])}, key=lambda t: (CHANS.index(t[0]), t[1], t[2]))
    pmask = {pt: (T["chan"] == pt[0]) & (T["mbs"] == pt[1]) & (T["mdp"] == pt[2]) & big for pt in points}
    scale = np.zeros(N)
    for pt in points:
        x = (T["chan"] == pt[0]) & (T["mbs"] == pt[1]) & (T["mdp"] == pt[2])
        scale[x] = np.median(T["xe"][x & ~big])
    ft, fv = np.abs(T["zw"] / scale) > FAR, np.abs(V["zw"] / scale) > FAR
    slope = ft[kept].mean() - ft[cls == 2].mean()
    w("A run of several passes estimates its cross section from seven times the points of pass 1, so the cross sections of the chunks of "
      f"several passes scatter less ({100 * T['zw'][cls == 2].std(ddof=1):.2f}%) than those of the chunks that kept pass 1 "
      f"({100 * T['zw'][kept].std(ddof=1):.2f}%). *Far*: a chunk of 1,000 events whose cross section lies more than {FAR} relative errors of one "
      "pass from the mean of the chunks of 500 events of its sample; the relative error of one pass is the median of the run records of this "
      "production's chunks of 500 events of the mass point, and the cut was chosen on this production's chunks, before v2's cross sections were read. In this production "
      f"{100 * ft[kept].mean():.1f}% of the chunks that kept pass 1 are far and {100 * ft[cls == 2].mean():.1f}% of the chunks of several passes, "
      "so the share of far chunks follows the share of runs that kept pass 1: a difference of the far shares, divided by "
      f"{slope:.3f}, is a difference of the shares of pass 1. The share of pass 1 is a property of the gridpack of a mass point and of the "
      "request; it is the same in the two productions if they ran the same gridpacks with the same requests.\n")
    w("| channel | MBs / MDp [GeV] | this production: pass 1 kept, from the classes [%] | this production: far [%] | v2: far [%] | v2 - this production, n σ (binomial errors) |")
    w("|---|---|---|---|---|---|")
    chi, far2, top = 0.0, [], 0.0
    for pt, x in pmask.items():
        n, pa, pb = x.sum(), ft[x].mean(), fv[x].mean()
        pool = (pa + pb) / 2
        nsig = (pb - pa) / np.sqrt(pool * (1 - pool) * 2 / n)
        chi += nsig ** 2; far2.append((pa, pb)); top = max(top, abs(nsig))
        w(f"| {pt[0]} | {pt[1]} / {pt[2]:g} | {100 * kept[x].mean():.1f} | {100 * pa:.1f} | {100 * pb:.1f} | {nsig:+.1f} |")
    d, e, _, _ = strat([(fv[x].sum(), x.sum(), ft[x].sum(), x.sum()) for x in pmask.values()])
    w(f"| both | all | {100 * kept[big].mean():.1f} | {100 * ft[big].mean():.1f} | {100 * fv[big].mean():.1f} | {d / e:+.1f} |")
    far2 = np.array(far2)
    ds = np.array([fv[x].mean() - ft[x].mean() for x in (big & (T["sample"] == i) for i in range(len(D["samples"])))])
    need(abs(ds.mean() - d) < 1e-12, ds.mean(), d, "the mean over the samples is not the stratified difference")
    es = ds.std(ddof=1) / np.sqrt(len(ds))
    w(f"\nOver the {len(points)} mass points, with the binomial errors of the table: χ² = {chi:.1f} / {len(points)} for v2's far shares "
      f"against this production's. The far shares of this production range from {100 * far2[:, 0].min():.1f}% to "
      f"{100 * far2[:, 0].max():.1f}% between the mass points, and v2's follow them with a correlation coefficient of "
      f"{np.corrcoef(far2[:, 0], far2[:, 1])[0, 1]:.2f}. All mass points together, v2 - this production: {100 * d:+.2f} ± {100 * e:.2f} "
      "points of far share. The chunks of a sample share the mean of its chunks of 500 events, so they are not independent and the binomial "
      f"errors are too small: the scatter of the {len(ds)} samples gives {100 * es:.2f} points for all mass points together, {es / e:.2f} times "
      f"the binomial error. With that factor on every error, the last column shrinks to {d / es:+.1f} for all mass points together and to at "
      f"most {top * e / es:.1f} in a mass point, and χ² = {chi * (e / es) ** 2:.1f} / {len(points)}. The difference is then "
      f"{100 * d / slope:+.1f} ± {100 * es / slope:.1f} points of the share of pass 1, which is {100 * kept[big].mean():.1f}% in this production.")

    def versus(base, size, col=None):
        """this production - v2 on the LHE record within base, chunks of one size, over the samples: a fraction (col) or the mean |y|"""
        rows = []
        for i in sorted(set(T["sample"][base].tolist())):
            x = base & (T["sample"] == i) & (T["req"] == size)
            rows.append((T[col][x].sum(), T["n"][x].sum(), V[col][x].sum(), V["n"][x].sum()) if col else
                        (T["n"][x].sum(), T["y"][x].sum(), T["y2"][x].sum(), V["n"][x].sum(), V["y"][x].sum(), V["y2"][x].sum()))
        return strat(rows)[:2] if col else ydiff(rows)

    w("\n### The LHE record of v2's chunks against this production's\n")
    w("This production - v2 within a request size, on the LHE record: the lepton cuts as in the tables above and the mean \\|y\\| of the bound "
      "state, the difference taken within each mass point and era; fractions in percentage points, in brackets n σ. The generator scan gives "
      "the same comparison after the parton shower, for all decay lengths (`gen_scan.md`).\n")
    w("| channel | events per chunk | kin | \\|η\\| cut | pT cut | bound state \\|y\\| |")
    w("|---|---|---|---|---|---|")
    for c, base in ROWS:
        for size in (500, 1000):
            res = [versus(base, size, col) for col in ("lkin", "leta", "lpt")]
            d, e = versus(base, size)
            w(f"| {c} | {size:,} | " + " | ".join(f"{100 * a:+.3f} ± {100 * b:.3f} ({a / b:+.1f})" for a, b in res) + f" | {d:+.4f} ± {e:.4f} ({d / e:+.1f}) |")
    fp = collections.Counter()
    for arr in list(ev.values()) + [v for k, v in wsam.items() if k[0] == "v2"]:
        fp.update(tuple(r) for r in arr[:, 1:len(ECOL)].tolist())
    twice = sum(v for v in fp.values() if v > 1)
    w(f"\nTwo chunks with the same LHE events have the same counts and the same sums of \\|y\\| and y² on the LHE record. Among the "
      f"{sum(fp.values()):,} chunks of the two productions at 40 cm, {twice} have the counts and sums of another chunk"
      + (", so none of them is a copy of another; chunks that share single events would not be seen this way." if twice == 0 else "."))

    # ------------------------------------------------------------ the chunk-size difference in two parts
    v2 = {(x["era"], q["chan"], q["mbs"], q["mdp"]): q for x in G["sets"] if x["production"] == "v2" for q in x["points"] if q["length"] == 40.0}
    need(len(v2) == 120, len(v2), "v2 samples at 40 cm")

    def frac(col):
        def get(x):
            n = T["n"][x].sum(); f = T[col][x].sum() / n
            return f, f * (1 - f) / n
        return get

    def mean_y(x):
        n = T["n"][x].sum(); m = T["y"][x].sum() / n
        return m, (T["y2"][x].sum() / n - m * m) / n

    def frac_v2(col):
        """v2 after the parton shower, from the generator scan"""
        def get(i, q, size):
            a = np.array(q["files"], float); r = a[:, gcol["n"]] == size
            n = a[r, gcol["n"]].sum(); f = a[r, gcol[col]].sum() / n
            return f, f * (1 - f) / n, n
        return get

    def frac_v2l(col):
        """v2 on the LHE record, from the weight scan"""
        def get(i, q, size):
            x = (T["sample"] == i) & (V["req"] == size)
            n = V["n"][x].sum(); f = V[col][x].sum() / n
            return f, f * (1 - f) / n, n
        return get

    def mean_y_v2(i, q, size):
        x = (T["sample"] == i) & (V["req"] == size)
        n = V["n"][x].sum(); m = V["y"][x].sum() / n
        return m, (V["y2"][x].sum() / n - m * m) / n, n

    def parts(get, getv2, base):
        """per sample within base: (500 events - all chunks of 1,000 events), (several passes - all chunks of 1,000 events) and (500 events -
        several passes), with one weight per sample for the three, n1 n0 / (n1 + n0) of the first, so that the first is the sum of the other
        two; and the first in v2. get(chunks) and getv2(sample, point of the generator scan, size) return a mean and the variance of the
        mean. A sample without chunks of one of the classes is left out. Returns four (difference, error); the fourth is None without getv2."""
        tot, var, den, tv, vv, dv = np.zeros(3), np.zeros(3), 0.0, 0.0, 0.0, 0.0
        for i in sorted(set(T["sample"][base].tolist())):
            st = base & (T["sample"] == i)
            s5, sa, ss, sr = st & (cls == 0), st & big, st & (cls == 2), st & big & (cls != 2)
            if not (s5.any() and ss.any() and sr.any()):
                continue
            n5, na, nr = (T["n"][x].sum() for x in (s5, sa, sr))
            (m5, v5), (ma, va), (ms, vs), (mr, vr) = (get(x) for x in (s5, sa, ss, sr))
            wt, f = n5 * na / (n5 + na), nr / na                    # several - all = f (several - the other chunks of 1,000 events)
            tot += wt * np.array([m5 - ma, ms - ma, m5 - ms]); den += wt
            var += wt * wt * np.array([v5 + va, f * f * (vs + vr), v5 + vs])
            if getv2 is not None:
                q = v2[T["era"][st][0], T["chan"][st][0], T["mbs"][st][0], T["mdp"][st][0]]
                (a5, b5, c5), (a1, b1, c1) = getv2(i, q, 500), getv2(i, q, 1000)
                u = c5 * c1 / (c5 + c1)
                tv += u * (a5 - a1); vv += u * u * (b5 + b1); dv += u
        return [(t / den, np.sqrt(v) / den) for t, v in zip(tot, var)] + [(tv / dv, np.sqrt(vv) / dv) if getv2 is not None else None]

    w("\n## The difference between the chunk sizes in two parts\n")
    w("In each sample, (chunks of 500 events - all chunks of 1,000 events) = (several passes - all chunks of 1,000 events) + (chunks of 500 "
      "events - several passes). The first part is what the one-pass chunks do to the chunks of 1,000 events: it vanishes if they are like the "
      "others. It belongs to the gridpack, so any production that requests 1,000 events has it. The second part vanishes for exact unweighted "
      "samples; the two classes were accepted against different stretches of the generator's sequence (above), so it need not vanish here. "
      "The three differences have one weight per sample, n1 n0 / (n1 + n0) of the first, so that the parts add up; their values differ "
      "slightly from the tables above, where each pair of classes has its own weights. Last columns: the first difference in v2, after the "
      "shower from the generator scan and on the LHE record from the weight scan (v2's chunks cannot be split into the parts); the first "
      "difference of this production minus that of v2, which vanishes on average if the two productions differ in their seeds only; and the "
      "mean of the two productions, which in that case estimates what the request size does and is to be compared with the column "
      "'several passes - all of 1,000 events'. The error of the mean is multiplied by the n σ of the difference of the two productions where "
      "that is above 1. Fractions in percentage points, in brackets n σ.\n")
    w("| channel | quantity | 500 events - all of 1,000 events | several passes - all of 1,000 events | 500 events - several passes | "
      "v2: 500 events - all of 1,000 events | this production - v2 | mean of the two productions |")
    w("|---|---|---|---|---|---|---|---|")
    for c, base in ROWS:
        for lab, get, getv2, scale, digits in (("kin, after the shower", frac("kin"), frac_v2("kin"), 100, 3),
                                               ("\\|η\\| cut, after the shower", frac("eta"), frac_v2("eta"), 100, 3),
                                               ("pT cut, after the shower", frac("pt"), frac_v2("pt"), 100, 3),
                                               ("kin, LHE record", frac("lkin"), frac_v2l("lkin"), 100, 3),
                                               ("\\|η\\| cut, LHE record", frac("leta"), frac_v2l("leta"), 100, 3),
                                               ("pT cut, LHE record", frac("lpt"), frac_v2l("lpt"), 100, 3),
                                               ("bound state \\|y\\|, LHE record", mean_y, mean_y_v2, 1, 4)):
            res = parts(get, getv2, base)
            res.append(None if res[3] is None else (res[0][0] - res[3][0], np.hypot(res[0][1], res[3][1])))
            res.append(None if res[3] is None else ((res[0][0] + res[3][0]) / 2, np.hypot(res[0][1], res[3][1]) / 2 * max(1.0, abs(res[4][0] / res[4][1]))))
            w(f"| {c} | {lab} | " + " | ".join("-" if r is None else f"{scale * r[0]:+.{digits}f} ± {scale * r[1]:.{digits}f} ({r[0] / r[1]:+.1f})"
                                               for r in res) + " |")
    open(os.path.join(S, "results", "lhe_passes.md"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))


def ydiff(rows):
    """difference of two means over strata: rows = [(n1, sum1, sum of squares 1, n0, sum0, sum of squares 0), ...]; weights
    n1 n0 / (n1 + n0), the errors from the spread over events. Returns (difference, error)."""
    num = den = var = 0.0
    for n1, y1, q1, n0, y0, q0 in rows:
        wt = n1 * n0 / (n1 + n0)
        num += wt * (y1 / n1 - y0 / n0); den += wt
        var += wt * wt * ((q1 / n1 - (y1 / n1) ** 2) / n1 + (q0 / n0 - (y0 / n0) ** 2) / n0)
    return num / den, np.sqrt(var) / den


if __name__ == "__main__":
    if len(sys.argv) >= 4 and sys.argv[1] == "scan":
        scan(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 6)
    elif len(sys.argv) >= 4 and sys.argv[1] == "events":
        import lhe_cuts
        need(lhe_cuts.LCOL == ECOL, "the columns of lhe_cuts.py changed")
        scan(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 6, events, ECOL)
    elif len(sys.argv) >= 4 and sys.argv[1] == "weights":
        import lhe_cuts
        need(lhe_cuts.LCOL == ECOL, "the columns of lhe_cuts.py changed")
        scan(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 6, weights, WCOL, (("v2", ERAS), ("miniaod", ERAS[-1:])))
    elif sys.argv[1:] == ["report"]:
        report()
    else:
        raise SystemExit(__doc__)
