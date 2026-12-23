#!/usr/bin/env python3
"""The numbers against which MadEvent accepts phase-space points, and what they predict for a chunk by event position.

usage: unwgt_sequence.py     prints the tables that the README of the study (position test of finding 6) and
                             results/pos_scan.md quote (numpy and scipy, no EOS access, about 10 s)

What the code of MG5_aMC 2.9.18 does (Template/LO in the release, the gridpacks carry the same files):
- `unwgt` (SubProcesses/unwgt.f) keeps a point of weight w when w > 10 twgt y. twgt is the target weight of the pass
  and y the next value of `xran1` (Source/ran1.f). A kept point becomes an event of weight 1, or of weight
  w / (10 twgt) if that is above 1.
- `xran1` keeps its own state and is started from idum = -1 in every run. The seed of a run (iseed) feeds another
  generator, `ranmar`, which draws the phase-space points. The values y are therefore one fixed sequence, the same in
  every run of every gridpack; `sequence` below reproduces it.
- A pass ends when its points of non-zero weight reach 4,000, 8,000 and 16,000 in passes 1, 2 and 3
  (`sample_put_point`, Source/dsample.f); each such point takes one value of the sequence. If the job goes on,
  `store_events` runs twice at the end of the pass and takes one value per stored event each time.
- The target of pass 1 is stored in the gridpack. After a pass, twgt = (cross section of the pass) / (13 x points of
  the next pass), so in later passes w / (10 twgt) has the mean 1 / (10 x share of non-zero points) over the points.
- The LHE file holds the events of a channel in the order of generation, and a chunk takes the first events of the
  file. With a largest weight m above 1 in the file, an event of weight 1 is kept with the probability 1 / m.

The position of an event in a chunk therefore tells against which stretch of the sequence it was accepted. A stretch
with few small values accepts fewer points of low weight, so the weights of the delivered events depend on the stretch.
This script computes, for weights with the measured mean and spread, the mean weight of the events by position.

Measured inputs, gridpack 2Mu2E MBs-500 MDp-1p2: the channel logs of the 12 runs made by hand (six seeds, requests of
500 and of 1,000 events; results/lhe_passes.md describes them) give the cross section, the share of non-zero points and
the events written per pass; the spread of the weights follows from the scatter of the cross sections of the 200 runs
of 500 events in results/lhe_passes.json.gz. Two shapes with that mean and spread are used, gamma and log-normal.
Made on 2026-12-22, before the position scan (pos_scan.py) read any event."""
import gzip, json, os
import numpy as np

S = os.path.dirname(os.path.abspath(__file__))
TWGT, ITM = 5.9944028889079374e-26, 13      # target weight of pass 1 stored in the gridpack (ftn26) [units of the log]; itm of dsample.f
SHARE = 0.986                               # events of the main channel (c cbar) per event of the request: 493.0 needed for 500
GRIDPACK = ("2Mu2E", 500, 1.2)
# pass 1 of the 7 independent first jobs: cross section of the pass [same units as TWGT x 1e5], share of non-zero points, events written
PASS1 = [(7.698029e-21, .982, 967), (7.627435e-21, .972, 969), (7.751585e-21, .977, 983), (7.731279e-21, .977, 981),
         (7.699455e-21, .973, 966), (7.753545e-21, .983, 958), (7.554581e-21, .976, 973)]
# the 6 jobs of three passes: mean of each pass (as printed, four digits for passes 2 and 3), non-zero share and events written in passes 2 and 3
PASS23 = [((0.7698029, 0.7575, 0.7643), (.975, .978), (812, 1654)), ((0.7627435, 0.7679, 0.7686), (.979, .976), (818, 1619)),
          ((0.7751585, 0.7657, 0.7659), (.977, .976), (813, 1620)), ((0.7731279, 0.7714, 0.7641), (.979, .977), (787, 1629)),
          ((0.7699455, 0.7676, 0.7733), (.976, .977), (844, 1671)), ((0.7753545, 0.7671, 0.7653), (.976, .976), (843, 1622))]
FOUND = (975, 823)                          # events stored at the end of passes 1 and 2 (written plus the 3 to 5 kept below the target)
PART_A, PART_B = (1, 200), (241, 440)       # the two parts of a chunk of 500 events that the position test compares
DIP = (801, 900)                            # the part of a chunk of 1,000 events of three passes that it compares with the rest
LARGEST = (1.0, 1.129, 1.30)                # largest weight of the file over the target: none above, the mean excess seen, a large one
R = np.linspace(1e-4, 4.0, 200001)          # w / (10 twgt of pass 1)
MULTIPLES = np.array([0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0])     # weights, in units of the mean weight of exact events, at which spectra are quoted


def sequence(n):
    """the first n values of xran1 after its start from idum = -1 (three linear congruential generators and a table of 97)"""
    m1, a1, c1, m2, a2, c2, m3, a3, c3 = 259200, 7141, 54773, 134456, 8121, 28411, 243000, 4561, 51349
    rm1, rm2 = np.float32(3.8580247e-6), np.float32(7.4373773e-6)
    x1 = (a1 * ((c1 + 1) % m1) + c1) % m1
    x2 = x1 % m2
    x1 = (a1 * x1 + c1) % m1
    x3 = x1 % m3
    table = np.zeros(98, dtype=np.float32)
    for j in range(1, 98):
        x1, x2 = (a1 * x1 + c1) % m1, (a2 * x2 + c2) % m2
        table[j] = (np.float32(x1) + np.float32(x2) * rm2) * rm1
    out = np.empty(n)
    for k in range(n):
        x1, x2, x3 = (a1 * x1 + c1) % m1, (a2 * x2 + c2) % m2, (a3 * x3 + c3) % m3
        j = 1 + (97 * x3) // m3
        out[k] = table[j]
        table[j] = (np.float32(x1) + np.float32(x2) * rm2) * rm1
    return out


def inputs():
    """mean of w / (10 twgt) over the non-zero points of pass 1, its ratio to that of later passes, the relative spread of the
    weights over the non-zero points, and the ratio (events written) / (sum of w / (10 twgt)) of passes 1 and 3 in the logs"""
    nz = np.mean([p[1] for p in PASS1])
    sums = [m / (10 * TWGT * ITM * z) for m, z, _ in PASS1]                     # sum of w / (10 twgt) over the pass, per run
    r1 = np.array([w / s for (_, _, w), s in zip(PASS1, sums)])
    r3 = np.array([w[1] / (m[2] / m[1] * 1600 / z[1]) for m, z, w in PASS23])
    cv, cv_err, runs = spreads(nz)[GRIDPACK]
    mean1 = np.mean(sums) / 4000
    return dict(mean1=mean1, ratio=mean1 * 10 * nz, cv=cv, cv_err=cv_err, runs=runs, nz=nz,
                r1=(r1.mean(), r1.std(ddof=1) / np.sqrt(len(r1))), r3=(r3.mean(), r3.std(ddof=1) / np.sqrt(len(r3))), sum1=np.mean(sums))


def spreads(nz):
    """per gridpack (channel, MBs, MDp): relative spread of the weights over the non-zero points of pass 1, its error and the runs behind it.
    The cross section of a run of 500 events is the mean weight of the 4,000 / nz points of its one pass, so the scatter of the cross
    sections of the 200 such runs of a gridpack in results/lhe_passes.json.gz gives the spread over all points, those of zero weight included."""
    D, x = json.load(gzip.open(os.path.join(S, "results", "lhe_passes.json.gz"))), {}
    for s in D["samples"]:
        a = np.array(s["files"], float)
        x.setdefault((s["chan"], s["mbs"], s["mdp"]), []).append(a[a[:, 0] < 40, 3])
    out = {}
    for k, v in x.items():
        v = np.concatenate(v)
        cv_all = v.std(ddof=1) / v.mean() * np.sqrt(4000 / nz)
        cv = np.sqrt((1 + cv_all ** 2) * nz - 1)
        out[k] = (cv, cv_all / np.sqrt(2 * (len(v) - 1)) * cv_all * nz / cv, len(v))
    return out


def shapes(mean, cv):
    from scipy import stats
    s = np.sqrt(np.log(1 + cv ** 2))
    return {"gamma": stats.gamma(1 / cv ** 2, scale=mean * cv ** 2), "log-normal": stats.lognorm(s, scale=mean * np.exp(-s * s / 2))}


class Stretch:
    """the events that a stretch of the sequence accepts from weights of distribution d; scale = (target of the pass) / (target of pass 1)"""

    def __init__(self, d, y, scale=1.0):
        f, step = d.pdf(R), R[1] - R[0]
        w = np.maximum(R / scale, 1.0)                           # weight of the event; the chunk keeps events in proportion to it
        self.thr = y * scale
        self.q = d.sf(self.thr)                                  # probability that the value accepts its point
        self.cq = np.cumsum(self.q)                              # events written up to each value
        i = np.clip(np.searchsorted(R, self.thr), 0, len(R) - 1)
        self.n = (np.cumsum((f * w)[::-1])[::-1] * step)[i]      # per value: events delivered, and their summed w / (10 twgt of pass 1)
        self.s = (np.cumsum((f * w * R)[::-1])[::-1] * step)[i]
        self.exact = np.trapezoid(R * R * f, R) / np.trapezoid(R * f, R)
        self.f, self.w = f, w

    def values(self, first, last, per_position):
        """indices of the values that accepted the events at positions first to last of the chunk"""
        return np.searchsorted(self.cq, (first - 1) * per_position), np.searchsorted(self.cq, last * per_position)

    def mean(self, first, last, per_position):
        """mean w / (10 twgt of pass 1) of the events at these positions, relative to an exact unweighted sample, minus 1"""
        a, b = self.values(first, last, per_position)
        return self.s[a:b].sum() / self.n[a:b].sum() / self.exact - 1

    def spectrum(self, first, last, per_position, at):
        """events at these positions per event of an exact unweighted sample, at the weights `at`, normalised over all weights"""
        a, b = self.values(first, last, per_position)
        got = np.searchsorted(np.sort(self.thr[a:b]), R, side="right") * self.f * self.w       # values of the part below each weight
        return np.interp(at, R, got / (R * self.f)) / (np.trapezoid(got, R) / np.trapezoid(R * self.f, R))


def predict(d, y, ratio, shift=0, detail=True):
    """the predictions for weights of distribution d: pass 1 serves the chunks of 500 events, pass 3 the chunks of three passes"""
    p1 = Stretch(d, y[:4000])
    start = 12000 + 2 * sum(FOUND) + shift
    p3 = Stretch(d, y[start:start + 16000], ratio)
    out = dict(written1=p1.cq[-1], var1=(p1.q * (1 - p1.q)).sum(), written3=p3.cq[-1], start3=start, above=4000 * d.sf(1.0))
    out["parts"] = {m: (p1.mean(*PART_A, SHARE * m), p1.mean(*PART_B, SHARE * m), p1.mean(1, 500, SHARE * m)) for m in LARGEST}
    out["three"] = p3.mean(1, 1000, SHARE)
    n = p3.values(1, 1000, SHARE)
    a, b = p3.values(*DIP, SHARE)
    rest = (p3.s[n[0]:a].sum() + p3.s[b:n[1]].sum()) / (p3.n[n[0]:a].sum() + p3.n[b:n[1]].sum()) / p3.exact - 1
    out["dip"] = (p3.mean(*DIP, SHARE), rest)
    out["exact"] = p1.exact
    if not detail:
        return out
    out["bins500"] = {m: [p1.mean(a, a + 19, SHARE * m) for a in range(1, 500, 20)] for m in LARGEST}
    out["values500"] = {m: (p1.values(*PART_A, SHARE * m), p1.values(*PART_B, SHARE * m), p1.values(1, 500, SHARE * m)) for m in LARGEST}
    out["bins1000"] = [p3.mean(a, a + 99, SHARE) for a in range(1, 1000, 100)]
    out["one"] = [p1.mean(a, a + 99, p1.cq[-1] / 1000) for a in range(1, 1000, 100)]        # a chunk of 1,000 of one pass: all of pass 1
    at = MULTIPLES * p1.exact
    out["at"] = at
    out["spectra"] = dict(A=p1.spectrum(*PART_A, SHARE * LARGEST[1], at), B=p1.spectrum(*PART_B, SHARE * LARGEST[1], at),
                          r500=p1.spectrum(1, 500, SHARE * LARGEST[1], at), three=p3.spectrum(1, 1000, SHARE, at),
                          dip=p3.spectrum(*DIP, SHARE, at))
    return out


def summary(largest=LARGEST[1]):
    """what results/pos_scan.md quotes: the inputs; per shape the predictions for the gridpack run by hand; and per gridpack and shape,
    with the spread of the gridpack and the given largest weight, the differences in mean weight (positions PART_A - PART_B of a
    chunk of 500 events, positions DIP - the others of a chunk of three passes, a chunk of 500 events - a chunk of three passes)"""
    y, I = sequence(40000), inputs()
    hand = {name: predict(d, y, I["ratio"]) for name, d in shapes(I["mean1"], I["cv"]).items()}
    grid = {}
    for k, (cv, err, _) in sorted(spreads(I["nz"]).items()):
        for name, d in shapes(I["mean1"], cv).items():
            p = predict(d, y, I["ratio"], detail=False)
            a, b, all5 = p["parts"][largest]
            grid[k, name] = (a - b, p["dip"][0] - p["dip"][1], all5 - p["three"], cv, err)
    return I, hand, grid


def main():
    y, I = sequence(40000), inputs()
    P = lambda v: f"{100 * v:+.2f}"
    print(f"sequence: first values {' '.join(f'{v:.4f}' for v in y[:6])}; mean of the first 4,000 {y[:4000].mean():.4f}")
    print(f"inputs: mean of w / (10 twgt) in pass 1 {I['mean1']:.4f} (sum per pass {I['sum1']:.1f}), {I['ratio']:.3f} times that of later passes; "
          f"non-zero share {I['nz']:.4f}; relative spread of the weights {I['cv']:.3f} +- {I['cv_err']:.3f} ({I['runs']} runs)")
    print(f"logs: events written / sum of w / (10 twgt): pass 1 {I['r1'][0]:.4f} +- {I['r1'][1]:.4f} (7 runs), pass 3 {I['r3'][0]:.4f} +- {I['r3'][1]:.4f} (6 runs)")
    for cv in (I["cv"], I["cv"] - 2 * I["cv_err"], I["cv"] + 2 * I["cv_err"], 0.33):
        print(f"\n== relative spread {cv:.3f}" + (" (measured)" if cv == I["cv"] else " (measured -+ 2 sigma)" if cv != 0.33 else " (the narrowest gridpacks)"))
        for name, d in shapes(I["mean1"], cv).items():
            p = predict(d, y, I["ratio"])
            print(f"-- {name}: pass 1 writes {p['written1']:.1f} events, {p['written1'] / I['sum1']:.4f} of the sum (variance {p['var1']:.0f}; independent values: "
                  f"{I['sum1'] * (1 - I['mean1'] * (1 + cv ** 2)):.0f}); pass 3 writes {p['written3']:.1f}, {p['written3'] / (16000 * I['mean1'] / I['ratio']):.4f} "
                  f"of the sum; events above the target per pass 1: {p['above']:.2f}; mean weight of exact events {p['exact']:.4f}")
            for m in LARGEST:
                a, b, all5 = p["parts"][m]
                va, vb, vall = p["values500"][m]
                print(f"   chunk of 500, largest weight {m:.3f}: positions {PART_A[0]}-{PART_A[1]} values {va[0] + 1}-{va[1]} {P(a)}% | {PART_B[0]}-{PART_B[1]} "
                      f"values {vb[0] + 1}-{vb[1]} {P(b)}% | all, values 1-{vall[1]}, {P(all5)}% | A - B {P(a - b)}% | (500) - (three passes) {P(all5 - p['three'])}% "
                      f"| lever {(a - b) / (all5 - p['three']):.1f}")
                print("      by 20 positions [%]: " + " ".join(P(v) for v in p["bins500"][m]))
            for shift in (-150, 0, 150):
                q = predict(d, y, I["ratio"], shift)
                print(f"   chunk of three passes, pass 3 from value {q['start3']}: positions {DIP[0]}-{DIP[1]} {P(q['dip'][0])}%, rest {P(q['dip'][1])}%, "
                      f"difference {P(q['dip'][0] - q['dip'][1])}%; all {P(q['three'])}% | by 100 positions [%]: " + " ".join(P(v) for v in q["bins1000"]))
            print("   chunk of 1,000 of one pass, by 100 positions [%]: " + " ".join(P(v) for v in p["one"]))
            print("   events per exact event, minus 1 [%], at weight / (mean weight of exact events) " + " ".join(f"{v:6.2f}" for v in MULTIPLES))
            for k, lab in (("A", "positions 1-200"), ("B", "positions 241-440"), ("r500", "chunk of 500"), ("three", "three passes"), ("dip", "801-900 of three")):
                print(f"      {lab:<18}" + " ".join(f"{100 * (v - 1):+6.1f}" for v in p["spectra"][k]))
            print(f"      {'A - B':<18}" + " ".join(f"{100 * v:+6.1f}" for v in p["spectra"]["A"] - p["spectra"]["B"]))
            print(f"      {'500 - three':<18}" + " ".join(f"{100 * v:+6.1f}" for v in p["spectra"]["r500"] - p["spectra"]["three"]))
    print("\n== every gridpack, with its own spread and the mean and non-zero share of the gridpack run by hand; largest weight "
          f"{LARGEST[1]}: A - B, (801-900) - rest, (500) - (three passes) [% of the mean weight], gamma / log-normal")
    rows, grid = [], summary()[2]
    for k in sorted({k for k, _ in grid}):
        v = list(grid[k, "gamma"][:3]) + list(grid[k, "log-normal"][:3])
        rows.append(v)
        print(f"   {k[0]:<6}{k[1]:>5} {k[2]:>5}: spread {grid[k, 'gamma'][3]:.3f} +- {grid[k, 'gamma'][4]:.3f} | {P(v[0])} / {P(v[3])} | {P(v[1])} / {P(v[4])} | {P(v[2])} / {P(v[5])}")
    m, lo, hi = np.mean(rows, axis=0), np.min(rows, axis=0), np.max(rows, axis=0)
    print(f"   mean of the 24: A - B {P(m[0])} / {P(m[3])} (from {P(min(lo[0], lo[3]))} to {P(max(hi[0], hi[3]))}) | (801-900) - rest {P(m[1])} / {P(m[4])} "
          f"(from {P(min(lo[1], lo[4]))} to {P(max(hi[1], hi[4]))}) | (500) - (three passes) {P(m[2])} / {P(m[5])} (from {P(min(lo[2], lo[5]))} to {P(max(hi[2], hi[5]))})")


if __name__ == "__main__":
    main()
