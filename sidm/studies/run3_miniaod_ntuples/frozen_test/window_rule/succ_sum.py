#!/usr/bin/env python3
"""The rule for the successor's window and PF direction (D1_design.md, rule of 13:10 PST as amended at 14:15 PST),
applied to the outputs of succ_study.py. The version before the amendment is kept as succ_sum_v1310.py.

usage: succ_sum.py --signal TAG [...] --data TAG [...] [--dir succ] [--pfdirs prop sa ...]

1. Direction table (point 4): good PF muons with a reference outer direction, pooled over the given samples, per
   candidate: how many have the candidate, and the fraction further than 0.1 from the reference direction after the
   fall-back to the propagated direction, in the 5-10 and 10-20 GeV bins.
2. Signal condition (points 2 and 4a as amended), per window and PF direction, against frozen G (3 x 5, propagated
   PF direction), with a = "reference kept, variant removed", b = "reference removed, variant kept":
   F1: a - a0 > 1 on a sample; F2: (a + b) - (a0 + b0) > max(1, 0.0025 n) on a sample of n selected DSA muons;
   Fp: sum of (a + b) - (a0 + b0) over the signal samples given, divided by the sum of n, above 0.0025.
   The PF direction "ref" is the reference's own (not available from MiniAOD): an upper bound, not a candidate.
3. Data (point 3): N(variant) / N(reference) per data pair and summed.
"""
import argparse
import json
import os

FROZEN = "3 x 5 (frozen)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--signal", nargs="*", default=[])
    ap.add_argument("--data", nargs="*", default=[])
    ap.add_argument("--dir", default="succ")
    ap.add_argument("--pfdirs", nargs="+", default=["prop", "sa", "prop1", "segA", "ref"])
    a = ap.parse_args()
    J = {t: json.load(open(os.path.join(a.dir, f"succ_{t}.json"))) for t in a.signal + a.data}
    for t, j in J.items():
        bad = {k: v for k, v in j["control"].items() if k != "aux_rows" and v != 0}
        print(f"{t:12s} events {j['events_used']:6d} selected DSA {j['n_sel']:6d} N(ref) {j['near_ref']:5d} control {'ok' if not bad else bad}"
              f" | selected DSA without outer direction {j['dsa_sel_outer_missing']}")
    windows = list(J[(a.signal + a.data)[0]]["combos"].keys())

    for group, tags in (("signal samples", a.signal), ("data pairs", a.data), ("all samples", a.signal + a.data)):
        if not tags:
            continue
        print(f"\n1. direction table, {group} pooled ({' '.join(tags)})")
        print("candidate | has the candidate, all good PF muons % | dR > 0.1 after fall-back: 5-10 GeV | 10-20 GeV | 20-50 GeV | 50+ GeV")
        for cand in ("prop", "sa", "prop1", "segA", "segB"):
            tot = sum(J[t]["dir"]["bins"]["5-inf"]["n"] for t in tags)
            miss = sum(J[t]["dir"]["bins"]["5-inf"][cand][0] for t in tags)
            cells = []
            for b in ("5-10", "10-20", "20-50", "50-inf"):
                n = sum(J[t]["dir"]["bins"][b]["n"] for t in tags)
                k = sum(J[t]["dir"]["bins"][b][cand][3] for t in tags)
                cells.append(f"{k:6d}/{n:<6d} {100 * k / max(n, 1):5.1f}%")
            print(f"{cand:9s} | {100 * (tot - miss) / max(tot, 1):6.2f} ({tot - miss}/{tot}) | " + " | ".join(cells))

    if a.signal:
        ntot = sum(J[t]["n_sel"] for t in a.signal)
        print("\n2. signal condition; entries refK,varR / refR,varK; against frozen G (3 x 5, propagated PF direction): F1 more than one "
              "extra 'reference kept, variant removed' on a sample, F2 net extra disagreements above max(1, 0.0025 n) on a sample, "
              "Fp pooled net above 0.25 points")
        print(f"{'window':34s} {'PF dir':6s} | " + " | ".join(f"{t + ' (' + str(J[t]['n_sel']) + ')':^14s}" for t in a.signal)
              + f" | pooled net / {ntot} | verdict")
        for w in windows:
            for d in a.pfdirs:
                cells, fails, net_sum = [], [], 0
                base = (w == FROZEN and d == "prop")
                for t in a.signal:
                    a0, b0, _ = J[t]["combos"][FROZEN]["prop"]
                    x, y, _ = J[t]["combos"][w][d]
                    n = J[t]["n_sel"]
                    net = (x + y) - (a0 + b0)
                    net_sum += net
                    f1 = (x - a0) > 1
                    f2 = net > max(1.0, 0.0025 * n) + 1e-9
                    mark = (" F1" if f1 else "") + (" F2" if f2 else "")
                    if f1 or f2:
                        fails.append(t + mark)
                    cells.append(f"{str(x) + '/' + str(y) + mark:^14s}")
                fp = net_sum / ntot > 0.0025 + 1e-12
                if base:
                    verdict = "(baseline)"
                elif fails or fp:
                    verdict = "fails: " + ", ".join(fails + (["pooled Fp"] if fp else []))
                else:
                    verdict = "meets 2"
                if d == "ref" and not base:
                    verdict += " (upper bound, not a candidate)"
                print(f"{w:34s} {d:6s} | " + " | ".join(cells) + f" | {net_sum:+4d} = {100.0 * net_sum / ntot:+.3f} pt | " + verdict)

    if a.data:
        print("\n3. data pairs: N(variant)/N(reference), N = selected DSA kept with a good PF muon within 0.4")
        print(f"{'window':34s} {'PF dir':6s} | " + " | ".join(f"{t:^16s}" for t in a.data) + " | sum")
        for w in windows:
            for d in a.pfdirs:
                cells, sx, sy = [], 0, 0
                for t in a.data:
                    v, r = J[t]["combos"][w][d][2], J[t]["near_ref"]
                    cells.append(f"{v:5d}/{r:<5d}{v / max(r, 1):5.3f}")
                    sx += v
                    sy += r
                print(f"{w:34s} {d:6s} | " + " | ".join(cells) + f" | {sx}/{sy} = {sx / max(sy, 1):.3f}")
        print("\n   agreement on data: refK,varR / refR,varK per pair")
        for w in windows:
            for d in a.pfdirs:
                print(f"{w:34s} {d:6s} | " + " | ".join(f"{str(J[t]['combos'][w][d][0]) + '/' + str(J[t]['combos'][w][d][1]):^16s}" for t in a.data))


if __name__ == "__main__":
    main()
