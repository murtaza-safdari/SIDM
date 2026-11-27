#!/usr/bin/env python
"""Second clause of requirement G3a: agreement with the reference of at least 98% in every Lxy bin that holds more
than 500 muons. The report of the test (g2_report.py) does not print it; this script reads it from the truth tables
that truth_g3d.py wrote during the test (truth_g3d_<TAG>_{G,G2}.json). Written after the test; it changes nothing.

The bins are those of truth_g3d.py: generated Lxy of the muon a selected DSA muon is matched to. Muons without a
generated match are in no bin; their 2x2 table is printed so that it can be seen whether any of them is discordant.

usage: python3 g3a_lxy_bins.py <directory with the json files> [TAG ...]
"""
import json
import os
import sys

TEST_SIM = ["TP1", "TA1", "TB1", "TP2", "TA2", "T1000"]
COLLIMATED = ["TP1", "TA1", "TB1", "TP2", "TA2"]


def bins_of(table):
    out = []
    for b in table["bins"]:
        if isinstance(b["lxy"], str):  # the summary entry over all bins
            continue
        n = b["dup_n"] + b["dist_n"]
        dis = b["dup_refrem_gkept"] + b["dup_refkept_grem"] + b["dist_refrem_gkept"] + b["dist_refkept_grem"]
        out.append((tuple(b["lxy"]), n, dis))
    return out


def label(lxy):
    return f"{lxy[0]:g}-{lxy[1]:g}" if lxy[1] < 1e6 else f"{lxy[0]:g}+"


def line(name, n, dis):
    flag = "  n > 500: " + ("met" if (n - dis) >= 0.98 * n else "NOT MET") if n > 500 else ""
    frac = f"{100.0 * (n - dis) / n:.2f}%" if n else "-"
    return f"  Lxy {name:>9} cm | muons {n:5d} | discordant {dis:2d} | agreement {n - dis}/{n} = {frac}{flag}"


def main():
    d = sys.argv[1]
    tags = sys.argv[2:] or TEST_SIM
    for definition, word in (("G", "fixed windows"), ("G2", "scaled windows")):
        print(f"===== {word} ({definition})")
        pooled = {}
        for tag in tags:
            t = json.load(open(os.path.join(d, f"truth_g3d_{tag}_{definition}.json")))
            bs = bins_of(t)
            tot = t["total_2x2_[refkept][gkept]"]
            unm = t["unmatched_2x2_[refkept][gkept]"]
            in_bins = sum(b[2] for b in bs)
            print(f"{tag}: selected {t['selected_dsa']}, matched {sum(b[1] for b in bs)}, unmatched {sum(map(sum, unm))} "
                  f"(discordant among them {unm[0][1] + unm[1][0]}); discordant in all {tot[0][1] + tot[1][0]}, in the bins {in_bins}")
            assert in_bins + unm[0][1] + unm[1][0] == tot[0][1] + tot[1][0], "bins and unmatched do not add up to the total"
            for lxy, n, dis in bs:
                if n:
                    print(line(label(lxy), n, dis))
                if tag in COLLIMATED:
                    a = pooled.setdefault(lxy, [0, 0])
                    a[0] += n
                    a[1] += dis
        if pooled:
            print("collimated files added together (the test plan also reads G3a pooled over the five files):")
            for lxy, (n, dis) in pooled.items():
                if n:
                    print(line(label(lxy), n, dis))


if __name__ == "__main__":
    main()
