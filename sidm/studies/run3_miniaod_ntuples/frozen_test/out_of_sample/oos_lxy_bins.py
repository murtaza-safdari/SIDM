#!/usr/bin/env python
"""Lxy clause of requirement G3a on the condor chunks of the signal chain, per point: agreement with the reference of
at least 98% in every bin of generated Lxy that holds more than 500 muons, with the chunks of a point added together.
Reads the truth tables truth_g3d_<TAG>_{G,G2}.json that truth_g3d.py wrote; uses the bin reading of g3a_lxy_bins.py.

usage: python3 oos_lxy_bins.py <directory with the json files> <directory of g3a_lxy_bins.py> NAME=TAG,TAG,... [NAME=...]
"""
import json
import os
import sys

sys.path.insert(0, sys.argv[2])
from g3a_lxy_bins import bins_of, label, line  # noqa: E402


def main():
    d = sys.argv[1]
    groups = [(a.split("=")[0], a.split("=")[1].split(",")) for a in sys.argv[3:]]
    for definition, word in (("G", "fixed windows"), ("G2", "scaled windows")):
        print(f"===== {word} ({definition})")
        for name, tags in groups:
            pooled, sel, unm_n, unm_dis, tot_dis = {}, 0, 0, 0, 0
            for tag in tags:
                t = json.load(open(os.path.join(d, f"truth_g3d_{tag}_{definition}.json")))
                tot = t["total_2x2_[refkept][gkept]"]
                unm = t["unmatched_2x2_[refkept][gkept]"]
                sel += t["selected_dsa"]
                unm_n += sum(map(sum, unm))
                unm_dis += unm[0][1] + unm[1][0]
                tot_dis += tot[0][1] + tot[1][0]
                for lxy, n, dis in bins_of(t):
                    a = pooled.setdefault(lxy, [0, 0])
                    a[0] += n
                    a[1] += dis
            in_bins = sum(v[1] for v in pooled.values())
            assert in_bins + unm_dis == tot_dis, "bins and unmatched do not add up to the total"
            print(f"{name} ({len(tags)} chunks): selected {sel}, matched {sum(v[0] for v in pooled.values())}, unmatched {unm_n} "
                  f"(discordant among them {unm_dis}); discordant in all {tot_dis}, in the bins {in_bins}")
            for lxy, (n, dis) in pooled.items():
                if n:
                    print(line(label(lxy), n, dis))


if __name__ == "__main__":
    main()
