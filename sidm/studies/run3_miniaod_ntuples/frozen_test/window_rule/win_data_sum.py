#!/usr/bin/env python3
"""Sum the 'kept with a good PF muon within 0.4' counts of win_study.py outputs over several data pairs.

usage: win_data_sum.py LABEL=win_file.txt [...]
Prints, per window variant, N(variant)/N(ref) for each file and for the sum, for the three direction choices
(own directions | reference PF direction | both reference directions).  Lines of the per-station-cap block
(label containing '/station') are listed separately at the end.
"""
import re
import sys

NEAR = re.compile(r"near\s+(\d+)/(\d+)")


def parse(path):
    out = {}
    for line in open(path):
        if "| G dirs:" not in line:
            continue
        f = [x.strip() for x in line.split("|")]
        lab = f[0]
        vals = []
        for field in f[1:4]:
            m = NEAR.search(field)
            vals.append((int(m.group(1)), int(m.group(2))) if m else None)
        if lab not in out:          # first occurrence wins
            out[lab] = vals
    return out


def main(argv):
    files = [a.split("=", 1) for a in argv]
    tabs = [(lab, parse(p)) for lab, p in files]
    labels = list(tabs[0][1].keys())
    for which, name in enumerate(["own directions", "reference PF direction", "both reference directions"]):
        print(f"\n{name}: N(variant)/N(ref), kept selected DSA with a good PF muon within 0.4")
        print(f"{'window variant':34s} | " + " | ".join(f"{lab:>14s}" for lab, _ in tabs) + " | sum")
        for lab in labels:
            cells, sx, sy, ok = [], 0, 0, True
            for _, t in tabs:
                v = t.get(lab)
                v = v[which] if v else None
                if v is None:
                    cells.append(f"{'n/a':>14s}")
                    ok = False
                    continue
                cells.append(f"{v[0]:4d}/{v[1]:<4d}{v[0] / v[1]:5.3f}" if v[1] else f"{v[0]:4d}/0        ")
                sx += v[0]
                sy += v[1]
            tot = f"{sx}/{sy} = {sx / sy:.3f}" if ok and sy else "n/a"
            print(f"{lab:34s} | " + " | ".join(cells) + f" | {tot}")


if __name__ == "__main__":
    main(sys.argv[1:])
