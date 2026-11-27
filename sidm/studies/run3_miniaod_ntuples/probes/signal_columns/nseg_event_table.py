#!/usr/bin/env python3
"""Event-level effect of the segment-count error in the central EXONanoAOD tables.

Reads the processor cutflows of eight 2024 signal files, each made twice from the same flat EXONanoAOD file:
with the stored `DSAMuon_nSegments` (`<name>_asprod_cutflow.txt`) and with the count recomputed as DT stations
plus ceil(CSC hits / 6) (`<name>_asprod_corr_cutflow.txt`). Prints one table row per file and the sums; a cell
shows "a -> b" where the two differ. Nothing is typed by hand.

usage: nseg_event_table.py [directory with the cutflow files; default: cutflows/ next to this script]
"""
import os, re, sys

D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "cutflows")
ROWS = [  # name of the file pair; channel, bound-state mass, dark-photon mass, proper decay length
    ("p1", "4mu, 1000 GeV, 0.25 GeV, 2.0 mm"),
    ("4Mu_1000GeV_1p2GeV_0p96mm", "4mu, 1000 GeV, 1.2 GeV, 0.96 mm"),
    ("4Mu_1000GeV_0p25GeV_0p2mm", "4mu, 1000 GeV, 0.25 GeV, 0.2 mm"),
    ("2Mu2E_1000GeV_0p25GeV_0p2mm", "2mu2e, 1000 GeV, 0.25 GeV, 0.2 mm"),
    ("2Mu2E_1000GeV_0p25GeV_2p0mm", "2mu2e, 1000 GeV, 0.25 GeV, 2.0 mm"),
    ("4Mu_500GeV_0p25GeV_4p0mm", "4mu, 500 GeV, 0.25 GeV, 4.0 mm"),
    ("S1", "4mu, 200 GeV, 1.2 GeV, 4.8 mm; the 300-event sample of `../dsa_identity_signal/`"),
    ("t000", "4mu, 200 GeV, 1.2 GeV, 4.8 mm; 2024 test file of the signal production"),
]
KEYS = [("base", "None"), ("base", ">=2 muons (pf or dsa) pT > 26 GeV"), ("base", "all cosAlpha(mu, mu) > -0.99"),
        ("base", ">=2 LJs"), ("4mu", "4mu"), ("2mu2e", "2mu2e")]
HDR = ["events", "two muons > 26 GeV", "cosAlpha", ">=2 LJs", "4mu", "2mu2e"]


def read(path):
    out = {}
    sec = None
    for line in open(path):
        m = re.match(r"== (\S+)", line)
        if m:
            sec = m.group(1)
            continue
        m = re.match(r"\s+(.*?)\s+raw (\d+)\s*$", line)
        if m:
            out[(sec, m.group(1).strip())] = int(m.group(2))
    return out


def cell(a, c):
    return f"{a} -> {c}" if a != c else f"{a}"


print("| file | " + " | ".join(HDR) + " |")
print("|---|" + "---|" * len(HDR))
tot = {k: [0, 0] for k in KEYS}
maxdiff = 0
for name, what in ROWS:
    a = read(os.path.join(D, name + "_asprod_cutflow.txt"))
    c = read(os.path.join(D, name + "_asprod_corr_cutflow.txt"))
    cells = []
    for k in KEYS:
        tot[k][0] += a[k]
        tot[k][1] += c[k]
        cells.append(cell(a[k], c[k]))
        maxdiff = max(maxdiff, abs(a[k] - c[k]))
    print(f"| `{name}` ({what}) | " + " | ".join(cells) + " |")
print("| sum of the eight files | " + " | ".join(cell(tot[k][0], tot[k][1]) for k in KEYS) + " |")
print()
print(f"largest change of one step in one file: {maxdiff} events")
print(f"selected events, both channels, as produced: 4mu {tot[('4mu', '4mu')][0]}, 2mu2e {tot[('2mu2e', '2mu2e')][0]}; "
      f"with the corrected count: 4mu {tot[('4mu', '4mu')][1]}, 2mu2e {tot[('2mu2e', '2mu2e')][1]}")
