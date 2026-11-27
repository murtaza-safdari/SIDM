#!/usr/bin/env python
"""Signal condition of the window rule (D1_design.md: rule of 2026-11-24 13:10 PST, point 2, as amended at 14:15 PST),
applied to outputs of win_study.py. The version before the amendment is kept as win_rule_v1310.py.

usage: python -I win_rule.py LABEL=win_file.txt[:n] [...]

For every window variant and sample: a = "reference kept, variant removed", b = "reference removed, variant kept"
(variant with G's own directions), n = selected DSA muons, read from the file's "selected DSA N;" line (a number
given after a colon is only checked against it).
Per sample, against frozen G (a0, b0):
  F1: a - a0 > 1                                  first clause, unchanged
  F2: (a + b) - (a0 + b0) > max(1, 0.0025 n)      second clause as amended
Pooled over the samples given:
  Fp: sum[(a + b) - (a0 + b0)] / sum[n] > 0.0025
A candidate meets point 2 only if it is present in every sample given and has no F1, F2 or Fp. Rows that are not
candidates (the stored columns, the frozen window itself, the control with the reference's counts) get no verdict.
"""
import re
import sys

FROZEN = "3 x 5 (frozen)"
NOT_CANDIDATE = {"stored G columns": "check of the rebuild", FROZEN: "baseline", "reference counts, G nSegments": "control"}

rows = {}
samples = []
for arg in sys.argv[1:]:
    lab, rest = arg.split("=", 1)
    given = None
    m = re.match(r"(.*):(\d+)$", rest)
    if m:
        rest, given = m.group(1), int(m.group(2))
    text = open(rest).read()
    m = re.search(r"selected DSA (\d+);", text)
    if not m:
        sys.exit(f"{rest}: no 'selected DSA N;' line")
    n = int(m.group(1))
    if given is not None and given != n:
        sys.exit(f"{rest}: n on the command line ({given}) differs from the file ({n})")
    samples.append((lab, n))
    for line in text.splitlines():
        if "G dirs:" not in line or "/station" in line:
            continue
        name = line.split("|")[0].strip()
        m = re.search(r"G dirs: refK/varR\s+(\d+) refR/varK\s+(\d+) near (\d+)/(\d+)", line)
        if name in rows and lab in rows[name]:
            sys.exit(f"{rest}: variant '{name}' appears twice")
        rows.setdefault(name, {})[lab] = (int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4)))

for lab, _ in samples:
    if lab not in rows.get(FROZEN, {}):
        sys.exit(f"sample {lab}: no '{FROZEN}' row")
ntot = sum(n for _, n in samples)
print("variant".ljust(34) + " | " + " | ".join(f"{lab} (n={n})".center(14) for lab, n in samples)
      + f" | pooled net / {ntot} | verdict")
for name, d in rows.items():
    cells, fails, missing, net_sum = [], [], [], 0
    for lab, n in samples:
        if lab not in d:
            cells.append("-".center(14))
            missing.append(lab)
            continue
        a, b = d[lab][:2]
        a0, b0 = rows[FROZEN][lab][:2]
        net = (a + b) - (a0 + b0)
        net_sum += net
        f1 = (a - a0) > 1
        f2 = net > max(1.0, 0.0025 * n) + 1e-9
        mark = (" F1" if f1 else "") + (" F2" if f2 else "")
        if name not in NOT_CANDIDATE and mark:
            fails.append(lab + mark)
        cells.append(f"{a}/{b}{mark if name not in NOT_CANDIDATE else ''}".center(14))
    fp = net_sum / ntot > 0.0025 + 1e-12
    pooled = f"{net_sum:+d} = {100.0 * net_sum / ntot:+.3f} pt".center(18)
    if name in NOT_CANDIDATE:
        verdict = f"({NOT_CANDIDATE[name]})"
    elif missing:
        verdict = "incomplete: no " + ", ".join(missing) + ("; fails: " + ", ".join(fails) if fails else "")
    elif fails or fp:
        verdict = "fails: " + ", ".join(fails + (["pooled Fp"] if fp else []))
    else:
        verdict = "meets 2"
    print(name.ljust(34) + " | " + " | ".join(cells) + " | " + pooled + " | " + verdict)
