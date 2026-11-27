"""Tables of the processor runs of run_selection_on_main.sh: raw counts of the cutflows, three flavours side by side.

usage: python make_tables.py RUNDIR DESTDIR LISTFILE...
  RUNDIR   the driver's OUT directory (<TAG>_{ref,G,G2}_cutflow.txt)
  DESTDIR  receives yields.txt and cutflows/<group>.txt
  LISTFILE the driver's lists (lines TAG SAMPLE YEAR REFP; lines without SAMPLE are skipped)
Groups: tags O<p>_... are condor chunks of point <p> (O<p>, and all of them in condor_chunks); the other tags are the
test samples (test_samples). The counts are raw (unweighted) events of the last row of each channel's cutflow and,
in cutflows/, of every row, summed over the tags of the group.
"""
import os
import sys

FLAVOURS = [("ref", "reference"), ("G", "fixed windows"), ("G2", "scaled windows")]
CHANNELS = ["4mu", "2mu2e"]


def read_cutflow(path):
    """{channel: [(row, raw count), ...]} of one _cutflow.txt."""
    out, ch = {}, None
    for line in open(path):
        if line.startswith("== "):
            ch = line[3:].strip()
            out[ch] = []
        elif line.strip():
            name, raw = line.rstrip("\n").rsplit(" raw ", 1)
            out[ch].append((name.strip(), float(raw)))
    return out


def fmt(x):
    return str(int(x)) if x == int(x) else f"{x:g}"


def add(total, cf):
    """Sum cutflow cf into total row by row; the row names must agree."""
    for ch, rows in cf.items():
        if ch not in total:
            total[ch] = [list(r) for r in rows]
            continue
        if [r[0] for r in total[ch]] != [r[0] for r in rows]:
            raise RuntimeError(f"cutflow rows differ in channel {ch}")
        for t, (_, n) in zip(total[ch], rows):
            t[1] += n


def last(cf, ch):
    return cf[ch][-1][1]


rundir, dest, lists = sys.argv[1], sys.argv[2], sys.argv[3:]
tags, skipped = [], []
for lf in lists:
    for line in open(lf):
        w = line.split()
        if not w or w[0].startswith("#"):
            continue
        (tags if len(w) >= 4 else skipped).append(w[0])

cfs, missing = {}, []
for t in tags:
    try:
        cfs[t] = {f: read_cutflow(os.path.join(rundir, f"{t}_{f}_cutflow.txt")) for f, _ in FLAVOURS}
    except FileNotFoundError as e:
        missing.append(f"{t}: {e.filename}")

groups = {}
for t in cfs:
    g = t.split("_")[0] if t.startswith("O") else "test_samples"
    groups.setdefault(g, []).append(t)
    if t.startswith("O"):
        groups.setdefault("condor_chunks", []).append(t)
order = sorted(g for g in groups if g.startswith("O")) + ["test_samples", "condor_chunks"]
sums = {}
for g in order:
    sums[g] = {}
    for f, _ in FLAVOURS:
        tot = {}
        for t in groups[g]:
            add(tot, cfs[t][f])
        sums[g][f] = tot

hdr = "".join(f" | {ch:>5s} ref   G  G2" for ch in CHANNELS)
lines = ["Raw events after the last row of the 4mu and of the 2mu2e cutflow, per flavour of the DSA-muon cross-cleaning",
         "columns: ref = reference of the AOD route, G = rebuilt with fixed windows, G2 = rebuilt with scaled windows.",
         f"tags with all three cutflows: {len(cfs)} of {len(tags)}" + (f"; skipped list lines without a sample name: "
                                                                       f"{' '.join(skipped)}" if skipped else ""), ""]
for m in missing:
    lines.append("missing: " + m)


def row(label, cf3, first_row):
    s = f"{label:14s} {fmt(first_row):>6s}"
    for ch in CHANNELS:
        s += f" | {'':5s} " + " ".join(f"{fmt(last(cf3[f], ch)):>3s}" for f, _ in FLAVOURS)
    return s


title = f"{'':14s} {'events':>6s}" + hdr
lines += ["== per tag", title]
for t in cfs:
    lines.append(row(t, cfs[t], cfs[t]["ref"]["4mu"][0][1]))
lines += ["", "== per group (sums over the tags; events = first cutflow row, reference)", title]
for g in order:
    lines.append(row(g, sums[g], sums[g]["ref"]["4mu"][0][1]) + f"   ({len(groups[g])} tags)")
os.makedirs(os.path.join(dest, "cutflows"), exist_ok=True)
with open(os.path.join(dest, "yields.txt"), "w") as o:
    o.write("\n".join(lines) + "\n")

for g in order:
    out = [f"{g}: raw counts summed over {len(groups[g])} tags: {' '.join(groups[g])}", ""]
    for ch in sums[g]["ref"]:
        out.append(f"== {ch}")
        out.append(f"  {'':45s} {'ref':>7s} {'G':>7s} {'G2':>7s}")
        names = [r[0] for r in sums[g]["ref"][ch]]
        for f, _ in FLAVOURS[1:]:
            if [r[0] for r in sums[g][f][ch]] != names:
                raise RuntimeError(f"{g} {ch}: rows of {f} differ from ref")
        for i, n in enumerate(names):
            out.append(f"  {n:45s} " + " ".join(f"{fmt(sums[g][f][ch][i][1]):>7s}" for f, _ in FLAVOURS))
        out.append("")
    with open(os.path.join(dest, "cutflows", f"{g}.txt"), "w") as o:
        o.write("\n".join(out))
print(f"tags {len(cfs)} of {len(tags)}, missing {len(missing)}, skipped {len(skipped)}; groups {' '.join(order)}")
