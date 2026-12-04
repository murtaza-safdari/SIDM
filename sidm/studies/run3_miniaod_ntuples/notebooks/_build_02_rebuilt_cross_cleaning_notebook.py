"""Builder of 02_rebuilt_cross_cleaning.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 02_rebuilt_cross_cleaning.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root."""
import os

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell

cells = [
md(r"""# 02. Rebuilding the cross-cleaning columns without the hits

**Question.** How does our producer (the CMSSW package in `cmssw/`) count the segments that a DSA muon shares with a
PF muon when MiniAOD does not keep the hits of the DSA track, and why are the windows it uses scaled with the DSA
muon's pT?

**The idea.** The reference, the cross-cleaning columns computed from AOD where the DSA hits exist (notebook 01),
calls a segment of a PF muon shared when it is one of the DSA track's own segments: it compares the hits. MiniAOD
keeps the PF muon's segment matches (chamber, local position x, y of each segment) and the DSA track's parameters
with their covariance, but not the DSA track's hits. Our producer therefore propagates the DSA track from its
reference point to every chamber in which the PF muon has a segment match (a stepping-helix propagation through the
magnetic field and the iron). It calls the segment shared when the propagated track passes close to it: within a
window abs(dx) < 3 cm and abs(dy) < 5 cm in the chamber's local coordinates (x is the precise bending coordinate,
y the other one), and only in a station where the DSA track has valid hits. A chamber with at least one such segment
counts once. dx and dy are the *residuals*: segment position minus propagated position.

A muon of low momentum is deflected more by multiple scattering in the iron between the stations, so the
propagated track misses its own segments by more. The *pT-scaled windows* multiply both half-widths by
max(1, 20 GeV / pT of the DSA muon); above 20 GeV they equal the *fixed windows* of 3 cm by 5 cm. The outer
directions are taken from the propagated track as well (section 5).

**Samples.** Only the development samples, the samples used while choosing the definition: the window size was
chosen on them. The test, on files not used to choose the definition, is the subject of notebook 03. Sections 1 to
3 need the reference's decision for each segment (shared or not). It exists only where the reference was made by
running our producer on AOD, which then writes the AOD-based columns next to the rebuilt ones (table
`DSAMuonMASeg`, column `isRef`: 1 when the segment is one of the DSA track's own segments). These are the
development samples `S1` (SIDM signal, 300 events), `s2a`, `s2b` (TTALPto2Mu, cτ 100 and 1000 mm) and
`Muon0_2024D` (2024 data); their AOD-based files are listed in `frozen_test/samples/refs.txt`. The diagnostic files
made from MiniAOD (`verify/g5/out/<TAG>_diag.root`) carry the same table with `isRef` = -1 in every row, since
MiniAOD has no hits; the first cell below shows that their rows are otherwise the same as those of the files made
from AOD. Sections 4 and 5 use all 17 development samples.

**Terms.**

- *Selected* DSA muon, *good* PF muon and *reference*: as in notebook 01.
- *Fixed windows*: 3 cm x 5 cm. *pT-scaled windows*: the same times max(1, 20 GeV / pT). The tools and their report
  files call them `G` and `G2`.
- *Live* segment match: the DSA track has valid hits in that station and the propagation reached the chamber; only
  live matches can be shared. A DT segment without a φ (z) projection carries no measured x (y), and that coordinate
  is not tested.
- *Duplicate*: a selected DSA muon that is the same muon as a PF muon. *Kept next to a PF muon*: a selected DSA muon
  that survives the cut with a good PF muon within dR < 0.4. On data, which have no generator truth, surviving
  duplicates would show up in the count N of such muons.
"""),
code(r"""import os, sys, json, re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

sys.path.insert(0, os.getcwd())
import nb_lib as L
gv, g2lib = L.tools()
L.set_style()
ORACLE = {}

chk = L.seg_rows_vs_diag("s2a")
print("s2a, auxiliary rows of the AOD-route reference files against the MiniAOD-route diagnostic file:", chk)
ORACLE["diag_check"] = chk
SEG = {t: L.segments(t) for t in L.SEG_TAGS}
SIM, DAT = ["S1", "s2a", "s2b"], ["Muon0_2024D"]
rows = {g: pd.concat([SEG[t][0] for t in ts]) for g, ts in (("sim", SIM), ("data", DAT))}
pairs = {g: pd.concat([SEG[t][1] for t in ts]) for g, ts in (("sim", SIM), ("data", DAT))}
for g in rows:
    r = rows[g]
    print(f"{g}: segment matches of the first five PF muons {len(r)}, of selected DSA muons {int(r.sel.sum())}, live {int((r.sel & r.live).sum())}, "
          f"counted as shared by the reference {int((r.sel & (r.isRef == 1)).sum())}")
"""),
md(r"""The rows made from AOD and from MiniAOD are the same rows, with the same stored flag of the fixed windows; the dx
and dy values that differ do so in the last bit of a float (largest difference printed, in cm, on values of up to
several metres for segments far from the track). Below, every `isRef` comes from the files made from AOD.

## 1. Residuals at the PF muon's segments

### How to read the next two figures

Simulation (the SIDM signal file and the two TTALPto2Mu samples) in the first figure, 2024 data in the second. For
every live segment match of a PF muon to a selected DSA muon: dx (left) and dy (right) for DT (top) and CSC (bottom)
chambers, separately for the segments the reference counts as shared (red: they are the DSA track's own segments)
and for the others (grey).
Only measured coordinates are drawn; values beyond ±40 cm are put in the outermost bins. The dashed lines are the
fixed windows, ±3 cm in x and ±5 cm in y.
"""),
code(r"""def residual_figure(g):
    r = rows[g]
    r = r[r.sel & r.live]
    fig, axs = plt.subplots(2, 2, figsize=(16, 13), layout="constrained")
    fig.get_layout_engine().set(h_pad=0.3)
    edges = np.linspace(-40, 40, 81)
    out = {}
    for i, (sd, sname) in enumerate(((1, "DT"), (2, "CSC"))):
        for j, (c, w, meas) in enumerate((("dx", 3, "xt"), ("dy", 5, "yt"))):
            ax = axs[i, j]
            s = r[(r.subdet == sd) & r[meas]]
            for isref, col, lab in ((0, "gray", "not shared in the reference"), (1, "#d62728", "shared in the reference")):
                v = np.clip(s[s.isRef == isref][c], edges[0] + 1e-3, edges[-1] - 1e-3)
                ax.hist(v, edges, histtype="step", lw=2, color=col, label=f"{lab} ({len(v):,})")
            for v in (-w, w):
                ax.axvline(v, ls="--", color="black", lw=1)
            ax.set_yscale("log"); L.log_minor(ax)
            ax.set_ylim(0.5, ax.get_ylim()[1] * 50)
            ax.set_xlabel(f"{c} [cm], {sname} chambers"); ax.set_ylabel("segment matches / 1 cm")
            L.opaque_legend(ax, loc="upper left", fontsize=16)
            own = s[s.isRef == 1][c].abs()
            out[(sname, c)] = (len(own), float((own < w).mean()), float((s[s.isRef == 0][c].abs() < w).mean()))
    L.labels(axs.ravel(), data=(g == "data"))
    L.save(fig, f"nb02_residuals_{g}")
    plt.show()
    for k, (n, f_in, f_other) in out.items():
        print(f"{g} {k[0]} {k[1]}: own segments {n}, inside the fixed window {100*f_in:.2f}%; other segments inside it {100*f_other:.2f}%")

residual_figure("sim")
residual_figure("data")
"""),
md(r"""**What the figures show.** The segments the reference counts as shared sit in a narrow peak at zero, a few
millimetres wide in x; the other segments of the same PF muon (in other stations or other chambers, or segments of
the PF muon that the DSA track did not use) spread over tens of centimetres. The fixed window holds the peak; the
printout gives the fractions inside it. What lies outside it in the red histograms is the tail that the next
figure studies.

## 2. Why the windows scale with pT

### How to read the next figure

For the DSA muon's own segments (red in the previous figures), the 95% and 99% quantiles of abs(dx) (top) and
abs(dy) (bottom) in bins of the DSA muon's pT, DT (left) and CSC (right), simulation (filled markers) and 2024 data
(open markers, bins with at least 20 segments). The window must contain nearly all of them. The black lines are the
half-widths of the two definitions: fixed (dashed, 3 cm and 5 cm) and pT-scaled (solid, the same times
max(1, 20 GeV / pT)).
"""),
code(r"""pt_edges = np.array([10, 12.5, 15, 20, 25, 30, 40, 50, 75, 100, 200, 1000])
ptc = np.sqrt(pt_edges[1:] * pt_edges[:-1])
fig, axs = plt.subplots(2, 2, figsize=(16, 13), layout="constrained", sharex=True)
fig.get_layout_engine().set(h_pad=0.3)
QT = {}
for i, (c, w, meas) in enumerate((("dx", 3, "xt"), ("dy", 5, "yt"))):
    for j, (sd, sname) in enumerate(((1, "DT"), (2, "CSC"))):
        ax = axs[i, j]
        for g, fill in (("sim", True), ("data", False)):
            r = rows[g]
            s = r[r.sel & r.live & (r.isRef == 1) & (r.subdet == sd) & r[meas]]
            b = np.digitize(s.dsa_pt, pt_edges) - 1
            for q, mk, col in ((0.95, "o", "#1f77b4"), (0.99, "s", "#d62728")):
                vals = [np.quantile(s[c][b == k].abs(), q) if (b == k).sum() >= 20 else np.nan for k in range(len(ptc))]
                QT[(g, c, sname, q)] = vals
                ax.plot(ptc, vals, mk, color=col, mfc=col if fill else "none", ms=9, mew=2,
                        label=f"{int(q*100)}% quantile, {'simulation' if g == 'sim' else '2024 data'}")
        x = np.geomspace(10, 1000, 200)
        ax.plot(x, w * np.ones_like(x), "k--", lw=2, label="fixed window (3 cm in x, 5 cm in y)")
        ax.plot(x, w * np.maximum(1, 20 / x), "k-", lw=2, label="pT-scaled window, the same × max(1, 20 GeV/pT)")
        ax.set_xscale("log"); ax.set_yscale("log"); L.log_minor(ax); L.log_minor(ax, "x")
        ax.set_ylim(0.05, 60)
        if j == 0:
            ax.set_ylabel(f"abs({c}) of own segments [cm]")
        ax.text(0.97, 0.93, f"{sname} chambers", transform=ax.transAxes, ha="right", va="top", fontsize=18)
        if i == 1:
            ax.set_xlabel("pT of the DSA muon [GeV]")
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncols=3, fontsize=16)
L.labels(axs.ravel(), data=True)   # every panel holds simulation and data
L.save(fig, "nb02_width_vs_pt")
plt.show()
print("pT bins [GeV]:", [f"{a:g}-{b:g}" for a, b in zip(pt_edges[:-1], pt_edges[1:])])
for k in [("sim", "dx", "DT", 0.99), ("sim", "dx", "CSC", 0.99), ("data", "dx", "DT", 0.99), ("data", "dx", "CSC", 0.99)]:
    print(k, " ".join("-" if np.isnan(v) else f"{v:.2f}" for v in QT[k]))
"""),
md(r"""**What the figure shows.** In the bending coordinate x the width of the own-segment residuals falls steadily
with pT, as multiple scattering in the iron predicts. The 99% quantile of abs(dx) is a few millimetres above 75 GeV
and exceeds the fixed half-width of 3 cm in the lowest bin, 10 to 12.5 GeV (5.4 cm in DT and 4.4 cm in CSC chambers
in simulation, 4.2 cm in both in data; printout), where the pT-scaled half-width is 4.8 to 6 cm. In y the DT
residuals behave the same way, well inside 5 cm. The CSC y residuals level off near 2 cm above 20 GeV: this is the
coarse resolution of the CSC wire groups, not scattering. The pT-scaled window widens only where the residuals are
wide and keeps the fixed size above 20 GeV. The next figure counts the own segments that fall outside each window.

### How to read the next figure

The fraction of the DSA muon's own segments (live, measured coordinate) that fall outside the window, against pT,
for the fixed windows (blue) and the pT-scaled windows (red, drawn slightly to the right), simulation (left) and
2024 data (right), DT and CSC together, in percent; 95% Clopper-Pearson intervals, bins with at least 20 segments.
The bins above 50 GeV are merged into two (50-100 and 100-1000 GeV) so that no bin holds only a few segments. An own
segment outside the window is a segment the rebuilt count misses. Above 20 GeV the two windows are the same.
"""),
code(r"""LOSS_EDGES = np.array([10, 12.5, 15, 20, 25, 30, 40, 50, 100, 1000])   # coarser above 50 GeV: no bin with a few segments only
fig, axs = plt.subplots(1, 2, figsize=(16, 8), layout="constrained", sharey=True)
LOSS = {}
for ax, g in zip(axs, ("sim", "data")):
    r = rows[g]
    s = r[r.sel & r.live & (r.isRef == 1)]
    for x, col, lab, sh in (("G", "#1f77b4", "fixed windows", 0.97), ("G2", "#d62728", "pT-scaled windows", 1.03)):
        c, w, k, n, p, lo, hi = L.eff_points(s.dsa_pt, ~s["pass_" + x], LOSS_EDGES)
        ax.errorbar(c * sh, 100 * p, yerr=[100 * (p - lo), 100 * (hi - p)], fmt="o", ms=8, color=col, label=lab)
        LOSS[(g, x)] = (int((~s["pass_" + x]).sum()), len(s), k, n)
    ax.set_xscale("log"); L.log_minor(ax, "x")
    ax.set_ylim(0, 5)
    ax.set_xlabel("pT of the DSA muon [GeV]")
    ax.legend(loc="upper right", fontsize=17, title="simulation" if g == "sim" else "2024 data", title_fontsize=17)
axs[0].set_ylabel("own segments outside the window [%]")
L.labels(axs, data=[False, True])
L.save(fig, "nb02_own_segments_lost")
plt.show()
for (g, x), (k, n, kb, nb) in LOSS.items():
    print(f"{g}, {L.DEFS[x]}: own segments outside the window {k} of {n} ({100*k/n:.2f}%); per pT bin: "
          + " ".join(f"{a}/{b}" for a, b in zip(kb, nb)))
"""),
md(r"""**What the figure shows.** Above 20 GeV the rebuilt count misses well below 1% of the own segments. Below 20 GeV
the fixed windows miss up to about 3% of them in the lowest bin; the pT-scaled windows reduce that to about 1% in
simulation and in data (per-bin counts in the printout). Over all pT the loss falls from 0.46% to 0.28% of the own
segments in simulation and from 0.52% to 0.26% in data.

## 3. Agreement with the reference, segment by segment and muon by muon

### How to read the next figure

Each live segment match of a PF muon to a selected DSA muon is either shared in both (reference and rebuilt), in
the reference only, in the rebuilt definition only, or in neither. The bars count the first three classes for the
fixed (blue) and pT-scaled (red) windows, DT and CSC separately, simulation (left) and 2024 data (right), on a
logarithmic axis. Segments shared in neither are given in the printout.
"""),
code(r"""fig, axs = plt.subplots(1, 2, figsize=(16, 8), layout="constrained", sharey=True)
SEGCNT = {}
cats = ["both", "reference only", "rebuilt only"]
for ax, g in zip(axs, ("sim", "data")):
    r = rows[g]
    s = r[r.sel & r.live]
    xs = np.arange(6)
    for off, (x, col) in zip((-0.2, 0.2), (("G", "#1f77b4"), ("G2", "#d62728"))):
        vals = []
        for sd in (1, 2):
            t = s[s.subdet == sd]
            ref, reb = t.isRef.values == 1, t["pass_" + x].values
            c = dict(both=int((ref & reb).sum()), ref_only=int((ref & ~reb).sum()), reb_only=int((~ref & reb).sum()),
                     neither=int((~ref & ~reb).sum()))
            SEGCNT[(g, x, sd)] = c
            vals += [c["both"], c["ref_only"], c["reb_only"]]
        ax.bar(xs + off, vals, width=0.4, color=col, label=L.DEFS[x])
        for xx, v in zip(xs + off, vals):
            ax.text(xx, v * 1.15, f"{v:,}", ha="center", va="bottom", fontsize=12, rotation=90)
    ax.set_xticks(xs, [f"DT\n{c}" for c in cats] + [f"CSC\n{c}" for c in cats], fontsize=14)
    ax.set_yscale("log"); L.log_minor(ax)
    ax.set_ylim(1, 3e6)
    ax.legend(loc="upper right", fontsize=17, title="simulation" if g == "sim" else "2024 data", title_fontsize=17)
axs[0].set_ylabel("live segment matches")
L.labels(axs, data=[False, True])
L.save(fig, "nb02_segment_agreement")
plt.show()
for k, c in SEGCNT.items():
    print(k[0], L.DEFS[k[1]], "DT" if k[2] == 1 else "CSC", c)
"""),
md(r"""**What the figure shows.** Almost every segment the reference counts as shared is also shared in the rebuilt
definition (reference only: 68 and 62, in DT and CSC, of about 28,000 in simulation with the fixed windows, 41 and
39 with the pT-scaled ones; printout). The rebuilt-only class is larger, 6 to 14% of the number shared in both:
segments of the PF muon that lie inside the window around the propagated track without being one of the DSA track's
own segments. The pT-scaled windows add to it slightly at low pT. The cut does not use single segments but the
number of chambers per PF muon, which the next figure compares.

### How to read the next figure

For each selected DSA muon, the PF muon (among the first five, good or not) with the largest shared count in the
reference; when the reference shares nothing with any of them, the one with the largest rebuilt count. The 2D
histograms give its number of shared chambers in the reference (x) against the pT-scaled windows (y), DT chambers
(left) and CSC chambers (right), simulation (top) and 2024 data (bottom); the number in each cell is the number of
DSA muons. Entries on the diagonal agree.
"""),
code(r"""def best_pairs(p, x):
    q = p.copy()
    q["key"] = q.n_ref_all * 100 + q[f"n_{x}_all"]
    q = q.sort_values(["tag", "dsa", "key"], ascending=[True, True, False])
    return q.drop_duplicates(["tag", "dsa"])

fig, axs = plt.subplots(2, 2, figsize=(15, 14), layout="constrained")
fig.get_layout_engine().set(h_pad=0.3)
DIAG = {}
for i, g in enumerate(("sim", "data")):
    for x in ("G", "G2"):
        b = best_pairs(pairs[g], x)
        for sname in ("DT", "CSC", "all"):
            DIAG[(g, x, sname)] = (int((b[f"n_ref_{sname}"] == b[f"n_{x}_{sname}"]).sum()), len(b))
    b = best_pairs(pairs[g], "G2")
    for j, sname in enumerate(("DT", "CSC")):
        ax = axs[i, j]
        h, _, _ = np.histogram2d(b[f"n_ref_{sname}"], b[f"n_G2_{sname}"], bins=[np.arange(-0.5, 5.5), np.arange(-0.5, 5.5)])
        ax.imshow(h.T, origin="lower", extent=[-0.5, 4.5, -0.5, 4.5], norm=LogNorm(vmin=1, vmax=max(h.max(), 2)), cmap="Blues")
        for a in range(5):
            for c in range(5):
                if h[a, c]:
                    ax.text(a, c, f"{int(h[a, c])}", ha="center", va="center", fontsize=15,
                            color="white" if h[a, c] > h.max() ** 0.6 else "black")
        ax.set_xlabel(f"shared {sname} chambers, reference"); ax.set_ylabel(f"shared {sname} chambers,\npT-scaled windows")
        ax.set_xticks(range(5)); ax.set_yticks(range(5))
        ax.text(0.97, 0.05, "simulation" if g == "sim" else "2024 data", transform=ax.transAxes, ha="right", fontsize=17)
L.labels(axs.ravel(), data=[False, False, True, True])
L.save(fig, "nb02_shared_count_2d")
plt.show()
for k, (ok, n) in DIAG.items():
    print(f"{k[0]}, {L.DEFS[k[1]]}, {k[2]}: same shared count as the reference for {ok} of {n} DSA muons ({100*ok/n:.2f}%)")
"""),
md(r"""**What the figure shows.** Most DSA muons lie on the diagonal; the printout gives the fractions per subdetector
and in total, for both definitions (97.65% in simulation and 96.89% in data with the same total count for the
pT-scaled windows). The off-diagonal entries lie on both sides, almost all one chamber away from the diagonal. For
the decision only three things matter: whether a good PF muon shares at least one chamber, whether the count
reaches 0.34 of the DSA muon's segments, and whether it reaches all of them. A count that is one too high does not
change the decision when the muon is removed anyway. The decision
itself is compared in section 4 and in notebook 03.

## 4. How the scale was chosen

The pT-scaled form and its constant (20 GeV) were chosen by a rule written down before the development files of the
collimated signal points (light, boosted dark photons, whose two muons are close together) were read
(`frozen_test/README.md`, "Order of events", step 3). The scripts in `frozen_test/window_rule/` apply the rule; the
inputs here are their printed outputs, read as they are:

- `succ_sum_14sig_3data.txt`, block 2 (signal condition) and block 3 (data), PF direction `prop` (the propagated
  direction, the one adopted): per window variant and sample, "reference kept, variant removed" / "reference
  removed, variant kept" on the 14 simulation samples, and N(variant) / N(reference) on the three data pairs (each a
  pair of files holding the same data events, one made from MiniAOD and one AOD-based), where N counts the selected
  DSA muons kept next to a PF muon (within dR < 0.4);
- `win_rule_14samples_amended.txt`: the result of the signal condition per variant (the same 14 samples);
- `win_data_sum_3pairs_lumi616.txt`: the earlier data sum with lumi section 616 only of the 2024D pair.

### How to read the next figure

Left: on the 14 simulation samples pooled, the number of selected DSA muons on which the variant and the reference
disagree, minus that of the fixed windows (a negative value is fewer disagreements). Right: on the three
development data pairs pooled, N(variant) / N(reference) (the dotted line is 1.10, the limit set by the requirement
of notebook 03). The x axis is the constant p of the window half-widths (3 cm × 5 cm) × max(1, p / pT); p = 0 stands
for the fixed windows. Circles: the linear form; squares: (3 cm × 5 cm) × max(1, (p / pT)²). A filled marker meets
the signal condition of the rule, an open one fails it. The chosen variant, p = 20 GeV in the linear form, is
marked with the vertical band.
"""),
code(r"""def parse_succ(path):
    sig, dat, cur = {}, {}, None
    for line in open(path):
        if line.startswith("2. signal condition"):
            cur = "sig"; continue
        if line.startswith("3. data pairs"):
            cur = "dat"; continue
        if line.strip().startswith("agreement on data"):
            cur = None; continue
        if cur and "|" in line and not line.startswith("window"):
            name, rest = line.split("|", 1)
            name, pf = name.rstrip()[:-6].strip(), name.rstrip()[-6:].strip()
            if pf != "prop":
                continue
            cells = [c.strip() for c in rest.split("|")]
            if cur == "sig":   # the last two cells are the pooled net and the verdict
                sig[name] = [tuple(int(v) for v in re.match(r"(\d+)/(\d+)", c).groups()) for c in cells[:-2]]
            else:
                mm = re.search(r"(\d+)/(\d+) = ([\d.]+)", cells[-1])
                dat[name] = (int(mm.group(1)), int(mm.group(2)), float(mm.group(3)))
    return sig, dat

def parse_rule(path):
    out, ns = {}, None
    for line in open(path):
        if line.startswith("variant"):
            ns = [int(x) for x in re.findall(r"n=(\d+)", line)]
            continue
        cells = [c.strip() for c in line.split("|")]
        mm = re.match(r"([+-]\d+) = ", cells[-2])
        out[cells[0]] = dict(net=int(mm.group(1)), verdict=cells[-1])
    return out, ns

SIG, DATR = parse_succ(os.path.join(L.WINRULE, "succ_sum_14sig_3data.txt"))
RULE, NS = parse_rule(os.path.join(L.WINRULE, "win_rule_14samples_amended.txt"))
NTOT = sum(NS)
VARS = {"linear": [(0, g2lib.FROZEN)] + [(p, f"(3 x 5) * max(1, {p}/pT)") for p in (20, 30, 40, 60)],
        "squared": [(0, g2lib.FROZEN)] + [(p, f"(3 x 5) * max(1, ({p}/pT)^2)") for p in (20, 30)]}
base = sum(a + b for a, b in SIG[g2lib.FROZEN])
fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 8), layout="constrained")
for form, mk in (("linear", "o"), ("squared", "s")):
    for p, name in VARS[form]:
        d = sum(a + b for a, b in SIG[name]) - base
        meets = RULE[name]["verdict"].startswith("meets") or name == g2lib.FROZEN
        a1.plot(p, d, mk, color="#d62728" if form == "linear" else "#9467bd", mfc="#d62728" if (meets and form == "linear") else ("#9467bd" if meets else "none"), ms=13, mew=2)
        a2.plot(p, DATR[name][2], mk, color="#d62728" if form == "linear" else "#9467bd", mfc="#d62728" if (meets and form == "linear") else ("#9467bd" if meets else "none"), ms=13, mew=2)
for ax in (a1, a2):
    ax.axvspan(17, 23, color="gold", alpha=0.35, lw=0)
    ax.set_xlabel("p [GeV] in max(1, p / pT)  (0: fixed windows)")
    ax.set_xlim(-5, 65)
a1.axhline(0, color="gray", lw=1)
a1.set_ylabel(f"disagreements − fixed windows\n(14 simulation samples, {NTOT:,} muons)")
a2.axhline(1.10, ls=":", color="gray")
a2.set_ylabel("N(variant) / N(reference), 3 data pairs")
from matplotlib.lines import Line2D
h = [Line2D([], [], marker="o", ls="", color="#d62728", ms=12, label="(3 × 5) × max(1, p/pT)"),
     Line2D([], [], marker="s", ls="", color="#9467bd", ms=12, label="(3 × 5) × max(1, (p/pT)²)"),
     Line2D([], [], marker="o", ls="", color="gray", mfc="none", mew=2, ms=12, label="fails the signal condition")]
a1.legend(handles=h, loc="upper left", fontsize=16)
L.labels([a1, a2], data=[False, True])
L.save(fig, "nb02_scale_choice")
plt.show()
print(f"{'variant':34s} | disagreements on 14 simulation samples (a + b, pooled) | change | verdict | data N(variant)/N(reference)")
for name in [g2lib.FROZEN] + [n for f in VARS.values() for _, n in f[1:]] + ["3 x 5*max(1, 40/pT)  (y only)", "4 x 8", "5 x 10", "6 x 15", "10 x 20", "20 x 40"]:
    d = sum(a + b for a, b in SIG[name])
    print(f"{name:34s} | {d:4d} | {d - base:+4d} | {RULE[name]['verdict']:40s} | {DATR[name][0]}/{DATR[name][1]} = {DATR[name][2]:.3f}")
"""),
md(r"""**What the figure shows.** On simulation, every pT-scaled variant agrees with the reference to within a few
muons of the fixed windows, out of 13,590 muons. The signal condition of the rule caps the extra disagreements per
sample. p = 20 GeV meets it; every larger constant and the squared forms fail it (printout: the variants listed
under "fails" lose agreement on single samples). On data, a larger constant always brings N closer to the reference
(fewer duplicates kept), from 1.131 for the fixed windows to 1.076 at p = 20 GeV. p = 20 GeV is therefore the
largest constant that meets the signal condition. Among the candidates that meet it, it keeps the fewest muons next
to a PF muon on data: the variant that widens only the y window, which also meets it, gives 570 where p = 20 GeV
gives 551 (full list in the printout above). The wider fixed windows (4 × 8 cm and beyond) fail the signal condition
(last rows of the printout).

An earlier version of the data sum, with only lumi section 616 of the 2024D pair, is printed below; the full pair
replaced it.
"""),
code(r"""lumi616 = {}
block = None
for line in open(os.path.join(L.WINRULE, "win_data_sum_3pairs_lumi616.txt")):
    if line.startswith("own directions"):
        block = "own"; continue
    if line.startswith("reference PF direction"):
        block = None
    if block == "own" and "|" in line and not line.startswith("window"):
        name = line.split("|")[0].strip()
        mm = re.search(r"(\d+)/(\d+) = ([\d.]+)\s*$", line)
        lumi616[name] = (int(mm.group(1)), int(mm.group(2)), float(mm.group(3)))
for name in (g2lib.FROZEN, "(3 x 5) * max(1, 20/pT)", "(3 x 5) * max(1, 30/pT)", "(3 x 5) * max(1, 40/pT)", "(3 x 5) * max(1, 60/pT)"):
    print(f"{name:34s} lumi 616 only: {lumi616[name][0]}/{lumi616[name][1]} = {lumi616[name][2]:.3f} | full pair: {DATR[name][0]}/{DATR[name][1]} = {DATR[name][2]:.3f}")
"""),
md(r"""## 5. The outer directions

The cut compares the directions of the two muons at their outermost muon station (`outerEta`, `outerPhi`). The
reference takes them from the hits: for the DSA muon the state of the track at its outermost hit, for the PF muon
the measured direction of its outer (standalone) track. Our producer takes the momentum direction of the
propagated track at the outermost station layer with valid hits: for the DSA muon its own track, for the PF muon
the global track propagated from the vertex. Both definitions (fixed and pT-scaled windows) use the same
directions.

### How to read the next two figures

Rebuilt minus reference, Δη (top) and Δφ (bottom), for selected DSA muons (first figure) and for good PF muons
(second figure), on the 17 development samples: simulation (left: twelve SIDM signal files and the two TTALPto2Mu
samples) and data (right: 2022D, 2023C, 2024D). The muons are split by abs(η): barrel (below 0.9), overlap (0.9 to
1.2) and endcap (above 1.2). Values beyond ±0.3 are put in the outermost bins; logarithmic axis. Muons without a
direction on either side are left out and counted in the printout.
"""),
code(r"""MU = {t: L.tables(t) for t in L.DEV_ALL}
SIMT, DATT = L.DEV_SIGNAL + L.DEV_TTALP, L.DEV_DATA
REG = (("barrel, abs(η) < 0.9", 0, 0.9, "#1f77b4"), ("overlap, 0.9-1.2", 0.9, 1.2, "#2ca02c"), ("endcap, abs(η) > 1.2", 1.2, 2.5, "#d62728"))
valid = lambda e, p: (e > -4.9) & (p > -4.9) & np.isfinite(e) & np.isfinite(p)

def direction_figure(kind):
    fig, axs = plt.subplots(2, 2, figsize=(16, 13), layout="constrained", sharex=True)
    fig.get_layout_engine().set(h_pad=0.3)
    edges = np.linspace(-0.3, 0.3, 61)
    for j, (g, tags) in enumerate((("simulation", SIMT), ("data", DATT))):
        d = pd.concat([MU[t][0 if kind == "DSA" else 2] for t in tags])
        ok = valid(d.outer_eta_ref, d.outer_phi_ref) & valid(d.outer_eta_def, d.outer_phi_def)
        print(f"{kind}, {g}: {len(d)} muons, without a direction on one side or both {int((~ok).sum())}")
        d = d[ok]
        de = d.outer_eta_def - d.outer_eta_ref
        dp = L.dphi(d.outer_phi_def.values, d.outer_phi_ref.values)
        for i, (v, lab) in enumerate(((de.values, "Δη (rebuilt − reference)"), (dp, "Δφ (rebuilt − reference)"))):
            ax = axs[i, j]
            for name, lo, hi, col in REG:
                m = (d.eta.abs() >= lo) & (d.eta.abs() < hi)
                ax.hist(np.clip(v[m.values], -0.2999, 0.2999), edges, histtype="step", lw=2, color=col, label=f"{name} ({int(m.sum()):,})")
                print(f"   {g} {lab[:2]} {name}: median abs {np.median(np.abs(v[m.values])):.4f}, above 0.05: {100*np.mean(np.abs(v[m.values]) > 0.05):.2f}%")
            ax.set_yscale("log"); L.log_minor(ax)
            ax.set_ylim(0.5, ax.get_ylim()[1] * 50)
            ax.set_ylabel(f"{kind} muons / 0.01")
            if i == 1:
                ax.set_xlabel(lab)
            else:
                ax.set_xlabel(lab)
            ax.legend(loc="upper left", fontsize=14, title=g, title_fontsize=15)
    L.labels(axs.ravel(), data=[False, True, False, True])
    L.save(fig, f"nb02_outer_direction_{kind}")
    plt.show()

direction_figure("DSA")
direction_figure("PF")
"""),
md(r"""**What the figures show.** For the DSA muon both sides describe the same track at its outermost hits, and the
difference is narrow: medians of 0.001 to 0.003 (printout). In the data endcap Δη has a broad tail, 5.2% of the
muons beyond 0.05 against 1.4% in simulation; the study README (section 8) reports this tail per data pair and finds
it smaller on 2023D, the one pair whose reference was made directly from the central AOD. For the PF muon the
difference is wider, medians of 0.005 to 0.009 and 6 to 13% beyond 0.05. The reference measures the direction in
the muon system; our producer extrapolates the global track from the vertex, through the material and field, to the
outermost station. How far that extrapolation drifts depends on the PF
muon's momentum, which the next figure shows.

### How to read the next figure

For good PF muons, the distance dR between the rebuilt and the reference outer direction: its median (circles)
and the fraction above 0.1 (squares, right axis), in bins of the PF muon's pT, simulation (filled) and data (open).
Compare these numbers with the cut value 0.1 of `dR_outer`: a PF muon whose rebuilt outer direction is more than
0.1 off can move `dR_outer` across the cut value on its own.
"""),
code(r"""pf_edges = np.array([5, 6, 7, 8, 10, 12.5, 15, 20, 30, 50, 100, 300])
pfc = np.sqrt(pf_edges[1:] * pf_edges[:-1])
fig, ax = plt.subplots(figsize=(12, 9), layout="constrained")
ax2 = ax.twinx()
PFM = {}
for g, tags, fill in (("simulation", SIMT, True), ("data", DATT, False)):
    d = pd.concat([MU[t][2] for t in tags])
    d = d[valid(d.outer_eta_ref, d.outer_phi_ref) & valid(d.outer_eta_def, d.outer_phi_def)]
    dr = np.hypot(d.outer_eta_def - d.outer_eta_ref, L.dphi(d.outer_phi_def.values, d.outer_phi_ref.values))
    b = np.digitize(d.pt, pf_edges) - 1
    med = [np.median(dr[b == k]) if (b == k).sum() >= 20 else np.nan for k in range(len(pfc))]
    frac = [np.mean(dr[b == k] > 0.1) if (b == k).sum() >= 20 else np.nan for k in range(len(pfc))]
    ax.plot(pfc, med, "o", color="#1f77b4", mfc="#1f77b4" if fill else "none", mew=2, ms=10, label=f"median dR, {g}")
    ax2.plot(pfc, frac, "s", color="#d62728", mfc="#d62728" if fill else "none", mew=2, ms=10, label=f"fraction dR > 0.1, {g}")
    PFM[g] = (dr, d.pt.values)
ax.set_xscale("log"); ax.set_yscale("log"); L.log_minor(ax); L.log_minor(ax, "x")
ax.set_ylim(1e-3, 1); ax2.set_ylim(0, 0.5)
ax.set_xlabel("pT of the good PF muon [GeV]")
ax.set_ylabel("median dR(rebuilt, reference outer direction)", color="#1f77b4")
ax2.set_ylabel("fraction with dR > 0.1", color="#d62728")
h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=15)
L.labels([ax], data=True)   # simulation and data
L.save(fig, "nb02_pf_outer_vs_pt")
plt.show()
for g, (dr, pt) in PFM.items():
    for lo, hi in ((5, 10), (10, 1e9)):
        m = (pt >= lo) & (pt < hi)
        print(f"{g}, PF pT {lo}-{hi if hi < 1e8 else 'inf'} GeV: {int(m.sum())} muons, median dR {np.median(dr[m]):.4f}, above 0.1: {100*np.mean(dr[m] > 0.1):.2f}%")
"""),
md(r"""**What the figure shows.** Above 20 GeV the median distance is below 0.012 and 1 to 2% of the PF muons
(simulation; below 1% in data) are more than 0.1 away. Below 10 GeV the median grows to 0.04 to 0.1 and about a
quarter of the PF muons are more than 0.1 away (24% in simulation, 25% in data between 5 and 10 GeV; printout). How
much of the remaining differences of notebook 03 this accounts for depends on the sample. For the muons that the
reference removes and the pT-scaled windows keep, `frozen_test/results/discordant_muons/cause_split.txt` records
which of the reference's inputs, put in place of the rebuilt ones, restore the reference's decision: on 2022F data
76 muons, of which the shared count alone restores 36, the outer directions alone 25 and either of the two 15; on
2023D 36 muons (9, 20, 7); on 2024I 9 muons (2, 7, 0). On TTALPto2Mu (fixed windows, which take the same decisions
there) all 7 are restored by the directions alone, and the PF muon that removes the DSA muon in the reference is
below 10 GeV for none of them. Notebook 03 draws this split. The study README names a measured outer direction of
the PF muon as the most promising change for a better definition; that would be a third definition, with its own
test.
"""),
md(r"""## Checks against the committed files

- `validation/round2.md`, section d: the abs(dx) quantiles (50, 90, 95, 99%) of the DSA muon's own segments, per
  subdetector and station, on `S1` and `s2a` (files made from AOD, selected DSA muons, live matches), recomputed
  from the rows
  used above; and `validation/round3_diagnostics.md`: "isRef rows, S1 + s2a: 0 of 17491".
- Controls of the segment tables: the stored flag of the fixed windows equals the window applied to dx, dy; the
  chambers with an `isRef` segment per (DSA muon, PF muon) equal the reference's stored count; the chambers inside
  the fixed window equal the stored count of the fixed windows.
- The window-rule numbers drawn in section 4, and the text of `frozen_test/README.md` ("551 against 512 in the
  reference, 570 for the y-only form, 579 for the fixed windows").
- `frozen_test/results/report_dev_all.txt`: for each of the 17 development samples and both definitions, the
  selected muons, the two kinds of disagreement, the agreement and N (`G3f` in the report), recomputed from the
  tables of
  section 5 (the same joins as the report).
- `frozen_test/results/discordant_muons/pf_outer_medians.txt`: the PF outer-direction numbers of the two
  development data pairs it holds (`Muon_2022D`, `Muon0_2023C`).
"""),
code(r"""# round2 d: abs(dx) quantiles of own segments
r2 = open(os.path.join(L.STUDY, "validation", "round2.md")).read()
blk = r2[r2.index("|dx| (cm) quantiles"):]
own = pd.concat([SEG[t][0] for t in ("S1", "s2a")])
own = own[own.sel & own.live & (own.isRef == 1)]
assert len(own) == 17491 and "0 of 17491" in open(os.path.join(L.STUDY, "validation", "round3_diagnostics.md")).read()
for sname, sd in (("DT", 1), ("CSC", 2)):
    line = [l for l in blk.splitlines() if l.startswith(f"| {sname} |")][0]
    cells = [c.strip() for c in line.split("|")[2:6]]
    for st, cell in zip((1, 2, 3, 4), cells):
        want = [float(v) for v in cell.split("/")]
        v = own[(own.subdet == sd) & (own.station == st) & own.xt].dx.abs()
        got = np.quantile(v, [0.5, 0.9, 0.95, 0.99])
        for w, x in zip(want, got):
            dec = len(str(w).split(".")[1]) if "." in str(w) else 0
            assert abs(round(x, dec) - w) < 1e-9 or abs(x - w) <= 0.5 * 10 ** (-dec) + 1e-9, (sname, st, want, got)
    print(f"round2.md d, {sname}: quantiles reproduced", cells)
# controls of the segment tables
for t in L.SEG_TAGS:
    r, p = SEG[t]
    assert int((r.shared_G != r.pass_G).sum()) == 0
    assert int((p.n_ref_all != p.stored_ref_).sum()) == 0 and int((p.n_G_all != p.stored_G_).sum()) == 0
print("segment tables: stored fixed-window flags, reference counts and fixed-window counts reproduced for", L.SEG_TAGS)
assert chk["events_row_count_differs"] == 0 and chk["shared_differ"] == 0 and chk["rawId_differ"] == 0
# window rule
ft = " ".join(open(os.path.join(L.FROZEN, "README.md")).read().split())   # line breaks as spaces
assert "551 against 512 in the reference, 570 for the y-only form, 579 for the fixed windows" in ft
assert DATR["(3 x 5) * max(1, 20/pT)"][:2] == (551, 512) and DATR[g2lib.FROZEN][:2] == (579, 512)
assert DATR["3 x 5*max(1, 40/pT)  (y only)"][:2] == (570, 512)
assert RULE["(3 x 5) * max(1, 20/pT)"]["verdict"] == "meets 2" and RULE["(3 x 5) * max(1, 20/pT)"]["net"] == -3
for name in RULE:   # the pooled net of win_rule equals the sum of the cells of succ_sum (same 14 samples)
    if name in SIG:
        assert sum(a + b for a, b in SIG[name]) - base == RULE[name]["net"], name
print("window rule: plotted values equal the files; README numbers 551, 570, 579 against 512 reproduced")
# report_dev_all
rep = L.parse_report(os.path.join(L.RESULTS, "report_dev_all.txt"))
nchk = 0
for (grp, tag, x), v in rep.items():
    if tag == "POOLED":
        continue
    c = L.counts(MU[tag][0], x)
    assert (c["n"], c["a"], c["b"], c["kk"] + c["rr"], c["Nref"], c["NX"]) == (v["n"], v["a"], v["b"], v["agree"], v["Nref"], v["NX"]), (tag, x, c, v)
    nchk += 1
print("report_dev_all.txt: counts reproduced for", nchk, "rows (17 samples x 2 definitions)")
# pf_outer_medians
pom = open(os.path.join(L.RESULTS, "discordant_muons", "pf_outer_medians.txt")).read()
for t in ("Muon_2022D", "Muon0_2023C"):
    d = MU[t][2]
    d = d[valid(d.outer_eta_ref, d.outer_phi_ref) & valid(d.outer_eta_def, d.outer_phi_def)]
    dr = np.hypot(d.outer_eta_def - d.outer_eta_ref, L.dphi(d.outer_phi_def.values, d.outer_phi_ref.values))
    parts = []
    for m in ((d.pt < 10).values, (d.pt >= 10).values):
        parts.append(f"{int(m.sum())}, {np.median(dr[m]):.4f}, {np.mean(dr[m] > 0.1):.4f}")
    line = [l for l in pom.splitlines() if l.startswith(t + " |")][0]
    assert f"| {len(d)} |" in line and parts[0] in line and parts[1] in line, (t, len(d), parts, line)
    print(f"pf_outer_medians.txt {t}: {len(d)} PF muons, {parts} reproduced")
print("all checks passed")
"""),
]

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "02_rebuilt_cross_cleaning.ipynb")
nbf.write(nb, out)
print("wrote", out)
