"""Builder of 04_beyond_the_test.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 04_beyond_the_test.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root."""
import os

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
_readme = open(os.path.join(os.path.dirname(HERE), "README.md")).read()
_i = _readme.index("- The MET filters in Run 3.")
BULLET = _readme[_i + 2:_readme.index("\n- ", _i)]
QUOTE = "\n".join("> " + l.strip() for l in BULLET.splitlines())
import sys
sys.path.insert(0, HERE)
import nb_lib as KL   # the sample key
KEY_POINTS = KL.key_markdown(list("abcdefgh"))
md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell

cells = [
md(r"""# 04. Beyond the test: further signal, the selection on main, the MET filters

**Question.** What was measured after the test, for information, and does it change the results of notebook 03?

**Terms.**

- *Reference*: the cross-cleaning columns computed from AOD, where the hits of the DSA tracks exist (here the
  EXONanoAOD of the same production job). *Rebuilt*: the same columns computed from MiniAOD by our producer (the
  CMSSW package in `cmssw/`).
- *Fixed windows* (3 cm by 5 cm) and *pT-scaled windows* (the same × max(1, 20 GeV / pT), so wider only for DSA
  muons below 20 GeV): the two rebuilt definitions; the pT-scaled windows are the one proposed.
- *The test* (notebook 03): the comparison on files not used to choose the definition, with the definition and the
  evaluation code committed before those files were read.
- *Selected* DSA muon: as in notebook 01. *Agreement*: the fraction of selected DSA muons on which the rebuilt cut
  takes the reference's decision.
- *Point*: one signal sample (channel, m(Bs), m(Zd), cτ). *Triggered*: passing one of the four trigger paths of the
  cut `pass triggers`.

Three measurements were made after the test. None of them enters the choice of the definition:

1. **Further signal events.** The condor jobs of our private signal production had not finished when the test was
   made. They finished later: 52 files ("chunks") with 22,400 events at eight 2024 signal points. How they would be
   read, and what was expected, was written down before any chunk was opened (`frozen_test/README.md`, last
   section). They were read with the 13 files of evaluation code as committed for the test, each chunk against the
   EXONanoAOD of the same production job.
2. **The selection on main.** The processor comparison of the test (reference columns, fixed windows, pT-scaled
   windows, on the same events) was repeated with the `sidm` package of the main branch at commit 727bca88. Its
   selection differs from that of the test; among other changes it adds the cut `pass flags` (ten MET-filter flags)
   to the base selection (`selection_on_main/`).
3. **The MET-filter flags.** How often each of those ten flags fails on the signal, in 2024 and, for comparison, on
   the 2018 signal ntuples of the same ten samples.

All three are simulation.
"""),
code(r"""import os, sys, re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.getcwd())
import nb_lib as L
L.set_style()
OOS_DIR = os.path.join(L.FROZEN, "out_of_sample")
SOM = os.path.join(L.STUDY, "selection_on_main")
FT = " ".join(open(os.path.join(L.FROZEN, "README.md")).read().split())
README = " ".join(open(os.path.join(L.STUDY, "README.md")).read().split())
"""),
md(r"""## 1. Agreement on the further signal events

### How to read the next figure

Per signal point (the chunks of a point added together) and for all 22,400 events, the fraction of selected DSA
muons on which the rebuilt cut takes the reference's decision, fixed windows (blue) and pT-scaled windows (red),
with 95% Clopper-Pearson intervals, from `frozen_test/out_of_sample/report_oos_pooled.txt`. The dashed line is the
99% that the agreement requirement of the test asks for, the dotted line its 95% fail line. The points are labelled
a to h, as the groups of `frozen_test/out_of_sample/`; the same labels are used for these points in every figure of
this notebook:

""" + KEY_POINTS + r"""
"""),
code(r"""OOS = L.parse_report(os.path.join(OOS_DIR, "report_oos_pooled.txt"))
# the table of the last section of frozen_test/README.md: one row per point, in the order of groups a to h
tab = open(os.path.join(L.FROZEN, "README.md")).read()
tab = tab[tab.index("| channel, m_XX, m_Zd [GeV], ctau [mm]"):]
ROWS = [[c.strip() for c in l.strip("|").split("|")] for l in tab.splitlines()[2:11]]
GROUPS = list("abcdefgh")
POINT = {}
for g, r in zip(GROUPS, ROWS[:8]):
    assert int(r[2].replace(",", "")) == OOS[(g, "POOLED", "G")]["n"], (g, r)   # the row of this group: same selected muons
    POINT[g] = r[0]
fig, ax = plt.subplots(figsize=(16, 8.5), layout="constrained")
names = GROUPS + ["all"]
for i, g in enumerate(names):
    for x, off in (("G", -0.15), ("G2", 0.15)):
        r = OOS[(g, "POOLED", x)]
        v = 100 * r["agree"] / r["n"]
        ax.errorbar(i + off, v, yerr=[[v - r["lo"]], [r["hi"] - v]], fmt="o", ms=10, color=L.COLORS[x], label=L.DEFS[x] if i == 0 else None)
ax.axhline(99, ls="--", color="green"); ax.axhline(95, ls=":", color="red")
ax.set_xticks(range(len(names)), GROUPS + ["all"], fontsize=20)
ax.set_ylim(94.5, 100.4); ax.set_ylabel("same decision as the reference [%]")
h_, l_ = ax.get_legend_handles_labels()
ax.legend(h_ + [Line2D([], [], ls="--", color="green"), Line2D([], [], ls=":", color="red")],
          l_ + ["test requirement: at least 99%", "test fail line: below 95%"], loc="center right", fontsize=16)
L.labels([ax], data=False)
L.save(fig, "nb04_oos_agreement")
plt.show()
for g in names:
    s = OOS[(g, "POOLED", "G2")]; f = OOS[(g, "POOLED", "G")]
    print(f"{g:3s} {POINT.get(g, 'all points'):32s} scaled {s['agree']}/{s['n']} = {100*s['agree']/s['n']:.2f}% [{s['lo']:.2f}, {s['hi']:.2f}]  fixed {f['agree']}/{f['n']}")
"""),
md(r"""**What it shows.** At every point the agreement is above 99% for both definitions, between 99.48% and 99.85%.
Over all 22,400 events it is 24,730 of 24,813 selected DSA muons (99.67%) with the pT-scaled windows and 24,729 with
the fixed ones. The two definitions differ most at the fourth point (4mu, 1000 GeV, 1.2 GeV, 0.96 mm: 4,813 against
4,811 muons in agreement) and by one muon at three other points (printout). The README notes that the two
definitions take different decisions on 13 of the 24,813 muons, all kept by the fixed and removed by the pT-scaled
windows.

### How to read the next figure

The same agreement in bins of the generated transverse decay length Lxy of the muon each DSA muon is matched to,
all eight points added together (`out_of_sample/oos_lxy_bins.txt`, bins as in `truth_g3d.py`; muons without a
generator match are in no bin). Bins with at least 20 muons; the y range starts below the lowest interval.
"""),
code(r"""def parse_oos_lxy(path):
    out, x, name = {}, None, None
    for line in open(path):
        if line.startswith("====="):
            x = "G" if "(G)" in line else "G2"
        elif re.match(r"^(\w+) \(\d+ chunks\)", line):
            name = line.split()[0]
        elif "Lxy" in line and "|" in line:
            mm = re.match(r"\s+Lxy\s+(\S+) cm \| muons\s+(\d+) \| discordant\s+(\d+)", line)
            out.setdefault((x, name), []).append((mm.group(1), int(mm.group(2)), int(mm.group(3))))
    return out
LB = parse_oos_lxy(os.path.join(OOS_DIR, "oos_lxy_bins.txt"))
fig, ax = plt.subplots(figsize=(13, 8), layout="constrained")
lowest = 100
for x, sh in (("G", 0.94), ("G2", 1.06)):
    rows = LB[(x, "all")]
    lo_e = np.array([float(r[0].split("-")[0]) for r in rows]); hi_e = np.array([float(r[0].split("-")[1]) for r in rows])
    n = np.array([r[1] for r in rows]); k = n - np.array([r[2] for r in rows])
    use = n >= 20
    p, lo, hi = L.cp(k[use], n[use])
    c = np.sqrt(np.maximum(lo_e[use], 0.03) * hi_e[use])
    ax.errorbar(c * sh, 100 * p, yerr=[100 * (p - lo), 100 * (hi - p)], fmt="o", ms=9, color=L.COLORS[x], label=L.DEFS[x])
    lowest = min(lowest, 100 * lo.min())
    print(L.DEFS[x], "; ".join(f"{r[0]} cm: {r[1] - r[2]}/{r[1]}" for r in rows))
ax.axhline(99, ls="--", color="green")
ax.set_xscale("log"); L.log_minor(ax, "x")
ax.set_ylim(np.floor(lowest) - 0.5, 100.3)
ax.set_xlabel("generated Lxy of the matched muon [cm]"); ax.set_ylabel("same decision as the reference [%]")
h_, l_ = ax.get_legend_handles_labels()
h_.append(Line2D([], [], ls="--", color="green")); l_.append("99%: the agreement requirement of the test")
ax.legend(h_, l_, loc="center", bbox_to_anchor=(0.45, 0.42), fontsize=16, title="8 points, 22,400 events", title_fontsize=16)
L.labels([ax], data=False)
L.save(fig, "nb04_oos_agreement_lxy")
plt.show()
"""),
md(r"""**What it shows.** In every Lxy bin the agreement is above 99% (printout), from prompt muons to decays beyond
3 m. The requirement of the test also asked for 98% in every bin with more than 500 muons of one point;
`frozen_test/README.md` states that every such bin agrees at 99.3% or better.

## 2. Yields with the selection on main

The processor of the main branch at commit 727bca88 was run on the same 57 files (the five test files and the 52
chunks) with the three sets of columns. The `sidm` package carried only the three changes that any Run 3 ntuple
needs (`selection_on_main/README.md`).

### How to read the next figure

Events selected in the 4mu (left) and 2mu2e (right) channels per point, reference (grey), fixed windows (blue)
and pT-scaled windows (red): filled bars with the selection on main, open markers with the selection of the test
(the "old selection" columns of `selection_on_main/README.md`). Raw counts, simulation. The points are labelled as
in the key of section 1.
"""),
code(r"""def parse_yields(path):
    out = {}
    blk = open(path).read().split("== per group")[1]
    for line in blk.splitlines():
        mm = re.match(r"^(\w+)\s+(\d+) \|\s+(\d+)\s+(\d+)\s+(\d+) \|\s+(\d+)\s+(\d+)\s+(\d+)", line)
        if mm:
            v = [int(x) for x in mm.groups()[1:]]
            out[mm.group(1)] = dict(events=v[0], m4=v[1:4], e2=v[4:7])
    return out
YM = parse_yields(os.path.join(SOM, "yields.txt"))
# old selection: the README table of selection_on_main (sums of the stored cutflows of the earlier runs)
som = open(os.path.join(SOM, "README.md")).read()
YO = {}
for line in som.splitlines():
    mm = re.match(r"^\| (\w[\w ]*?) \| (\d+) \| (\d+) \| ([\d /]+) \| ([\d /]+) \| ([\d /]+) \| ([\d /]+) \|", line)
    if mm:
        key = {"test samples": "test_samples", "condor chunks": "condor_chunks"}.get(mm.group(1), mm.group(1))
        YO[key] = dict(m4_new=[int(v) for v in mm.group(4).split("/")], e2_new=[int(v) for v in mm.group(5).split("/")],
                       m4=[int(v) for v in mm.group(6).split("/")], e2=[int(v) for v in mm.group(7).split("/")])
PG = ["Oa", "Ob", "Oc", "Od", "Oe", "Of", "Og", "Oh"]
fig, axs = plt.subplots(1, 2, figsize=(18, 8.5), layout="constrained")
cols = ["#bdbdbd", L.COLORS["G"], L.COLORS["G2"]]
for ax, ch, chname in ((axs[0], "m4", "4mu"), (axs[1], "e2", "2mu2e")):
    for i, g in enumerate(PG):
        for k in range(3):
            ax.bar(i + (k - 1) * 0.27, YM[g][ch][k], 0.26, color=cols[k], label=["reference", "fixed windows", "pT-scaled windows"][k] if i == 0 else None)
            ax.plot(i + (k - 1) * 0.27, YO[g][ch][k], "o", mfc="none", mec="black", ms=8, mew=1.5, label="selection of the test" if (i == 0 and k == 0) else None)
    ax.set_xticks(range(len(PG)), [g[1] for g in PG], fontsize=20)
    ax.set_xlabel("signal point (key in section 1)", fontsize=18)
    ax.set_ylabel(f"selected events, {chname}")
    ax.set_ylim(0, max(max(YO[g][ch]) for g in PG) * 1.3)
axs[0].legend(loc="upper left", fontsize=15)
L.labels(axs, data=False)
L.save(fig, "nb04_yields_main")
plt.show()
for g in PG + ["test_samples", "condor_chunks"]:
    print(f"{g:14s} main: 4mu {YM[g]['m4']}, 2mu2e {YM[g]['e2']} | test selection: 4mu {YO[g]['m4']}, 2mu2e {YO[g]['e2']}  (reference, fixed, scaled)")
"""),
md(r"""**What it shows.** With either selection the three sets of columns give nearly the same yields at every point.
Summed over the 52 chunks the selection on main selects 686 (reference), 679 (fixed windows) and 677 (pT-scaled
windows) events in 4mu and 182 in 2mu2e with all three; the selection of the test gave 865, 860, 858 and 149. Most
of the difference between the columns is at the fourth point (4mu, 1000 GeV, 1.2 GeV, 0.96 mm: 403, 398, 396). The
selection on main selects fewer 4mu events and more 2mu2e events than that of the test; how much of that each
change of the selection accounts for was not traced (study README, section 8).

### How to read the next figure

The cutflow of the selection on main summed over the 52 chunks (`selection_on_main/cutflows/condor_chunks.txt`):
events after each step for the reference (bars), fixed and pT-scaled windows (markers); lower panel: rebuilt minus
reference, in events. The base steps are common to both channels; the last two bars are the 4mu and 2mu2e channels.
"""),
code(r"""def parse_cf_table(path):
    out, ch = {}, None
    for line in open(path):
        if line.startswith("== "):
            ch = line[3:].strip(); out[ch] = []
        elif ch and re.search(r"\s(\d+)\s+(\d+)\s+(\d+)\s*$", line) and not line.strip().startswith("ref"):
            mm = re.match(r"^\s+(.*?)\s+(\d+)\s+(\d+)\s+(\d+)\s*$", line)
            out[ch].append((mm.group(1), [int(mm.group(k)) for k in (2, 3, 4)]))
    return out
CFC = parse_cf_table(os.path.join(SOM, "cutflows", "condor_chunks.txt"))
short = {"None": "all", "pass triggers": "trigger", "PV filter": "PV", "pass flags": "MET flags",
         ">=2 muons (pf or dsa) pT > 26 GeV": "2 μ, pT > 26", "all cosAlpha(mu, mu) > -0.99": "cos α", ">=2 LJs": "≥ 2 LJs"}
steps = CFC["base"] + [CFC["4mu"][-1], CFC["2mu2e"][-1]]
fig = plt.figure(figsize=(14, 10), layout="constrained")
gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.2])
ax = fig.add_subplot(gs[0]); axd = fig.add_subplot(gs[1], sharex=ax)
xs = np.arange(len(steps))
ax.bar(xs, [v[0] for _, v in steps], color="#cccccc", label="reference")
for k, (x, off) in enumerate((("G", -0.15), ("G2", 0.15)), start=1):
    ax.plot(xs + off, [v[k] for _, v in steps], "o", color=L.COLORS[x], ms=8, label=L.DEFS[x])
    axd.plot(xs + off, [v[k] - v[0] for _, v in steps], "o", color=L.COLORS[x], ms=9)
ax.set_yscale("log"); L.log_minor(ax); ax.set_ylim(100, 1e5)
ax.tick_params(labelbottom=False)
ax.set_ylabel("events (raw)")
ax.legend(loc="upper right", fontsize=16, title="52 chunks, 22,400 events, selection on main", title_fontsize=15)
axd.axhline(0, color="gray", lw=1); axd.set_ylim(-11, 5)
axd.set_ylabel("rebuilt −\nreference", fontsize=16)
axd.set_xticks(xs, [short.get(s, s) for s, _ in steps], rotation=45, ha="right", fontsize=15)
L.labels([ax], data=False)
L.save(fig, "nb04_cutflow_main")
plt.show()
for s, v in steps:
    print(f"{s:40s} {v[0]:6d} {v[1]:6d} {v[2]:6d}")
"""),
md(r"""**What it shows.** The three sets of columns pass the same events up to and including the MET flags (9,650 of
22,400; the flags remove 873 of the 10,523 triggered events). The DSA cross-cleaning enters the muon counting from
the next step on: one event fewer passes the pT step and two fewer the cos α step with the rebuilt columns, three
more reach two lepton jets (3,362 against 3,359), and 7 (fixed) and 9 (pT-scaled) fewer end in the 4mu channel.

## 3. The MET-filter flags on signal

The cut `pass flags` of main (`sidm/definitions/cuts.py`) requires ten flags in every year: `goodVertices`,
`globalSuperTightHalo2016Filter`, `HBHENoiseFilter`, `HBHENoiseIsoFilter`, `EcalDeadCellTriggerPrimitiveFilter`,
`BadPFMuonFilter`, `BadPFMuonDzFilter`, `eeBadScFilter`, `ecalBadCalibFilter`, `hfNoisyHitsFilter`. The counts below
are per sample, over the events that pass the trigger cut: in the 57 reference files of 2024 (EXONanoAOD of our
private signal production) and in the 484 files of the 2018 signal ntuples (LLPNanoAOD) that the analysis
configuration names for the same ten samples (`selection_on_main/flags_2024_by_sample.txt`,
`flags_2018_by_sample.txt`).

### How to read the next figure

For each sample, the percentage of triggered events that fail `BadPFMuonDzFilter` (left) and `HBHENoiseIsoFilter`
(right), 2018 (open squares) and 2024 (filled circles), with 95% Clopper-Pearson intervals. The 2018 points are
13 TeV, the 2024 points 13.6 TeV simulation. The ten samples are the same signal points in both years; a to h as in
section 1, and two more:

""" + KL.key_markdown(["TA", "TB"]) + r"""
"""),
code(r"""FLAGS = ["goodVertices", "globalSuperTightHalo2016Filter", "HBHENoiseFilter", "HBHENoiseIsoFilter", "EcalDeadCellTriggerPrimitiveFilter",
         "BadPFMuonFilter", "BadPFMuonDzFilter", "eeBadScFilter", "ecalBadCalibFilter", "hfNoisyHitsFilter"]
def parse_flags(path):
    text = open(path).read()
    trig = text[text.index("== events passing the trigger cut: events"):]
    ev = {}
    for line in trig.split("\n== ")[0].splitlines()[1:]:
        mm = re.match(r"^\s+(\S+)\s+files\s+(\d+)\s+(\d+) \|\s+(\d+)", line)
        if mm:
            ev[mm.group(1)] = (int(mm.group(3)), int(mm.group(4)))
    per = {}
    blk = text[text.index("== events passing the trigger cut, events failing each flag"):]
    for line in blk.splitlines()[1:]:
        mm = re.match(r"^\s+(\S+)((?:\s+\d+){10})\s*$", line)
        if not mm:
            break
        per[mm.group(1)] = dict(zip(FLAGS, [int(v) for v in mm.group(2).split()]))
    return ev, per
EV18, F18 = parse_flags(os.path.join(SOM, "flags_2018_by_sample.txt"))
EV24, F24 = parse_flags(os.path.join(SOM, "flags_2024_by_sample.txt"))
SAMP = [s for s in EV24 if s != "sum"]
fig, axs = plt.subplots(1, 2, figsize=(18, 9), layout="constrained", sharey=False)
for ax, flag in zip(axs, ("BadPFMuonDzFilter", "HBHENoiseIsoFilter")):
    for yr, EV, F, mk, off in (("2018 (13 TeV)", EV18, F18, "s", -0.15), ("2024 (13.6 TeV)", EV24, F24, "o", 0.15)):
        k = np.array([F[s][flag] for s in SAMP]); n = np.array([EV[s][0] for s in SAMP])
        p, lo, hi = L.cp(k, n)
        ax.errorbar(np.arange(len(SAMP)) + off, 100 * p, yerr=[100 * (p - lo), 100 * (hi - p)], fmt=mk, ms=9,
                    mfc="none" if yr.startswith("2018") else "#d62728", color="black" if yr.startswith("2018") else "#d62728", mew=1.8, label=yr)
    ax.set_xticks(range(len(SAMP)), [L.SAMPLE_TAG_2024[s] for s in SAMP], fontsize=20)
    ax.set_xlabel("signal point (key above)", fontsize=18)
    ax.set_ylabel(f"triggered events failing {flag} [%]", fontsize=18)
    ax.set_ylim(-0.7, 22)   # points at 0 stay whole
    ax.legend(loc="upper right", fontsize=16)
L.labels(axs, data=False, com="13 TeV and 13.6 TeV")
L.save(fig, "nb04_met_flags_by_sample")
plt.show()
for yr, EV, F in (("2018", EV18, F18), ("2024", EV24, F24)):
    n = EV["sum"][0]
    print(f"{yr}: triggered events {n}; fail BadPFMuonDzFilter {F['sum']['BadPFMuonDzFilter']} ({100*F['sum']['BadPFMuonDzFilter']/n:.2f}%), "
          f"HBHENoiseIsoFilter {F['sum']['HBHENoiseIsoFilter']} ({100*F['sum']['HBHENoiseIsoFilter']/n:.2f}%)")
for s in SAMP:
    print(f"  {s:30s} 2018 BadPFMuonDz {F18[s]['BadPFMuonDzFilter']}/{EV18[s][0]}, HBHENoiseIso {F18[s]['HBHENoiseIsoFilter']}/{EV18[s][0]} | "
          f"2024 BadPFMuonDz {F24[s]['BadPFMuonDzFilter']}/{EV24[s][0]}, HBHENoiseIso {F24[s]['HBHENoiseIsoFilter']}/{EV24[s][0]}")
"""),
md(r"""**What it shows.** `BadPFMuonDzFilter` fails at a similar rate in the two years: 8.33% of the 782,518
triggered 2018 events and 8.49% of the 11,309 triggered 2024 events, between 1.7% and 14% per sample. It is not
specific to Run 3 or to ntuples made from MiniAOD: the 2024 files read here are EXONanoAOD. `HBHENoiseIsoFilter`
fails only in 2018: for 13.76% and 16.70% of the triggered events of the two displaced 2mu2e samples
(`2Mu2E_1000GeV_0p25GeV_2p0mm`, `2Mu2E_500GeV_1p2GeV_19p0mm`) and for 0.3 to 2.6% elsewhere; no event of the
2024 files fails it.

### How to read the next figure

All ten flags, summed over the ten samples: the percentage of triggered events that fail each, 2018 and 2024, on a
logarithmic axis. A flag with no failing event is drawn at the bottom edge and marked "0".
"""),
code(r"""fig, ax = plt.subplots(figsize=(16, 8.5), layout="constrained")
xs = np.arange(len(FLAGS))
for yr, EV, F, col, off in (("2018 (13 TeV)", EV18, F18, "#969696", -0.2), ("2024 (13.6 TeV)", EV24, F24, "#d62728", 0.2)):
    n = EV["sum"][0]
    v = np.array([100 * F["sum"][f] / n for f in FLAGS])
    ax.bar(xs + off, np.where(v > 0, v, 1e-4), 0.38, color=col, label=f"{yr}, {n:,} triggered events")
    for x, val, f in zip(xs + off, v, FLAGS):
        ax.text(x, max(val, 1.2e-3) * 1.2, f"{F['sum'][f]}" if val > 0 else "0", ha="center", fontsize=12, rotation=90, va="bottom")
ax.set_yscale("log"); L.log_minor(ax); ax.set_ylim(5e-4, 100)
ax.set_xticks(xs, FLAGS, rotation=40, ha="right", fontsize=14)
ax.set_ylabel("triggered events failing the flag [%]")
ax.legend(loc="upper left", fontsize=16)
L.labels([ax], data=False, com="13 TeV and 13.6 TeV")
L.save(fig, "nb04_met_flags_all")
plt.show()
"""),
md(r"""**What it shows.** Besides `BadPFMuonDzFilter` and, in 2018, `HBHENoiseIsoFilter`, only `BadPFMuonFilter`
fails for a sizeable fraction (23,929 of 782,518 in 2018, 324 of 11,309 in 2024). Of all 22,400 events of the
2024 chunks, triggered or not, 389 fail it, each of them together with another flag (`selection_on_main/README.md`).
The others fail for a few events per ten thousand or for none. The numbers above the bars are event counts.

## 4. The MET-filter list in Run 3

Quoted from the study README, section 8:

""" + QUOTE + r"""

On the 2024 signal read here, dropping the two HBHE flags would change no count (they fail for no event). The
choice matters for data, and for displaced signal if `HBHENoiseIsoFilter` behaves there as it did in 2018.

## Checks against the committed files

- `frozen_test/out_of_sample/report_oos_pooled.txt` (agreement per point and pooled) against the table of the last
  section of `frozen_test/README.md` and the study README (24,730 and 24,729 of 24,813, 13 muons differing).
- `frozen_test/out_of_sample/oos_lxy_bins.txt`: the bins drawn, their sum equal to the matched muons of the file.
- `selection_on_main/yields.txt` and `cutflows/condor_chunks.txt` against the table of `selection_on_main/README.md`
  and the study README (686, 679, 677, 182; 865, 860, 858, 149; 9,650; 873 of 10,523).
- `selection_on_main/flags_*_by_sample.txt` against the table of `selection_on_main/README.md`, the sums, and the
  study README statements (8.3% and 8.5%; 14 and 17%).
- The quoted README paragraph and the ten flags of `pass flags` in `sidm/definitions/cuts.py`.
"""),
code(f"BULLET = {BULLET!r}\n" + r"""# further signal events, read after the test
tot = [r for r in ROWS if r[0] == "all"][0]
assert tot[2] == "24,813" and tot[3].startswith("24,729") and tot[4].startswith("24,730")
assert (OOS[("all", "POOLED", "G2")]["agree"], OOS[("all", "POOLED", "G")]["agree"], OOS[("all", "POOLED", "G")]["n"]) == (24730, 24729, 24813)
for g, r in zip(GROUPS, ROWS[:8]):
    for x, col in (("G", 3), ("G2", 4)):
        assert r[col].startswith(f"{OOS[(g, 'POOLED', x)]['agree']:,}"), (g, x, r[col])
assert "24,730 of 24,813 selected DSA muons (99.67%" in README
assert "The two definitions differ on 13 of the 24,813 muons" in FT
for x in ("G", "G2"):
    hdr = [l for l in open(os.path.join(OOS_DIR, "oos_lxy_bins.txt")) if l.startswith("all (52 chunks)")]
    matched = [int(re.search(r"matched (\d+)", l).group(1)) for l in hdr]
    assert sum(r[1] for r in LB[(x, "all")]) == matched[0] == matched[1]
print("out of sample: per-point and pooled agreement as in report_oos_pooled.txt, frozen_test/README.md and the study README")
# yields and cutflow
for g in PG + ["test_samples", "condor_chunks"]:
    assert YM[g]["m4"] == YO[g]["m4_new"] and YM[g]["e2"] == YO[g]["e2_new"], g
assert YM["condor_chunks"]["m4"] == [686, 679, 677] and YM["condor_chunks"]["e2"] == [182, 182, 182]
assert YO["condor_chunks"]["m4"] == [865, 860, 858] and YO["condor_chunks"]["e2"] == [149, 149, 149]
assert "677 against 686 and 182 against 182" in README
base = dict(CFC["base"])
assert base["pass flags"] == [9650] * 3 and base["pass triggers"] == [10523] * 3 and base[">=2 LJs"] == [3359, 3362, 3362]
assert dict(CFC["4mu"])["4mu"] == [686, 679, 677] and dict(CFC["2mu2e"])["2mu2e"] == [182, 182, 182]
som_flat = " ".join(som.split())
assert "it removes 873 of 10523 events of the condor chunks" in som_flat and 10523 - 9650 == 873
print("selection of main: yields.txt, the cutflow and selection_on_main/README.md agree (686/679/677, 182; 9,650; 873 of 10,523)")
# flags
for yr, EV, F in (("2018", EV18, F18), ("2024", EV24, F24)):
    assert EV["sum"][0] == sum(EV[s][0] for s in SAMP)
    for f in FLAGS:
        assert F["sum"][f] == sum(F[s][f] for s in SAMP), (yr, f)
rows = [l for l in som.splitlines() if l.startswith("| `") and "GeV" in l]
for l in rows:
    c = [x.strip() for x in l.strip("|").split("|")]
    s = c[0].strip("`")
    want = (int(c[1]), int(c[2].split()[0]), int(c[3].split()[0]), int(c[4]), int(c[5].split()[0]), int(c[6].split()[0]))
    got = (EV18[s][0], F18[s]["BadPFMuonDzFilter"], F18[s]["HBHENoiseIsoFilter"], EV24[s][0], F24[s]["BadPFMuonDzFilter"], F24[s]["HBHENoiseIsoFilter"])
    assert want == got, (s, want, got)
assert (EV18["sum"][0], F18["sum"]["BadPFMuonDzFilter"], F18["sum"]["HBHENoiseIsoFilter"]) == (782518, 65170, 12948)
assert (EV24["sum"][0], F24["sum"]["BadPFMuonDzFilter"], F24["sum"]["HBHENoiseIsoFilter"]) == (11309, 960, 0)
assert (F18["sum"]["BadPFMuonFilter"], F24["sum"]["BadPFMuonFilter"]) == (23929, 324)
assert "389 fail `BadPFMuonFilter` (none of them that flag alone)" in som_flat
assert round(100 * 619 / 4497, 2) == 13.76 and round(100 * 4342 / 26002, 2) == 16.70
assert "that flag fails for 8.3% of the triggered events, against 8.5% here" in README
assert "for 14 and 17% of the triggered events of the two displaced 2mu2e samples" in README
print("MET flags: per-sample counts equal the table of selection_on_main/README.md; sums; README statements")
# quoted paragraph and the cut
assert " ".join(BULLET.split()) in README
for s in ("The cut `pass flags` applies the same ten flags in every year.", "it does not require `HBHENoiseFilter` and `HBHENoiseIsoFilter` in Run 3",
          "it asks for a special treatment of `ecalBadCalibFilter` in the prompt reconstruction of 2022 and 2023"):
    assert s in README, s
cuts = open(os.path.join(L.STUDY.split("/sidm/studies")[0], "sidm", "definitions", "cuts.py")).read()
blk = cuts[cuts.index('"pass flags"'):cuts.index('">=1 muon"')]
assert re.findall(r'objs\["flags"\]\.(\w+)', blk) == FLAGS
print("README quote and the ten flags of pass flags in sidm/definitions/cuts.py: as shown")
print("all checks passed")
"""),
]

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "04_beyond_the_test.ipynb")
nbf.write(nb, out)
print("wrote", out)
