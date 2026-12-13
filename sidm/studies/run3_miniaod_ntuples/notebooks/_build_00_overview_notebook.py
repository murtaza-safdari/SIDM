"""Builder of 00_overview.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 00_overview.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root."""
import os

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell

cells = [
md(r"""# 00. Run 3 ntuples from standard MiniAOD: overview

The Run 3 analysis reads EXONanoAOD, a flavour of NanoAOD made from AOD. Its central production does not follow the
analysis timeline. The study asked whether ntuples the analysis can read can be made from standard MiniAOD instead.
MiniAOD exists for all of 2022 to 2024, data and simulation.

**Short answer.** Yes, for every selection the analysis runs today. Almost everything the analysis reads is in
MiniAOD as it is. One group of columns had to be rebuilt in a different way: the inputs of the cut that removes a
displaced muon when it is the same muon as a prompt one. The rebuilt cut was tested against the AOD-based one on
files that were not used to design it. Five groups of EXONanoAOD tables are not made, and no selection reads any of
them: two need information that MiniAOD drops, three were left out by choice.

Since the test, two cuts of the selection were found to read columns whose content changed in Run 3, in EXONanoAOD
and in these ntuples alike: the displacement cut of the muon-type lepton jets and the custom photon identification
(section 5). They do not change the answer about MiniAOD. They mean that the selection is not yet right for Run 3 on
any ntuple. The displacement cut is one of the signal-region cuts, so it does not act on the yields of section 4,
which come from the 4mu and 2mu2e channels.

This notebook gives one figure per question, with the numbers taken from the study's committed files and checked in
the last cell. The details are in notebooks 01 to 03 and in the study README; notebook 11 compares the other ways of
removing a DSA muon that duplicates a PF muon.

**Words used below.**

- *DSA muon*: a displaced standalone muon, reconstructed from the muon chambers alone so that muons from decays far
  from the beam line are found. *PF muon*: a muon of the standard particle-flow muon collection.
- *Cross-cleaning*: the cut that removes a DSA muon that is the same muon as a PF muon.
- *Reference*: the cross-cleaning columns computed from AOD, where the hits of the DSA tracks exist, as the AOD-based
  producers (EXONanoAOD, LLPNanoAOD) write them. On the 2024 signal the stored `nSegments` of EXONanoAOD is replaced
  by the correction of notebook 06.
- *Rebuilt*: the same columns made from MiniAOD by our producer, a small CMSSW package in `cmssw/`. *Our
  configuration*: the standard NANO step plus our producer.
- *Fixed windows* and *pT-scaled windows*: the two definitions of a shared segment that were compared. Fixed windows
  are 3 cm by 5 cm; pT-scaled windows are the same windows widened by 20 GeV / pT for DSA muons below 20 GeV. The
  pT-scaled windows are the definition proposed.
- *The test*: the comparison of rebuilt and reference columns on files not used to choose the definition, with the
  definition and the evaluation code committed before those files were read.
"""),
code(r"""import os, sys, re
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from IPython.display import SVG, display

sys.path.insert(0, os.getcwd())
import nb_lib as L
L.set_style()
README = open(os.path.join(L.STUDY, "README.md")).read()
FLAT = " ".join(README.split())
"""),
md(r"""## 1. Where the ntuples come from

### How to read the next figure

Boxes are data formats, arrows are production steps. The analysis processor (right) reads either EXONanoAOD, made
centrally from AOD, or the ntuples of this study, made from MiniAOD; both carry the same column names, so the
processor reads both with the same code, apart from the `nSegments` correction that EXONanoAOD needs (notebook 06).
AOD enters this study only for comparison: the new ntuples were compared with AOD-based ntuples of the same events.
"""),
code(r"""fig, ax = plt.subplots(figsize=(16, 7), layout="constrained")
ax.set_xlim(0, 16); ax.set_ylim(0, 7); ax.axis("off")
def box(x, y, w, h, title, sub, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.12", fc=col, ec="black", lw=1.5))
    ax.text(x + w / 2, y + h - 0.35, title, ha="center", va="top", fontsize=19, weight="bold")
    ax.text(x + w / 2, y + h - 0.95, sub, ha="center", va="top", fontsize=14, linespacing=1.3)
def arrow(x0, y0, x1, y1, lab="", tx=None, ty=None, ha="center", style="-|>", ls="-"):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle=style, lw=2.2, color="black", ls=ls, mutation_scale=22))
    if lab:
        ax.text(tx, ty, lab, ha=ha, va="center", fontsize=14, color="#333333")
box(0.3, 2.6, 3.0, 1.9, "AOD", "fuller format, keeps\nthe hits of the DSA tracks", "#e0e0e0")
box(5.0, 4.4, 3.6, 2.1, "MiniAOD", "DSA tracks kept, their hits\ndropped; all of 2022-2024", "#c6dbef")
box(5.0, 0.4, 3.6, 2.1, "EXONanoAOD", "central production,\nbehind the analysis timeline", "#fdd0a2")
box(10.0, 4.4, 3.2, 2.1, "our ntuples", "standard NANO step\n+ our producer (cmssw/)", "#c7e9c0")
box(13.9, 2.5, 1.9, 2.1, "SIDM\nprocessor", "\nsame column\nnames", "#f2f0f7")
arrow(3.4, 4.0, 4.9, 5.3, "central\nproduction", tx=3.9, ty=5.2, ha="right")
arrow(3.4, 3.1, 4.9, 1.6, "central EXO\nproduction", tx=3.9, ty=1.7, ha="right")
arrow(8.7, 5.45, 9.9, 5.45, "this study", tx=9.3, ty=5.95)
arrow(13.3, 5.2, 13.9, 4.2)
arrow(8.7, 1.45, 13.9, 2.9)
arrow(11.6, 4.2, 8.9, 2.6, style="<|-|>", ls="--")
ax.text(10.45, 3.1, "compared on the\nsame events", ha="left", va="center", fontsize=14, style="italic", color="#555555")
L.save(fig, "nb00_flow")
plt.show()
"""),
md(r"""## 2. The one thing that had to be rebuilt

### How to read the next figure

A sketch of the cross-cleaning in the two formats (`cross_cleaning_cartoon.svg`). Top: in ntuples made from AOD, the
segments a DSA muon shares with a PF muon are counted hit by hit, since both tracks still have their hits. Bottom:
MiniAOD keeps the PF muon's segments but not the DSA track's hits. The DSA track is therefore extrapolated to each
chamber where the PF muon has a segment, and the segment counts as shared when the track passes within a window
around it (3 cm × 5 cm, widened for DSA muons below 20 GeV in the pT-scaled windows). The cut then removes the DSA
muon when enough of its segments are shared and the two muons point the same way at the outermost muon station.
"""),
code(r"""svg, src = L.study_file("cross_cleaning_cartoon.svg")
print("read from:", src)
svgsrc_ok = src.startswith("this branch: ")
display(SVG(svg))
"""),
md(r"""## 3. What is made, rebuilt or left out

### How to read the next figure

One row per group of columns the processor could read, as in the study README's table "At a glance". The colour
gives the status in the ntuples made from MiniAOD; the text on the right says how it was checked or why the group is
not made.
"""),
code(r"""ROWS = [
    ("PF muons, electrons, photons, jets,\nMET, trigger bits, MET-filter flags", "as is", "standard NanoAOD content; equal to central NanoAODv15 of the same\nevents except jet tagger scores and a few generator branches"),
    ("generator particles with\nproduction vertices", "as is", "written by our producer as in EXONanoAOD; displacement\nquantiles of the dark-photon muons the same as from AOD"),
    ("DSA muons: kinematic and\nquality columns", "as is", "identical to EXONanoAOD for all 24,659 DSA muons of two\ncentral 2024 samples (notebook 01)"),
    ("cross-cleaning inputs\n(nSegments, muonMatch1..5, outer directions)", "rebuilt", "same keep-or-remove decision as the AOD-based columns\nfor 99.35 to 99.82% of the selected DSA muons of the test (notebooks 02, 03)"),
    ("dimuon vertex tables,\nmuon-shower cluster tables", "not made: inputs dropped", "need tracker tracks and muon rec hits, which MiniAOD drops;\nno selection reads them (the vertex-fit study does)"),
    ("electron vertex table, displaced-jet\ntables (DispJet*), JetCHS", "not made: by choice", "no selection reads them; the EXO NANO step writes them\nfrom 2024 MiniAOD, content not checked"),
    ("columns added after the test\n(2026-12-07 and 08)", "added: after the test", "Fall17V2 electron identification under its 2018 names, time of\nPF and DSA muons, AK4-jet PF candidates, HLT muons in TrigObj"),
]
COL = {"as is": "#74c476", "rebuilt": "#fd8d3c", "not made: inputs dropped": "#de2d26", "not made: by choice": "#bdbdbd",
       "added: after the test": "#9ecae1"}
fig, ax = plt.subplots(figsize=(16, 10.3), layout="constrained")
ax.set_xlim(0, 16); ax.set_ylim(0, len(ROWS) + 0.6); ax.axis("off")
for i, (what, st, how) in enumerate(ROWS):
    y = len(ROWS) - 1 - i + 0.1
    ax.text(0.1, y + 0.4, what, va="center", fontsize=15)
    ax.add_patch(FancyBboxPatch((5.3, y + 0.08), 2.6, 0.64, boxstyle="round,pad=0.05", fc=COL[st], ec="none"))
    ax.text(6.6, y + 0.4, st.replace(": ", ":\n"), ha="center", va="center", fontsize=14, weight="bold")
    ax.text(8.2, y + 0.4, how, va="center", fontsize=13.5)
ax.text(0.1, len(ROWS) + 0.3, "column group", fontsize=16, weight="bold", va="center")
ax.text(6.6, len(ROWS) + 0.3, "from MiniAOD", fontsize=16, weight="bold", va="center", ha="center")
ax.text(8.2, len(ROWS) + 0.3, "checked / reason", fontsize=16, weight="bold", va="center")
L.save(fig, "nb00_status")
plt.show()
"""),
md(r"""## 4. Headline numbers

### Does the rebuilt cut take the reference's decisions?

How to read it: for each sample, the fraction of selected DSA muons on which the rebuilt cut takes the same
keep-or-remove decision as the reference, with its 95% Clopper-Pearson interval. Red: the pT-scaled windows (the
definition proposed); light blue: the fixed windows. The dashed line is the 99% requirement set before the test; a
sample below the dotted line (95%) fails. The first three samples are the test (files not used to choose the
definition); the last is 22,400 further signal events, read after the test and shown for information.
"""),
code(r"""REP = L.parse_report(os.path.join(L.RESULTS, "report_test_final.txt"))
OOS = L.parse_report(os.path.join(L.FROZEN, "out_of_sample", "report_oos_pooled.txt"))
AGR = [("collimated signal\n5 test files", REP[("test_coll", "POOLED", "G2")], REP[("test_coll", "POOLED", "G")]),
       ("TTALPto2Mu\ntest", REP[("test_ttalp", "POOLED", "G2")], REP[("test_ttalp", "POOLED", "G")]),
       ("2024 data\ntest", REP[("test_data24", "POOLED", "G2")], REP[("test_data24", "POOLED", "G")]),
       ("signal, 22,400 events\nafter the test", OOS[("all", "POOLED", "G2")], OOS[("all", "POOLED", "G")])]
fig, ax = plt.subplots(figsize=(14, 8), layout="constrained")
for i, (lab, s, f) in enumerate(AGR):
    for r, off, col, name in ((f, -0.12, "#9ecae1", "fixed windows"), (s, 0.12, "#d62728", "pT-scaled windows (proposed)")):
        v = 100 * r["agree"] / r["n"]
        ax.errorbar(i + off, v, yerr=[[v - r["lo"]], [r["hi"] - v]], fmt="o", ms=12, color=col, label=name if i == 0 else None)
    ax.text(i + 0.12, s["hi"] + 0.12, f"{s['agree']:,}/{s['n']:,}", ha="center", fontsize=15)
ax.axhline(99, ls="--", color="green"); ax.axhline(95, ls=":", color="red")
ax.set_xticks(range(len(AGR)), [a[0] for a in AGR], fontsize=16)
ax.set_ylim(94.5, 100.6); ax.set_xlim(-0.6, len(AGR) - 0.4)
ax.set_ylabel("same decision as the reference [%]")
from matplotlib.lines import Line2D
h_, l_ = ax.get_legend_handles_labels()
h_ += [Line2D([], [], ls="--", color="green"), Line2D([], [], ls=":", color="red")]
l_ += ["requirement: at least 99%", "fail line: below 95%"]
ax.legend(h_, l_, loc="center right", fontsize=17)
L.labels([ax], data=True)
L.save(fig, "nb00_agreement")
plt.show()
for lab, s, f in AGR:
    print(f"{lab.replace(chr(10), ' ')}: scaled {s['agree']}/{s['n']} = {100*s['agree']/s['n']:.2f}% [{s['lo']:.2f}, {s['hi']:.2f}], fixed {f['agree']}/{f['n']}")
"""),
md(r"""**What it shows.** On every sample the point estimate is above 99%: 1,537 of 1,547, 3,892 of 3,900, 5,092 of
5,101 and, after the test, 24,730 of 24,813. The interval of the five test signal files reaches below 99% (98.81%);
the requirement applies to the point estimate.

### Does the event selection change?

How to read it: events selected by the analysis processor in the 4mu and 2mu2e channels, with the reference
columns (grey), the fixed windows (blue) and the pT-scaled windows (red). Left: the five test signal files, with the
selection used in the test. Right: the 22,400 further signal events with the selection on the main branch at commit
727bca88, which adds the MET filters to the base selection. Simulation only; the processor was not run on data.
"""),
code(r"""CF = {t: {d: L.parse_cutflow(os.path.join(L.PROC_DIR, f"{t}_{d}_cutflow.txt")) for d in ("ref", "G", "G2")} for t in L.TEST_COLL}
YT = {d: {ch: sum(CF[t][d][ch][-1][1] for t in L.TEST_COLL) for ch in ("4mu", "2mu2e")} for d in ("ref", "G", "G2")}
line = [l for l in open(os.path.join(L.STUDY, "selection_on_main", "yields.txt")) if l.startswith("condor_chunks")][0]
nums = [int(v) for v in re.findall(r"\d+", line.split("|", 1)[1])]
YM = {"ref": {"4mu": nums[0], "2mu2e": nums[3]}, "G": {"4mu": nums[1], "2mu2e": nums[4]}, "G2": {"4mu": nums[2], "2mu2e": nums[5]}}
fig, axs = plt.subplots(1, 2, figsize=(16, 8), layout="constrained")
for ax, Y, title in ((axs[0], YT, "test: 5 signal files, 1,000 events"), (axs[1], YM, "22,400 further signal events,\nselection of main (727bca88)")):
    for j, ch in enumerate(("4mu", "2mu2e")):
        for k, (d, col, name) in enumerate((("ref", "#bdbdbd", "reference"), ("G", L.COLORS["G"], "fixed windows"), ("G2", L.COLORS["G2"], "pT-scaled windows"))):
            ax.bar(j + (k - 1) * 0.27, Y[d][ch], 0.26, color=col, label=name if j == 0 else None)
            ax.text(j + (k - 1) * 0.27, Y[d][ch] * 1.01, str(Y[d][ch]), ha="center", va="bottom", fontsize=15)
    ax.set_xticks([0, 1], ["4mu", "2mu2e"])
    ax.set_ylabel("selected events")
    ax.set_ylim(0, max(Y["ref"].values()) * 1.45)
    ax.text(0.97, 0.97, title, transform=ax.transAxes, ha="right", va="top", fontsize=16)
axs[0].legend(loc="center right", fontsize=16)
L.labels(axs, data=False)
L.save(fig, "nb00_yields")
plt.show()
print("test:", YT, "| main selection:", YM)
"""),
md(r"""**What it shows.** On the test files the three sets of columns select the same numbers of events: 118 in 4mu
and 37 in 2mu2e. On the further signal events with the selection on main, 686 (reference), 679 (fixed windows) and
677 (pT-scaled windows) in 4mu, and 182 in 2mu2e for all three: 1.3% fewer 4mu events with the proposed definition.
These yields come from the 4mu and 2mu2e channels, which do not apply the displacement cut of the muon-type lepton
jets (it is one of the signal-region cuts): with the filled pixel-hit column the 4mu yield stays 686 (section 5). With
the Run 3 photon bit positions the 2mu2e yield is 187 instead of 182.

### On data, do more DSA muons survive next to a PF muon?

How to read it: data have no generator truth, so only muon counts were compared. N counts the selected DSA muons
that the cut keeps and that have a good PF muon within dR < 0.4 ("kept next to a PF muon"). A DSA muon that is the
same muon as a PF muon (a duplicate) and survives the cut would be among them. The figure shows N(rebuilt) /
N(reference) with the uncertainty printed by the test report. The requirement set before the test: at most 1.10
(dashed line); a sample above 1.5 (dotted line) fails. The 2024I data hold fewer than 100 such muons in the reference
and were not evaluated (open markers).
"""),
code(r"""fig, ax = plt.subplots(figsize=(12, 8), layout="constrained")
DS = [("2022F", REP[("test_data", "T22F", "G2")], REP[("test_data", "T22F", "G")]),
      ("2023D", REP[("test_data", "T23D", "G2")], REP[("test_data", "T23D", "G")]),
      ("2024I", REP[("test_data24", "T24I", "G2")], REP[("test_data24", "T24I", "G")]),
      ("3 samples\nsummed", REP[("test_data", "POOLED", "G2")], REP[("test_data", "POOLED", "G")])]
for i, (lab, s, f) in enumerate(DS):
    for r, off, col, name in ((f, -0.12, L.COLORS["G"], "fixed windows"), (s, 0.12, L.COLORS["G2"], "pT-scaled windows (proposed)")):
        ne = r["g3f"].startswith("not evaluated")
        ax.errorbar(i + off, r["ratio"], yerr=r["ratio_err"], fmt="o", ms=12, color=col, mfc="none" if ne else col, mew=2, label=name if i == 0 else None)
    ax.text(i + 0.12, s["ratio"] + s["ratio_err"] + 0.035, f"{s['NX']}/{s['Nref']}", ha="center", fontsize=15,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.9), zorder=5)
ax.axhline(1.10, ls="--", color="green"); ax.axhline(1.5, ls=":", color="red"); ax.axhline(1.0, color="gray", lw=1)
ax.set_xticks(range(len(DS)), [d[0] for d in DS], fontsize=17)
ax.set_ylim(0.95, 1.72); ax.set_xlim(-0.6, len(DS) - 0.4)
ax.set_ylabel("N(rebuilt) / N(reference)")
from matplotlib.lines import Line2D
h_, l_ = ax.get_legend_handles_labels()
h_ += [Line2D([], [], ls="--", color="green"), Line2D([], [], ls=":", color="red")]
h_ += [Line2D([], [], marker="o", ls="", mfc="none", mec="gray", mew=2, ms=12)]
l_ += ["requirement: at most 1.10", "fail line: above 1.5", "open: not evaluated, N(reference) below 100"]
ax.legend(h_, l_, loc="upper right", fontsize=17)
L.labels([ax], data=True)
L.save(fig, "nb00_data_ratio")
plt.show()
for lab, s, f in DS:
    print(f"{lab.replace(chr(10), ' ')}: scaled {s['NX']}/{s['Nref']} = {s['ratio']:.3f} +- {s['ratio_err']:.3f} ({s['g3f']}); fixed {f['NX']}/{f['Nref']} = {f['ratio']:.3f}")
"""),
md(r"""**What it shows.** On 2022F data the rebuilt cut keeps 386 such muons where the reference keeps 345, a ratio
of 1.119 ± 0.024: above the 1.10 the requirement allows, below the fail line. On 2023D data 308 against 292
(1.055 ± 0.019). Summed over the three samples 759 against 699 (1.086 ± 0.014). On background simulation the two sets of
columns select the same events through the full selection up to 2 of 146,382 (section 5); both keep these muons
there, so what they add to the background yields has not been measured.

### What does it cost, and why not AOD?

How to read it: left, CPU time per event on one thread on 2024 data, for the standard NANO step, our configuration
(the standard NANO step plus our producer) and the EXO flavour of the NANO step run on the same MiniAOD
(logarithmic axis; two files where measured). Middle, bytes per event of AOD and of the MiniAOD made from it, for
four datasets. Right, how the 20 AOD datasets behind the Run 3 `Muon` and `Muon0` MiniAOD are stored: with two or
more complete disk copies, with one, or on tape only (DAS snapshot of 2026-11-30); every Run 3 MiniAOD dataset of
the inventory has a complete disk copy.
"""),
code(r"""pc = " ".join(open(os.path.join(L.STUDY, "probes", "production_cost", "README.md")).read().split())
lean1 = float(re.search(r"one thread: ([\d.]+) s per event for our configuration", pc).group(1))
std1 = float(re.search(r"([\d.]+) s for standard NANO and", pc).group(1))
exo_lo, exo_hi = (float(v) for v in re.search(r"and ([\d.]+) to ([\d.]+) s for the EXO flavour", pc).groups())
lean2 = float(re.search(r"A second 2024 data file gave ([\d.]+) s", pc).group(1))
aodtxt, aodsrc = L.study_file("probes/aod_location/README.md")
print("aod_location read from:", aodsrc)
SZ = re.findall(r"\| `?([^|`]+?)`?[^|]*\| (\d+) \| (\d+) \| ([\d.]+) \| ([\d.]+) \|", aodtxt[aodtxt.index("## Size per event"):])
flat_aod = " ".join(aodtxt.split())
n_one = 9 if "9 of them have exactly one" in flat_aod else None
n_disk = int(re.search(r"(\d+) have at least one complete disk copy", flat_aod).group(1))
n_none = int(re.search(r"(\d+) have none", flat_aod).group(1))
n_tot = int(re.search(r"(\d+) datasets, Run2022C to Run2024I", flat_aod).group(1))
fig, axs = plt.subplots(1, 3, figsize=(18, 7.5), layout="constrained", width_ratios=[1, 1.3, 1])
ax = axs[0]
ax.bar([0], [std1], color="#bdbdbd"); ax.bar([1], [lean1], color="#2ca02c"); ax.bar([2], [exo_hi], color="#fd8d3c")
ax.plot([1], [lean2], "_", color="black", ms=40, mew=3)
for x, s_, v in ((0, f"{std1:.3g} s", std1), (1, f"{lean1:.3g} s", lean1), (2, f"{exo_lo:.2f}-{exo_hi:.2f} s", exo_hi)):
    ax.text(x, v * 1.25, s_, ha="center", fontsize=15)
ax.text(1, lean2 * 0.6, f"{lean2:.3g} s\n(2nd file)", ha="center", fontsize=12, va="top")
ax.set_yscale("log"); L.log_minor(ax); ax.set_ylim(5e-3, 5)
ax.set_xticks([0, 1, 2], ["standard\nNANO", "with our\nproducer", "EXO\nflavour"], fontsize=15)
ax.set_ylabel("CPU per event [s]")
ax = axs[1]
names = ["2022F data", "2024F data", "QCD 2022EE", "TTto2L2Nu 2024"]
for i, (nm, (_, a, m, r, tb)) in enumerate(zip(names, SZ)):
    ax.bar(i - 0.18, int(a), 0.35, color="#969696", label="AOD" if i == 0 else None)
    ax.bar(i + 0.18, int(m), 0.35, color="#6baed6", label="MiniAOD" if i == 0 else None)
    ax.text(i, int(a) + 12, f"× {float(r):.1f}", ha="center", fontsize=15)
ax.set_xticks(range(len(names)), [n.replace(" ", "\n") for n in names], fontsize=14)
ax.set_ylabel("size per event [kB]"); ax.set_ylim(0, 620)
ax.legend(loc="upper left", fontsize=16)
ax = axs[2]
cats = [n_disk - n_one, n_one, n_none]
ax.bar(range(3), cats, color=["#74c476", "#fdae6b", "#de2d26"])
for i, v in enumerate(cats):
    ax.text(i, v + 0.3, str(v), ha="center", fontsize=17)
ax.set_xticks(range(3), ["≥ 2 disk\ncopies", "1 disk\ncopy", "tape\nonly"], fontsize=15)
ax.set_ylabel(f"Run 3 Muon AOD datasets (of {n_tot})"); ax.set_ylim(0, 12)
L.labels(axs[:2], data=True, fontsize=18)   # the right panel counts datasets: no measurement, no CMS label
L.save(fig, "nb00_cost_size_disk")
plt.show()
print(f"CPU per event, 2024 data: standard {std1}, ours {lean1} and {lean2} (second file), EXO flavour {exo_lo} to {exo_hi} s")
print("size per event (AOD, MiniAOD kB, ratio):", [(n, a, m, r) for n, (_, a, m, r, tb) in zip(names, SZ)])
print(f"AOD datasets: {n_tot}; at least one complete disk copy {n_disk}, of which exactly one {n_one}; none {n_none}")
"""),
md(r"""**What it shows.** Our configuration takes 0.0304 s per event on a 2024 data file where the standard NANO step
alone takes 0.0261 s, and 0.025 s on a second 2024 data file. That is about 33 times less than the EXO flavour run on
the same MiniAOD (about 1 s, almost all of it in the displaced-jet vertexing, whose output the processor does not
read). AOD takes six to eight times the bytes of MiniAOD per event, and less of it is on disk: of the 20 AOD datasets
behind the Run 3 muon data, 9 have a single complete disk copy and 2 are on tape only, while every MiniAOD dataset
has a complete disk copy.

## 5. Found after the test (2026-12-07 to 2026-12-11)

### Two cuts read columns whose content changed in Run 3

Both points hold for EXONanoAOD and for the ntuples made here alike, so no comparison of the two kinds of ntuple
shows them (`probes/selection_inputs_run3/`).

- The displacement cut of the muon-type lepton jets (`displaced` in `sidm/definitions/cuts.py`: at most 2 pixel hits
  on every muon of the lepton jet) reads `Muon_trkNumPixelHits`. The central `MuonExtendedTableProducer` never fills
  that column: it is -1 for every muon, so the cut passes every lepton jet. `Muon_numberOfValidPixelHits` is filled.
- The custom photon identification reads the Run 3 photon bitmap at the 2018 bit positions. Two of the two-bit
  fields it reads swapped places and two hold other isolations, so on Run 3 it leaves out H/E and the HCAL-cluster
  isolation instead of σiηiη and the photon isolation. With the Run 3 positions the decision differs for 130 of
  1,911 photons (6.8%) in the 13 files of two 2mu2e signal points.

### How to read the next figure

Three points of the 2024 signal, each read at the five lifetimes of the grid. For each, the share of the events read
that pass the signal-region channel (4mu or 2mu2e), with the pixel-hit column as stored (open markers, dashed: the
cut passes every lepton jet) and with `Muon_numberOfValidPixelHits` in its place (filled markers, solid). The x axis
is the mean transverse decay length of the dark photons in the lab.
"""),
code(r"""PROBE = open(os.path.join(L.STUDY, "probes", "selection_inputs_run3", "README.md")).read()
sec = PROBE[PROBE.index("### Against the decay length"):]
sec = sec[:sec.index("\n\n", sec.index("| channel and point"))]
LT, cur = [], None
for row in sec.splitlines():
    m = re.match(r"\|\s*(.*?)\s*\|\s*([\d.]+)\s*\|\s*([\d.]+) cm\s*\|\s*([\d,]+)\s*\|\s*([\d,]+)\s*\|\s*([\d,]+)\s*\|$", row)
    if not m:
        continue
    if m.group(1):
        cur = m.group(1).replace("`", "")
    LT.append((cur, float(m.group(2)), float(m.group(3)), *(int(m.group(k).replace(",", "")) for k in (4, 5, 6))))
from matplotlib.lines import Line2D
fig, ax = plt.subplots(figsize=(12, 8), layout="constrained")
POINTS = list(dict.fromkeys(r[0] for r in LT))
handles = []
for name, col in zip(POINTS, ["#1f77b4", "#d62728", "#2ca02c"]):
    rr = [r for r in LT if r[0] == name]
    x = [r[2] for r in rr]
    ax.plot(x, [100 * r[4] / r[3] for r in rr], "o--", ms=11, mfc="none", mew=2, color=col)
    ax.plot(x, [100 * r[5] / r[3] for r in rr], "o-", ms=11, color=col)
    ch, mb, mzd = name.split(", ")
    handles.append(Line2D([], [], color=col, lw=3, label=f"{ch.replace('_sr', '')}, {mb}, {mzd.replace('m(Zd) ', '')}"))
handles += [Line2D([], [], color="gray", ls="--", marker="o", mfc="none", mew=2, ms=11, label="Muon_trkNumPixelHits as stored (-1)"),
            Line2D([], [], color="gray", ls="-", marker="o", ms=11, label="Muon_numberOfValidPixelHits")]
ax.legend(handles=handles, loc="upper right", fontsize=15, title="signal region: channel, m(bound state), m(Zd)", title_fontsize=15)
ax.set_xscale("log")
ax.set_xlim(0.2, 450); ax.set_ylim(0, 60)
ax.set_xlabel("mean transverse decay length in the lab [cm]")
ax.set_ylabel("events in the signal region [% of events read]")
L.labels([ax])
L.save(fig, "nb00_pixel_column")
plt.show()
for r in LT:
    print(f"{r[0]:36s} ctau {r[1]:>5} mm  {r[2]:>5} cm  read {r[3]:5d}  stored {r[4]:5d}  filled {r[5]:5d}")
"""),
md(r"""**What it shows.** Where the dark photons decay inside the pixel detector, the cut removes almost every event once
it reads a filled column: at 0.3 cm the 4mu signal region keeps 1 of 2,000 events of the 200 GeV, m(Zd) = 0.25 GeV
point instead of 840. At 300 cm it keeps 60 instead of 71. On the eight 2024 signal points behind the yields of
section 4, the signal region keeps 382 instead of 611 events in 4mu and 62 instead of 71 in 2mu2e, while the 4mu and
2mu2e channels of section 4, which do not apply the cut, keep 686 and 182 with either column. Every run of the
processor in this study read the column as stored, and both sets of columns of every comparison were read the same
way, so the comparisons stand.

### Other ways to remove a duplicate DSA muon (notebook 11)

`link_comparison/` and notebook 11 compare the rebuilt windows with the other ways a DSA muon can be tied to a PF muon
in MiniAOD, on collimated signal, 18 background file pairs and data:

- Our windows, windows without the y cut and CMSSW-style matching with a calibrated pull are equivalent to the
  hit-based reference on every sample. Ours takes the reference's decision for 99.35% (collimated signal) to 99.89%
  (background simulation) of the selected DSA muons, and the chosen window size sits in a flat region of its scan.
- Segment identity after CMSSW's muon-segment arbitration loses 30% of the distinct DSA muons in the collimated signal
  and 70% in background simulation.
- Through the full selection the two sets of columns give the same background events up to 2 of 146,382. On
  collimated signal the 4mu yield is 858 with ours against 865 with the reference.
- On Z → μμ in 2022F the removal of the duplicate DSA muon agrees between data and simulation to better than 0.1% for
  probes with a segment match. A distinct muon is removed when its DSA track passes within about 5 cm of the other
  muon's segment; there J/ψ → μμ data and simulation agree within their errors (ratio 0.81 [0.54, 1.29]).

### The trigger paths in 2022 to 2024

The four L2 NoVtx paths of the analysis were live at total prescale 1 for 99.969% of the golden luminosity of 2022
(34.761 fb⁻¹), 99.907% of 2023 (28.281 fb⁻¹) and 99.401% of 2024 (109.947 fb⁻¹; 99.996% counting three runs that
have no prescale row in the database and whose trigger bits fire), with `normtag_PHYSICS.json`
(`probes/trigger_prescales_run3/`). Their L1 seeds are not those of 2018. No trigger efficiency was measured.

### Columns added after the test

The production layout now also writes the 2018 electron identification `Electron_mvaFall17V2noIso_WPL`, which the
cut `MVANonIsoWPL` reads (a Run 2 training without Run 3 support from EGM), the time of the PF and DSA muons, the PF
candidates of the AK4 jets, and in `TrigObj` the HLT muons of the four trigger paths (bits 32 to 35), which standard
NANO and EXONanoAOD leave out (study README, section 4).

## 6. What is missing or not yet shown

From the study README ("At a glance"), in short:

- **Not made from MiniAOD**: the dimuon vertex tables and the muon-shower cluster tables (MiniAOD drops the
  tracker tracks and muon rec hits they need; no selection reads them, the vertex-fit study does). Whether a
  reduced vertex table can be made from the DSA tracks, which MiniAOD keeps with their covariance, was not tried.
- **Left out by choice**: the electron vertex table, the displaced-jet tables (`DispJet*`) and the extra CHS jet
  collection `JetCHS`; their content in the EXO NANO step on MiniAOD was not checked.
- **Known difference on data**: more DSA muons next to a PF muon survive the rebuilt cut (2022F 12% more, 2023D
  5.5% more). What they add to the background yields has not been measured (section 4).
- **The selection is not right for Run 3 yet**, on EXONanoAOD and on these ntuples alike: the two cuts of section 5;
  `Jet_jetId`, the jet identification of the two top-pair control regions, is absent; the beam spot has no x and y
  (no cut of the current selections reads it).
- **Open for any Run 3 ntuple, EXONanoAOD included**: the search selection on Run 3 data (no Run 3 golden JSON or
  luminosities in the processor on main), a replacement for the electron identification `MVANonIsoWPL` (Run 3
  NanoAOD has WP80 and WP90 only; the ntuples made here carry the 2018 one, section 5), whether the 2018 trigger
  paths suit 2022 to 2024 (live and unprescaled, with other L1 seeds; section 5), a Run 3 working point for the
  b-jet cut of the two ttbar control regions, the Run 3 list of MET filters, and a production at scale.
- **Processor changes** any Run 3 ntuple needs (not on main yet): placeholder luminosities, a guard for the absent
  `Muon_dsaMatch*` columns, mass 0 for photons, and the two cuts of section 5 (`Muon_numberOfValidPixelHits`, the
  Run 3 photon bit positions).

What the group has to decide is listed in section 7 of the study README.

## Checks against the committed files

Every number in the figures and text above, against the file it comes from: `frozen_test/results/report_test_final.txt`
(agreement, intervals, data ratios), `frozen_test/out_of_sample/report_oos_pooled.txt` (24,730 / 24,813),
`proc/<TAG>_*_cutflow.txt` (118, 37), `selection_on_main/yields.txt` (686, 679, 677, 182),
`probes/production_cost/README.md` (CPU per event), `probes/aod_location/README.md` (sizes, disk copies),
`probes/selection_inputs_run3/README.md` (pixel-hit column, photon bitmap), `link_comparison/README.md` (the other
ways of removing a duplicate), `probes/trigger_prescales_run3/README.md` (prescales, luminosities), and the
statements of the study README that quote them.
"""),
code(r"""def has(text, s):
    assert " ".join(s.split()) in " ".join(text.split()), s
for s in ("1,537 of 1,547", "3,892 of 3,900", "5,092 of 5,101", "24,730 of 24,813", "118 events in the 4mu channel and 37",
          "677 against 686 and 182 against 182", "386 against 345", "308 against 292", "0.025 to 0.030 s per event"):
    has(README, s)
assert [(r["agree"], r["n"]) for _, r, _ in AGR] == [(1537, 1547), (3892, 3900), (5092, 5101), (24730, 24813)]
assert (AGR[0][2]["agree"], AGR[0][2]["n"]) == (1536, 1547)
assert (AGR[0][1]["lo"], AGR[0][1]["hi"]) == (98.81, 99.69)
assert YT == {"ref": {"4mu": 118, "2mu2e": 37}, "G": {"4mu": 118, "2mu2e": 37}, "G2": {"4mu": 118, "2mu2e": 37}}
assert YM == {"ref": {"4mu": 686, "2mu2e": 182}, "G": {"4mu": 679, "2mu2e": 182}, "G2": {"4mu": 677, "2mu2e": 182}}
assert (DS[0][1]["NX"], DS[0][1]["Nref"], DS[0][1]["ratio"], DS[0][1]["ratio_err"]) == (386, 345, 1.119, 0.024)
assert (DS[1][1]["NX"], DS[1][1]["Nref"], DS[1][1]["ratio"], DS[1][1]["ratio_err"]) == (308, 292, 1.055, 0.019)
assert (DS[3][1]["NX"], DS[3][1]["Nref"], DS[3][1]["ratio"], DS[3][1]["ratio_err"]) == (759, 699, 1.086, 0.014)
has(README, "33 times less than the EXO flavour")
# the README sentences quoted in section 5
for s in ("Five table groups of EXONanoAOD that no selection reads are not made: two need what MiniAOD drops, three were left out by choice",
          "the electron vertex table, the displaced-jet tables (`DispJet*`) and the extra CHS jet collection `JetCHS`",
          "Whether a reduced vertex table can be made from the DSA tracks, which MiniAOD keeps with their covariance, was not tried",
          "a replacement for the electron identification `MVANonIsoWPL`",
          "whether the trigger paths of the 2018 analysis suit 2022 to 2024",
          "a Run 3 working point for the b-jet cut of the two ttbar control regions (0.7100 is the tight DeepJet point of 2018)",
          "the Run 3 list of MET filters (JME does not require the two HBHE noise filters in Run 3)",
          "the processor on main has no Run 3 golden JSON or luminosities",
          "386 against 345 in 45,201 events of 2022F (12% more) and 308 against 292 in 29,836 events of 2023D (5.5% more)"):
    has(README, s)
assert svgsrc_ok and aodsrc.startswith("this branch: "), aodsrc
assert (lean1, lean2, std1, exo_lo, exo_hi) == (0.0304, 0.0250, 0.0261, 0.9896, 1.0371)
assert 0.025 <= lean2 and lean1 <= 0.0305 and round(exo_lo / lean1) == 33
assert [(int(a), int(m), float(r)) for _, a, m, r, _ in SZ] == [(392, 53, 7.4), (452, 59, 7.7), (408, 58, 7.0), (491, 84, 5.8)]
assert (n_tot, n_disk, n_one, n_none) == (20, 18, 9, 2)
has(aodtxt, "9 of them have exactly one")
# section 5: the two cuts
TRIG = open(os.path.join(L.STUDY, "probes", "trigger_prescales_run3", "README.md")).read()
LC = open(os.path.join(L.STUDY, "link_comparison", "README.md")).read()
assert len(LT) == 15 and POINTS == ["4mu_sr, 200 GeV, m(Zd) 0.25 GeV", "4mu_sr, 500 GeV, m(Zd) 1.2 GeV", "2mu2e_sr, 500 GeV, m(Zd) 0.25 GeV"]
assert sorted({r[2] for r in LT}) == [0.3, 3.0, 30.0, 150.0, 300.0]
assert LT[0][2:] == (0.3, 2000, 840, 1) and LT[4][2:] == (300.0, 2000, 71, 60)
for s_ in ("| stored (-1) | 2018 | 686 | 611 | 182 | 71 |", "| `Muon_numberOfValidPixelHits` | 2018 | 686 | 382 | 182 | 62 |",
           "| all 13 | 1,911 | 1,402 (73.4%) | 1,380 (72.2%) | 130 (6.8%) |", "in the 13 EXONanoAOD files of the two 2mu2e points",
           "| stored (-1) | Run 3 | 686 | 611 | 187 | 70 |", "where the lepton-jet cuts of the signal region act",
           "On a Run 3 bitmap the same code leaves out H/E and the HCAL-cluster isolation",
           "The 2018 selection leaves out sigma_ietaieta and the photon isolation",
           "asks for at most 2 pixel hits on every muon of the lepton jet and reads `Muon_trkNumPixelHits`"):
    has(PROBE, s_)
for s_ in ("keeps 382 instead of 611 events in 4mu and 62 instead of 71 in 2mu2e on eight 2024 signal points",
           "Both sets of columns of every comparison in this study were read the same way, so the comparisons stand",
           "`Jet_jetId`, the jet identification of the two top-pair control regions, is absent, and the beam spot has no x and y",
           "their L1 seeds are not those of 2018", "Run 3 NanoAOD has WP80 and WP90 only",
           "carry the 2018 identification itself under its 2018 name, `Electron_mvaFall17V2noIso_WPL`, which is a Run 2 training without Run 3 support from EGM",
           "(bits 32 to 35 of `TrigObj_filterBits`), which standard NANO and EXONanoAOD leave out",
           "the time of the PF muons", "the PF candidates of the AK4 jets"):
    has(README, s_)
# section 5: the other ways of removing a duplicate
for s_ in ("Ours takes the reference's decision for 99.35% (collimated signal) to 99.89% (background simulation) of the selected DSA muons",
           "The chosen window size sits in a flat region of the scan",
           "loses 30% of the distinct DSA muons in the collimated signal and 70% in background simulation",
           "the two column sets give the same background events up to 2 of 146,382", "858 against 865 events",
           "agrees to better than 0.1% for probes with a segment match", "within about 5 cm of that muon's segment",
           "(ratio 0.81 [0.54, 1.29])", "since both keep these muons, that comparison does not measure what they add to the background yields"):
    has(LC if not s_.startswith("since") else README, s_)
# section 5: the trigger paths
for s_ in ("| 2022 | 362 | 34.761 | 34.750 | 99.969% |", "| 2023 | 189 | 28.281 | 28.255 | 99.907% |",
           "| 2024 | 475 | 109.947 | 109.289 by the database, 109.943 with the three runs below | 99.401%, 99.996% |",
           "The luminosity is the one of `normtag_PHYSICS.json`", "No efficiency is measured here"):
    has(TRIG, s_)
print("all checks passed")
"""),
]

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "00_overview.ipynb")
nbf.write(nb, out)
print("wrote", out)
