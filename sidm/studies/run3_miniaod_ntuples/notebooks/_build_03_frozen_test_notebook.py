"""Builder of 03_frozen_test.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 03_frozen_test.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root.

Section 1 of the notebook quotes two sections of ../frozen_test/README.md verbatim; they are read from the README
when the notebook is built, and the last cell of the notebook checks that the README still holds them."""
import os

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
FT_README = os.path.join(os.path.dirname(HERE), "frozen_test", "README.md")
md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell


def section(title):
    """Body of the README section '## <title>' up to the next '## ' header, verbatim."""
    text = open(FT_README).read()
    start = text.index(f"## {title}")
    body = text[text.index("\n", start) + 1:]
    end = body.find("\n## ")
    return body[:end].strip("\n") if end >= 0 else body.strip("\n")


REQUIREMENTS = section("Requirements, fixed before the test")
ORDER = section("Order of events (2026-11-24; times are US Central, as in the cluster logs)")
quote = lambda s: "\n".join("> " + l if l else ">" for l in s.splitlines())

cells = [
md(r"""# 03. The test on files not used to choose the definition

**Question.** On files that were not used to choose the definition, does the rebuilt cut take the same decisions as
the reference? The *reference* is the cross-cleaning columns computed from AOD, where the hits of the DSA tracks
exist; the *rebuilt* columns are those our producer (the CMSSW package in `cmssw/`) computes from MiniAOD.

**What was tested.** Two definitions of the rebuilt cross-cleaning columns (notebook 02): the *fixed windows*
(3 cm × 5 cm; `G` in the tools) and the *pT-scaled windows* (the same × max(1, 20 GeV / pT), so wider only for DSA
muons below 20 GeV; `G2` in the tools, "successor" in the reports). Before any test file was opened, both were
committed together with the evaluation code (13 files, with checksums), the pass and fail thresholds, the list of
test files and the rule for choosing between the two. Each test file was then read once with the evaluation code as
committed; the results come from that reading (`frozen_test/results/report_test_final.txt`). This notebook draws
those results and the muons behind them. It recomputes the decisions with the same code from the same files, and
checks at the end that every number it shows equals the committed report.

**Test samples** (the tags used by the tools and in the figures, with their meaning):

| tag | sample | reference |
|---|---|---|
| `TP1`, `TP2` | 2024 SIDM signal, 4mu, m(Bs) 1000 GeV, m(Zd) 1.2 GeV, cτ 0.96 mm, two files of 200 events | EXONanoAOD of the same production job, segment count corrected |
| `TA1`, `TA2` | the same, m(Zd) 0.25 GeV, cτ 0.2 mm | same |
| `TB1` | 2mu2e, 1000 GeV, 0.25 GeV, 0.2 mm, one file | same |
| `T1000` | central TTALPto2Mu, cτ 1000 mm, m(ALP) 7 GeV, four lumi sections (4,183 events) | the AOD-based producer, run on the AODSIM of the same events |
| `T24I` | 2024I data, run 386604, lumi section 223 (7,900 events) | the AOD-based producer, run on the AOD of the same events |
| `T22F` | 2022F data, one file (45,201 events) | stored columns of the private LLPNanoAOD of the same events |
| `T23D` | 2023D data, three files (29,836 events) | same |

The five signal files are called *collimated signal* below: the dark photons are light (0.25 and 1.2 GeV) and
boosted, so their two muons are close together and a DSA muon often has a PF muon nearby that is a different
muon.

**Terms.**

- *Selected* DSA muon and *good* PF muon: as in notebook 01.
- *Kept next to a PF muon*: a selected DSA muon that survives the cut with a good PF muon within dR < 0.4
  (directions at the vertex).
- *Agreement*: the fraction of selected DSA muons on which the rebuilt cut takes the reference's decision.
  *Discordant* muon: a selected DSA muon on which the two decisions differ.
- *Duplicate* and *distinct*: a selected DSA muon that is the same muon as a good PF muon (matched to the same
  generated muon), or a different muon (matched to a generated muon that no good PF muon is matched to).
- The requirements are named by what they test. The reports and the quoted README call them `G3a` (agreement),
  `G3b` (AOD-removed muons also removed), `G3d` (truth check), `G3f` (ratio of muons kept next to a PF muon) and
  `G4` (yield check).
"""),
code(r"""import os, sys, re, json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.getcwd())
import nb_lib as L
L.set_style()
REP = L.parse_report(os.path.join(L.RESULTS, "report_test_final.txt"))
MU = {t: L.tables(t)[0] for t in L.TEST_ALL}
for t in L.TEST_ALL:
    m = MU[t]
    print(f"{t:6s} {L.NAMES[t]:30s} selected DSA muons {len(m):6d}" + (f", with a generator match {int(m.lxy.notna().sum())}" if "lxy" in m else ""))
"""),
md("## 1. The requirements and the order of events, as written down before the test\n\n"
   "Quoted from `frozen_test/README.md`, section \"Requirements, fixed before the test\":\n\n" + quote(REQUIREMENTS)),
md("Quoted from `frozen_test/README.md`, section \"Order of events (2026-11-24; times are US Central, as in the "
   "cluster logs)\":\n\n" + quote(ORDER)),
md(r"""### How to read the next figure

The times of the order of events above (US Central, 2026-11-24) on one axis: what was read before the pT-scaled
definition and the evaluation code were committed at 17:32 (left of the dashed line), and the time each test sample
was first read after that. The cell below reads the times from the quoted text.
"""),
code(r"""order = open(os.path.join(L.FROZEN, "README.md")).read()
order = order[order.index("## Order of events"):order.index("## How the test is run")]
flat = " ".join(order.split())
ev = [("2022F, 2023D pairs read by the column comparison\n(DSA columns, reference decisions only)", "12:43"),
      ("", "12:52"),
      ("window rule amended", "16:15"), ("arithmetic error in an expectation corrected", "16:35"),
      ("pT-scaled windows, code, thresholds,\nsample list and rule committed", "17:32")]
reads = re.findall(r"`(T\w+)`(?: and `(T\w+)`)? \((\d\d:\d\d)\)", flat[flat.index("Test samples read"):])
for a, b, tm in reads:
    ev.append((a + (" and " + b if b else ""), tm))
tmin = lambda s: int(s[:2]) * 60 + int(s[3:])
for lab, tm in ev:
    assert tm in flat, tm
fig, ax = plt.subplots(figsize=(16, 8), layout="constrained")
# every event on the time axis, its label in one column to the right; the earliest label is the highest, so that no
# two leader lines cross and no line passes through a label
XCOL, YTOP, DY = 20.35, 4.75, 0.4
for k, (lab, tm) in enumerate(ev):
    t = tmin(tm) / 60
    after = tmin(tm) > tmin("17:32")
    col = "#d62728" if after else ("black" if tm == "17:32" else "gray")
    ax.plot(t, 0, "o", color=col, ms=11, zorder=3)
    y = YTOP - DY * k
    ax.plot([t, XCOL - 0.05], [0, y], color=col, lw=0.8)
    text = f"{tm}  " + (lab.replace(chr(10), " ") if lab else "(second file pair of the same comparison)")
    ax.text(XCOL, y, text, fontsize=13, ha="left", va="center", color=col)
ax.axvline(tmin("17:32") / 60, ymax=0.12, ls="--", color="black")
ax.set_xlim(12, 26.5); ax.set_ylim(-0.6, 5.0)
ax.set_yticks([])
ax.set_xticks(range(12, 21))
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(top=False, right=False, which="both")
ax.set_xlabel("time on 2026-11-24 [hours, US Central]", loc="left")
ax.text(12.1, -0.35, "before the definition was committed", fontsize=15, color="gray", va="center")
ax.text(17.65, -0.35, "test samples read", fontsize=15, color="#d62728", va="center")
L.save(fig, "nb03_timeline")   # times only: no CMS label
plt.show()
print("first readings after 17:32:", [(a + ("+" + b if b else ""), tm) for a, b, tm in reads])
"""),
md(r"""**What the figure shows.** No test sample was read with either definition before 17:32. The entries at 12:43 and
12:52 are the column comparison of the 2022F and 2023D file pairs, which looked at the DSA columns and at the
reference's own decisions, as the quoted step 4 states. The nine test samples were then read between 17:40 and
19:46.

## 2. Results per requirement

### How to read the next figure

One panel per requirement; in each panel one column per test sample (and the five collimated files pooled), with
the fixed windows (blue, left) and the pT-scaled windows (red, right) side by side, each with its 95% Clopper-Pearson
interval where the report gives one. The green dashed line is the pass line, the red dotted line the fail line.
Grey markers are results that the plan lists as information only, not as a requirement (for example the
AOD-removed check on the collimated files, or the agreement on the 2022F and 2023D data). Open markers: not
evaluated (the ratio of muons kept next to a PF muon, when the reference has fewer than 100 of them).

- Agreement, in percent. AOD-removed muons also removed: the percentage of the muons the reference removes that
  the rebuilt cut removes too.
- Truth check: the change, in percentage points, of P(removed | duplicate) and P(kept | distinct) against the
  reference.
- Kept next to a PF muon: N(definition) / N(reference), where N counts the selected DSA muons kept next to a good PF
  muon, with the uncertainty printed by the report.
- Yield check: the relative difference of the processor yield, (definition − reference) / reference, in percent,
  4mu (circles) and 2mu2e (squares) channels; a channel with no events in the reference is not drawn.
"""),
code(r"""SAMPLES = ["TP1", "TA1", "TB1", "TP2", "TA2", "POOLED", "T1000", "T24I", "T22F", "T23D", "DATA"]
GROUP = {t: "test_coll" for t in L.TEST_COLL}
GROUP.update(POOLED="test_coll", T1000="test_ttalp", T22F="test_data", T23D="test_data", DATA="test_data")
REPKEY = lambda t, x: ("test_data24", "T24I", x) if t == "T24I" else ((GROUP[t], "POOLED", x) if t in ("POOLED", "DATA") else (GROUP[t], t, x))
xt = {"POOLED": "5 coll.\npooled", "DATA": "3 data\npooled"}
SC = {}
for t in SAMPLES:
    for x in ("G", "G2"):
        r = REP[REPKEY(t, x)]
        k, n, lo, hi, verdict = L.parse_g3b(r["g3b"])
        SC[(t, x)] = dict(agree=(r["agree"], r["n"], r["lo"], r["hi"]), g3a=r["g3a"], g3b=(k, n, lo, hi, verdict),
                          g3f=(r["NX"], r["Nref"], r["ratio"], r["ratio_err"], r["g3f"]))
# truth check (G3d) from the truth tables of the test
TRUTH = {}
for t in L.TEST_COLL + ["T1000"]:
    for x in ("G", "G2"):
        j = json.load(open(os.path.join(L.RESULTS, "per_sample", f"truth_g3d_{t}_{x}.json")))
        a = [b for b in j["bins"] if b["lxy"] == "all"][0]
        TRUTH[(t, x)] = (a["dup_n"], a["dup_removed_ref"], a["dup_removed_g"], a["dist_n"], a["dist_kept_ref"], a["dist_kept_g"])
for x in ("G", "G2"):
    TRUTH[("POOLED", x)] = tuple(np.sum([TRUTH[(t, x)] for t in L.TEST_COLL], axis=0))
# yield check (G4)
CF = {t: {d: L.parse_cutflow(os.path.join(L.PROC_DIR, f"{t}_{d}_cutflow.txt")) for d in ("ref", "G", "G2")} for t in L.TEST_COLL}
Y = {t: {d: {ch: CF[t][d][ch][-1][1] for ch in ("base", "4mu", "2mu2e")} for d in ("ref", "G", "G2")} for t in L.TEST_COLL}
Y["POOLED"] = {d: {ch: sum(Y[t][d][ch] for t in L.TEST_COLL) for ch in ("base", "4mu", "2mu2e")} for d in ("ref", "G", "G2")}

INFO_G3A = {"T22F", "T23D", "DATA"}
REQ_G3B = {"T1000", "T24I", "T22F", "T23D", "DATA"}
REQ_G3F = {"T1000", "T22F", "T23D", "DATA"}
fig, axs = plt.subplots(3, 2, figsize=(16, 18), layout="constrained")
fig.get_layout_engine().set(h_pad=0.25)
xs = np.arange(len(SAMPLES))
def pt(ax, i, x, v, lo=None, hi=None, info=False, open_=False, mk="o"):
    col = "gray" if info else L.COLORS[x]
    off = -0.17 if x == "G" else 0.17
    yerr = None if lo is None else [[v - lo], [hi - v]]
    ax.errorbar(i + off, v, yerr=yerr, fmt=mk, color=col, mfc="none" if open_ else col, ms=9, mew=2, capsize=0)
# agreement (G3a)
ax = axs[0, 0]
for i, t in enumerate(SAMPLES):
    for x in ("G", "G2"):
        k, n, lo, hi = SC[(t, x)]["agree"]
        pt(ax, i, x, 100 * k / n, lo, hi, info=t in INFO_G3A)
ax.axhline(99, ls="--", color="green"); ax.axhline(95, ls=":", color="red")
ax.set_ylim(94, 100.9); ax.set_ylabel("percent")
ax.text(0.03, 0.97, "agreement", transform=ax.transAxes, va="top", fontsize=17, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
# AOD-removed muons also removed (G3b)
ax = axs[0, 1]
for i, t in enumerate(SAMPLES):
    for x in ("G", "G2"):
        k, n, lo, hi, _ = SC[(t, x)]["g3b"]
        pt(ax, i, x, 100 * k / n, lo, hi, info=t not in REQ_G3B)
ax.axhline(99, ls="--", color="green"); ax.axhline(95, ls=":", color="red")
ax.set_ylim(94, 100.9); ax.set_ylabel("percent")
ax.text(0.03, 0.97, "AOD-removed muons also removed", transform=ax.transAxes, va="top", fontsize=17, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
# truth check (G3d)
for j, (lab, ni, ri, gi) in enumerate((("P(removed | duplicate)", 0, 1, 2), ("P(kept | distinct)", 3, 4, 5))):
    ax = axs[1, j]
    for i, t in enumerate(SAMPLES):
        if (t, "G") not in TRUTH:
            continue
        for x in ("G", "G2"):
            tr = TRUTH[(t, x)]
            pt(ax, i, x, 100 * (tr[gi] - tr[ri]) / tr[ni])
    ax.axhline(-1.0, ls="--", color="green"); ax.axhline(0, color="gray", lw=1)
    ax.set_ylim(-3, 2.2); ax.set_ylabel("percentage points")
    ax.text(0.03, 0.97, f"truth check: Δ {lab}", transform=ax.transAxes, va="top", fontsize=17, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
# kept next to a PF muon (G3f)
ax = axs[2, 0]
for i, t in enumerate(SAMPLES):
    for x in ("G", "G2"):
        nx, nref, ratio, err, verdict = SC[(t, x)]["g3f"]
        pt(ax, i, x, ratio, ratio - err, ratio + err, info=t not in REQ_G3F and t != "T24I", open_=verdict.startswith("not evaluated"))
ax.axhline(1.10, ls="--", color="green"); ax.axhline(1.5, ls=":", color="red")
ax.set_ylim(0.9, 1.6); ax.set_ylabel("ratio")
ax.text(0.03, 0.97, "kept next to a PF muon: N(definition) / N(reference)", transform=ax.transAxes, va="top", fontsize=17, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
# yield check (G4)
ax = axs[2, 1]
for i, t in enumerate(SAMPLES):
    if t not in Y:
        continue
    for x in ("G", "G2"):
        for ch, mk in (("4mu", "o"), ("2mu2e", "s")):
            r, v = Y[t]["ref"][ch], Y[t][x][ch]
            if r > 0:
                pt(ax, i, x, 100 * (v - r) / r, mk=mk)
for v in (-2, 2):
    ax.axhline(v, ls="--", color="green")
ax.axhline(0, color="gray", lw=1)
ax.set_ylim(-6, 6.8); ax.set_ylabel("percent")
ax.text(0.03, 0.97, "yield check: (definition − reference) / reference", transform=ax.transAxes, va="top", fontsize=17, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
for ax in axs.ravel():
    ax.set_xticks(xs, [xt.get(t, t) for t in SAMPLES], fontsize=15, rotation=0)
    ax.set_xlim(-0.6, len(SAMPLES) - 0.4)
h = [Line2D([], [], marker="o", ls="", color=L.COLORS["G"], ms=10, label="fixed windows"),
     Line2D([], [], marker="o", ls="", color=L.COLORS["G2"], ms=10, label="pT-scaled windows"),
     Line2D([], [], marker="o", ls="", color="gray", ms=10, label="information only"),
     Line2D([], [], marker="o", ls="", color="gray", mfc="none", mew=2, ms=10, label="not evaluated"),
     Line2D([], [], ls="--", color="green", label="pass line"), Line2D([], [], ls=":", color="red", label="fail line"),
     Line2D([], [], marker="s", ls="", color="black", ms=9, label="yield check: 2mu2e channel")]
fig.legend(handles=h, loc="outside lower center", ncols=4, fontsize=17)
L.labels(axs.ravel(), data=[True, True, False, False, True, False])   # the truth-check and yield panels hold simulation only
L.save(fig, "nb03_scorecard")
plt.show()
print(f"{'sample':7s} {'def':3s} | agreement | G3a | G3b | G3f")
for t in SAMPLES:
    for x in ("G", "G2"):
        s = SC[(t, x)]
        print(f"{t:7s} {x:3s} | {s['agree'][0]}/{s['agree'][1]} = {100*s['agree'][0]/s['agree'][1]:.2f}% [{s['agree'][2]:.2f}, {s['agree'][3]:.2f}] | {s['g3a']} | "
              f"{s['g3b'][0]}/{s['g3b'][1]} {s['g3b'][4]} | {s['g3f'][0]}/{s['g3f'][1]} = {s['g3f'][2]:.3f} +- {s['g3f'][3]:.3f} {s['g3f'][4]}")
for t in L.TEST_COLL + ["POOLED", "T1000"]:
    for x in ("G", "G2"):
        tr = TRUTH[(t, x)]
        print(f"G3d {t:6s} {x:3s}: duplicates removed {tr[2]}/{tr[0]} (reference {tr[1]}), distinct kept {tr[5]}/{tr[3]} (reference {tr[4]})")
for t in L.TEST_COLL + ["POOLED"]:
    print(f"G4 {t:6s}: " + "; ".join(f"{ch} {Y[t]['ref'][ch]} | {Y[t]['G'][ch]} | {Y[t]['G2'][ch]}" for ch in ("base", "4mu", "2mu2e")) + "  (reference | fixed | scaled; base = at least two lepton jets)")
"""),
md(r"""**What the figure shows** (numbers in the printout above, the same as `report_test_final.txt`).

- Agreement: every sample is above the 99% pass line with the pT-scaled windows. The pooled collimated files are at
  99.35% (1,537 of 1,547) with the pT-scaled and 99.29% (1,536 of 1,547) with the fixed windows. The 2mu2e file
  (`TB1`) is at 163 of 164 (99.39%) with the pT-scaled windows and at 162 of 164 (98.78%, between the pass and the
  fail line) with the fixed windows. The intervals of the pooled collimated files reach below 99%; the requirement
  applies to the point estimate.
- AOD-removed muons also removed: met on TTALPto2Mu and on the three data samples, for both definitions.
- Truth check: within one point of the reference on every sample but one. On the first 4mu file at m(Zd) 0.25 GeV
  (`TA1`) the rebuilt cut keeps 92 of 101 distinct muons where the reference keeps 94 (−1.98 points), for both
  definitions.
- Kept next to a PF muon: met on TTALPto2Mu (279 / 273) and on 2023D data. On 2022F data 386 / 345 = 1.119
  (pT-scaled) and 409 / 345 = 1.186 (fixed), between the pass and the fail line. 2024I data are not evaluated
  (62 muons in the reference).
- Yield check: pooled over the five files the yields are equal (118 in 4mu and 37 in 2mu2e for all three sets of
  columns). Per file, `TA1` (22 against 23) and `TP2` (33 against 32) differ by one 4mu event, which is more than
  2% of those yields, for both definitions.

Nothing fails. The two definitions differ only on the 2mu2e file (agreement) among the simulation results, and on
the data in the ratio of muons kept next to a PF muon; each time the pT-scaled windows do better.

## 3. Agreement against Lxy, pT, η and the distance to the nearest good PF muon

### How to read the next four figures

The agreement of the rebuilt cut with the reference, in bins of one variable, for three groups: the five
collimated files pooled, the TTALPto2Mu sample, and the three data samples pooled. Fixed windows blue, pT-scaled
windows red (drawn slightly to the right); 95% Clopper-Pearson intervals; only bins with at least 20 selected DSA
muons. The generated Lxy bins are those of `results/g3a_lxy_bins.txt` (Lxy of the generated muon the DSA muon is
matched to, as in `truth_g3d.py`; muons without a match are not in any bin). The dashed line is 99%. The y axis is
zoomed: the agreement is never far from 100%.
"""),
code(r"""GROUPS = (("collimated signal, 5 files", L.TEST_COLL, False), ("TTALPto2Mu, cτ 1000 mm", ["T1000"], False),
          ("data: 2022F, 2023D, 2024I", L.TEST_DATA, True))
G = {name: pd.concat([MU[t] for t in tags]) for name, tags, _ in GROUPS}
LXY = np.array([0.0, 0.1, 1.0, 10.0, 30.0, 60.0, 110.0, 300.0, 700.0])
VARS = [("lxy", "generated Lxy of the matched muon [cm]", LXY, True),
        ("pt", "pT of the DSA muon [GeV]", np.array([10, 15, 20, 30, 50, 75, 100, 150, 200, 300, 500, 1000]), True),
        ("eta", "η of the DSA muon", np.linspace(-2.4, 2.4, 9), False),
        ("dr_pf", "dR to the nearest good PF muon", np.r_[1e-3, 0.01, 0.03, 0.1, 0.3, 1.0, 5.0], True)]
for var, lab, edges, logx in VARS:
    groups = [g for g in GROUPS if not (var == "lxy" and g[2])]
    fig, axs = plt.subplots(1, len(groups), figsize=(18 if len(groups) == 3 else 14, 7.5), layout="constrained", sharey=True)
    lowest = 100.0
    for ax, (name, tags, isdata) in zip(axs, groups):
        m = G[name]
        v = m[var].values.astype(float)
        if var == "lxy":
            v = np.clip(v, 0.05, None); e = np.r_[0.05, edges[1:]]
        else:
            e = edges
        ok = np.isfinite(v)
        for x, sh in (("G", 0.985 if logx else -0.04), ("G2", 1.015 if logx else 0.04)):
            c, w, k, n, p, lo, hi = L.eff_points(v[ok], (m.keep_ref == m["keep_" + x]).values[ok], e)
            cc = c * sh if logx else c + sh
            ax.errorbar(cc, 100 * p, yerr=[100 * (p - lo), 100 * (hi - p)], fmt="o", ms=7, color=L.COLORS[x], label=L.DEFS[x])
            lowest = min(lowest, 100 * lo.min()) if len(lo) else lowest
            if x == "G2" and var in ("dr_pf", "eta"):
                print(f"  {var}, {name}, scaled windows: " + ", ".join(f"[{a:.3g}, {b_:.3g}) {kk}/{nn}" for a, b_, kk, nn in zip(c - w, c + w, k, n)))
        ax.axhline(99, ls="--", color="gray")
        if logx:
            ax.set_xscale("log"); L.log_minor(ax, "x")
        if var == "pt":
            ax.set_xticks([20, 50, 100, 200, 500], ["20", "50", "100", "200", "500"])
        ax.set_xlabel(lab, fontsize=20)
        ax.text(0.04, 0.05, name, transform=ax.transAxes, fontsize=19, va="bottom")
    axs[0].set_ylim(min(90, np.floor(lowest) - 1), 100.8)   # no interval cut by the axis
    print(f"{var}: lowest lower edge of an interval {lowest:.2f}%")
    axs[0].set_ylabel("agreement with the reference [%]")
    h_, l_ = axs[0].get_legend_handles_labels()
    h_.append(Line2D([], [], ls="--", color="gray")); l_.append("99%: the agreement requirement of the test")
    fig.legend(h_, l_, loc="outside lower center", ncols=3, fontsize=19)
    L.labels(axs, data=[g[2] for g in groups], fontsize=20)
    L.save(fig, f"nb03_agreement_vs_{var}")
    plt.show()
for name, tags, isdata in GROUPS:
    m = G[name]
    for x in ("G", "G2"):
        d = m.keep_ref != m["keep_" + x]
        low = m.pt < 20
        print(f"{name}, {L.DEFS[x]}: disagreements {int(d.sum())} of {len(m)}; with pT < 20 GeV {int(d[low].sum())} of {int(low.sum())} "
              f"({100*d[low].mean():.2f}%), pT ≥ 20 GeV {int(d[~low].sum())} of {int((~low).sum())} ({100*d[~low].mean():.2f}%)")
"""),
md(r"""**What the figures show.** Against Lxy, pT and η the agreement is above 96% in every bin with at least 20 muons
and above 99% in most. The disagreements gather at low pT (printout: in data 0.66% of the muons below 20 GeV with
the pT-scaled windows against 0.06% above), where notebook 02 found the rebuilt outer direction of a soft PF muon
least precise. Against the distance to the nearest good PF muon the agreement is highest close to it and lowest at
intermediate distances, about 0.1 to 1. There it falls to 90.1% in data between 0.3 and 1 (601 of 667 with the
pT-scaled windows) and to 95.7% in the collimated signal between 0.1 and 0.3 (90 of 94; printout). Against Lxy
(simulation only) the lowest agreement of the pooled collimated files is in the 30 to 60 cm bin (288 of 293,
98.29%; the requirement applies to bins with more than 500 muons, see the check cell). Against η no region stands
out beyond the statistics of the bins.

## 4. The muons on which the decisions differ

### How to read the next figure

For the four samples with an AOD or LLPNanoAOD reference (TTALPto2Mu and the three data samples), every
discordant muon was passed through the rebuilt cut again with the reference's shared count, the reference's outer
directions, or both put in place of the rebuilt ones. The smallest such change that restores the reference's
decision was recorded (`results/discordant_muons/cause_split.txt`, from `slots_*.txt`). The bars count the
discordant muons by that cause: restored by the count only, by the directions only, by either, only by both
together, by none. Left: muons the reference removes and the rebuilt cut keeps; right: muons the reference keeps
and the rebuilt cut removes. Fixed windows hatched, pT-scaled windows filled.
"""),
code(r"""CS = {}
cur = None
for line in open(os.path.join(L.RESULTS, "discordant_muons", "cause_split.txt")):
    mm = re.match(r"== slots_(\w+)_(G2?)\.txt: discordant muons (\d+)", line)
    if mm:
        cur = (mm.group(1), mm.group(2)); CS[cur] = {"total": int(mm.group(3))}; continue
    mm = re.match(r"\s+(reference removes, definition keeps|reference keeps, definition removes): (\d+) \| count only (\d+), direction only (\d+), either (\d+), both needed (\d+), none (\d+)", line)
    if mm and cur:
        CS[cur][mm.group(1)] = [int(v) for v in mm.groups()[1:]]
CATS = ["count only", "direction only", "either", "both needed", "none"]
TAGS4 = ["T1000", "T24I", "T22F", "T23D"]
fig, axs = plt.subplots(1, 2, figsize=(16, 8.5), layout="constrained", sharey=True)
colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd", "#7f7f7f"]
for ax, kind in zip(axs, ("reference removes, definition keeps", "reference keeps, definition removes")):
    xs = np.arange(len(TAGS4))
    for x, hatch, off in (("G", "//", -0.2), ("G2", None, 0.2)):
        bottom = np.zeros(len(TAGS4))
        for ci, cat in enumerate(CATS):
            v = np.array([CS[(t, x)][kind][1 + ci] if (t, x) in CS else 0 for t in TAGS4])
            ax.bar(xs + off, v, 0.38, bottom=bottom, color=colors[ci], hatch=hatch, edgecolor="white" if hatch else colors[ci],
                   label=cat if x == "G2" else None)
            bottom += v
        for xx, b_, t in zip(xs + off, bottom, TAGS4):
            if (t, x) in CS:
                ax.text(xx, b_ + 1, f"{int(b_)}", ha="center", va="bottom", fontsize=13)
            else:
                ax.text(xx, 2, "same decisions\nas fixed windows", ha="center", va="bottom", fontsize=11, rotation=90)
    ax.set_xticks(xs, [L.NAMES[t].replace(", ", "\n") for t in TAGS4], fontsize=15)
    ax.text(0.03, 0.97, kind.replace("definition", "rebuilt cut"), transform=ax.transAxes, va="top", fontsize=17)
axs[0].set_ylabel("discordant selected DSA muons")
axs[0].set_ylim(0, 120)
from matplotlib.patches import Patch
h_, l_ = axs[1].get_legend_handles_labels()
h_ += [Patch(facecolor="white", edgecolor="black", hatch="///"), Patch(facecolor="white", edgecolor="black", lw=2)]
l_ += ["hatched bar: fixed windows", "plain bar: pT-scaled windows"]
axs[1].legend(h_, l_, loc="center right", fontsize=16, title="restored by the reference's", title_fontsize=16)
L.labels(axs, data=True)   # TTALPto2Mu is simulation, the other three are data
L.save(fig, "nb03_discordant_causes")
plt.show()
for k, v in CS.items():
    print(k, v)
"""),
md(r"""**What the figure shows.** TTALPto2Mu has no table for the pT-scaled windows: the two definitions take the
same decisions there. The largest group is on 2022F data: the muons the reference removes and the rebuilt cut keeps
(76 with the pT-scaled windows, 97 with the fixed ones). On TTALPto2Mu and on 2024I data the outer direction alone
restores the reference's decision for most of them. On 2022F data the shared count alone does so for about half
(36 of 76 with the pT-scaled windows) and the directions alone for a third (25). The study README notes that in all
25 direction-only cases of 2022F the PF muon that removes the DSA muon in the reference is below 10 GeV. No
discordant muon needs a change other than these two.

### How to read the next figure

The discordant muons of the pT-scaled windows (red, all nine test samples; simulation and data together, since there
are few) against all selected DSA muons (grey), as fractions of their totals: DSA muon pT (left), dR to the nearest
good PF muon (middle; muons with no good PF muon in the event to the right of 5), and generated Lxy of the
simulation muons with a generator match (right).
"""),
code(r"""allm = pd.concat([MU[t] for t in L.TEST_ALL])
dis = allm[allm.keep_ref != allm.keep_G2]
fig, axs = plt.subplots(1, 3, figsize=(18, 7.5), layout="constrained")
for ax, (var, lab, e, logx) in zip(axs, [("pt", "pT of the DSA muon [GeV]", np.geomspace(10, 1000, 21), True),
                                         ("dr_pf", "dR to the nearest good PF muon", np.geomspace(1e-3, 10, 21), True),
                                         ("lxy", "generated Lxy [cm]", np.geomspace(0.01, 1000, 21), True)]):
    a, d = allm[var].values.astype(float), dis[var].values.astype(float)
    if var == "dr_pf":
        a, d = np.where(np.isfinite(a), a, 9), np.where(np.isfinite(d), d, 9)
    a, d = a[np.isfinite(a)], d[np.isfinite(d)]
    a, d = np.clip(a, e[0], e[-1] * 0.999), np.clip(d, e[0], e[-1] * 0.999)
    ax.hist(a, e, weights=np.full(len(a), 1 / len(a)), histtype="stepfilled", color="#cccccc", label=f"all selected ({len(a):,})")
    ax.hist(d, e, weights=np.full(len(d), 1 / len(d)), histtype="step", lw=2.5, color=L.COLORS["G2"], label=f"discordant ({len(d)})")
    ax.set_xscale("log"); L.log_minor(ax, "x")
    ax.set_xlabel(lab, fontsize=20)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.35)
    L.opaque_legend(ax, loc="upper right", fontsize=17)
axs[0].set_ylabel("fraction of muons")
L.labels(axs, data=[True, True, False], fontsize=20)   # Lxy: simulation only
L.save(fig, "nb03_discordant_kinematics")
plt.show()
print(f"discordant (scaled windows) {len(dis)} of {len(allm)}; pT < 20 GeV: {int((dis.pt < 20).sum())} ({100*(dis.pt < 20).mean():.0f}%) "
      f"against {100*(allm.pt < 20).mean():.0f}% of all; dR to a good PF muon < 0.4: {int((dis.dr_pf < 0.4).sum())} "
      f"({100*(dis.dr_pf < 0.4).mean():.0f}%) against {100*(allm.dr_pf < 0.4).mean():.0f}% of all")
"""),
md(r"""**What the figure shows.** The discordant muons are softer than the selected muons as a whole (78% below 20 GeV
against 33%; printout). Most of them have a good PF muon within dR < 0.4 (75%, against 94% of all), but they sit at
larger distances than the bulk: the selected DSA muons peak near 0.02, the discordant ones between 0.1 and 0.5,
where the previous figures show the lowest agreement. In Lxy (simulation only, 18 muons) they lie at 5 cm and beyond,
none at the short decay lengths where a large share of all selected muons is.

## 5. Data: DSA muons kept next to a PF muon

On data only muon counts were made: no event selection, no lepton jets. N counts the selected DSA muons that the
cut keeps and that have a good PF muon within dR < 0.4. A duplicate of a PF muon that survives the cut would be
among them, and such a muon could form a two-muon lepton jet with that PF muon.

### How to read the next figure

Left: N for the reference (black), the fixed windows (blue) and the pT-scaled windows (red), per data sample and
summed. The number above each rebuilt bar is the ratio to the reference with the uncertainty printed by the report.
Right: for each data sample, the distribution of the distance to the nearest good PF muon of the kept selected DSA
muons with a good PF muon closer than 1, reference (black line) against the pT-scaled windows (red) and the fixed
windows (blue dashed); the dotted line is 0.4.
"""),
code(r"""fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 8), layout="constrained", width_ratios=[1, 1.2])
DT = ["T22F", "T23D", "T24I", "DATA"]
for i, t in enumerate(DT):
    nref = SC[(t, "G")]["g3f"][1]
    a1.bar(i - 0.27, nref, 0.26, color="black", label="reference" if i == 0 else None)
    for x, off in (("G", 0.0), ("G2", 0.27)):
        nx, _, ratio, err, _ = SC[(t, x)]["g3f"]
        a1.bar(i + off, nx, 0.26, color=L.COLORS[x], label=L.DEFS[x] if i == 0 else None)
        a1.text(i + off, nx + 12, f"{ratio:.3f} ± {err:.3f}", ha="center", va="bottom", fontsize=13, rotation=90)
a1.set_xticks(range(4), ["2022F", "2023D", "2024I", "sum"])
a1.set_ylabel("selected DSA muons kept\nnext to a good PF muon")
a1.set_ylim(0, 1000)
a1.legend(loc="upper left", fontsize=16)
e = np.geomspace(1e-3, 1, 25)
ls = {"T22F": "-", "T23D": "-", "T24I": "-"}
for t, off in (("T22F", 1.0), ("T23D", 1.0), ("T24I", 1.0)):
    m = MU[t]
    for x, col, sty in (("ref", "black", "-"), ("G2", L.COLORS["G2"], "-"), ("G", L.COLORS["G"], "--")):
        sel = m["keep_" + x] & (m.dr_pf < 1)
        a2.hist(np.clip(m.dr_pf[sel], e[0], e[-1] * 0.999), e, histtype="step", lw=2, ls=sty, color=col,
                label=f"{L.NAMES[t]}, {'reference' if x == 'ref' else L.DEFS[x]}" if t == "T22F" else None)
a2.axvline(0.4, ls=":", color="gray")
a2.set_xscale("log"); a2.set_yscale("log"); L.log_minor(a2); L.log_minor(a2, "x")
a2.set_xlabel("dR to the nearest good PF muon"); a2.set_ylabel("kept selected DSA muons")
h = [Line2D([], [], color="black", lw=2, label="reference"), Line2D([], [], color=L.COLORS["G2"], lw=2, label="pT-scaled windows"),
     Line2D([], [], color=L.COLORS["G"], lw=2, ls="--", label="fixed windows"), Line2D([], [], color="gray", ls=":", label="dR = 0.4")]
a2.legend(handles=h, loc="upper left", fontsize=16, title="2022F, 2023D and 2024I\n(one curve each)", title_fontsize=15)
L.labels([a1, a2], data=True)
L.save(fig, "nb03_data_kept_near")
plt.show()
for t in DT:
    print(t, " | ".join(f"{L.DEFS[x]}: {SC[(t, x)]['g3f'][0]}/{SC[(t, x)]['g3f'][1]} = {SC[(t, x)]['g3f'][2]:.3f} +- {SC[(t, x)]['g3f'][3]:.3f}, {SC[(t, x)]['g3f'][4]}" for x in ("G", "G2")))
for t in L.TEST_DATA:
    m = MU[t]
    for x in ("ref", "G", "G2"):
        k = m["keep_" + x]
        print(f"{t} {x:3s}: kept {int(k.sum())}, of which dR < 0.05 to a good PF muon {int((k & (m.dr_pf < 0.05)).sum())}, 0.05-0.4 {int((k & (m.dr_pf >= 0.05) & (m.dr_pf < 0.4)).sum())}")
"""),
md(r"""**What the figure shows.** On all three data samples the rebuilt cut keeps more DSA muons next to a good PF
muon than the reference, and the pT-scaled windows keep fewer than the fixed ones: summed, 759 (pT-scaled) and 796
(fixed) against 699, ratios 1.086 ± 0.014 and 1.139 ± 0.017. On 2022F data the pT-scaled ratio, 1.119 ± 0.024, lies
between the pass line 1.10 and the fail line 1.5. On 2023D data it is 1.055 ± 0.019 (met). On 2024I data the
reference holds 62 such muons, fewer than the 100 the requirement needs, and the ratio 65 / 62 is not evaluated.
The excess is not at the smallest distances: below 0.05 the rebuilt cut keeps slightly fewer muons than the
reference (2022F: 110 with the pT-scaled windows against 116). The excess lies between 0.05 and 0.4 (276 against
229 on 2022F, 215 against 196 on 2023D; printout), the distances at which section 3 shows the lowest agreement.
Whether any of these muons pass the rest of the selection and form a lepton jet with the PF muon has not been
measured (study README, section 8).

## 6. Processor yields on the collimated signal files

The processor of the analysis (the `sidm` package as used in the test, with the three changes listed in
`frozen_test/build/pkg_provenance.txt`) was run on each collimated file three times: with the reference columns,
with the fixed windows and with the pT-scaled windows, all else equal. Simulation only.

### How to read the next figure

For each of the five files, the number of events after each step of the base selection, the last step being at
least two lepton jets, and the 4mu and 2mu2e channels (from `proc/<TAG>_{ref,G,G2}_cutflow.txt`). Upper panel:
events of the reference run (bars) with the two rebuilt runs as markers; lower panel: rebuilt minus reference, in
events.
"""),
code(r"""steps = [s for s, _ in CF["TP1"]["ref"]["base"]]
short = {"None": "all", "pass triggers": "trigger", "PV filter": "PV", ">=2 muons (pf or dsa) pT > 26 GeV": "2 μ, pT > 26",
         "all cosAlpha(mu, mu) > -0.99": "cos α", ">=2 LJs": "≥ 2 LJs"}
labels_ = [short.get(s, s) for s in steps] + ["4mu", "2mu2e"]
fig = plt.figure(figsize=(18, 11), layout="constrained")
gs = fig.add_gridspec(2, 5, height_ratios=[3, 1.2])
axes = []
for j, t in enumerate(L.TEST_COLL):
    ax = fig.add_subplot(gs[0, j]); axd = fig.add_subplot(gs[1, j], sharex=ax)
    vals = {d: [v for _, v in CF[t][d]["base"]] + [Y[t][d]["4mu"], Y[t][d]["2mu2e"]] for d in ("ref", "G", "G2")}
    xs = np.arange(len(labels_))
    ax.bar(xs, vals["ref"], color="#cccccc", label="reference")
    for x, off in (("G", -0.15), ("G2", 0.15)):
        ax.plot(xs + off, vals[x], "o", color=L.COLORS[x], ms=6, label=L.DEFS[x])
        axd.plot(xs + off, np.array(vals[x]) - np.array(vals["ref"]), "o", color=L.COLORS[x], ms=7)
    axd.axhline(0, color="gray", lw=1)
    axd.set_ylim(-2.5, 2.5)
    ax.set_ylim(0, 230)
    ax.tick_params(labelbottom=False)
    axd.set_xticks(xs, labels_, rotation=90, fontsize=13)
    ax.text(0.96, 0.97, L.NAMES[t].replace(", m(Zd)", "\nm(Zd)").replace(", file", "\nfile"), transform=ax.transAxes, ha="right", va="top", fontsize=14)
    if j == 0:
        ax.set_ylabel("events (raw)"); axd.set_ylabel("rebuilt −\nreference", fontsize=15)
    axes.append(ax)
h_, l_ = axes[0].get_legend_handles_labels()
fig.legend(h_, l_, loc="outside lower center", ncols=3, fontsize=17)
L.labels(axes, data=False, fontsize=14)
L.save(fig, "nb03_cutflows")
plt.show()
"""),
md(r"""**What the figure shows.** The three runs select the same events at every step except two. On `TP1` and `TB1`
the step "at least two muons above 26 GeV" (and the next one) differs by one event, without changing the number of
events with two lepton jets. In the 4mu channel `TA1` loses one event and `TP2` gains one, with either
definition. Summed over the five files: 482 events with two lepton jets, 118 in 4mu and 37 in 2mu2e for all three
sets of columns.

### How to read the next figure

Histograms of the processor, summed over the five files, in the 4mu channel: number of PF muons, PF muon pT, and
the numbers of PF and DSA muons in muon-type lepton jets. Upper panels: reference (grey), fixed windows (blue) and
pT-scaled windows (red), each divided by the sum of the reference histogram (the processor's weights use a
placeholder luminosity, so only shapes and ratios are meaningful). Lower panels: rebuilt over reference. PF muon pT
is merged into bins 25 to 200 GeV wide and drawn per 25 GeV, so that a wide bin is not drawn taller than its content
per GeV. The cell prints, per file, how many of the 22 histograms are identical in the three runs.
"""),
code(r"""from coffea import util
if L.PKG not in sys.path:
    sys.path.insert(0, L.PKG)   # the package of the test, to unpickle its outputs (as cmp_coffea.py does with PYTHONPATH)
H = {}
for t in L.TEST_COLL:
    for d in ("ref", "G", "G2"):
        (_, o), = util.load(os.path.join(L.PROC_DIR, f"{t}_{d}.coffea")).items()
        H[(t, d)] = o["hists"]
for t in L.TEST_COLL:
    names = sorted(H[(t, "ref")])
    same = [n for n in names if all(np.array_equal(H[(t, "ref")][n].values(flow=True), H[(t, x)][n].values(flow=True)) for x in ("G", "G2"))]
    print(f"{t}: histograms {len(names)}, identical in the three runs {len(same)}; differing: {sorted(set(names) - set(same)) or 'none'}")

def summed(name, d, ch, axis=None):
    h = sum(H[(t, d)][name] for t in L.TEST_COLL)[{"channel": ch}]
    if axis is not None:
        h = h.project(axis)
    return h

RATIOS = {}
PANELS = [("muon_n", None, "number of PF muons"), ("muon_pt", None, "PF muon pT [GeV]"),
          ("mu_lj_pfN_dsaN", "mu_lj_pfN", "PF muons per muon-type lepton jet"), ("mu_lj_pfN_dsaN", "mu_lj_dsaN", "DSA muons per muon-type lepton jet")]
fig = plt.figure(figsize=(16, 14), layout="constrained")
gs = fig.add_gridspec(5, 2, height_ratios=[3, 1.2, 0.45, 3, 1.2])
fig.add_subplot(gs[2, :]).set_visible(False)
axes = []
for k, (name, axis, lab) in enumerate(PANELS):
    r0 = 3 * (k // 2)
    ax = fig.add_subplot(gs[r0, k % 2]); axr = fig.add_subplot(gs[r0 + 1, k % 2], sharex=ax)
    href = summed(name, "ref", "4mu", axis)
    edges = href.axes[0].edges
    vals = {d: summed(name, d, "4mu", axis).values() for d in ("ref", "G", "G2")}
    if name == "muon_pt":   # 5 GeV bins hold single muons: merge into wider bins before any ratio
        new = np.array([0, 25, 50, 75, 100, 150, 200, 300, 500])
        idx = np.digitize(0.5 * (edges[1:] + edges[:-1]), new) - 1
        vals = {d: np.bincount(idx, weights=v, minlength=len(new) - 1)[:len(new) - 1] for d, v in vals.items()}
        edges = new
    norm_ = vals["ref"].sum()
    per = np.diff(edges) / 25 if name == "muon_pt" else 1   # unequal pT bins: drawn per 25 GeV, so wide bins do not look taller
    vr = vals["ref"] / norm_ / per
    ax.stairs(vr, edges, fill=True, color="#cccccc", label="reference")
    cen = 0.5 * (edges[1:] + edges[:-1])
    for x, sty, sh in (("G", "--", -0.15), ("G2", "-", 0.15)):
        v = vals[x] / norm_ / per
        ax.stairs(v, edges, color=L.COLORS[x], lw=2, ls=sty, label=L.DEFS[x])
        filled = vr > 0   # no ratio where the reference bin is empty
        rat = np.where(filled, v / np.where(filled, vr, 1), np.nan)
        xs_ = cen + sh * (edges[1:] - edges[:-1])
        inside = filled & (rat >= 0.8) & (rat <= 1.2)
        axr.plot(xs_[inside], rat[inside], "o", color=L.COLORS[x], ms=7)
        for lim, mk in ((1.2, "^"), (0.8, "v")):   # outside the range: an arrow marker at the edge
            out = filled & ((rat > 1.2) if lim > 1 else (rat < 0.8))
            axr.plot(xs_[out], np.full(out.sum(), lim - 0.02 if lim > 1 else lim + 0.02), mk, color=L.COLORS[x], ms=10)
        RATIOS[(name, axis, x)] = rat
    nz = np.flatnonzero(vr > 0)
    ax.set_xlim(edges[0], edges[min(nz[-1] + 2, len(edges) - 1)] if len(nz) else edges[-1])
    ax.set_ylim(0, vr.max() * 1.45)
    ax.tick_params(labelbottom=False)
    axr.axhline(1, color="gray", lw=1); axr.set_ylim(0.8, 1.2)
    axr.set_xlabel(lab); axr.set_ylabel("rebuilt /\nreference", fontsize=15)
    ax.set_ylabel("fraction of the reference" + (" per 25 GeV" if name == "muon_pt" else ""), fontsize=17)
    if k == 0:
        ax.legend(loc="upper right", fontsize=16, title="4mu channel, 5 files", title_fontsize=16)
    axes.append(ax)
L.labels(axes, data=False, fontsize=18)
L.save(fig, "nb03_processor_histograms_4mu")
plt.show()
for (name, axis, x), rat in RATIOS.items():
    out = np.isfinite(rat) & ((rat < 0.8) | (rat > 1.2))
    print(f"{axis or name}, {L.DEFS[x]}: ratio in {int(np.isfinite(rat).sum())} filled bins, between {np.nanmin(rat):.3f} and {np.nanmax(rat):.3f}; outside 0.8-1.2: {int(out.sum())}")
"""),
md(r"""**What the figure shows.** The distributions of the three runs agree within the one-event differences of the
cutflow. On two of the five files (`TP1`, `TB1`) all 22 histograms are identical in the three runs (printout). On
`TA1` and `TP2` the PF muon histograms differ by the event that enters or leaves the 4mu channel, and on `TA2` two
lepton-jet histograms differ without a change of the yields. The yields summed over the five files are equal.

## Checks against the committed files

- `results/report_test_final.txt`: for every test sample and both definitions, the selected muons, the two kinds of
  disagreement, the agreement and its interval, the AOD-removed check, and N of the ratio of muons kept next to a PF
  muon, recomputed here from the per-muon tables and compared with the values drawn in section 2 (which are read
  from the report); the pooled lines; the truth-check numbers against the report's truth lines; the processor yields
  per file and pooled.
- The numbers quoted from the study README: pooled collimated 1,537 / 1,547 (pT-scaled) and 1,536 / 1,547 (fixed),
  `TB1` 163 / 164 and 162 / 164, TTALPto2Mu 3,892 of 3,900, 2024 data 5,092 of 5,101, the yields 118 and 37.
- `results/g3a_lxy_bins.txt`: muons and discordant muons per generated-Lxy bin, per sample and for the pooled
  collimated files, both definitions.
- `results/discordant_muons/slots_*.txt` and `cause_split.txt`: the discordant muons found here are the muons listed
  there (event and DSA index), and the cause totals equal the discordant counts.
- The two quoted sections of `frozen_test/README.md` are still in the README word for word.
"""),
code(r"""def norm(s):
    return " ".join(s.split())
readme = norm(open(os.path.join(L.STUDY, "README.md")).read())
ft = open(os.path.join(L.FROZEN, "README.md")).read()
assert REQ_TEXT in ft and ORDER_TEXT in ft
print("quoted sections of frozen_test/README.md: present word for word")
# report rows against the tables
n = 0
for (grp, tag, x), v in REP.items():
    if tag == "POOLED":
        tags = {"test_coll": L.TEST_COLL, "test_ttalp": ["T1000"], "test_data": L.TEST_DATA, "test_data24": ["T24I"]}[grp]
        m = pd.concat([MU[t] for t in tags])
    else:
        m = MU[tag]
    c = L.counts(m, x)
    p, plo, phi = L.cp(c["kk"] + c["rr"], c["n"])
    g3b = L.parse_g3b(v["g3b"])
    assert (c["n"], c["a"], c["b"], c["kk"] + c["rr"], c["Nref"], c["NX"]) == (v["n"], v["a"], v["b"], v["agree"], v["Nref"], v["NX"]), (grp, tag, x, c, v)
    assert (c["rr"], c["b"] + c["rr"]) == g3b[:2]
    assert abs(100 * plo - v["lo"]) < 0.006 and abs(100 * phi - v["hi"]) < 0.006, (tag, x, plo, phi, v)
    assert abs(np.sqrt(c["an"] + c["bn"]) / c["Nref"] - v["ratio_err"]) < 0.0006
    n += 1
print("report_test_final.txt: counts, intervals, G3b and G3f reproduced for", n, "rows")
# README numbers
for s in ("1,537 of 1,547", "3,892 of 3,900", "5,092 of 5,101", "118 events in the 4mu channel and 37 in the 2mu2e channel"):
    assert s in readme, s
cc = {x: L.counts(pd.concat([MU[t] for t in L.TEST_COLL]), x) for x in ("G", "G2")}
assert (cc["G2"]["kk"] + cc["G2"]["rr"], cc["G"]["kk"] + cc["G"]["rr"], cc["G"]["n"]) == (1537, 1536, 1547)
tb = {x: L.counts(MU["TB1"], x) for x in ("G", "G2")}
assert (tb["G2"]["kk"] + tb["G2"]["rr"], tb["G"]["kk"] + tb["G"]["rr"], tb["G"]["n"]) == (163, 162, 164)
c1 = L.counts(MU["T1000"], "G2"); assert (c1["kk"] + c1["rr"], c1["n"]) == (3892, 3900)
c2 = L.counts(MU["T24I"], "G2"); assert (c2["kk"] + c2["rr"], c2["n"]) == (5092, 5101)
assert Y["POOLED"]["ref"]["4mu"] == Y["POOLED"]["G"]["4mu"] == Y["POOLED"]["G2"]["4mu"] == 118
assert Y["POOLED"]["ref"]["2mu2e"] == Y["POOLED"]["G"]["2mu2e"] == Y["POOLED"]["G2"]["2mu2e"] == 37
print("README numbers reproduced: 1537/1547, 1536/1547, TB1 163/164 and 162/164, 3892/3900, 5092/5101, yields 118 and 37")
# G3d and G4 against the report's text
rt = open(os.path.join(L.RESULTS, "report_test_final.txt")).read()
for t in L.TEST_COLL + ["T1000"]:
    blk = rt[rt.index(f"\n{t}\n  "):]
    line = [l for l in blk.splitlines() if l.strip().startswith("all ")][0]
    trG, trG2 = TRUTH[(t, "G")], TRUTH[(t, "G2")]
    want = (f"duplicates {trG[0]:5d}: removed by reference {trG[1]} ", f"frozen G {trG[2]} ", f"successor {trG2[2]} ",
            f"distinct {trG[3]:5d}: kept by reference {trG[4]} ", f"frozen G {trG[5]} ", f"successor {trG2[5]} ")
    assert all(w in line for w in want), (t, line, want)
pl = rt[rt.index("pooled, with intervals: P(removed | duplicate)"):]
trG, trG2 = TRUTH[("POOLED", "G")], TRUTH[("POOLED", "G2")]
assert f"reference {trG[1]}/{trG[0]}" in pl and f"frozen G {trG[2]}/{trG[0]}" in pl and f"successor {trG2[2]}/{trG2[0]}" in pl
for t in L.TEST_COLL:
    line = [l for l in rt.splitlines() if l.startswith(f"{t}: >=2 LJs")][0]
    for ch, lab in (("base", ">=2 LJs"), ("4mu", "4mu"), ("2mu2e", "2mu2e")):
        assert f"{lab} {Y[t]['ref'][ch]} | {Y[t]['G'][ch]} | {Y[t]['G2'][ch]}" in line, (t, ch, line)
pooled = [l for l in rt.splitlines() if l.startswith("POOLED over 5 files")][0]
for ch, lab in (("base", ">=2 LJs"), ("4mu", "4mu"), ("2mu2e", "2mu2e")):
    assert f"{lab} {Y['POOLED']['ref'][ch]} | {Y['POOLED']['G'][ch]} | {Y['POOLED']['G2'][ch]}" in pooled
print("G3d truth lines and G4 yields: equal to report_test_final.txt")
# Lxy bins
LB = L.parse_lxy_bins()
lab_of = lambda lo, hi: f"{lo:g}-{hi:g}"
for x in ("G", "G2"):
    for tag in L.TEST_COLL + ["T1000", "collimated"]:
        m = pd.concat([MU[t] for t in L.TEST_COLL]) if tag == "collimated" else MU[tag]
        m = m[m.lxy.notna()]
        got = []
        for lo, hi in zip(LXY[:-1], LXY[1:]):
            s = m[(m.lxy >= lo) & (m.lxy < hi)]
            if len(s):
                got.append((lab_of(lo, hi), len(s), int((s.keep_ref != s["keep_" + x]).sum())))
        assert got == LB[(x, tag)], (x, tag, got, LB[(x, tag)])
print("g3a_lxy_bins.txt: muons and discordant muons per Lxy bin reproduced (5 files, T1000, pooled; both definitions)")
# discordant muons against slots files and cause_split
for t, x in [(t, x) for t in ("T1000", "T24I", "T22F", "T23D") for x in ("G", "G2") if os.path.exists(os.path.join(L.RESULTS, "discordant_muons", f"slots_{t}_{x}.txt"))]:
    listed = set(re.findall(r"^===== (\d+):(\d+):(\d+) DSA (\d+):", open(os.path.join(L.RESULTS, "discordant_muons", f"slots_{t}_{x}.txt")).read(), re.M))
    listed = {tuple(int(v) for v in k) for k in listed}
    m = MU[t]
    d = m[m.keep_ref != m["keep_" + x]]
    mine = set(zip(d.run, d.lumi, d.event, d.idx))
    assert mine == listed, (t, x, len(mine), len(listed))
    assert CS[(t, x)]["total"] == len(mine) == sum(v[0] for k, v in CS[(t, x)].items() if k != "total")
print("discordant muons: equal to the slots_*.txt lists and to the cause_split.txt totals")
print("all checks passed")
"""),
]

# the quoted texts, for the check cell
cells[-1].source = (f"REQ_TEXT = {REQUIREMENTS!r}\nORDER_TEXT = {ORDER!r}\n" + cells[-1].source)
nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "03_frozen_test.ipynb")
nbf.write(nb, out)
print("wrote", out)
