"""Builder of 08_stored_segment_matches.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 08_stored_segment_matches.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root."""
import os
import sys

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import nb_lib as KL   # the sample key

md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell
TEST = ["TP1", "TA1", "TB1", "TP2", "TA2", "T1000", "T24I", "T22F", "T23D"]

cells = [
md(r"""# 08. The displaced muon's stored segment matches: the method that was not adopted

**Question.** MiniAOD keeps, for every displaced PAT muon (`slimmedDisplacedMuons`), its matches to muon-chamber
segments. Why are the cross-cleaning inputs not simply read from those stored segment matches?

**The two methods.** Both start from the DSA track of MiniAOD, which has no hits, and both count, for each of the
first five PF muons, the segments it shares with the DSA muon.

- *Stored segment matches.* The DSA track is linked to its displaced PAT muon by identical kinematics of the
  standalone track embedded in that PAT muon. The DSA muon's segments are taken to be that PAT muon's arbitrated
  segment matches, in stations where the DSA hit pattern has valid DT or CSC hits. A PF muon shares a segment when it
  has a segment match in the same chamber at the same local position. This was the study's first approach.
- *Propagation (the method adopted).* The DSA track itself is propagated to each chamber where a PF muon has a
  segment match, and the segment counts as shared when the track passes within a window around it (notebook 02).
  Two window sizes were tested: *fixed windows* (3 cm by 5 cm) and *pT-scaled windows* (the same windows widened by
  the factor 20 GeV / pT for DSA muons below 20 GeV). The pT-scaled windows are the definition proposed. In the code
  and the printouts the propagation is `G`; `G2`, "G scaled" and the "G" of the ten examples of section 4 are its
  pT-scaled version.

In both, the denominator `nSegments` can come from the DSA hit pattern. The first version of the stored-match method
used its own count of the arbitrated segments and, as outer directions, the positions of the displaced muon's track
at its outermost matched chamber; both versions are shown below.

**Samples.** Every sample with a diagnostic file of our producer and a reference: the nine test samples, the 17
development samples (including the four era files) and 52 chunks of further signal events, read after the test. The
diagnostic files carry, on the same muons, the columns of both methods, the class of the track and the index and type
of its displaced PAT muon.

**Terms.**

- *Our producer*: the CMSSW package of this study (`cmssw/`), which writes the ntuples from MiniAOD. Its diagnostic
  build writes extra columns, among them those of the stored-match method.
- *The reference*: the cross-cleaning columns computed from AOD, where the DSA hits exist.
- *Selected* DSA muon: pT > 10 GeV, |η| < 2.4 and the displaced ID. *Good* PF muon: loose ID, pT > 5 GeV,
  |η| < 2.4, more than three DT plus CSC hits.
- *Cut `all`*: the DSA cross-cleaning cut (`sidm/definitions/cuts.py`). It removes a selected DSA muon when, for a
  good PF muon among the first five PF muons of the event, the two share at least one segment (n ≥ 1) and either
  n / `nSegments` ≥ 0.34 with their directions at the outermost muon station within ΔR 0.1, or n / `nSegments` ≥ 1.
- *The test* (notebook 03): the comparison with the reference on nine samples not used to choose the definition, run
  with the definition and the evaluation code committed before the files were read. *Development samples*: the
  samples used while choosing the definition.
- *Agreement*: the fraction of selected DSA muons on which a method takes the reference's decision of cut `all`.
"""),
code(r"""import os, sys, re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LogNorm

sys.path.insert(0, os.getcwd())
import nb_lib as L
L.set_style()
TEST = """ + repr(TEST) + r"""
GROUPS = {"development, SIDM signal": L.DEV_SIGNAL, "development, TTALPto2Mu": L.DEV_TTALP, "development, data": L.DEV_DATA,
          "out of sample, 52 signal chunks": L.OOS_TAGS}
T = {t: L.segmatch(t) for t in TEST + [x for v in GROUPS.values() for x in v]}
ALL = pd.concat(T.values(), ignore_index=True)
ALL["data"] = ALL.tag.isin(list(L.DATA_TAGS))
print("selected DSA muons:", len(ALL), "| simulation", int((~ALL.data).sum()), "| data", int(ALL.data.sum()))
"""),
md(r"""## 1. The two methods in the code

The code of the diagnostic build of our producer (commit d8734740), read from a copy whose checksum equals the one
recorded for that build (`frozen_test/build/build_snapshot_diag.txt`, checked in the last cell). First the
stored-match method: the link to the displaced PAT muon has been made just before; the segments are the arbitrated
segment matches of that muon in stations with valid DT or CSC hits, and `fill` counts, per PF muon, the segments in
the same chamber at the same local x, y (within 1e-6 cm). Then the propagation (G): the DSA track is propagated to
every chamber of the first five PF muons that holds segment matches, with a window around each segment.
"""),
code(r"""DB = "/uscms_data/d3/murtazas/miniaod_probe/diagbuild_work"
src = open(os.path.join(DB, "MiniAODDSAMuonTableProducer.cc")).read()
seg = open(os.path.join(DB, "MuonSegmentTools.h")).read()
i = src.index("      // ---- rb3:"); RB3 = src[i:src.index("rb3Cols.fill(&segs", i)] + "rb3Cols.fill(&segs, patMuons, minPositionDiffForMatching);"
j = seg.index("inline std::vector<Segment> segmentsFromMatches"); SFM = seg[j:seg.index("\n  }\n", j) + 4]
k = src.index("    // ---- G: hit-pattern counts"); GB = src[k:src.index("      shared.push_back(nShared);", k)] + "      shared.push_back(nShared);"
print("== stored segment matches (MiniAODDSAMuonTableProducer.cc)\n" + RB3)
print("\n== segmentsFromMatches (MuonSegmentTools.h)\n" + SFM)
print("\n== definition G (MiniAODDSAMuonTableProducer.cc)\n" + GB)
"""),
md(r"""How the decisions are formed here: the reference columns, and the diagnostic file's propagation columns with the
five match slots `muonMatch1..5` (and their indices) replaced by those of the stored-match method (`rb3_muonMatch*`;
`rb3` in the printouts), are given to `decide()` of `frozen_test/tools/g_vs_ref.py`, unchanged
(`nb_lib.build_segmatch`). In the *hit-pattern* version everything else is taken from the propagation columns:
`nSegments` from the hit pattern and the propagation's outer directions. In the *first* version, `nSegments` is the
method's own count (`rb3_nSegments`) and the outer directions are those of the displaced muon's track at its
outermost matched chamber (`rb_outerEta/Phi`, `Muon_rbOuterEta/Phi`).

## 2. Agreement with the reference decision, sample by sample

### How to read the next figure

For each test sample, and for the other samples pooled by group, the agreement of three sets of columns with the
reference: the stored-match method in its first version (orange) and with the hit-pattern denominator (purple), and
the propagation with the pT-scaled windows (red), with 95% Clopper-Pearson intervals. The dashed line is the 99%
requirement of the test. The sample tags are those of notebook 03 (key below the figure's printout); "further
events" are the 52 chunks of signal read after the test.
"""),
code(r"""ROWS = [(t, T[t]) for t in TEST] + [(g, pd.concat([T[t] for t in v])) for g, v in GROUPS.items()]
VAR = [("rb3own", "#ff7f0e", "stored matches, first version"), ("rb3", "#9467bd", "stored matches, hit-pattern denominator"),
       ("G2", "#d62728", "propagation, pT-scaled windows (proposed)")]
AG = {}
for name, d in ROWS:
    for v, _, _ in VAR:
        k = int((d.keep_ref == d["keep_" + v]).sum()); n = len(d)
        p, lo, hi = L.cp(k, n); AG[(name, v)] = (k, n, 100 * p, 100 * lo, 100 * hi)
fig, ax = plt.subplots(figsize=(18, 9), layout="constrained")
labs = [r[0] for r in ROWS]
for i, name in enumerate(labs):
    for j, (v, col, lab) in enumerate(VAR):
        k, n, p, lo, hi = AG[(name, v)]
        ax.errorbar(i + (j - 1) * 0.22, p, yerr=[[p - lo], [hi - p]], fmt="o", ms=9, color=col, label=lab if i == 0 else None)
ax.axhline(99, ls="--", color="green")
short = {"development, SIDM signal": "dev.\nsignal", "development, TTALPto2Mu": "dev.\nTTALP", "development, data": "dev.\ndata",
         "out of sample, 52 signal chunks": "further\nevents"}
ax.set_xticks(range(len(labs)), [short.get(x, x) for x in labs], fontsize=18)
lowest = min(AG[(n, v)][3] for n in labs for v, _, _ in VAR)
ax.set_ylim(np.floor(lowest) - 1, 101.5); ax.set_ylabel("same decision as the reference [%]")
h_, l_ = ax.get_legend_handles_labels()
L.opaque_legend(ax, handles=h_ + [Line2D([], [], ls="--", color="green")], labels=l_ + ["99%: the agreement requirement of the test"],
                loc="lower right", fontsize=19)
L.labels([ax], data=True)
L.save(fig, "nb08_agreement")
plt.show()
print(f"{'sample':32s} | " + " | ".join(f"{lab:>40s}" for _, _, lab in VAR))
for name in labs:
    print(f"{name:32s} | " + " | ".join(f"{AG[(name, v)][0]:>8,}/{AG[(name, v)][1]:<8,} = {AG[(name, v)][2]:6.2f}% [{AG[(name, v)][3]:.2f}, {AG[(name, v)][4]:.2f}]" for v, _, _ in VAR))
S1 = T["S1"]
print("S1:", {v: f"{int((S1.keep_ref == S1['keep_' + v]).sum())}/{len(S1)}" for v in ("rb3own", "rb3", "G", "G2")})
"""),
md("The tags, as in notebooks 03 to 05:\n\n" + KL.key_markdown(TEST) + r"""

**What it shows.** On every sample the stored-match method stays below the 99% requirement, while the propagation
with the pT-scaled windows is above it everywhere. On the five collimated test files the stored-match method takes
the reference's decision for 85.9 to 94.8% of the selected DSA muons (propagation: 99.06 to 99.72%), on TTALPto2Mu
for 98.49% (propagation 99.79%), on the data test samples for 97.79 to 98.25% (propagation 99.69 to 99.82%), and on
the 52 chunks of further signal events for 23,727 of 24,813 = 95.62% (propagation 24,730). Replacing the method's
own segment count by the hit-pattern count changes little on simulation and lowers the agreement on data (2024I data,
`T24I`: 96.45% against 97.92%). On the development signal file `S1` (4mu, m(Bs) 200 GeV, m(Zd) 1.2 GeV, cτ 4.8 mm)
the first version gives 640 of 674 (94.96%), the number recorded when the method was first tried; with the
hit-pattern denominator it gives 631. The propagation numbers equal those of the test and of the further events read
after it (last cell).
"""),
md(r"""## 3. Where the stored-match method fails

### How to read the next figure

The selected DSA muons split by what their displaced PAT muon is, from its type bits: none linked; standalone only;
global and tracker; global but not tracker; tracker and standalone but not global. For each class, the agreement
with the reference of the stored-match method (first version, orange) and of the propagation with the pT-scaled
windows (red),
simulation (left) and data (right), 95% intervals; a class with fewer than 20 muons shows only its count. The number
of muons of the class is written under each pair, and in brackets how many of them have no arbitrated segment match
at all (`rb3_nSegments` = 0).
"""),
code(r"""def cls(d):
    t = d.dispMuType.values.astype(int); i = d.dispMuIdx.values
    glb, trk, sa = (t & 2) > 0, (t & 4) > 0, (t & 8) > 0
    return np.select([i < 0, sa & ~glb & ~trk, glb & trk, glb & ~trk, trk & sa & ~glb], ["none linked", "standalone only", "global + tracker",
                     "global, not tracker", "tracker + SA,\nnot global"], "other")
ALL["mtype"] = cls(ALL)
CLS = ["none linked", "standalone only", "global + tracker", "global, not tracker", "tracker + SA,\nnot global", "other"]
fig, axs = plt.subplots(1, 2, figsize=(18, 8.5), layout="constrained", sharey=True)
BYCLS = {}
for ax, isdata in zip(axs, (False, True)):
    d = ALL[ALL.data == isdata]
    for i, c in enumerate(CLS):
        s = d[d.mtype == c]
        BYCLS[(isdata, c)] = (len(s), int((s.rb3_nSegments == 0).sum()), int((s.keep_ref == s.keep_rb3own).sum()), int((s.keep_ref == s.keep_G2).sum()))
        if len(s) < 20:
            ax.text(i, 2, f"{len(s):,}", ha="center", va="bottom", fontsize=19)
            continue
        for v, off, col in (("rb3own", -0.15, "#ff7f0e"), ("G2", 0.15, "#d62728")):
            p, lo, hi = L.cp(int((s.keep_ref == s["keep_" + v]).sum()), len(s))
            ax.errorbar(i + off, 100 * p, yerr=[[100 * (p - lo)], [100 * (hi - p)]], fmt="o", ms=10, color=col)
        ax.text(i, 2, f"{len(s):,}\n({BYCLS[(isdata, c)][1]:,})", ha="center", va="bottom", fontsize=19)
    ax.set_xticks(range(len(CLS)), CLS, fontsize=19, rotation=25, ha="right")
    ax.set_xlim(-0.6, len(CLS) - 0.4); ax.set_ylim(0, 104); ax.axhline(99, ls="--", color="green")
    ax.text(0.98, 0.84, "data" if isdata else "simulation", transform=ax.transAxes, ha="right", fontsize=19)
axs[0].set_ylabel("same decision as the reference [%]")
L.opaque_legend(axs[1], handles=[Line2D([], [], marker="o", ls="", color="#ff7f0e", ms=10), Line2D([], [], marker="o", ls="", color="#d62728", ms=10),
                                 Line2D([], [], ls="--", color="green")],
                labels=["stored matches, first version", "propagation, pT-scaled windows", "99%"], loc="center", fontsize=19)
L.labels(axs, data=[False, True])
L.save(fig, "nb08_by_type")
plt.show()
for (isdata, c), (n, n0, kr, kg) in BYCLS.items():
    if n:
        print(f"{'data' if isdata else 'sim '} {c.replace(chr(10), ' '):28s} muons {n:7,}  no arbitrated segment {n0:7,}  stored matches {kr:7,} ({100*kr/n:6.2f}%)  G scaled {kg:7,} ({100*kg/n:6.2f}%)")
"""),
md(r"""**What it shows.** In data the failures concentrate in one class. Every DSA muon whose displaced PAT muon is global
but not a tracker muon has no arbitrated segment match at all (1,635 of 1,635 in simulation, 1,767 of 1,767 in data),
so the method finds no shared segment and a DSA muon that duplicates a PF muon survives: the stored-match method
agrees with the reference for 77.7% of them in simulation and 24.5% in data, the propagation for 99.5% and 99.3%. In
data these muons make 1,334 of the method's 1,673 disagreements. In simulation the method also disagrees for 1,153
of the 22,003 global and tracker muons (94.8% agreement), more disagreements than the 365 of the global-not-tracker
class; in data it agrees for 99.7% of the global and tracker muons. For standalone-only muons, whose segments the
method reads directly, it agrees for 99.4% (simulation) and 98.2% (data).

### How to read the next figure

The agreement of the stored-match method (first version, orange) and of the propagation (pT-scaled windows, red)
against four
quantities, simulation (top row) and data (bottom row; generated Lxy exists only in simulation): ΔR from the DSA
muon to the nearest other selected DSA muon (collimation of two displaced muons), ΔR to the nearest good PF muon,
the DSA muon's pT, and the generated Lxy. 95% intervals, bins with at least 20 muons; muons with no other muon in
the event are left out of the ΔR panels.
"""),
code(r"""VARS = [("dr_dsa", "ΔR to nearest other DSA muon", np.array([0, 0.02, 0.05, 0.1, 0.2, 0.4, 1, 3, 6]), True),
        ("dr_pf", "ΔR to nearest good PF muon", np.array([1e-3, 0.01, 0.03, 0.1, 0.3, 1, 5]), True),
        ("pt", "pT of the DSA muon [GeV]", np.array([10, 15, 20, 25, 30, 40, 60, 100, 200, 1000]), True),
        ("lxy", "generated Lxy [cm]", np.array([0.1, 1, 10, 30, 60, 110, 300, 700]), True)]
fig, axs = plt.subplots(2, 4, figsize=(22, 12.5), layout="constrained", sharey=True)
fig.get_layout_engine().set(h_pad=0.4)
LOWEST = 100
for r, isdata in enumerate((False, True)):
    d = ALL[ALL.data == isdata]
    for c, (var, lab, e, logx) in enumerate(VARS):
        ax = axs[r, c]
        if var == "lxy" and isdata:
            ax.set_visible(False); continue
        x = d[var].values.astype(float); ok = np.isfinite(x)
        if var == "dr_dsa":
            x = np.clip(x, 0.005, None); e = np.r_[0.005, e[1:]]
        for v, sh, col in (("rb3own", 0.95, "#ff7f0e"), ("G2", 1.05, "#d62728")):
            cc, w, k, n, p, lo, hi = L.eff_points(x[ok], (d.keep_ref == d["keep_" + v]).values[ok], e)
            ax.errorbar(cc * sh, 100 * p, yerr=[100 * (p - lo), 100 * (hi - p)], fmt="o", ms=7, color=col)
            if len(lo):
                LOWEST = min(LOWEST, 100 * lo.min())
        ax.axhline(99, ls="--", color="green")
        ax.set_xscale("log"); L.log_minor(ax, "x")
        ax.set_xlabel(lab, fontsize=20)
        ax.text(0.04, 0.05, "data" if isdata else "simulation", transform=ax.transAxes, fontsize=20)
for ax in axs[:, 0]:
    ax.set_ylabel("same decision [%]")
axs[0, 0].set_ylim(np.floor(LOWEST) - 1, 101)
fig.legend(handles=[Line2D([], [], marker="o", ls="", color="#ff7f0e", ms=9), Line2D([], [], marker="o", ls="", color="#d62728", ms=9),
                    Line2D([], [], ls="--", color="green")], labels=["stored matches, first version", "propagation, pT-scaled windows", "99%"],
           loc="outside lower center", ncols=3, fontsize=20)
L.labels([a for a in axs.ravel() if a.get_visible()], data=[False] * 4 + [True] * 3, fontsize=20)
L.save(fig, "nb08_breakdown")
plt.show()
for isdata in (False, True):
    d = ALL[ALL.data == isdata]
    for name, m in (("ΔR(DSA, DSA) < 0.05", d.dr_dsa < 0.05), ("ΔR(DSA, DSA) ≥ 0.4", d.dr_dsa >= 0.4), ("pT < 25 GeV", d.pt < 25), ("pT ≥ 25 GeV", d.pt >= 25)):
        s = d[m]
        print(f"{'data' if isdata else 'sim '} {name:22s} muons {len(s):7,}: stored matches {100*(s.keep_ref == s.keep_rb3own).mean():6.2f}%, G scaled {100*(s.keep_ref == s.keep_G2).mean():6.2f}%")
"""),
md(r"""**What it shows.** The stored-match method is below the propagation in every bin of all four quantities. In
simulation it does somewhat worse for collimated muons (94.4% within ΔR 0.05 of another selected DSA muon, against
96.5% beyond 0.4), but the difference is small compared with that between the two methods (propagation: 99.8% and
99.6%); in data, where few DSA muons have a displaced neighbour, it is 95.9% against 98.3%. Against pT the
stored-match method agrees for 97.3% of the data muons below 25 GeV and 98.9% above (propagation: 99.45% and
99.95%). Collimation, suggested as the cause when the method was first tried, is not the main cause on the full set;
the missing segment matches of the previous figure are.

### How to read the next figure

For each selected DSA muon, `muonMatch1` (the largest shared count over the first five PF muons) of the reference
on the x axis against that of the stored-match method (left) and of the propagation with the pT-scaled windows
(right), simulation
(top) and data (bottom), all classes together; logarithmic colour scale, entries on the diagonal agree.
"""),
code(r"""fig, axs = plt.subplots(2, 2, figsize=(15, 13.5), layout="constrained")
fig.get_layout_engine().set(h_pad=0.4)
DIAG = {}
for r, isdata in enumerate((False, True)):
    d = ALL[ALL.data == isdata]
    for c, (v, lab) in enumerate((("rb3", "stored matches"), ("G2", "propagation, pT-scaled windows"))):
        ax = axs[r, c]
        e = np.arange(-1.5, 8.5)
        h, _, _ = np.histogram2d(d.m1_ref.clip(-1, 7.9), d["m1_" + v].clip(-1, 7.9), [e, e])
        im = ax.imshow(np.where(h > 0, h, np.nan).T, origin="lower", extent=[e[0], e[-1], e[0], e[-1]], norm=LogNorm(vmin=1, vmax=1e5), cmap="Blues")
        ax.plot([-1.5, 8.5], [-1.5, 8.5], "k--", lw=1)
        ax.set_xlabel("muonMatch1, reference", fontsize=17); ax.set_ylabel(f"muonMatch1, {lab}", fontsize=16)
        ax.text(0.97, 0.05, "data" if isdata else "simulation", transform=ax.transAxes, ha="right", fontsize=17)
        DIAG[(isdata, v)] = (int((d.m1_ref == d["m1_" + v]).sum()), len(d))
fig.colorbar(im, ax=axs, label="selected DSA muons")
L.labels(axs.ravel(), data=[False, False, True, True], fontsize=17)
L.save(fig, "nb08_muonmatch1")
plt.show()
for (isdata, v), (k, n) in DIAG.items():
    print(f"{'data' if isdata else 'sim '} {v:4s}: muonMatch1 equal to the reference for {k:,} of {n:,} ({100*k/n:.2f}%)")
for isdata in (False, True):
    d = ALL[(ALL.data == isdata) & (ALL.mtype == "global, not tracker")]
    print(f"{'data' if isdata else 'sim '} global, not tracker: muonMatch1 reference > 0 and stored matches = 0 for {int(((d.m1_ref > 0) & (d.m1_rb3 == 0)).sum()):,} of {len(d):,}")
"""),
md(r"""**What it shows.** The largest shared count of the stored-match method equals the reference's for 89.5% of
the simulation muons and 91.3% of the data muons, against 96.9% and 97.2% for the propagation. The off-diagonal
entries of the stored-match method lie mostly at a count of 0 where the reference has 1 or more: these are the
global-not-tracker muons, of which 1,012 (simulation) and 1,473 (data) have a reference count above 0 and a
stored-match count of 0.

## 4. Ten disagreeing muons

Five from the simulation test files and five from the data test samples, chosen in order of appearance among the
muons on which the stored-match method (first version) and the reference disagree while the propagation with the
pT-scaled windows agrees. For each: the decisions, the type of the displaced PAT muon, the number of arbitrated
segment matches in hit stations (`rb3_nSegments`) and the hit-pattern count, ΔR to the nearest other selected DSA
muon and to the nearest PF muon, and the five match slots (shared count : PF muon index) under the reference, the
stored-match method and the propagation ("G" in the printout).
"""),
code(r"""def slots(r, v):
    return " ".join(f"{int(r[f'm{k}_{v}'])}:{int(r[f'm{k}idx_{v}'])}" for k in range(1, 6) if r[f'm{k}idx_{v}'] >= 0)
EX = []
for pool, n in ((["TP1", "TA1", "TB1", "TP2", "TA2", "T1000"], 5), (["T24I", "T22F", "T23D"], 5)):
    d = pd.concat([T[t] for t in pool])
    d = d[(d.keep_ref != d.keep_rb3own) & (d.keep_ref == d.keep_G2)]
    EX.append(d.head(n))
EXA = pd.concat(EX)
for _, r in EXA.iterrows():
    t = int(r.dispMuType)
    print(f"{r.tag} {int(r.run)}:{int(r.lumi)}:{int(r.event)} DSA {int(r.idx)}  pT {r.pt:.1f} eta {r.eta:.2f} | kept: reference {int(r.keep_ref)}, stored matches {int(r.keep_rb3own)}, G {int(r.keep_G2)}"
          f" | displaced PAT muon {'none' if r.dispMuIdx < 0 else 'type ' + str(t) + ' (' + ('global ' if t & 2 else '') + ('tracker ' if t & 4 else '') + ('standalone' if t & 8 else '') + ')'}"
          f" | arbitrated segments {int(r.rb3_nSegments)}, hit-pattern nSegments {int(r.G_nSegments)}"
          f" | ΔR to other DSA {r.dr_dsa:.3f}, to PF {r.dr_pf_any:.3f}")
    print(f"    reference: {slots(r, 'ref')} | stored matches: {slots(r, 'rb3')} | G: {slots(r, 'G2')}")
"""),
md(r"""**What they show.** Nine of the ten have a displaced PAT muon that is global but not a tracker muon (type bits
global and standalone), no arbitrated segment match, and a PF muon at ΔR of 0.003 to 0.056 with which the reference
shares 2 to 4 segments: with no segment of its own the stored-match method shares none and keeps the muon, while
the reference and the propagation remove it. The second example goes the other way: the stored-match method
attributes 3 segments to PF muon 1, with which the reference shares none (the displaced muon's arbitrated segments
are not the DSA track's), and removes a muon the reference keeps. The fifth has the same shared count under all
three (1 with PF muon 1), but the stored-match method's own segment count is 1 where the hit pattern gives 2, so the
fraction reaches 1 and the stored-match method removes the muon. None of the ten
shows segments taken from a neighbouring displaced muon.

## 5. The consequence on data, at object level

### How to read the next figure

As in notebook 00: N counts the selected DSA muons that the cut keeps although a good PF muon lies within ΔR 0.4
(kept next to a PF muon). A DSA muon that duplicates a PF muon and survives the cut would be among them. The figure
shows N(method) / N(reference) for each data sample, for the stored-match method (first version) and for the
propagation with the pT-scaled windows. The dashed line is the requirement of the test on this ratio (at most 1.10),
the dotted line its fail line (1.5). Development data samples are drawn with open markers.
"""),
code(r"""DT = ["T22F", "T23D", "T24I", "Muon_2022D", "Muon0_2023C", "Muon0_2024D"]
fig, ax = plt.subplots(figsize=(15, 8.5), layout="constrained")
RAT = {}
for i, t in enumerate(DT):
    d = T[t]
    nref = int((d.keep_ref & d.near_ref).sum())
    for v, off, col in (("rb3own", -0.12, "#ff7f0e"), ("G2", 0.12, "#d62728")):
        nx = int((d["keep_" + v] & d["near_" + v]).sum())
        an = int(((d.keep_ref & d.near_ref) & ~(d["keep_" + v] & d["near_" + v])).sum()); bn = int((~(d.keep_ref & d.near_ref) & (d["keep_" + v] & d["near_" + v])).sum())
        r_, e_ = nx / nref, np.sqrt(an + bn) / nref
        RAT[(t, v)] = (nx, nref, r_, e_)
        ax.errorbar(i + off, r_, yerr=e_, fmt="o", ms=11, color=col, mfc=col if t.startswith("T") else "none", mew=2)
    ax.text(i, max(RAT[(t, "rb3own")][2] + RAT[(t, "rb3own")][3], RAT[(t, "G2")][2]) + 0.05, f"{RAT[(t, 'rb3own')][0]} | {RAT[(t, 'G2')][0]}\nof {nref}", ha="center", fontsize=16,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
ax.axhline(1.10, ls="--", color="green"); ax.axhline(1.5, ls=":", color="red"); ax.axhline(1.0, color="gray", lw=1)
ax.set_xticks(range(len(DT)), ["2022F\n(test)", "2023D\n(test)", "2024I\n(test)", "2022D\n(dev.)", "2023C\n(dev.)", "2024D\n(dev.)"], fontsize=17)
ax.set_ylabel("N(method) / N(reference)")
top = max(v[2] + v[3] for v in RAT.values())
ax.set_ylim(0.9, max(1.7, top + 0.75))
L.opaque_legend(ax, handles=[Line2D([], [], marker="o", ls="", color="#ff7f0e", ms=11), Line2D([], [], marker="o", ls="", color="#d62728", ms=11),
                             Line2D([], [], ls="--", color="green"), Line2D([], [], ls=":", color="red")],
                labels=["stored matches, first version", "propagation, pT-scaled windows", "requirement: at most 1.10", "fail line: above 1.5"],
                loc="upper right", fontsize=16, ncols=2)
L.labels([ax], data=True)
L.save(fig, "nb08_data_ratio")
plt.show()
for (t, v), (nx, nref, r_, e_) in RAT.items():
    print(f"{t:12s} {v:6s}: {nx}/{nref} = {r_:.3f} +- {e_:.3f}")
"""),
md(r"""**What it shows.** On data the stored-match method keeps about twice as many selected DSA muons next to a good
PF muon as the reference: 759 against 345 on 2022F (2.20), 668 against 292 on 2023D (2.29), 162 against 62 on 2024I
(2.61), and 1.73 to 2.03 on the development data; the propagation with the pT-scaled windows gives 1.05 to 1.12. All
three data test samples would fail the requirement (fail line 1.5) with the stored-match method.

## 6. Processor yields with the stored-match columns

Not made. The processor runs of the test read the rebuilt columns through `frozen_test/tools/run_proc_g2.py`, which
takes them from the files of the evaluation code under the prefixes `G_` and `G2_` only. Reading the stored-match
columns would need a change to that tool, which was committed before the test and is kept as it was.

## 7. Why the propagation is used instead

The displaced muon's stored segment matches are missing exactly where the cut needs them: a displaced PAT muon that
is global but not a tracker muon carries no arbitrated segment match, so its DSA track shares no segment with the PF
muon it duplicates and survives the cut. In data this gap makes 1,334 of the stored-match method's 1,673
disagreements, and the method keeps about twice as many DSA muons next to a good PF muon as the reference. In
simulation the method also disagrees for 1,153 of the 22,003 global and tracker muons; where segment matches exist,
the displaced muon's segments are not always those of the DSA track (example 2), and the method's own segment count
can differ from the track's (example 5). The stored-match method agrees with the reference for less than 99% of the
selected DSA muons on every sample. Propagating the DSA track itself needs only what MiniAOD keeps for every DSA
track, its parameters and hit pattern, and the PF muons' segment matches; with the pT-scaled windows it agrees with
the reference for 99.06 to 99.82% of the selected DSA muons of every test sample.

## Checks against the committed files

- The propagation columns on the same muons as the stored-match method: the pT-scaled windows give the numbers of
  `frozen_test/results/report_test_final.txt` and the study README (1,537 of 1,547 on the five collimated files,
  3,892 of 3,900, 5,092 of 5,101, every test sample's row), and of `out_of_sample/report_oos_pooled.txt` (24,730 of
  24,813); the fixed windows read from the diagnostic files give the report's fixed-window rows.
- `S1`: the first version of the stored-match method gives the number recorded when it was first tried, 640 of 674
  (`compare_round1.txt` of the prototype, copied to `proto_work/c1/`).
- The code excerpts come from files whose md5 equals the diagnostic build's (`frozen_test/build/build_snapshot_diag.txt`).
- The numbers in the text of sections 3, 5 and 7 equal those computed in the cells above.
"""),
code(r"""import hashlib
snap = {l.split()[2]: l.split()[0] for l in open(os.path.join(L.FROZEN, "build", "build_snapshot_diag.txt")) if re.match(r"^[0-9a-f]{32} ", l)}
for f, key in (("MiniAODDSAMuonTableProducer.cc", "plugins/MiniAODDSAMuonTableProducer.cc"), ("MuonSegmentTools.h", "interface/MuonSegmentTools.h")):
    assert hashlib.md5(open(os.path.join(DB, f), "rb").read()).hexdigest() == snap[key], f
print("code excerpts: files with the checksums of the diagnostic build")
REP = L.parse_report(os.path.join(L.RESULTS, "report_test_final.txt"))
grp = {t: "test_coll" for t in L.TEST_COLL}; grp.update(T1000="test_ttalp", T22F="test_data", T23D="test_data", T24I="test_data")
for t in TEST:
    for v, x in (("G", "G"), ("G2", "G2")):
        r = REP[(grp[t], t, x)]; d = T[t]
        assert (len(d), int((d.keep_ref == d["keep_" + v]).sum())) == (r["n"], r["agree"]), (t, v, len(d), r)
coll = pd.concat([T[t] for t in L.TEST_COLL])
assert (int((coll.keep_ref == coll.keep_G2).sum()), int((coll.keep_ref == coll.keep_G).sum()), len(coll)) == (1537, 1536, 1547)
assert AG[("T1000", "G2")][:2] == (3892, 3900) and AG[("T24I", "G2")][:2] == (5092, 5101)
readme = " ".join(open(os.path.join(L.STUDY, "README.md")).read().split())
for s in ("1,537 of 1,547", "3,892 of 3,900", "5,092 of 5,101", "24,730 of 24,813"):
    assert s in readme
OOS = L.parse_report(os.path.join(L.FROZEN, "out_of_sample", "report_oos_pooled.txt"))
oo = pd.concat([T[t] for t in L.OOS_TAGS])
assert (int((oo.keep_ref == oo.keep_G2).sum()), len(oo)) == (OOS[("all", "POOLED", "G2")]["agree"], OOS[("all", "POOLED", "G2")]["n"]) == (24730, 24813)
assert int((oo.keep_ref == oo.keep_G).sum()) == OOS[("all", "POOLED", "G")]["agree"] == 24729
assert AG[("out of sample, 52 signal chunks", "G2")][:2] == (24730, 24813)
print("G on these muons: the numbers of report_test_final.txt, report_oos_pooled.txt and the study README")
r1 = open("/uscms_data/d3/murtazas/miniaod_probe/proto_work/c1/compare_round1.txt").read()
blk = r1[r1.index("  --- rb3 ---"):]
mm = re.search(r"all\s+N=\s*(\d+)\s+pass/pass=\s*(\d+)\s+pass/fail=\s*(\d+)\s+fail/pass=\s*(\d+)\s+fail/fail=\s*(\d+)\s+agree=\s*([\d.]+)%", blk)
n1, pp, pf, fp, ff = (int(mm.group(i)) for i in range(1, 6))
s1own = (int((S1.keep_ref & S1.keep_rb3own).sum()), int((S1.keep_ref & ~S1.keep_rb3own).sum()), int((~S1.keep_ref & S1.keep_rb3own).sum()), int((~S1.keep_ref & ~S1.keep_rb3own).sum()))
assert (len(S1), *s1own) == (n1, pp, pf, fp, ff) == (674, 175, 12, 22, 465), (len(S1), s1own)
assert pp + ff == 640 and mm.group(6) == "94.96"
print("S1, stored matches in their first version: 640 of 674, the 2x2 table of compare_round1.txt (175, 12, 22, 465)")
gnt_s, gnt_d = BYCLS[(False, "global, not tracker")], BYCLS[(True, "global, not tracker")]
gt_s, gt_d = BYCLS[(False, "global + tracker")], BYCLS[(True, "global + tracker")]
sa_s, sa_d = BYCLS[(False, "standalone only")], BYCLS[(True, "standalone only")]
ndis = lambda isdata: sum(n - kr for (dd, c), (n, n0, kr, kg) in BYCLS.items() if dd == isdata)
assert (gnt_s[0], gnt_s[1], gnt_d[0], gnt_d[1]) == (1635, 1635, 1767, 1767)
assert (gnt_d[0] - gnt_d[2], ndis(True), gt_s[0] - gt_s[2], gt_s[0], gnt_s[0] - gnt_s[2]) == (1334, 1673, 1153, 22003, 365)
assert [round(100 * x[2] / x[0], 1) for x in (gnt_s, gnt_d, gt_s, gt_d, sa_s, sa_d)] == [77.7, 24.5, 94.8, 99.7, 99.4, 98.2]
assert [round(100 * x[3] / x[0], 1) for x in (gnt_s, gnt_d)] == [99.5, 99.3]
assert [RAT[(t, "rb3own")][:2] for t in ("T22F", "T23D", "T24I")] == [(759, 345), (668, 292), (162, 62)]
assert [round(RAT[(t, "rb3own")][2], 2) for t in ("T22F", "T23D", "T24I")] == [2.20, 2.29, 2.61]
dev = [RAT[(t, "rb3own")][2] for t in ("Muon_2022D", "Muon0_2023C", "Muon0_2024D")]
g2r = [RAT[(t, "G2")][2] for t in DT]
assert (round(min(dev), 2), round(max(dev), 2), round(min(g2r), 2), round(max(g2r), 2)) == (1.73, 2.03, 1.05, 1.12)
assert all(k / n < 0.99 for (name, v), (k, n, *_) in AG.items() if v in ("rb3own", "rb3"))
print("the numbers in the text of sections 3, 5 and 7: as computed in the cells above")
print("all checks passed")
"""),
]

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "08_stored_segment_matches.ipynb")
nbf.write(nb, out)
print("wrote", out)
