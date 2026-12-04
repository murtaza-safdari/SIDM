"""Builder of 06_central_nsegments.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 06_central_nsegments.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root."""
import os

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
import json, sys
sys.path.insert(0, HERE)
import nb_lib as KL   # the sample key
_names18 = [s for s in json.loads(KL.probe_output("signal_columns/ceil6_2018_signal.json")[0]) if s != "TOTAL"]
KEY_2018 = KL.key_markdown([f"R{i + 1:02d}" for i in range(len(_names18))],
                           {f"R{i + 1:02d}": KL.sample_2018(s) for i, s in enumerate(_names18)})
FILE_TAGS = ["P1", "P2", "PA", "PB", "PC", "PD", "S1", "era_2024"]
md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell

cells = [
md(r"""# 06. The `nSegments` error of the central EXONanoAOD producer

**Question.** The central `DSAMuonTableProducer` of CMSSW_16_0_10, which writes the `DSAMuon` table of EXONanoAOD,
stores twice the number of DT segments and no CSC segments in `DSAMuon_nSegments` (study README, section 6). What
does that do to the column and to the cross-cleaning decisions, how is it corrected, and why do ntuples made from
MiniAOD not inherit it?

**Why it matters.** The DSA cross-cleaning cut `all` reads the fraction n / `nSegments`: the segments a PF muon
shares with the DSA muon, over the segments of the DSA muon. With `nSegments` too large the fraction is too small,
so a DSA muon that duplicates a PF muon can fall below the cut values (0.34 and 1) and be kept; with `nSegments` too
small, the reverse. Our existing signal samples (second private production, kept as EXONanoAOD only) were made with
this release, so they carry the error. Ntuples made from MiniAOD do not.

**Terms.**

- *Segment*: the track stub a DT or CSC chamber fits. A standalone muon track is fitted from segments, so its valid
  muon "hits" are segments: one per DT chamber crossed, and one per CSC chamber, built from up to six CSC layer hits.
- *Cut `all`* (`sidm/definitions/cuts.py`): removes a selected DSA muon when, for a good PF muon among the first five
  PF muons of the event, the two share at least one segment (n ≥ 1) and either n / `nSegments` ≥ 0.34 with their
  directions at the outermost muon station within ΔR 0.1, or n / `nSegments` ≥ 1.
- *Selected* DSA muon: pT > 10 GeV, |η| < 2.4 and the displaced ID. *Good* PF muon: loose ID, pT > 5 GeV,
  |η| < 2.4, more than three DT plus CSC hits.
- *The reference*: the cross-cleaning columns computed from AOD, where the DSA hits exist. Here: the central
  algorithm with the CSC segments counted, written beside the central columns by a development version of our
  producer run on AOD (`DSAMuonMA_ref_*`).
- *Our producer*: the CMSSW package of this study (`cmssw/`), which writes the ntuples from MiniAOD.
"""),
code(r"""import os, sys, re, json
import numpy as np
import awkward as ak
import uproot
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

sys.path.insert(0, os.getcwd())
import nb_lib as L
gv, _ = L.tools()
L.set_style()
README = " ".join(open(os.path.join(L.STUDY, "README.md")).read().split())
SC = "probes/signal_columns/"
"""),
md(r"""## 1. The code

The central producer (`PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc` of CMSSW_16_0_10, read from cvmfs by
the next cell) counts the valid DT and CSC hits stored in the TrackExtra of the DSA track (the part of a track that
holds its hits). The second test asks for DT again instead of CSC, so the CSC counter receives the DT count, and the
sum is twice the DT count. In MiniAOD the DSA track has no TrackExtra, so both counters stay 0.

Our producer counts from the hit pattern of the track, which MiniAOD keeps: DT stations with valid hits, plus,
per CSC station, ceil(valid CSC hits / 6) (`cmssw/SIDMNano/MiniAODDSA/interface/GeometricMatchTools.h`).
"""),
code(r"""CENTRAL = "/cvmfs/cms.cern.ch/el8_amd64_gcc13/cms/cmssw/CMSSW_16_0_10/src/PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc"
src = open(CENTRAL).read()
i = src.index("std::tuple<int, int> DSAMuonTableProducer::getSegments")
GETSEG = src[i:src.index("\n}\n", i) + 2]
print(CENTRAL); print(GETSEG)
mk = open(os.path.join(L.STUDY, "cmssw", "SIDMNano", "MiniAODDSA", "interface", "GeometricMatchTools.h")).read()
j = mk.index("inline HitPatternCounts hitPatternCounts")
HPC = mk[j:mk.index("\n  }\n", j) + 4]
print("cmssw/SIDMNano/MiniAODDSA/interface/GeometricMatchTools.h:"); print(HPC)
"""),
md(r"""## 2. What the error does to the column

The sample: 300 events of the 2024 SIDM signal point 4mu, m(Bs) 200 GeV, m(Zd) 1.2 GeV, cτ 4.8 mm, made from AOD
with the central EXONanoAOD tables and, in the same file, the reference columns (the input of `probes/signal_columns/`,
check 1; `proto_work/s1/aod_nano.root`).

### How to read the next figure

Left: `nSegments` as produced against the reference, every DSA muon (logarithmic colour scale); the dashed line is
equality. Right: for the selected DSA muons, the number of valid CSC hits against the reference's number of CSC
segments, with the counts ceil(hits / 6) of the correction drawn as steps: a muon on the step agrees.
"""),
code(r"""F = [os.path.join(L.PROTO_WORK, "s1", "aod_nano.root")]
REF = gv.load(F, "DSAMuonMA", "ref_", "MuonMA")          # reference columns
CEN = gv.load(F)                                         # central columns as produced
X = uproot.open(F[0])["Events"].arrays(["DSAMuon_nDTSegments", "DSAMuon_nCSCSegments", "DSAMuon_trkNumCSCHits", "DSAMuonMA_ref_nCSCSegments", "DSAMuonMA_ref_nDTSegments"])
fl = lambda x: ak.to_numpy(ak.flatten(x))
dR = gv.decide(REF)
sel = fl(dR["sel"])
n_cen, n_ref = fl(CEN.DSAMuon_nSegments), fl(REF.DSAMuon_nSegments)
ndt, ncsc_cen, csch = fl(X.DSAMuon_nDTSegments), fl(X.DSAMuon_nCSCSegments), fl(X.DSAMuon_trkNumCSCHits)
ncsc_ref, ndt_ref = fl(X.DSAMuonMA_ref_nCSCSegments), fl(X.DSAMuonMA_ref_nDTSegments)
COL = dict(rows=len(n_cen), selected=int(sel.sum()), differ=int((n_cen != n_ref).sum()), differ_sel=int(((n_cen != n_ref) & sel).sum()),
           csc_eq_dt=int((ncsc_cen == ndt).sum()), twice=int((n_cen == 2 * ndt).sum()), dt_eq_ref=int((ndt == ndt_ref).sum()))
print(COL)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 8), layout="constrained")
e = np.arange(-0.5, 10.5)
h, _, _ = np.histogram2d(n_ref, n_cen, [e, e])
im = a1.imshow(h.T, origin="lower", extent=[e[0], e[-1], e[0], e[-1]], norm=LogNorm(vmin=1), cmap="Blues")
a1.plot([0, 10], [0, 10], "k--", lw=1)
a1.set_xlabel("nSegments, reference"); a1.set_ylabel("nSegments, central, as produced")
fig.colorbar(im, ax=a1, label="DSA muons")
s = sel & (ncsc_ref >= 0)
h2, _, _ = np.histogram2d(csch[s], ncsc_ref[s], [np.arange(-0.5, 40.5), np.arange(-0.5, 7.5)])
im2 = a2.imshow(h2.T, origin="lower", extent=[-0.5, 39.5, -0.5, 6.5], aspect="auto", norm=LogNorm(vmin=1), cmap="Blues")
xx = np.arange(0, 40)
a2.step(xx, np.ceil(xx / 6), where="mid", color="#d62728", lw=2, label="ceil(CSC hits / 6)")
a2.set_xlabel("valid CSC hits of the DSA track"); a2.set_ylabel("CSC segments, reference")
a2.legend(loc="upper left", fontsize=16)
fig.colorbar(im2, ax=a2, label="selected DSA muons")
L.labels([a1, a2], data=False)
L.save(fig, "nb06_nsegments_column")
plt.show()
one = s & (ncsc_ref == 1)
HITS1 = dict(zip(*np.unique(csch[one].astype(int), return_counts=True)))
print("selected DSA muons with one reference CSC segment, by valid CSC hits:", {int(k): int(v) for k, v in HITS1.items()})
"""),
md(r"""**What it shows.** As produced, `nSegments` is exactly twice `nDTSegments` in all 1,279 rows and `nCSCSegments`
equals `nDTSegments` in all of them; it differs from the reference in 1,206 rows (645 of the 674 selected muons).
`nDTSegments` itself is right (equal to the reference everywhere). A DSA muon with no DT segment, in the endcap,
gets 0 whatever its CSC segments (bottom row of the left panel). The CSC segments of the reference follow
ceil(CSC hits / 6) closely: a segment uses up to six layer hits, and a DSA muon with one CSC segment has 3 to 6 CSC
hits (printout).

## 3. What it does to the decisions, and the correction

### How to read the next figure

Each bar is one way of filling `nSegments` before cut `all` is applied to the 674 selected DSA muons, the other
inputs being those of the reference: the column as produced, the DT count alone, and four ways of adding the CSC
count from the number of CSC hits. Left: how many of the 674 have the reference's `nSegments`. Right: how many
decisions differ from the reference's, split into muons the reference removes and the variant keeps (dark) and the
reverse (light).
"""),
code(r"""ALTS = [("as produced\n(2 × nDT)", n_cen), ("nDT only", ndt), ("nDT + ceil(CSC/6)", ndt + np.ceil(csch / 6)),
        ("nDT + ceil(CSC/5)", ndt + np.ceil(csch / 5)), ("nDT + round(CSC/5)", ndt + np.round(csch / 5)), ("nDT + ceil(CSC/4)", ndt + np.ceil(csch / 4))]
kr = fl(dR["keep_nv"])
nd = ak.num(REF.DSAMuon_pt)
RES = []
for lab, v in ALTS:
    Xr = ak.with_field(REF, ak.unflatten(v.astype(np.float32), nd), "DSAMuon_nSegments")
    kx = fl(gv.decide(Xr)["keep_nv"])
    RES.append((lab, int(((v == n_ref) & sel).sum()), int((sel & ~kr & kx).sum()), int((sel & kr & ~kx).sum())))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(17, 8), layout="constrained")
xs = np.arange(len(RES))
a1.bar(xs, [r[1] for r in RES], color=["#d62728", "#bdbdbd", "#2ca02c", "#bdbdbd", "#bdbdbd", "#bdbdbd"])
for x, r in zip(xs, RES):
    a1.text(x, r[1] + 8, str(r[1]), ha="center", fontsize=15)
a1.axhline(COL["selected"], ls="--", color="gray")
a1.text(5.4, COL["selected"] + 10, f"all {COL['selected']} selected", ha="right", va="bottom", fontsize=14, color="gray")
a1.set_ylabel("selected muons, nSegments as reference"); a1.set_ylim(0, 760)
a2.bar(xs, [r[2] for r in RES], color="#08519c", label="reference removes, variant keeps")
a2.bar(xs, [r[3] for r in RES], bottom=[r[2] for r in RES], color="#9ecae1", label="reference keeps, variant removes")
for x, r in zip(xs, RES):
    a2.text(x, r[2] + r[3] + 0.3, str(r[2] + r[3]), ha="center", fontsize=15)
a2.set_ylabel("decisions that differ from the reference"); a2.set_ylim(0, 20)
a2.legend(loc="upper right", fontsize=15)
for ax in (a1, a2):
    ax.set_xticks(xs, [r[0] for r in RES], rotation=35, ha="right", fontsize=13)
L.labels([a1, a2], data=False)
L.save(fig, "nb06_replacements")
plt.show()
for r in RES:
    print(f"{r[0].replace(chr(10), ' '):24s} nSegments equal to the reference {r[1]:4d} of {COL['selected']}; decisions differing {r[2] + r[3]} "
          f"({r[2]} kept that the reference removes, {r[3]} removed that it keeps)")
"""),
md(r"""**What it shows.** As produced, the column takes 17 decisions that differ from the reference on this sample: 16
duplicates kept that the reference removes, one muon removed that it keeps. The DT count alone gets the decision
wrong for 2 muons; the correction `nSegments = nDTSegments + ceil(trkNumCSCHits / 6)` reproduces the reference's
count for 673 of the 674 selected muons and its decision for all 674; the other divisors tried get 1 or 2 decisions
wrong. This is the correction the study proposes for EXONanoAOD made with the central producer, which counts the
DT segments twice in every release that has it (notebook 10). It is not in the processor on main; the test in
notebook 03 applies it through `frozen_test/tools/run_proc_alias.py`.

## 4. The same formula on the 2018 signal

The 2018 signal LLPNanoAOD stores a correct `nSegments` (DT plus CSC count), so there the stored column is the
reference. The measurement in `probes/signal_columns/` (check 2) applied the three ways of filling the column to the
first two files of each of 18 signal samples. Its output, `ceil6_2018_signal.json`, is kept on the author's
development branch of the study; a copy of it is read here (listed in `inputs.txt`).

### How to read the next figure

Per sample, the number of selected DSA muons whose cut decision changes when the stored count is replaced by
twice the DT count (the central error, red), by the DT count alone (grey) or by the correction (green); without the
eta-phi veto of the 2018 selection. Logarithmic axis; a sample with no change has no bar and is marked "0". The
samples are tagged R01 to R18:

""" + KEY_2018 + r"""
"""),
code(r"""txt, SRC2018 = L.probe_output("signal_columns/ceil6_2018_signal.json")
print("read from:", SRC2018)
J = json.loads(txt)
SAMP = [s for s in J if s != "TOTAL"]   # TOTAL: the sums, checked in the last cell
def changed(d):   # [kept both, kept stored & removed variant, removed stored & kept variant, removed both]
    return d[1] + d[2]
fig, ax = plt.subplots(figsize=(17, 8.5), layout="constrained")
xs = np.arange(len(SAMP))
for off, key, col, lab in ((-0.27, "uncorrected_2xnDT", "#d62728", "2 × nDT (central error)"), (0, "nDT_only", "#969696", "nDT only"),
                           (0.27, "nDT_plus_ceil_hits_over_6", "#2ca02c", "nDT + ceil(CSC hits / 6)")):
    v = np.array([changed(J[s][key]["nv"]) for s in SAMP])
    ax.bar(xs + off, np.where(v > 0, v, np.nan), 0.26, color=col, label=f"{lab}: {v.sum():,} of {sum(J[s]['selected'] for s in SAMP):,}")
    for x, val in zip(xs + off, v):
        if val == 0:
            ax.text(x, 0.65, "0", ha="center", va="bottom", fontsize=13, color=col)
ax.set_yscale("log"); L.log_minor(ax); ax.set_ylim(0.5, 3e3)
ax.set_xticks(xs, [f"R{i + 1:02d}" for i in range(len(SAMP))], fontsize=16, rotation=90)
ax.set_xlabel("2018 SIDM signal sample (key above), first two files each", fontsize=18)
ax.set_ylabel("selected DSA muons whose decision changes")
ax.legend(loc="upper left", fontsize=15, ncols=3, title="2018 signal LLPNanoAOD, 18 samples", title_fontsize=15)
L.labels([ax], data=False, com=13)
L.save(fig, "nb06_2018_signal")
plt.show()
T = {k: [sum(J[s][k]["nv"][i] for s in SAMP) for i in range(4)] for k in ("uncorrected_2xnDT", "nDT_only", "nDT_plus_ceil_hits_over_6")}
TV = {k: [sum(J[s][k]["v"][i] for s in SAMP) for i in range(4)] for k in T}
SEL18 = sum(J[s]["selected"] for s in SAMP); EQ18 = sum(J[s]["nDT_plus_ceil_hits_over_6"]["nseg_equal_selected"] for s in SAMP)
for k in T:
    print(f"{k:28s} no veto: changed {changed(T[k])} ({T[k][1]} removed that the stored count keeps, {T[k][2]} kept that it removes); with the veto: {changed(TV[k])}")
print(f"samples {len(SAMP)}, selected {SEL18:,}; the correction equals the stored count for {EQ18:,} and gives its decision for {SEL18 - changed(T['nDT_plus_ceil_hits_over_6']):,}")
"""),
md(r"""**What it shows.** Over the 159,155 selected DSA muons of the 18 samples, twice the DT count would change 2,755
decisions (999 removed that the stored count keeps, 1,756 kept that it removes) and the DT count alone 1,078; the
correction equals the stored count for 158,574 muons and gives its decision for 159,150 (five changes, all removals).
The 2018 points are 13 TeV simulation.

## 5. Effect on the event selection

The SIDM processor run on eight 2024 signal files, with the columns as produced and with the corrected count
(`probes/signal_columns/`, check 3; `nseg_event_table.txt`, read from a copy as above).

### How to read the next figure

Per file, the events after "at least two lepton jets" and in the 4mu and 2mu2e channels, as produced (left bar of a
pair) and with the correction (right bar); the number above the pair is the change. The measurement names its files
by its own tags (`p1`, sample names, `S1`, `t000`). They are the files below, used while choosing the definition of
our producer's cross-cleaning columns (development files). Their cutflows with the reference columns, kept with the
processor outputs of the test of notebook 03, hold the same corrected counts (checked in the last cell):

""" + KL.key_markdown(FILE_TAGS) + r"""
"""),
code(r"""# the probe's file tags -> the development tags of these files (same events; see the last cell)
PROBE_TAG = {"p1": "P1", "4Mu_1000GeV_1p2GeV_0p96mm": "P2", "4Mu_1000GeV_0p25GeV_0p2mm": "PA", "2Mu2E_1000GeV_0p25GeV_0p2mm": "PB",
             "2Mu2E_1000GeV_0p25GeV_2p0mm": "PC", "4Mu_500GeV_0p25GeV_4p0mm": "PD", "S1": "S1", "t000": "era_2024"}
tbl, SRCT = L.probe_output("signal_columns/nseg_event_table.txt")
print("read from:", SRCT)
rows = []
for line in tbl.splitlines():
    if line.startswith("| `"):
        c = [x.strip() for x in line.strip("|").split("|")]
        pair = lambda s: tuple(int(v) for v in s.split(" -> ")) if "->" in s else (int(s), int(s))
        rows.append((PROBE_TAG[c[0].split("`")[1]], int(c[1]), pair(c[4]), pair(c[5]), pair(c[6])))
SUM = [l for l in tbl.splitlines() if l.startswith("| sum")][0]
fig, axs = plt.subplots(1, 3, figsize=(18, 8), layout="constrained", sharey=False)
for ax, k, lab in zip(axs, (2, 3, 4), ("at least two lepton jets", "4mu", "2mu2e")):
    xs = np.arange(len(rows))
    a = [r[k][0] for r in rows]; b = [r[k][1] for r in rows]
    ax.bar(xs - 0.2, a, 0.38, color="#fc9272", label="as produced")
    ax.bar(xs + 0.2, b, 0.38, color="#2ca02c", label="corrected")
    for x, u, v in zip(xs, a, b):
        ax.text(x, max(u, v) + 2, f"{v - u:+d}" if v != u else "0", ha="center", fontsize=13)
    ax.set_xticks(xs, [r[0] for r in rows], rotation=60, ha="right", fontsize=17)
    ax.set_ylabel(f"events, {lab}"); ax.set_ylim(0, max(a + b) * 1.25 + 3)
axs[0].legend(loc="upper right", fontsize=15)
L.labels(axs, data=False, fontsize=19)
L.save(fig, "nb06_event_selection")
plt.show()
TOT = {lab: (sum(r[k][0] for r in rows), sum(r[k][1] for r in rows)) for k, lab in ((2, "LJ"), (3, "4mu"), (4, "2mu2e"))}
print("sums over the eight files (as produced, corrected):", TOT, "| events", sum(r[1] for r in rows))
"""),
md(r"""**What it shows.** Per file the yields move by up to two events, in both directions; summed over the eight files
(1,700 events) the step "at least two lepton jets" goes from 559 to 557 and the selected yields stay at 200 (4mu) and
36 (2mu2e). The error is small for these samples, but it is a bias of a column the cut reads, and its size depends on
the CSC content of a sample.

## 6. Why ntuples made from MiniAOD do not inherit it

Our producer computes `nSegments` from the hit pattern (section 1), not with the central producer, and writes it
under the standard name. On the same 300 events, made once from AOD (with the reference) and once from MiniAOD by
our producer, with the output proposed for production:
"""),
code(r"""P = os.path.join(L.PROTO_WORK, "r4s1f", "S1_production_ws20.root")
M = gv.load([P])
_, iR, iM = np.intersect1d(gv.keyrec(REF), gv.keyrec(M), return_indices=True)
Rj, Mj = REF[iR], M[iM]
same = ak.to_numpy(ak.num(Rj.DSAMuon_pt) == ak.num(Mj.DSAMuon_pt))
Rj, Mj = Rj[same], Mj[same]
s_j = fl(gv.decide(Rj)["sel"])
eq = fl(Rj.DSAMuon_nSegments) == fl(Mj.DSAMuon_nSegments)
MINI = dict(events=int(same.sum()), rows=len(eq), equal=int(eq.sum()), sel=int(s_j.sum()), equal_sel=int((eq & s_j).sum()))
print(f"events joined {MINI['events']}; DSA muons {MINI['rows']}: nSegments of the MiniAOD route equal to the reference for {MINI['equal']} "
      f"({MINI['equal_sel']} of {MINI['sel']} selected)")
"""),
md(r"""**What it shows.** The `nSegments` of the ntuple made from MiniAOD equals the reference for every selected DSA
muon of this sample (printout), because it is the corrected formula applied per CSC station from the hit pattern.
Data and background made from MiniAOD carry the right count, while our existing signal samples, EXONanoAOD of
CMSSW_16_0_10, need the one-line correction in the processor. The two then differ only in how the shared count and
the outer directions are defined, which notebook 03 measured on signal. The study found no report of the error
upstream; who reports it is item 5 of section 7 of the study README.

## Checks against the committed files

- `probes/signal_columns/README.md` (check 1: 1,206 and 645 rows; the table of replacements; the CSC hits of muons
  with one CSC segment; check 2: 159,155, 158,574, 159,150, 2,755 = 999 + 1,756, 1,078, with the veto 2,666 and
  1,058; check 3: 559 to 557, 200 and 36), against the numbers computed here or read from the outputs.
- `asprod_vs_ref_S1dev.json` and `nseg_as_produced_S1.txt` of the development branch, against the computation here.
- The study README, section 6 (674 of 674; 159,150 of 159,155; 2,755; 2,666; 200 and 36).
- The two code excerpts: the second DT test in the central `getSegments`, and ceil(n / 6) in our producer.
"""),
code(r"""sc = " ".join(open(os.path.join(L.STUDY, SC, "README.md")).read().split())
assert (COL["rows"], COL["selected"], COL["differ"], COL["differ_sel"], COL["csc_eq_dt"], COL["twice"], COL["dt_eq_ref"]) == (1279, 674, 1206, 645, 1279, 1279, 1279)
assert "differ from the reference in 1,206 rows (645 selected)" in sc
want = [29, 17, 399, 2, 673, 0, 442, 2, 556, 1, 406, 2]
got = [x for r in RES for x in (r[1], r[2] + r[3])]
assert got == want, got
assert (RES[0][2], RES[0][3]) == (16, 1) and "17: 16 kept that the reference removes, 1 removed that it keeps" in sc
assert {int(k): int(v) for k, v in HITS1.items()} == {3: 1, 4: 6, 5: 12, 6: 29} and "have 3 (1 muon), 4 (6), 5 (12) or 6 (29) CSC hits" in sc
js, _ = L.probe_output("signal_columns/asprod_vs_ref_S1dev.json")
js = json.loads(js)
assert js["columns_differing_rows__all_selected"]["nSegments"] == [1206, 645] and js["csc_hits_per_ref_segment"] == {"3": 1, "4": 6, "5": 12, "6": 29}
assert js["decision_vs_reference"]["as_produced (2 x nDT)"]["nSegments_equal_ref_selected"] == 29
nap, _ = L.probe_output("signal_columns/nseg_as_produced_S1.txt")
assert "rows with nSegments == 2 * nDTSegments: 1279" in nap and "rows with nCSCSegments == nDTSegments: 1279" in nap
print("check 1: column and decision table reproduced from proto_work/s1/aod_nano.root, as in the README and the json")
assert (len(SAMP), SEL18, EQ18, SEL18 - changed(T["nDT_plus_ceil_hits_over_6"])) == (18, 159155, 158574, 159150)
assert (changed(T["uncorrected_2xnDT"]), T["uncorrected_2xnDT"][1], T["uncorrected_2xnDT"][2], changed(T["nDT_only"])) == (2755, 999, 1756, 1078)
assert (changed(TV["uncorrected_2xnDT"]), changed(TV["nDT_only"])) == (2666, 1058)
TOT18 = J["TOTAL"]
for k in T:   # the per-sample lists add up to the TOTAL entry of the file
    for lab, A_ in (("nv", T), ("v", TV)):
        t = TOT18[k][lab]
        assert A_[k] == [t["kept_both"], t["kept_ref_removed_x"], t["removed_ref_kept_x"], t["removed_both"]], (k, lab)
assert (TOT18["selected"], TOT18["dsa_rows"]) == (159155, 394172)
assert "394,172 DSA rows, 159,155 selected" in sc and "Twice the DT count would change 2,755 of them (2,666 when the PF muons must also pass the `eta-phi_veto` cut of the 2018 selection)" in README
assert "gives the decision of the stored count for 159,150 of 159,155 selected DSA muons (18 samples)" in README
print("check 2: 2018 numbers of ceil6_2018_signal.json as in the READMEs")
assert TOT == {"LJ": (559, 557), "4mu": (200, 200), "2mu2e": (36, 36)} and sum(r[1] for r in rows) == 1700
assert "the step `>=2 LJs` goes from 559 to 557 and the selected yields stay at 200 (4mu) and 36 (2mu2e)" in sc
assert "Over eight 2024 signal files the 4mu and 2mu2e sums are unchanged at 200 and 36" in README
assert "largest change of one step in one file: 2 events" in tbl
for tag, n, lj, m4, e2 in rows:   # the corrected counts are those of the reference cutflow of the development file of that tag
    cf = L.parse_cutflow(os.path.join(L.PROC_DIR, f"{tag}_ref_cutflow.txt"))
    assert (dict(cf["base"])[">=2 LJs"], cf["4mu"][-1][1], cf["2mu2e"][-1][1]) == (lj[1], m4[1], e2[1]), tag
print("check 3: event table as in the READMEs")
assert "if (id.subdetId() == MuonSubdetId::DT)\n        nHitsCSC++;" in GETSEG and "(n + 5) / 6" in HPC
assert "the decision of the cut equals the reference on 674 of 674 selected DSA muons" in README
assert MINI["equal_sel"] == MINI["sel"] and MINI["events"] == 300
print("code excerpts and the MiniAOD route: as stated")
print("all checks passed")
"""),
]

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "06_central_nsegments.ipynb")
nbf.write(nb, out)
print("wrote", out)
