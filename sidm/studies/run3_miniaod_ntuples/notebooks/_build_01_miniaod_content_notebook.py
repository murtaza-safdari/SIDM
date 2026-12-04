"""Builder of 01_miniaod_content.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 01_miniaod_content.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root."""
import os

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell

cells = [
md(r"""# 01. What standard MiniAOD keeps of the DSA muons

**Questions.** (1) Are the `DSAMuon` columns of the ntuples made from MiniAOD the same as those of EXONanoAOD on the
same events? (2) What does the DSA cross-cleaning cut use, and which of its inputs does MiniAOD not keep?

**Background.** A displaced standalone (DSA) muon is a track fitted from hits in the muon chambers only, without
the inner tracker, so that muons produced far from the beam line are still reconstructed. The Run 3 analysis reads
EXONanoAOD, a flavour of NanoAOD made from AOD that adds a `DSAMuon` table (one row per DSA track) to standard
NanoAOD. AOD holds the tracks together with their hits. MiniAOD, the format that exists for all of 2022 to 2024,
keeps the DSA tracks (`displacedStandAloneMuons`) but, for most of them, not their hits. The study asks whether
ntuples that the analysis can read can be made from MiniAOD instead (study `README.md`, section 1).

A DSA muon and a PF muon (a muon of the standard particle-flow list, `Muon` table) are often the same physical
muon, reconstructed twice. The DSA cross-cleaning cut removes such duplicates. It needs to know how many muon
segments (short track stubs fitted in one muon chamber) the two reconstructions share. That count is computed from
the hits, which is why it is the one part of the `DSAMuon` table that MiniAOD cannot give directly.

**Terms** (as in the study README).

- *Reference*: the cross-cleaning columns computed from AOD, where the hits of the DSA tracks exist: as EXONanoAOD
  or LLPNanoAOD write them, or as the AOD-based producer writes them when run on the AOD of the same events.
- *Selected* DSA muon: pT > 10 GeV, abs(η) < 2.4 and the displaced ID. *Good* PF muon: loose ID, pT > 5 GeV,
  abs(η) < 2.4, more than three DT plus CSC hits.
- *Our producer*: the CMSSW package of the study (`cmssw/`) used to write the ntuples from MiniAOD. *Our
  configuration*: the standard NANO step plus our producer, with the output as proposed for a production.
- *pT-scaled windows*: the definition of a shared segment proposed in notebook 02: windows of 3 cm by 5 cm around
  each segment, widened by 20 GeV / pT for DSA muons below 20 GeV.
- *Development samples*: the samples used while choosing that definition.

**Inputs.** Listed in `inputs.txt`. Per-muon tables are cached in the directory named by the environment variable
`RUN3_MINIAOD_NB_DATA` (default in `nb_lib.py`).
"""),
code(r"""import os, sys, json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

here = os.getcwd()
sys.path.insert(0, here)
import nb_lib as L

L.set_style()
pd.set_option("display.width", 200)
ORACLE = {}   # numbers checked against committed files in the last cell
"""),
md(r"""## 1. The DSA muon columns: ntuples from MiniAOD against EXONanoAOD, same events

Three pairs of files hold the same events on both sides:

| pair | ntuples from MiniAOD (our configuration, pT-scaled windows) | EXONanoAOD |
|---|---|---|
| TTALPto2Mu, cτ 100 mm, m(ALP) 7 GeV, 4 lumi sections | central MiniAODv6 of the 2024 campaign, then our configuration | central EXONanoAOD (NanoAODv15) of the same AODSIM |
| TTALPto2Mu, cτ 1000 mm, 4 other lumi sections | same | same |
| SIDM 4mu, m(Bs) 200 GeV, m(Zd) 1.2 GeV, cτ 4.8 mm, 300 events | MiniAODv6 recipe run on our AODSIM, then our configuration | `PAT,NANO:@EXO` run on the same AODSIM |

The first two are the samples of `probes/dsa_identity_central/`, the third that of `probes/dsa_identity_signal/`.
Events are joined on (run, lumi section, event). Within an event the DSA muons are taken in the order of the
collection, after checking that both files have the same number of them; the two sides then refer to the same
tracks if every column agrees.

The columns compared are those computed from the track alone: kinematics and their uncertainties, impact
parameters (`dxy`, `dz` at the beam line; `dzPV`, `dxyPVTraj`, `dxyPVSigned`, `ip3DPVSigned` with respect to the
primary vertex), fit quality, hit-pattern counts and the displaced ID. The cross-cleaning columns are not compared
here: our producer computes them in its own way (notebook 02).
"""),
code(r"""ID = {}
for name in L.IDENTITY_PAIRS:
    df, meta = L.identity(name)
    ID[name] = df
    sel = (df.mini_pt > 10) & (df.mini_eta.abs() < 2.4) & (df.mini_displacedID > 0)
    ndiff = {c: int((df["mini_" + c].values != df["nano_" + c].values).sum()) for c in L.IDENTITY_COLS}
    print(f"{L.IDENTITY_TITLES[name]}: events {meta['events_mini']} (joined {meta['events_joined']}, "
          f"different DSA multiplicity {meta['events_dsa_count_differs']}), DSA muons {len(df)}, selected {int(sel.sum())}, "
          f"columns with any unequal value: {[c for c, v in ndiff.items() if v] or 'none'}")
    ORACLE[name] = dict(n=len(df), selected=int(sel.sum()), ndiff=sum(ndiff.values()), events=meta["events_joined"])
"""),
md(r"""### How to read the next six figures

One figure per sample and column group (track kinematics and impact parameters; fit quality and hit counts). Each
column has two panels. Upper: the distribution of the column over all DSA muons, from the ntuples made from MiniAOD
(filled) and from EXONanoAOD (black line); identical inputs give lines that lie exactly on the filled histogram.
Lower: for every muon, the value from MiniAOD minus the EXONanoAOD value, plotted against the value; identical
columns give a row of points on zero. The y range of the lower panel is ±1e-6 in units of the column, so a
difference at the level of float32 rounding of a typical value would show.
"""),
code(r"""GROUPS = {
    "kinematics": [("pt", "pT [GeV]", np.geomspace(1, 2000, 41), True), ("eta", "η", np.linspace(-3, 3, 41), False),
                   ("phi", "φ", np.linspace(-np.pi, np.pi, 41), False), ("dxy", "dxy [cm]", np.linspace(-300, 300, 41), False),
                   ("dz", "dz [cm]", np.linspace(-600, 600, 41), False), ("ptErr", "σ(pT) [GeV]", np.geomspace(0.01, 1e4, 41), True)],
    "quality": [("normChi2", "χ²/ndof", np.geomspace(0.01, 100, 41), True), ("trkNumHits", "valid muon hits", np.arange(-0.5, 80.5, 2), False),
                ("trkNumDTHits", "valid DT hits", np.arange(-0.5, 60.5, 2), False), ("trkNumCSCHits", "valid CSC hits", np.arange(-0.5, 50.5, 2), False),
                ("trkNumPlanes", "stations with valid hits", np.arange(-0.5, 8.5, 1), False), ("displacedID", "displaced ID", np.arange(-0.5, 2.5, 1), False)],
}

def identity_figure(name, group):
    df = ID[name]
    fig = plt.figure(figsize=(16, 15), layout="constrained")
    gs = fig.add_gridspec(5, 3, height_ratios=[3, 1.3, 0.45, 3, 1.3])
    fig.add_subplot(gs[2, :]).set_visible(False)
    axes = []
    for k, (col, lab, edges, logx) in enumerate(GROUPS[group]):
        r, c = 3 * (k // 3), k % 3
        ax = fig.add_subplot(gs[r, c])
        axd = fig.add_subplot(gs[r + 1, c], sharex=ax)
        ax.tick_params(labelbottom=False)
        a, b = df["mini_" + col].values.astype(float), df["nano_" + col].values.astype(float)
        ax.hist(np.clip(a, edges[0], edges[-1]), edges, histtype="stepfilled", color="#9ecae1", label="from MiniAOD")
        ax.hist(np.clip(b, edges[0], edges[-1]), edges, histtype="step", color="black", lw=1.8, label="EXONanoAOD")
        if col in ("eta", "phi"):   # flat distributions: linear axis
            ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
        else:
            ax.set_yscale("log"); L.log_minor(ax)
        ax.set_ylabel("DSA muons")
        axd.plot(np.clip(b, edges[0], edges[-1]), a - b, ".", color="#d62728", ms=3)
        axd.axhline(0, color="gray", lw=1)
        axd.set_ylim(-1e-6, 1e-6)
        axd.set_ylabel("MiniAOD −\nEXONano", fontsize=16)
        axd.set_xlabel(lab)
        if logx:
            ax.set_xscale("log"); axd.set_xscale("log")
        ax.set_xlim(edges[0], edges[-1])
        if ax.get_yscale() == "log":
            ax.set_ylim(top=ax.get_ylim()[1] * 30)
        axes.append(ax)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncols=2, fontsize=18, title=L.IDENTITY_TITLES[name], title_fontsize=18)
    L.labels(axes, fontsize=17)
    L.save(fig, f"nb01_identity_{name}_{group}")
    plt.show()

for name in L.IDENTITY_PAIRS:
    for group in GROUPS:
        identity_figure(name, group)
"""),
md(r"""**What the figures show.** In every panel of the three samples the EXONanoAOD line lies on the MiniAOD
histogram and every difference is zero (the figure below counts them). The cell above printed the populations:
13,240 DSA muons in 3,973 events (cτ 100 mm), 11,419 in 4,178 events (cτ 1000 mm) and 1,279 in 300 events (signal).
Every event of the file made from MiniAOD is found in the EXONanoAOD file with the same number of DSA muons.
"""),
md(r"""### Summary over all compared columns

How to read it: left, the number of DSA muons joined per sample, with the selected ones (pT > 10 GeV, abs(η) < 2.4,
displaced ID) as the darker part of each bar. Right, for each of the 28 columns, the number of muons whose value
differs between the two files, per sample; a column whose value differs for no muon sits on the zero line.
"""),
code(r"""fig, (axn, axd) = plt.subplots(1, 2, figsize=(16, 10), width_ratios=[1.4, 2], layout="constrained")
names = list(L.IDENTITY_PAIRS)
short = {"ttalp_ctau100": "TTALP\ncτ 100 mm", "ttalp_ctau1000": "TTALP\ncτ 1000 mm", "signal_S1": "SIDM\nsignal"}
axn.bar(range(3), [ORACLE[n]["n"] for n in names], color="#9ecae1", label="all DSA muons")
axn.bar(range(3), [ORACLE[n]["selected"] for n in names], color="#3182bd", label="selected")
for i, n in enumerate(names):
    axn.text(i, ORACLE[n]["n"] * 1.02, f"{ORACLE[n]['n']:,}", ha="center", va="bottom", fontsize=17)
axn.set_xticks(range(3), [short[n] for n in names], fontsize=16)
axn.set_ylabel("DSA muons joined")
axn.set_ylim(0, 16500)
axn.legend(loc="upper right", fontsize=17)
cols = L.IDENTITY_COLS
mk = {"ttalp_ctau100": ("o", "#1f77b4"), "ttalp_ctau1000": ("s", "#ff7f0e"), "signal_S1": ("^", "#2ca02c")}
for n in names:
    df = ID[n]
    nd = [int((df["mini_" + c].values != df["nano_" + c].values).sum()) for c in cols]
    axd.plot(range(len(cols)), nd, mk[n][0], color=mk[n][1], ms=9, label=short[n].replace("\n", " "))
axd.set_xticks(range(len(cols)), cols, rotation=90, fontsize=14)
axd.set_ylabel("muons with a different value")
axd.set_ylim(-1, 10)
axd.axhline(0, color="gray", lw=1)
axd.legend(loc="upper right", fontsize=17, ncols=3)
L.labels([axn, axd], fontsize=20)
L.save(fig, "nb01_identity_summary")
plt.show()
total = sum(ORACLE[n]["n"] for n in ["ttalp_ctau100", "ttalp_ctau1000"])
print("DSA muons of the two central samples:", total, "| differing values over all columns and samples:",
      sum(ORACLE[n]["ndiff"] for n in names))
"""),
md(r"""**What the figure shows.** 13,240 + 11,419 = 24,659 DSA muons of the two central samples and 1,279 of the signal
sample are joined, and no value of any of the 28 columns differs: the ntuple columns are bit-for-bit those of
EXONanoAOD. The selected muons are 5,459, 3,901 and 674.

The study README quotes, for the central samples, "a largest relative difference of 6e-8". That number comes from
the earlier comparison of `probes/dsa_identity_central/` (file `results/c2_ctau-1e2mm-MALP-7.md` and its cτ 1000 mm
twin, section "Columns of the MiniAOD reco::Track vs the nano row"), which compared the track in MiniAOD, held in
double precision, with the float32 value stored in EXONanoAOD: for example `pt: n=13240, equal after float32
cast=13240, max rel diff=5.92e-08`. After the cast to float32 every value was equal there too. The comparison here
is between two float32 ntuples and gives exactly zero, which is the same statement.
"""),
md(r"""## 2. What the cross-cleaning cut reads, shown on the reference

Cut `all` of the DSA muons (`sidm/definitions/cuts.py`) removes a selected DSA muon when, for a good PF muon among
the first five PF muons of the event,

- the two share at least one segment (`n ≥ 1`), and
- either they share at least 0.34 of the DSA muon's segments (`n / nSegments ≥ 0.34`) **and** their directions at
  the outermost muon station are within 0.1 of each other (`dR_outer ≤ 0.1`),
- or they share all of them (`n / nSegments ≥ 1`), whatever the outer directions.

`n` is the shared-segment count of that PF muon, stored in one of the five match slots `muonMatch1..5` with the PF
muon's index in `muonMatch1idx..5idx`; `nSegments` is the number of segments of the DSA muon; `dR_outer` is
√(Δη² + Δφ²) between the `outerEta`, `outerPhi` columns of the two muons. The study evaluates the cut with
`decide()` of `frozen_test/tools/g_vs_ref.py`, which is used here unchanged.

The figures in this section show these inputs as the **reference** writes them (from AOD, using the hits), on the
development samples of the study: twelve files of SIDM signal (one file of each of seven signal points, `S1`, `P1`,
`P2`, `PA` to `PD`, and one 200-event file of each of the five eras) and three data samples (`Muon_2022D`,
`Muon0_2023C`, `Muon0_2024D`). For the 2022 and 2023 data the reference is the private LLPNanoAOD of the same
events; for 2024 data it is the AOD-based producer, run on the AOD of the same events; for the signal files it is
the EXONanoAOD of the same production job with the corrected segment count (study README, section 6). One entry per
(selected DSA muon, match slot) whose PF muon exists and is good.
"""),
code(r"""M, P = {}, {}
for tag in L.DEV_SIGNAL + L.DEV_DATA:
    m, p, _ = L.tables(tag)
    M[tag], P[tag] = m, p
msig = pd.concat([M[t] for t in L.DEV_SIGNAL]); mdat = pd.concat([M[t] for t in L.DEV_DATA])
psig = pd.concat([P[t] for t in L.DEV_SIGNAL]); pdat = pd.concat([P[t] for t in L.DEV_DATA])
for lab, m, p in (("signal", msig, psig), ("data", mdat, pdat)):
    s = p[p.n_ref >= 1]
    print(f"{lab}: selected DSA muons {len(m)}, removed by the reference {int((~m.keep_ref).sum())}; "
          f"(muon, good PF muon) slots {len(p)}, of which with n ≥ 1: {len(s)}")
"""),
md(r"""### How to read the next figure

Upper row: the fraction `n / nSegments` for every slot with `n ≥ 1`, signal (left) and data (right), drawn
separately for muons the reference keeps and removes. The dashed lines are the two cut values, 0.34 and 1. Lower
row: `dR_outer` of the same slots on a logarithmic axis, for the slots in which the fraction lies between 0.34 and
1, where the outer direction decides; the dashed line is the cut value 0.1. A slot of a removed muon to the left of
it is a slot that removes the muon.
"""),
code(r"""fig, axs = plt.subplots(2, 2, figsize=(16, 14), layout="constrained")
fig.get_layout_engine().set(h_pad=0.35)
fe = np.linspace(0, 2.0, 41)
de = np.geomspace(1e-4, 10, 41)
for j, (lab, p) in enumerate((("SIDM signal, 12 development files", psig), ("data, 3 development samples", pdat))):
    s = p[p.n_ref >= 1]
    fr = (s.n_ref / s.nseg_ref).clip(upper=fe[-1] - 1e-6)
    ax = axs[0, j]
    for keep, col, name in ((True, "#1f77b4", "reference keeps the DSA muon"), (False, "#d62728", "reference removes it")):
        ax.hist(fr[s.keep_ref == keep], fe, histtype="step", lw=2, color=col, label=name)
    for v in (0.34, 1.0):
        ax.axvline(v, ls="--", color="gray")
    ax.set_yscale("log"); L.log_minor(ax)
    ax.set_xlabel("n / nSegments (shared over DSA segments)"); ax.set_ylabel("slots with n ≥ 1")
    ax.legend(loc="upper right", fontsize=16, title=lab, title_fontsize=16)
    ax.set_ylim(0.5, ax.get_ylim()[1] * 30)
    mid = s[(s.n_ref / s.nseg_ref >= 0.34) & (s.n_ref / s.nseg_ref < 1)]
    ax = axs[1, j]
    for keep, col, name in ((True, "#1f77b4", "reference keeps"), (False, "#d62728", "reference removes")):
        ax.hist(mid.dro_ref[mid.keep_ref == keep].clip(de[0], de[-1] * 0.999), de, histtype="step", lw=2, color=col, label=name)
    ax.axvline(0.1, ls="--", color="gray")
    ax.set_xscale("log"); ax.set_yscale("log"); L.log_minor(ax); L.log_minor(ax, "x")
    ax.set_xlabel("dR_outer (DSA, PF muon)"); ax.set_ylabel("slots, 0.34 ≤ n/nSegments < 1")
    ax.legend(loc="upper left", fontsize=16)
    ax.set_ylim(0.5, ax.get_ylim()[1] * 30)
L.labels(axs.ravel(), data=[False, True, False, True])
L.save(fig, "nb01_cut_inputs_reference")
plt.show()
for lab, p in (("signal", psig), ("data", pdat)):
    s = p[p.n_ref >= 1]; f = s.n_ref / s.nseg_ref
    mid = s[(f >= 0.34) & (f < 1)]
    print(f"{lab}: slots with n ≥ 1 {len(s)}; fraction ≥ 1: {int((f >= 1).sum())}, below 0.34: {int((f < 0.34).sum())}, "
          f"between: {len(mid)}, of which dR_outer ≤ 0.1: {int((mid.dro_ref <= 0.1).sum())}")
"""),
md(r"""**What the figure shows.** The printout above gives the counts. Most slots with a shared segment share all of the
DSA muon's segments (fraction 1 and above: the PF muon's segments can outnumber the DSA muon's own count), and those
remove the muon whatever its outer direction. In the band between 0.34 and 1 the outer directions of a duplicate
are close: the removing slots pile up well below 0.1, and the slots of kept muons in that band lie above it. These
two quantities, the shared count and the outer direction, are what a producer working from MiniAOD has to provide.
"""),
md(r"""### How often the reference removes a DSA muon

How to read it: the fraction of selected DSA muons that the reference removes, with 95% Clopper-Pearson intervals,
only bins with at least 20 muons. Left: against the generated transverse decay length Lxy of the muon the DSA muon
is matched to (signal; matching as in `truth_g3d.py`: nearest generated muon of the same charge within dR < 0.3).
Right: against the distance dR, at the vertex, to the nearest good PF muon, for signal and data; muons with no good
PF muon in the event are not drawn and are counted in the printout.
"""),
code(r"""lxy_edges = np.array([0.0, 0.1, 1.0, 10.0, 30.0, 60.0, 110.0, 300.0, 700.0])
dr_edges = np.geomspace(1e-3, 5, 25)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 8), layout="constrained")
ms = msig[msig.lxy.notna()]
L.draw_eff(a1, np.clip(ms.lxy, 0.05, None), ~ms.keep_ref, np.r_[0.05, lxy_edges[1:]], color="#2ca02c")
a1.set_xscale("log"); L.log_minor(a1, "x")
a1.set_xlabel("generated Lxy of the matched muon [cm]"); a1.set_ylabel("removed by the reference")
a1.set_ylim(0, 1.15)
a1.text(0.97, 0.95, "SIDM signal,\n12 development files", transform=a1.transAxes, ha="right", va="top", fontsize=18)
f = np.isfinite(msig.dr_pf)
L.draw_eff(a2, msig.dr_pf[f], ~msig.keep_ref[f], dr_edges, color="#2ca02c")
a2.axvline(0.4, ls=":", color="gray")
a2.set_xscale("log"); L.log_minor(a2, "x")
a2.set_xlabel("dR to the nearest good PF muon"); a2.set_ylabel("removed by the reference")
a2.set_ylim(0, 1.15)
a2.text(0.03, 0.05, "SIDM signal,\n12 development files", transform=a2.transAxes, ha="left", va="bottom", fontsize=18)
L.labels([a1, a2])
L.save(fig, "nb01_reference_removal_signal")
plt.show()

fig, ax = plt.subplots(figsize=(10, 8), layout="constrained")
f = np.isfinite(mdat.dr_pf)
L.draw_eff(ax, mdat.dr_pf[f], ~mdat.keep_ref[f], dr_edges, color="black")
ax.axvline(0.4, ls=":", color="gray")
ax.set_xscale("log"); L.log_minor(ax, "x")
ax.set_xlabel("dR to the nearest good PF muon"); ax.set_ylabel("removed by the reference")
ax.set_ylim(0, 1.15)
ax.text(0.03, 0.05, "data, 2022D, 2023C, 2024D\n(development samples)", transform=ax.transAxes, ha="left", va="bottom", fontsize=16)
L.labels([ax], data=True)
L.save(fig, "nb01_reference_removal_data")
plt.show()
for lab, m in (("signal", msig), ("data", mdat)):
    f = np.isfinite(m.dr_pf)
    near = m.dr_pf < 0.05
    mid = (m.dr_pf >= 0.05) & (m.dr_pf < 0.4)
    far = (m.dr_pf >= 0.4) & f
    print(f"{lab}: selected {len(m)}; no good PF muon in the event {int((~f).sum())} (removed among them {int((~m.keep_ref[~f]).sum())}); "
          f"removed: dR < 0.05 {int((~m.keep_ref[near]).sum())}/{int(near.sum())} = {100*(~m.keep_ref[near]).mean():.1f}%, "
          f"0.05-0.4 {int((~m.keep_ref[mid]).sum())}/{int(mid.sum())} = {100*(~m.keep_ref[mid]).mean():.1f}%, "
          f"≥ 0.4 {int((~m.keep_ref[far]).sum())}/{int(far.sum())} = {100*(~m.keep_ref[far]).mean():.1f}%")
for lo, hi in ((0, 1), (1, 10), (10, 30), (30, 60), (60, 110), (110, 700)):
    s = ms[(ms.lxy >= lo) & (ms.lxy < hi)]
    print(f"signal, generated Lxy {lo}-{hi} cm: removed {int((~s.keep_ref).sum())}/{len(s)} = {100*(~s.keep_ref).mean():.1f}%")
"""),
md(r"""**What the figures show** (numbers in the printout above). The removed fraction falls with the generated decay
length: about 90% of the signal DSA muons from decays within 10 cm of the beam line are removed, about 10% at 60 to
110 cm and almost none beyond. A PF muon needs a track in the inner tracker, whose outermost layers are at about
1.1 m; the later the decay, the fewer tracker layers the muon crosses and the more rarely it is reconstructed twice.
Against the distance to the nearest good PF muon the removed fraction is highest close to the PF muon and falls
towards dR of 0.4 (dotted line; notebook 03 counts the DSA muons the cut keeps with a good PF muon within this
distance). In data it is far higher than in signal
at every distance and does not fall to zero beyond 0.4. The distance here uses the directions at the vertex, while
the cut reads the shared segments and the directions at the outermost muon station; this figure does not show why
some removed muons lie at a large vertex distance. In signal, about one muon in six within 0.05 of a good PF muon is
kept. Every removed DSA muon has a good PF muon in its event, as the cut requires.
"""),
md(r"""## 3. Why MiniAOD cannot give these columns directly

From `probes/miniaod_content/` (first 2,000 events of one data and one simulation file per year, read with FWLite)
and its column table `dsamuon_columns.md`, quoted:

| needed by cut `all` | what the reference uses | what standard Run 3 MiniAOD keeps |
|---|---|---|
| shared count `n` (`muonMatch1..5`) | the valid DT and CSC hits of the DSA track, compared with the segment matches of the first five PF muons ("same chamber with local x, y equal within 1e-6 cm") | the DSA track without its TrackExtra: "Its TrackExtra is not stored (0/6306 tracks in 2024 data, 0/6780 in 2024 MC; zero in every file)". Hits are reachable only through a standalone-only `slimmedDisplacedMuons` entry: for selected DSA muons "44/1359 = 0.032 [0.028, 0.038] (2024 data), 1296/2433 = 0.533 [0.523, 0.543] (2024 MC)". The PF muon side is complete: "Chamber matches (`matches()`, with the local x, y of every segment match) are stored for every `slimmedMuons` and `slimmedDisplacedMuons` entry" |
| `nSegments` | segments from the hits (the central producer of CMSSW_16_0_10 stores twice the number of DT segments and no CSC segments; study README, section 6) | the hit pattern of the track: valid hits per station, for every track |
| `outerEta`, `outerPhi` (DSA) | TrackExtra outer state | "only where recHits are reachable" |
| `outerEta`, `outerPhi` (PF muon) | measured direction of the outer track | not stored; the global track's vertex state is |

The study README (section 1) summarises: "The tracks come without their hits (no `TrackExtra`), except for those
that became a displaced PAT muon with stored extras: 1.3 to 4.0% of the selected DSA tracks in data [...], 53 to 63%
in simulation, none in UL18. Track parameters, covariance and the hit pattern are complete for all of them." Our
producer (notebook 02) therefore keeps everything that needs only the track (section 1 above) and rebuilds the
shared count and the outer directions from the track parameters, the hit pattern and the PF muons' segment matches.
"""),
md(r"""## Checks against the committed files

Every number above that also appears in a committed file, recomputed or read here and compared. Sources:
`probes/dsa_identity_central/results/c2_ctau-1e2mm-MALP-7.md` and `c2_ctau-1e3mm-MALP-7.md` (title lines
"13240 EXONanoAOD DSAMuon rows" and "11419 ...", and the "SIDM_presel" table, rows passing the selection),
`probes/dsa_identity_signal/README.md` ("1279/1279"), the study `README.md` ("all 24,659 DSA muons"), and
`frozen_test/results/report_dev_all.txt` for the selected and reference-removed muons of every development sample of
section 2 (`G3b` column: muons the reference removes).
"""),
code(r"""import re
P_ = os.path.join(L.STUDY, "probes")
readme = open(os.path.join(L.STUDY, "README.md")).read()
assert "all 24,659 DSA muons" in readme
assert ORACLE["ttalp_ctau100"]["n"] + ORACLE["ttalp_ctau1000"]["n"] == 24659
for name, f in (("ttalp_ctau100", "c2_ctau-1e2mm-MALP-7.md"), ("ttalp_ctau1000", "c2_ctau-1e3mm-MALP-7.md")):
    t = open(os.path.join(P_, "dsa_identity_central", "results", f)).read()
    n_rows = int(re.search(r"(\d+) EXONanoAOD DSAMuon rows", t).group(1))
    n_ev = int(re.search(r"# DSA retrieval, (\d+) events", t).group(1))
    presel = sum(int(x) for x in re.findall(r"\| pass, muonMatch1[!=]=0 \| (\d+) \|", t))
    assert (ORACLE[name]["n"], ORACLE[name]["events"], ORACLE[name]["selected"]) == (n_rows, n_ev, presel), (name, n_rows, n_ev, presel)
    assert ORACLE[name]["ndiff"] == 0
    print(f"{name}: {n_rows} rows, {n_ev} events, {presel} selected, as in {f}")
sig = open(os.path.join(P_, "dsa_identity_signal", "README.md")).read()
assert "1279/1279" in sig and ORACLE["signal_S1"]["n"] == 1279 and ORACLE["signal_S1"]["ndiff"] == 0
assert ORACLE["signal_S1"]["selected"] == 674   # S1 selected muons in validation/round1.md ("674 of 1279")
assert "674 of 1279 DSA muons" in open(os.path.join(L.STUDY, "validation", "round1.md")).read()
rep = L.parse_report(os.path.join(L.RESULTS, "report_dev_all.txt"))
byt = {t: v for (g, t, x), v in rep.items() if x == "G"}
for tag, m in M.items():
    k, n, *_ = L.parse_g3b(byt[tag]["g3b"])
    assert (len(m), int((~m.keep_ref).sum())) == (byt[tag]["n"], n), (tag, len(m), int((~m.keep_ref).sum()), byt[tag]["n"], n)
print("development samples of section 2: selected and reference-removed muons equal report_dev_all.txt for", len(M), "samples")
print("all checks passed")
"""),
]

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "01_miniaod_content.ipynb")
nbf.write(nb, out)
print("wrote", out)
