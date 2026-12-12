"""Builder of 11_overlap_removal_methods.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 11_overlap_removal_methods.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root.

The numbers of the text are read here from the tables of the comparison of removal methods (nb_lib.LINKCMP, listed in
inputs.txt) by nb_lib.lc_text; the last cell of the notebook recomputes them, compares them with the text, and checks
the per-muon recounts against the tables the comparison wrote. Rebuild after the input tables change."""
import json
import os
import pprint
import sys

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import nb_lib as KL

T = KL.lc_text()
INTERIM = ("The tables read here are interim: the Z, J/ψ and data samples will be extended. "
           if "interim" in KL.LC_R5 else "")
LB = KL.LC_LABEL
md = lambda s: nbf.v4.new_markdown_cell(s.strip("\n"))
code = nbf.v4.new_code_cell

cells = [
md(f"""# 11. Removing DSA muons that duplicate a PF muon: the methods that can be built from MiniAOD

**Question.** Which ways of removing DSA muons that duplicate a PF muon can be built from MiniAOD, how do they do on
signal, background and data, and can the efficiency of ours be measured in data?

**Short answer.**

- Three kinds of method can be built from MiniAOD: windows around the PF muon's segments on the propagated DSA track
  (ours, with or without the y cut, and a variant in the form CMSSW uses for its own muon-segment association);
  the segment matches stored with the displaced PAT muon; and identity links between the DSA muon's arbitrated
  segments and those of prompt muons, alone or with a proximity requirement.
- On the five collimated signal files ({T['sig_ndup']} duplicates, {T['sig_ndist']} distinct DSA muons) the window
  methods remove {T['sig_win_dup_lo']} to {T['sig_win_dup_hi']} duplicates and keep {T['sig_win_dist_lo']} to
  {T['sig_win_dist_hi']} distinct muons, about as many as the AOD-level hit-based cut ({T['sig_ref_dup']} and
  {T['sig_ref_dist']}). The segment-identity link keeps {T['sig_D1_dist']} distinct muons, and
  {T['sig_D2pp_0.1_dist']} with the proximity requirement. On background simulation the identity links lose
  {T['bg_D1_distloss_pct']}% and {T['bg_D2pp_0.1_distloss_pct']}% of the {T['bg_ndist']} distinct muons; that loss comes
  mostly from the link's candidate set ({T['bg_d1set_dup']} of the {T['bg_ndist']} are duplicates of a prompt muon that
  is not a good PF muon, and the link removes {T['bg_d1set_dup_D1rem']} of those). Restricted to our candidates the
  link keeps {T['bg_D3_dist']} of {T['bg_ndist']} in background but {T['sig_D3_dist']} of {T['sig_ndist']} in the
  collimated signal (ours {T['sig_Ours_dist']}).
- The removal efficiency of ours is measured on Z → μμ. On probes whose PF muon has segment matches it is
  {T['z_m_all_d']}% in 2022F data against {T['z_m_all_s']}% in simulation, ratio {T['z_m_all_ratio']}
  [{T['z_m_all_ratio_lo']}, {T['z_m_all_ratio_hi']}]. Duplicates whose PF muon has no segment match are removed neither
  by ours nor by the hit-based method; in simulation they make most of the duplicates that survive ours in background
  ({T['nm_bg_share']}%) and in `T1000` ({T['nm_tt_share']}%), and {T['nm_sig_share']}% in the collimated signal.
- On J/ψ → μμ, with the three ownership requirements of section 8, ours removes the DSA muon of the other muon in
  {T['jp_nom_Ours_d_pct']}% of the data entries and {T['jp_nom_Ours_s_pct']}% of the simulated ones, a data/simulation
  ratio of {T['jov_nom']} [{T['jov_nom_lo']}, {T['jov_nom_hi']}]. That ratio depends on the ownership requirements
  ({T['jov_noa']} without requirement (a)). The simulation has more entries where muon j's segment is close to the
  propagated DSA track; reweighted to the data's distribution of that distance the ratio is {T['jr_reweighted']}
  [{T['jr_reweighted_lo']}, {T['jr_reweighted_hi']}], and below 5 cm it is {T['jov_05']} [{T['jov_05_lo']},
  {T['jov_05_hi']}].
- Full selection: on background simulation the two column sets differ in {T['bs_differ']} (event, channel) pairs
  (base channel {T['bs_base_reference']} against {T['bs_base_ours']} events), neither involving a muon the truth
  labels distinct. On {T['ev_chunk_events']} signal events the
  4mu channel keeps {T['ev_frozen_events_reference']} events with the reference's columns and
  {T['ev_frozen_events_ours']} with ours; all {T['ev_frozen_ours_loses']} events ours loses have a dark photon with one
  PF muon and one DSA muon that ours removes and the reference keeps, a configuration in which no available truth tells
  a duplicate from a sibling (section 10).
- The DSA availability on Z probes differs between data and simulation ({T['av_avail_d']}% against
  {T['av_avail_s']}%); this is upstream of the removal and belongs to the DSA reconstruction and identification factor.

{INTERIM}Every number in the text is read from the tables and checked by the last cell.

**Terms.**

- *DSA muon*: a muon reconstructed from the muon chambers alone (displaced standalone). *PF muon*: a muon of the
  `Muon` collection (`slimmedMuons`). *Selected* DSA muon: pT > 10 GeV, |η| < 2.4 and the displaced ID.
  *Good* PF muon: loose ID, pT > 5 GeV, |η| < 2.4, more than three DT plus CSC hits.
- *Duplicate*: a DSA muon that is the standalone fit of a muon also reconstructed as a PF muon. *Distinct* DSA muon:
  a DSA muon of a muon that has no PF muon. In simulation (truth): a selected DSA muon matched (ΔR < 0.3, same
  charge) to the generated muon of a good PF muon is a duplicate; one matched to a generated muon that no good PF
  muon is matched to is distinct.
- *Collimated sibling*: a distinct displaced muon next to a PF muon, crossing the same chambers. In the signal of this
  analysis the two muons of a dark-photon decay are often collimated.
- *Removal cut*: cut `all` of `sidm/definitions/cuts.py`. It removes a selected DSA muon when, for a good PF muon among
  the first five PF muons, the two share at least one segment and either the shared fraction is at least 0.34 with
  their outer directions within ΔR 0.1, or the shared fraction is 1. The methods below differ in how "share a segment"
  is decided; the identity links replace the cut.
- *Agreement*: the fraction of selected DSA muons on which a method takes the hit-based method's decision.
  *Kept near*: selected DSA muons a method keeps with a good PF muon within ΔR < 0.4 (in data, where there is no
  truth, a method that misses duplicates keeps more of them).

**The methods.**

| label | what it is |
|---|---|
| {LB['ref']} | shared segments counted from the hits of the AOD tracks (as in EXONanoAOD and LLPNanoAOD) |
| {LB['Ours']} | the PF muon's segment matches within abs(dx) < 3 cm × s and abs(dy) < 5 cm × s of the propagated DSA track, s = max(1, 20 GeV / pT) |
| {LB['Wnoy']} | the same, x only |
| {LB['Wcms_cal']} | abs(dx) < 3 cm, else a pull below 3 with the track error calibrated per station on Z simulation; no y cut |
| {LB['D0']} | the arbitrated segment matches stored with the displaced PAT muon (notebook 08) |
| {LB['D1']} | the DSA muon's arbitrated segments identical to arbitrated segments of one prompt muon; removed if more than half are |
| segment identity + proximity (ΔR x) | segment identity, or a prompt muon within ΔR x of the DSA muon's innermost position (position to position) |
| {LB['D3']} | segment identity counting only prompt muons among the first five `Muon` rows that are good PF muons |

*Prompt muon* here: a muon of `slimmedMuons` that is global, or a tracker muon passing the arbitration
(`TrackerMuonArbitrated`). *Arbitration*: CMSSW assigns each segment that several tracker muons match to one of them
(best in chamber by ΔR); "arbitrated segments" are those a muon keeps. Proximity uses ΔR at x = 0.1 unless a scan is
shown. The identity fraction threshold (removed when more than half of the arbitrated segments are those of one
prompt muon) and the proximity ΔR x are choices made here; both are scanned below.

**Samples.**

- *Collimated signal*: the five 2024 SIDM signal files of the test of notebook 03 (`TP1`, `TA1`, `TB1`, `TP2`, `TA2`;
  {T['sig_n']} selected DSA muons), and `T1000` (central TTALPto2Mu 2024, cτ 1000 mm; {T['tt_n']}). Both were used
  while developing our method (development files).
- *Background simulation*: Run 3 DY (2022, 2023), TTto2L2Nu 2022 and QCD MuEnriched 50-80 2022, {T['bg_files']} file pairs with
  {T['bg_n']} selected DSA muons, not read with any of our definitions before this comparison.
- *Data*: the three data files of the test (2022F, 2023D, 2024I; {T['data_n']} selected DSA muons).
- *Control samples*: Z → μμ (2022F `Muon` data against DYto2Mu simulation; {T['z_probes_d']} and {T['z_probes_s']}
  probes with a selected DSA muon) and J/ψ → μμ (`HLT_Dimuon25_Jpsi`, 2022F data against Jpsito2Mu simulation;
  {T['jq_d_n']} and {T['jq_s_n']} entries with the ownership requirements of section 8), Run3Summer22EE simulation.
"""),
code(r"""import os, sys, json, re, hashlib
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

sys.path.insert(0, os.getcwd())
import nb_lib as L
L.set_style()
pd.set_option("display.width", 200); pd.set_option("display.max_columns", 30)
SG, BG, DA, TT = L.lc_muons(L.LC_SIGNAL), L.lc_muons(L.LC_BG_ALL), L.lc_muons(L.LC_DATA), L.lc_muons(["T1000"])
R5, SC = L.lc_r5(), L.lc_scan()
r5 = lambda **kw: L.lc_row(R5, **kw)
print("selected DSA muons: collimated signal", len(SG), "| T1000", len(TT), "| background", len(BG), "| data", len(DA))
"""),
md(r"""## 1. The problem in one figure

### How to read the next figure

A sketch, not to scale, of the muon chambers in the bending plane (r against the coordinate x along the chamber).
Left: a duplicate. The PF muon (blue) leaves segments in the chambers; the DSA muon (red, dashed) is the standalone fit
of the same muon and crosses the chambers at the same segments. Right: a collimated sibling. A displaced muon (red)
from a decay vertex beyond the tracker's first layers crosses the same chambers as the PF muon, a few centimetres
away, with its own segments. A method must remove the left DSA muon and keep the right one.
"""),
code(r"""fig, axs = plt.subplots(1, 2, figsize=(16, 7.5), layout="constrained")
stations = [(1.0, 1.25), (1.7, 1.95), (2.4, 2.65), (3.1, 3.35)]
for ax, title, sib in ((axs[0], "duplicate", False), (axs[1], "collimated sibling", True)):
    for r0, r1 in stations:
        ax.add_patch(Rectangle((-1.6, r0), 3.2, r1 - r0, color="0.88", zorder=0))
    r = np.linspace(0, 3.5, 50)
    xpf = 0.06 * r ** 2
    ax.plot(xpf, r, color="tab:blue", lw=3, label="PF muon (tracker and chambers)")
    for r0, r1 in stations:
        rm = 0.5 * (r0 + r1); ax.plot([0.06 * rm ** 2 - 0.12, 0.06 * rm ** 2 + 0.12], [rm, rm], color="tab:blue", lw=7)
    if not sib:
        ax.plot(xpf + 0.02, r * (r > 0.9) + 0.9 * (r <= 0.9), color="tab:red", lw=2.5, ls="--", label="DSA muon: the same muon, chambers only")
    else:
        rs = np.linspace(0.6, 3.5, 40); xs = -0.45 - 0.05 * (rs - 0.6) ** 2 + 0.06 * (rs - 0.6)
        ax.plot(xs, rs, color="tab:red", lw=3, label="displaced sibling (DSA muon only)")
        for r0, r1 in stations:
            rm = 0.5 * (r0 + r1); x0 = -0.45 - 0.05 * (rm - 0.6) ** 2 + 0.06 * (rm - 0.6)
            ax.plot([x0 - 0.12, x0 + 0.12], [rm, rm], color="tab:red", lw=7)
        ax.plot([-0.45], [0.6], "k*", ms=18, label="decay vertex")
    ax.plot([0], [0], "ko", ms=10)
    ax.set_xlim(-1.6, 1.6); ax.set_ylim(-0.1, 4.6); ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("x along the chamber"); ax.set_ylabel("r")
    ax.set_title(title, fontsize=22)
    L.opaque_legend(ax, loc="upper left", fontsize=17)
axs[0].text(0.98, 0.04, "grey: muon stations\nthick bars: segments", transform=axs[0].transAxes, ha="right", fontsize=17)
L.save(fig, "nb11_schematic")
plt.show()
"""),
md(f"""**What each method uses.** The hit-based method counts the hits the DSA track and the PF muon's track share
(AOD only). Ours, its no-y variant and the CMSSW-style matching propagate the DSA track to each chamber where one of
the first five PF muons has a segment match and count the segments the track passes within a window; they need only
the DSA track parameters, its hit pattern and the PF muons' segment matches, all in MiniAOD. The stored matches take
the displaced PAT muon's own arbitrated segments instead of the DSA track. The identity links compare the displaced
PAT muon's arbitrated segments with the arbitrated segments of prompt muons; the proximity variant adds the distance
between the DSA muon's innermost position and the prompt muon's track.

## 2. Why the hit-based cut cannot run on MiniAOD, and how ours reproduces it

MiniAOD keeps neither the DSA hits nor the PF muons' tracker-and-muon hits, so the shared-hit count of the hit-based
method cannot be formed (notebooks 01 and 02). Ours rebuilds it from what MiniAOD keeps (notebook 02), and the test of
notebook 03 compared it with the hit-based method on files not used to choose it.

The windows follow the matching CMSSW itself uses to associate muon segments with tracks. The next cell reads the
values from the configuration of CMSSW_16_0_10: the 3 cm in x is the `maxAbsDx` of the muon identification
(`MuonIdProducer`), which otherwise accepts a pull `maxAbsPullX`; the 5 cm in y is the `muonMaxDistanceY` of the
`TrackAssociator`. Ours replaces the pull alternative by the factor s = max(1, 20 GeV / pT), which widens both
windows for DSA muons below 20 GeV, where multiple scattering makes the propagated track less precise.
"""),
code(r"""SRC = "/cvmfs/cms.cern.ch/el8_amd64_gcc13/cms/cmssw/CMSSW_16_0_10/src/"
CFG = {"RecoMuon/MuonIdentification/python/muons1stStep_cfi.py": ["maxAbsDx", "maxAbsPullX", "maxAbsDy", "maxAbsPullY"],
       "TrackingTools/TrackAssociator/python/default_cfi.py": ["muonMaxDistanceX", "muonMaxDistanceY"]}
VAL = {}
for f, keys in CFG.items():
    txt = open(SRC + f).read()
    for k in keys:
        v = sorted(set(float(x) for x in re.findall(rf"\b{k}\s*=\s*cms\.double\(([-\d.eE+]+)\)", txt)))
        VAL[k] = v
        print(f"{f}: {k} = {', '.join(f'{x:g}' for x in v)}")
assert VAL["maxAbsDx"] == [3.0] and VAL["maxAbsPullX"] == [3.0] and VAL["muonMaxDistanceY"] == [5.0]
"""),
md(f"""## 3. Collimated signal (truth)

### How to read the next figure

One marker per method on the five collimated signal files: horizontal, the fraction of the {T['sig_ndist']} distinct
DSA muons the method keeps; vertical, the fraction of the {T['sig_ndup']} duplicates it removes. Up and to the right is
better on both. The lines are scans of the identity links: the threshold on the identity fraction (removed when more
than that fraction of the DSA muon's arbitrated segments are those of one prompt muon; from {T['maxF_lo']} to
{T['maxF_hi']}) and the ΔR x of the proximity requirement (from {T['d2pp_lo']} to {T['d2pp_hi']}). Error bars: 68%
Clopper-Pearson intervals. The lower panel enlarges the dashed box, where the window methods and the hit-based
method lie; the no-y variant and the CMSSW-style matching have the same counts ({T['sig_Wnoy_dup']} and
{T['sig_Wnoy_dist']}) and their markers coincide.
"""),
code(r"""def plane(ax, d, group, scans=True, zoom=None):
    # one marker per method, fractions with 68% CP intervals; the identity-link scans as lines
    nd, ns = int((d.truth == 0).sum()), int((d.truth == 1).sum())
    rows = []
    for k in ["ref", "Ours", "Wnoy", "Wcms_cal", "D0", "D1", "D2pp_0.1", "D3"]:
        c = L.lc_counts(d, k)
        py, ly, hy = L.cp(c["dup_removed"], nd, 0.68); px, lx, hx = L.cp(c["dist_kept"], ns, 0.68)
        ax.errorbar(100 * px, 100 * py, xerr=[[100 * (px - lx)], [100 * (hx - px)]], yerr=[[100 * (py - ly)], [100 * (hy - py)]],
                    fmt=L.LC_MARKER[k], color=L.LC_COLOR[k], ms={"ref": 16, "Wcms_cal": 20}.get(k, 12), label=L.LC_LABEL[k], zorder=3,
                    mfc="none" if k == "Wcms_cal" else L.LC_COLOR[k], mew=2.5 if k == "Wcms_cal" else 1)
        rows.append((L.LC_LABEL[k], c["dup_removed"], nd, c["dist_kept"], ns))
    if scans:
        for kind, xs, col, lab in (("maxF", L.MAXF_SCAN, L.LC_COLOR["D1"], "identity fraction threshold scan"),
                                   ("D2pp", L.D2PP_SCAN, L.LC_COLOR["D2pp_0.1"], "proximity ΔR scan")):
            pts = [(100 * ((d.truth == 1) & L.lc_keep_scan(d, kind, x)).sum() / ns,
                    100 * ((d.truth == 0) & ~L.lc_keep_scan(d, kind, x)).sum() / nd) for x in xs]
            ax.plot(*zip(*pts), "-", color=col, lw=2, alpha=0.7, label=lab, zorder=2)
    return pd.DataFrame(rows, columns=["method", "duplicates removed", "of", "distinct kept", "of "])

fig, (ax, az) = plt.subplots(2, 1, figsize=(16, 17), layout="constrained", height_ratios=[1.15, 1])
fig.get_layout_engine().set(h_pad=0.25)
TAB3 = plane(ax, SG, "signal5")
plane(az, SG, "signal5", scans=False)
for a_ in (ax, az):
    a_.set_xlabel("distinct DSA muons kept [%]"); a_.set_ylabel("duplicates removed [%]")
ax.set_xlim(30, 100); ax.set_ylim(78, 100.5)
az.set_xlim(88, 96); az.set_ylim(89, 94)
ax.add_patch(Rectangle((88, 89), 8, 5, fill=False, ls="--", color="0.4", lw=1.5))
ax.text(88.2, 94.3, "lower panel", fontsize=17, color="0.3")
L.opaque_legend(ax, loc="lower left", fontsize=17, ncols=2, title="five collimated signal files", title_fontsize=17)
hz, lz = az.get_legend_handles_labels()
keep = [L.LC_LABEL[k] for k in ("ref", "Ours", "Wnoy", "Wcms_cal")]
L.opaque_legend(az, handles=[h for h, l in zip(hz, lz) if l in keep], labels=[l for l in lz if l in keep], loc="upper left", fontsize=17)
L.labels([ax, az], data=False)
L.save(fig, "nb11_signal_plane")
plt.show()
TAB3["agreement with the hit-based method"] = [f"{L.lc_counts(SG, k)['agree']:,} / {len(SG):,}"
                                              for k in ["ref", "Ours", "Wnoy", "Wcms_cal", "D0", "D1", "D2pp_0.1", "D3"]]
TAB3
"""),
md(f"""**What it shows.** The window methods sit on the hit-based method: ours removes {T['sig_Ours_dup']} of
{T['sig_ndup']} duplicates and keeps {T['sig_Ours_dist']} of {T['sig_ndist']} distinct DSA muons, the hit-based method
{T['sig_ref_dup']} and {T['sig_ref_dist']}; ours takes the hit-based decision on {T['sig_Ours_agree']} of {T['sig_n']}
selected DSA muons. The no-y variant gives {T['sig_Wnoy_dup']} and {T['sig_Wnoy_dist']}, the CMSSW-style matching
{T['sig_Wcms_cal_dup']} and {T['sig_Wcms_cal_dist']}. The identity link removes about as many duplicates
({T['sig_D1_dup']}) but keeps {T['sig_D1_dist']} distinct muons ({T['sig_D1_dist_pct']}%), and with the proximity
requirement {T['sig_D2pp_0.1_dist']} ({T['sig_D2pp_0.1_dist_pct']}%). No point of the scans keeps more than
{T['sig_maxF_best_dist']} distinct muons (identity fraction) or {T['sig_d2pp_best_dist']} (proximity). The stored
matches keep {T['sig_D0_dist']} and the identity link restricted to our candidates {T['sig_D3_dist']}.

## 4. Why the identity links lose distinct muons

The segment identity removes a DSA muon when more than 0.49 of its arbitrated segments are identical to arbitrated
segments of one prompt muon, so at half of them as well; the proximity variant removes when the segment identity does
or when a prompt muon passes within ΔR 0.1 of the DSA muon's innermost position. Neither looks at where the DSA track
and the prompt muon are in the chambers, which is what the windows test. Proximity cannot tell a sibling from a
duplicate: a collimated sibling is close to its PF muon by construction, as a duplicate is.

Two checks separate the candidate set from the link:

- *Distinct defined against the identity link's own candidates* (no prompt muon of the link, not only no good PF
  muon, matched to the generated muon). On the collimated signal {T['a7_dist_to_dup']} of the {T['sig_ndist']}
  distinct muons become duplicates, leaving {T['a7_ndist']}; the identity link keeps {T['a7_D1_dist']} of them, ours
  {T['a7_Ours_dist']}. On background simulation {T['bg_d1set_dup']} of the {T['bg_ndist']} distinct muons become
  duplicates of a prompt muon that is not a good PF muon, and the identity link removes {T['bg_d1set_dup_D1rem']} of
  them: most of its background loss comes from its candidate set. Of the {T['bg_a7_ndist']} that stay distinct it
  keeps {T['bg_a7_D1_dist']}.
- *The identity link counting only our candidates* (good PF muons among the first five `Muon` rows) keeps
  {T['bg_D3_dist']} of {T['bg_ndist']} distinct muons in background, but {T['sig_D3_dist']} of {T['sig_ndist']} in the
  collimated signal against {T['sig_Ours_dist']} for ours, and removes {T['sig_D3_dup']} duplicates there.

### How to read the next figure

For the truth-distinct DSA muons of the five collimated signal files whose generated sibling has a good PF muon: the
fraction each method removes, against `dist_dsa_j`: the distance from the DSA track, propagated to the first muon
station both cross, to the sibling PF muon's segment there (close to the window cut's own variable). 68%
Clopper-Pearson intervals; the counts per bin are printed.
"""),
code(r"""X = L.lc_sib()
Xd = X[(X.truth == 1) & X.dist_dsa_j.notna()]
edges = np.array([0, 5, 10, 20, 30, 50, 100, 400])
fig, ax = plt.subplots(figsize=(16, 8), layout="constrained")
c = 0.5 * (edges[1:] + edges[:-1])
for i, k in enumerate(["ref", "Ours", "D1", "D2pp_0.1"]):
    rem = ~Xd["keep_" + k].astype(bool)
    n, _ = np.histogram(Xd.dist_dsa_j, edges); kk, _ = np.histogram(Xd.dist_dsa_j[rem], edges)
    p, lo, hi = L.cp(kk, n, 0.68)
    x = np.sqrt(edges[1:] * np.maximum(edges[:-1], 1)) * (1 + 0.04 * (i - 1.5))
    ax.errorbar(x, 100 * p, yerr=[100 * (p - lo), 100 * (hi - p)], fmt=L.LC_MARKER[k], color=L.LC_COLOR[k], ms=12, label=L.LC_LABEL[k])
    print(f"{L.LC_LABEL[k]:40s}", " ".join(f"{a}/{b}" for a, b in zip(kk, n)))
ax.set_xscale("log"); L.log_minor(ax, "x")
ax.set_xlabel("dist_dsa_j: propagated DSA track to the sibling's segment [cm]")
ax.set_ylabel("distinct DSA muons removed [%]"); ax.set_ylim(-3, 103)
for e in edges[1:-1]:
    ax.axvline(e, color="0.85", lw=1, zorder=0)
L.opaque_legend(ax, loc="upper right", fontsize=17, title="collimated signal, truth-distinct", title_fontsize=17)
L.labels([ax], data=False)
L.save(fig, "nb11_sibling_distance")
plt.show()
"""),
md(f"""**What it shows.** In the collimated signal ours removes {T['sep_ours_above5']} distinct muons whose sibling's segment
is farther than 5 cm from the propagated DSA track (`dist_dsa_j`), the hit-based method {T['sep_ref_above5']}, and the
identity link {T['sep_d1_above5']} of the {T['sep_n_above5']}.

**Where the identity link does work.** On J/ψ → μμ both muons are PF muons, each with its own prompt muon, so each
keeps its own segments in arbitration. There the identity link removes {T['jp_nom_D1_d_k']} of the {T['jp_nom_d_n']}
DSA muons of the other muon in data ({T['jp_nom_D1_d_pct']}%) and {T['jp_nom_D1_s_k']} of {T['jp_nom_s_n']} in
simulation ({T['jp_nom_D1_s_pct']}%), with the three ownership requirements of section 8; ours removes
{T['jp_nom_Ours_d_k']} and {T['jp_nom_Ours_s_k']}. The losses of the identity link above are on collimated lepton jets
and on background simulation; this is not a statement about analyses of well separated muon pairs.

## 5. Background simulation (truth)

### How to read the next figure

As in section 3, on the background simulation (DY, TTto2L2Nu and QCD MuEnriched, {T['bg_ndup']} duplicates and
{T['bg_ndist']} distinct DSA muons). The table gives the counts per method and the surviving duplicates (duplicates
the method keeps).
"""),
code(r"""fig, ax = plt.subplots(figsize=(16, 9), layout="constrained")
TAB5 = plane(ax, BG, "background")
ax.set_xlabel("distinct DSA muons kept [%]"); ax.set_ylabel("duplicates removed [%]")
ax.set_xlim(10, 95); ax.set_ylim(97.5, 99.4)
L.opaque_legend(ax, loc="center", bbox_to_anchor=(0.6, 0.42), fontsize=17, title="background simulation", title_fontsize=17)
L.labels([ax], data=False)
L.save(fig, "nb11_background_plane")
plt.show()
TAB5["surviving duplicates"] = TAB5["of"] - TAB5["duplicates removed"]
rows = []
for s, tags in L.LC_BG.items():
    d = BG[BG.tag.isin(tags)]
    for k in ["ref", "Ours", "Wnoy", "D1", "D2pp_0.1", "D3"]:
        c = L.lc_counts(d, k)
        rows.append((s, L.LC_LABEL[k], f"{c['dup_removed']:,} / {c['n_dup']:,}", f"{c['dist_kept']} / {c['n_dist']}", c["surviving"]))
display(TAB5)
pd.DataFrame(rows, columns=["sample", "method", "duplicates removed", "distinct kept", "surviving duplicates"])
"""),
md(f"""**What it shows.** The window methods follow the hit-based method: surviving duplicates {T['bg_Ours_surv']}
(ours), {T['bg_Wnoy_surv']} (no y cut), {T['bg_Wcms_cal_surv']} (CMSSW-style) against {T['bg_ref_surv']}
(hit-based), with {T['bg_Ours_dist']}, {T['bg_Wnoy_dist']}, {T['bg_Wcms_cal_dist']} and {T['bg_ref_dist']} of the
{T['bg_ndist']} distinct muons kept. The identity link loses {T['bg_D1_distloss_pct']}% of the distinct muons
({T['bg_D1_dist']} kept) and {T['bg_D1_surv']} duplicates survive it; with the proximity requirement
{T['bg_D2pp_0.1_distloss_pct']}% are lost ({T['bg_D2pp_0.1_dist']} kept). The identity link restricted to our
candidates keeps the distinct muons ({T['bg_D3_dist']}) but lets {T['bg_D3_surv']} duplicates survive,
{T['bg_D3_over_Ours']} times as many as ours.

## 6. Data

### How to read the next figure

On the three data files there is no truth. Left: the agreement of each method with the hit-based method, per era.
Right: the selected DSA muons each method keeps with a good PF muon within ΔR < 0.4 (kept near), per era; most of
them are duplicates the method missed.
"""),
code(r"""MD = ["ref", "Ours", "Wnoy", "Wcms_cal", "D0", "D1", "D2pp_0.1", "D3"]
fig, axs = plt.subplots(1, 2, figsize=(18, 8), layout="constrained")
for j, t in enumerate(L.LC_DATA):
    d = DA[DA.tag == t]
    for i, k in enumerate(MD):
        c = L.lc_counts(d, k); x = j + (i - 3.5) * 0.1
        p, lo, hi = L.cp(c["agree"], c["n"], 0.68)
        axs[0].errorbar(x, 100 * p, yerr=[[100 * (p - lo)], [100 * (hi - p)]], fmt=L.LC_MARKER[k], color=L.LC_COLOR[k], ms=11,
                        label=L.LC_LABEL[k] if j == 0 else None)
        axs[1].plot(x, c["near"], L.LC_MARKER[k], color=L.LC_COLOR[k], ms=11)
for ax in axs:
    ax.set_xticks(range(3), [L.LC_ERA[t] for t in L.LC_DATA]); ax.set_xlim(-0.6, 2.6)
axs[0].set_ylabel("same decision as the hit-based method [%]"); axs[0].set_ylim(92.5, 100.3)
axs[1].set_ylabel("kept near a good PF muon"); axs[1].set_yscale("log"); L.log_minor(axs[1])
L.opaque_legend(axs[0], loc="lower left", fontsize=16, ncols=2)
L.labels(list(axs), data=True)
L.save(fig, "nb11_data")
plt.show()
rows = []
for k in MD:
    rows.append([L.LC_LABEL[k]] + [f"{L.lc_counts(DA[DA.tag == t], k)['near']:,}" for t in L.LC_DATA] + [f"{L.lc_counts(DA, k)['near']:,}"])
pd.DataFrame(rows, columns=["method (kept near)"] + [L.LC_ERA[t] for t in L.LC_DATA] + ["all three"])
"""),
md(f"""**What it shows.** Ours keeps {T['data_Ours_near']} DSA muons near a good PF muon in the three files, the no-y
variant {T['data_Wnoy_near']}, the CMSSW-style matching {T['data_Wcms_cal_near']}, the hit-based method
{T['data_ref_near']}. Per era (2022F, 2023D, 2024I) the CMSSW-style matching agrees with the hit-based method on
{T['T22F_Wcms_cal_agree_pct']}%, {T['T23D_Wcms_cal_agree_pct']}% and {T['T24I_Wcms_cal_agree_pct']}% and keeps
{T['T22F_Wcms_cal_near']}, {T['T23D_Wcms_cal_near']} and {T['T24I_Wcms_cal_near']} near, against
{T['T22F_ref_near']}, {T['T23D_ref_near']} and {T['T24I_ref_near']} (hit-based) and {T['T22F_Ours_near']},
{T['T23D_Ours_near']} and {T['T24I_Ours_near']} (ours). The excess of ours, {T['data_excess']}, is largest in {T['data_excess_max_era']}
({T['data_excess_max']}: {T['T22F_Ours_near']} against {T['T22F_ref_near']}); it is the known excess of the test
(notebook 03). Ours agrees with the hit-based method on {T['data_Ours_agree_pct']}% of the {T['data_n']} selected DSA
muons. The stored matches and the identity links keep {T['data_D0_near']}, {T['data_D1_near']} (identity),
{T['data_D2pp_0.1_near']} (with proximity) and {T['data_D3_near']} (our candidates).

## 7. Window size and form

### How to read the next figure

The removal cut rerun with both window half-widths multiplied by k, for three families: ours (3k s cm × 5k s cm),
ours without the y cut (3k s cm), and fixed windows (3k cm × 5k cm, no pT scaling). k = 1 is ours, the no-y variant
and the fixed window of notebook 02. Panels: duplicates removed and distinct kept on the collimated signal; surviving
duplicates on background simulation; kept near in data (dotted line: the hit-based method, {T['ref_near']}); Z → μμ
removal in data and simulation, all probes; J/ψ → μμ removal of the other muon's DSA muon with the ownership
requirements of section 8. Signal, background and the three data files come from the scan of those files; Z and J/ψ
from the scan on the full control samples.
"""),
code(r"""FAM = {"scaled": ("ours (3k s × 5k s)", L.LC_COLOR["Ours"], "o"), "xonly": ("no y cut (3k s)", L.LC_COLOR["Wnoy"], "s"),
       "fixed": ("fixed (3k × 5k cm)", "#1f77b4", "^")}
def series(fam, grp, q, what="numerator"):
    d = SC[(SC.family == fam) & (SC.group == grp) & (SC.quantity == q)].sort_values("k")
    return d.k.to_numpy(), d[what].to_numpy(float), d
fig, axs = plt.subplots(3, 2, figsize=(16, 17), layout="constrained", sharex=True)
fig.get_layout_engine().set(h_pad=0.25)   # room for the CMS label of each panel
PAN = [(axs[0, 0], "signal5", "duplicates_removed", "collimated signal:\nduplicates removed"),
       (axs[0, 1], "signal5", "distinct_kept", "collimated signal:\ndistinct kept"),
       (axs[1, 0], "background", "surviving_duplicates", "background:\nsurviving duplicates"),
       (axs[1, 1], "data3", "kept_near", "data: kept near")]
for ax, grp, q, yl in PAN:
    for fam, (lab, col, mk) in FAM.items():
        k, v, d = series(fam, grp, q)
        ax.plot(k, v, "-" + mk, color=col, ms=9, label=lab)
    ax.set_ylabel(yl)
k, v, d = series("scaled", "data3", "kept_near_reference"); axs[1, 1].axhline(v[0], ls=":", color="k", lw=2, label="hit-based method")
CZ = L.lc_scan_cz(R5)
def czs(fam, s, b):
    d = CZ[(CZ.family == fam) & (CZ["sample"] == s) & (CZ.bin == b)].sort_values("k")
    return d.k.to_numpy(), d.value.to_numpy(float)
for fam, (lab, col, mk) in FAM.items():
    for grp, ls, fill in (("Z_data", "-", True), ("Z_simulation_w", "--", False)):
        k, v = czs(fam, grp, "all")
        axs[2, 0].plot(k, 100 * v, ls + mk, color=col, ms=9, mfc=col if fill else "white")
    for grp, ls, fill in (("Jpsi_data", "-", True), ("Jpsi_simulation_w", "--", False)):
        k, v = czs(fam, grp, "nominal ownership")
        axs[2, 1].plot(k, 100 * v, ls + mk, color=col, ms=9, mfc=col if fill else "white")
axs[2, 0].set_ylabel("Z → μμ: probe DSA\nmuon removed [%]"); axs[2, 1].set_ylabel("J/ψ → μμ: other muon's\nDSA muon removed [%]")
for ax in axs[2]:
    ax.set_xlabel("window scale k"); ax.set_xscale("log")
    ax.set_xticks([0.33, 0.5, 0.67, 1, 2, 3, 5], ["0.33", "0.5", "0.67", "1", "2", "3", "5"]); ax.minorticks_off()
for ax in axs.ravel():
    ax.axvline(1, color="0.7", lw=1.5, zorder=0)
L.opaque_legend(axs[0, 0], loc="lower right", fontsize=17, title="window family", title_fontsize=17)
L.opaque_legend(axs[1, 1], loc="upper right", fontsize=17)
axs[2, 0].legend(handles=[Line2D([], [], color="0.3", marker="o", ls="-", ms=9, label="data"),
                          Line2D([], [], color="0.3", marker="o", ls="--", mfc="white", ms=9, label="simulation")],
                 loc="lower right", fontsize=17, frameon=True, facecolor="white", edgecolor="none", framealpha=0.92)
L.labels(list(axs.ravel()), data=[False, False, False, True, True, True])
L.save(fig, "nb11_window_scan")
plt.show()
"""),
md(f"""**What it shows.** The lower edge comes from data. Below k ≈ 0.67 kept near in the three data files rises from
{T['k1_near']} at k = 1 to {T['k0p67_near']} at k = 0.67 and {T['k0p5_near']} at k = 0.5; on Z the data/simulation
ratio of the removal (all probes) falls from {T['k1_zratio']} at k = 1 to {T['k0p5_zratio']} at k = 0.5, and for
DSA muons of 10-20 GeV (all probes) from {T['k1_zr1020']} to {T['k0p5_zr1020']}. Between k = 0.83 and 2 the Z removal
in data stays between {T['kp83_2_zdata_lo']}% and {T['kp83_2_zdata_hi']}%. The upper edge comes from the signal
simulation and from J/ψ: distinct muons kept in the collimated signal fall from {T['k1_sigdist']} at k = 1 to
{T['k2_sigdist']} at k = 2, {T['k3_sigdist']} at k = 3 and {T['k5_sigdist']} at k = 5, and the J/ψ removal of the
other muon's DSA muon rises in data from {T['k1_jd']}% at k = 1 to {T['k2_jd']}% at k = 2, {T['k3_jd']}% at k = 3 and
{T['k5_jd']}% at k = 5 ({T['k1_js']}% to {T['k5_js']}% in simulation). Its data/simulation ratio stays between
{T['k_jratio_lo']} and {T['k_jratio_hi']} for every family and k (section 8 for what that ratio holds). The three
families are close at k = 1: the y cut and the pT scaling change few decisions.

### The pull of the CMSSW-style matching

The CMSSW-style matching accepts a segment at more than 3 cm in x when the pull dx / σ is below 3, with σ the segment
and the propagated track errors added in quadrature. On Z → μμ duplicates the raw pull has a width of
{T['pull_raw_lo']} to {T['pull_raw_hi']} (1.4826 × the median absolute deviation, per station): the propagated DSA track
error is far larger than the residuals, so "pull below 3" accepts nearly every segment in the chamber. Uncalibrated, this
variant is not a method; it appears here only to show why. The calibration scales the track error per station by a
factor c such that the width is 1 on simulation (no c reaches 1 in CSC station 1, where the segment error alone
already gives {T['pull_csc1_sim']}).

### How to read the next figure

Pull width per station (DT 1-4, CSC 1-4) on the segments of Z → μμ duplicates that pass our windows: raw (open
markers) and with the calibrated track error (filled), data and simulation. In simulation the calibrated width is 1
by construction; in CSC station 1, where no factor reaches 1, the width with the segment error alone is drawn.
"""),
code(r"""PT = L.lc_pull_table()
lab = list(PT.label)
W = {"raw data": PT["pull width data"].to_numpy(), "raw sim": PT["pull width sim"].to_numpy(),
     "cal data": PT["width data after c"].to_numpy(),
     "cal sim": np.where(PT.c > 0, 1.0, PT["sim width, segment error alone"].to_numpy())}
fig, ax = plt.subplots(figsize=(16, 8), layout="constrained")
x = np.arange(len(lab))
for key, col, mk, mfc, dx in (("raw data", "k", "o", "white", -0.15), ("raw sim", "tab:red", "s", "white", 0.15),
                              ("cal data", "k", "o", "k", -0.15), ("cal sim", "tab:red", "s", "tab:red", 0.15)):
    ax.plot(x + dx, W[key], mk, color=col, mfc=mfc, ms=13, mew=2, label=key.replace("raw", "raw pull,").replace("cal", "calibrated,").replace("sim", "simulation"))
ax.axhline(1, ls="--", color="0.5")
ax.set_yscale("log"); L.log_minor(ax); ax.set_ylim(0.004, 400)
ax.set_xticks(x, lab); ax.set_ylabel("pull width (1.4826 × MAD)")
L.opaque_legend(ax, loc="upper center", ncols=2, fontsize=17, title="Z → μμ duplicates", title_fontsize=17)
L.labels([ax], data=True)
L.save(fig, "nb11_pull_widths")
plt.show()
PT[["label", "segments data / sim", "pull width data", "pull width sim", "sim width, segment error alone", "c", "width data after c"]].round(4)
"""),
md(f"""**What it shows.** After the calibration the width on data is {T['pull_cal_data_lo']} to
{T['pull_cal_data_hi']}: the residuals are wider in data than in simulation in the inner stations, so the calibrated
pull cut is tighter in data. Calibrated, the CMSSW-style matching takes nearly the decisions of ours: on the collimated
signal {T['sig_Wcms_cal_dup']} duplicates removed and {T['sig_Wcms_cal_dist']} distinct kept (ours
{T['sig_Ours_dup']} and {T['sig_Ours_dist']}; uncalibrated {T['sig_Wcms_dup_r5']} and {T['sig_Wcms_dist_r5']}), Z
removal {T['z_Wcms_cal_data']}% in data and {T['z_Wcms_cal_sim']}% in simulation (ours {T['z_Ours_data']}% and
{T['z_Ours_sim']}%), kept near in data {T['data_Wcms_cal_near']} (ours {T['data_Ours_near']}). The form of the
window, scaled box or calibrated pull, changes few decisions once its size is set.

**DT segments without a φ projection.** A DT segment measured in z only is not tested in x. Such segments make
{T['zonly']} of the {T['zonly_rows']} segment-match rows tested in all files; {T['zonly_wnoy']} of them are counted
by the no-y variant and not by ours. The no-y and CMSSW-style variants rerun without them give the same numbers in
every column of the summary table of the comparison (checked in the last cell).

## 8. Measuring the cut in data

### Z → μμ: removal of the probe's DSA muon

Tag-and-probe pairs of opposite-charge PF muons with 81 < m < 101 GeV; {T['z_probes_d']} probes in data and
{T['z_probes_s']} in simulation have a selected DSA muon within ΔR 0.2 (simulation weighted with the sign of the
generator weight and a pileup weight). The probe's DSA muon is a
duplicate; the removal efficiency is the fraction removed. Two classes of probe behave differently:

- *Probes whose PF muon has at least one segment match*: removed in {T['z_m_all_d']}% of data
  ({T['z_m_all_dk']} of {T['z_m_all_dn']}) and {T['z_m_all_s']}% of simulation ({T['z_m_all_sk']} of
  {T['z_m_all_sn']}), ratio {T['z_m_all_ratio']} [{T['z_m_all_ratio_lo']}, {T['z_m_all_ratio_hi']}] (probes with
  segment matches); for DSA muons of 10-20 GeV {T['z_m_1020_d']}% against {T['z_m_1020_s']}%, ratio
  {T['z_m_1020_ratio']} [{T['z_m_1020_ratio_lo']}, {T['z_m_1020_ratio_hi']}] (probes with segment matches).
- *Probes whose PF muon has no segment match* ({T['z_nomatch_d']} in data, {T['z_nomatch_d_pct']}% of the probes;
  {T['z_nomatch_s']} in simulation, {T['z_nomatch_s_pct']}%): never removed ({T['z_nomatch_rem_d']} and
  {T['z_nomatch_rem_s']}), since no segment can be shared. They make {T['z_fail_nm_d']} of the {T['z_fail_d']}
  probes whose DSA muon survives in data and {T['z_fail_nm_s']} of {T['z_fail_s']} in simulation.

Over all probes the removal ratio is {T['z_a_all_ratio']} [{T['z_a_all_lo']}, {T['z_a_all_hi']}] (all probes), and
{T['z_a_rew_ratio']} with the data reweighted to the simulation's distribution of ΔR(DSA, probe), which is broader in
data (all probes); for DSA muons of 10-20 GeV it is {T['z_a_1020_ratio']} [{T['z_a_1020_lo']}, {T['z_a_1020_hi']}]
(all probes). Surviving duplicates: {T['z_surv_d_pct']}% in data ({T['z_surv_d']}) against {T['z_surv_s_pct']}% in
simulation ({T['z_surv_s']}), ratio {T['z_surv_ratio']} [{T['z_surv_ratio_lo']}, {T['z_surv_ratio_hi']}] (all
probes).

### How to read the next figure

Removal efficiency of the probe's DSA muon, data (black) and simulation (red), 68% Clopper-Pearson intervals; lower
panels: data / simulation with the 16-84% interval of a bootstrap over events, as the summary table gives it. Top: against the DSA
muon's pT, probes with segment matches. Middle and bottom: against ΔR(DSA, probe) and pT(DSA) / pT(probe), all probes.
"""),
code(r"""def binrows(**kw):
    d = R5.copy()
    for k, v in kw.items():
        d = d[d[k] == v]
    return d
RAT = L.lc_ratio_tables()
fig = plt.figure(figsize=(16, 17), layout="constrained")
fig.get_layout_engine().set(h_pad=0.2)
gs = fig.add_gridspec(6, 1, height_ratios=[3, 1.2] * 3)
PANELS = [(dict(part="A3", item="eff_by_class", selection="at least one match"), ["10-20", "20-30", "30-45", "45-60", "> 60"], "DSA muon pT [GeV], probes with segment matches"),
          (dict(part="A4", item="eff_bins", selection="dsa_dr"), None, "ΔR(DSA, probe), all probes"),
          (dict(part="A4", item="eff_bins", selection="dsa_ptratio"), None, "pT(DSA) / pT(probe), all probes")]
axes = []
for j, (sel, bins, xl) in enumerate(PANELS):
    a0 = fig.add_subplot(gs[2 * j]); a1 = fig.add_subplot(gs[2 * j + 1], sharex=a0); axes += [a0, a1]
    dd, ss = binrows(sample="data", **sel), binrows(sample="simulation_w", **sel)
    bins = bins or list(dd.bin)
    x = np.arange(len(bins))
    vals = {}
    for d, col, mk, dx in ((dd, "k", "o", -0.08), (ss, "tab:red", "s", 0.08)):
        d = d.set_index("bin").loc[bins]
        a0.errorbar(x + dx, 100 * d.value, yerr=[100 * (d.value - d.low), 100 * (d.high - d.value)], fmt=mk, color=col, ms=10)
        vals[col] = d
    key = sel["selection"]
    rv = np.array([RAT[(key, b)][:3] for b in bins], float)   # value, low, high of the table (bootstrap over events)
    assert np.allclose(rv[:, 0], vals["k"].value.to_numpy() / vals["tab:red"].value.to_numpy(), atol=6e-5), key
    fin = np.isfinite(rv[:, 2])
    a1.errorbar(x[fin], rv[fin, 0], yerr=[rv[fin, 0] - rv[fin, 1], rv[fin, 2] - rv[fin, 0]], fmt="ko", ms=9)
    for xi, (v_, lo_, _) in zip(x[~fin], rv[~fin]):   # unbounded upper end: lower bound with an arrow
        a1.errorbar(xi, v_, yerr=[[v_ - lo_], [0]], fmt="ko", ms=9)
        a1.annotate("", xy=(xi, 1.02), xytext=(xi, v_), arrowprops=dict(arrowstyle="->", color="k", lw=2))
    a1.axhline(1, color="0.5", ls="--")
    a0.set_ylim(95.8, 100.6); a1.set_ylim(0.976, 1.024)
    a1.set_xticks(x, [b.replace("-inf", "+") for b in bins]); plt.setp(a0.get_xticklabels(), visible=False)
    a1.set_xlabel(xl); a0.set_ylabel("removed [%]"); a1.set_ylabel("data / sim.")
axes[0].legend(handles=[Line2D([], [], color="k", marker="o", ls="", ms=10, label="2022F data"),
                        Line2D([], [], color="tab:red", marker="s", ls="", ms=10, label="DYto2Mu simulation")],
               loc="lower right", fontsize=17, frameon=True, facecolor="white", edgecolor="none", framealpha=0.92)
L.labels(axes[0::2], data=True)
L.save(fig, "nb11_z_removal")
plt.show()
"""),
md(f"""**Duplicates without a segment match.** In simulated signal the fraction of duplicates whose PF muon has no segment
match grows with the generated transverse decay length Lxy: at most {T['lxy_lt30_max']}% below 30 cm,
{T['lxy_30_60_lo']}-{T['lxy_30_60_hi']}% at 30-60 cm, {T['lxy_60_300_lo']}-{T['lxy_60_300_hi']}% at 60-300 cm and
{T['lxy_300_700']}% at 300-700 cm (next figure). The Z factor covers the class with segment matches only, and Z, whose
probes come from the beam spot, does not measure how often a displaced duplicate falls in the other class.

No method built on the PF muon's segments removes these duplicates, the hit-based one included. Per truth duplicate,
counting it in the class when every good PF muon matched to its generated muon (its partners) is among the first
five `Muon` rows and has no segment match:

| sample | duplicates | in the class | removed by the hit-based method | removed by ours | share of the duplicates surviving ours |
|---|---|---|---|---|---|
| background simulation | {T['nm_bg_n_dup']} | {T['nm_bg_n']} | {T['nm_bg_ref_removed']} | {T['nm_bg_ours_removed']} | {T['nm_bg_surv_ours_nm']} of {T['nm_bg_surv_ours']} ({T['nm_bg_share']}%) |
| `T1000` | {T['nm_tt_n_dup']} | {T['nm_tt_n']} | {T['nm_tt_ref_removed']} | {T['nm_tt_ours_removed']} | {T['nm_tt_surv_ours_nm']} of {T['nm_tt_surv_ours']} ({T['nm_tt_share']}%) |
| collimated signal | {T['nm_sig_n_dup']} | {T['nm_sig_n']} | {T['nm_sig_ref_removed']} | {T['nm_sig_ours_removed']} | {T['nm_sig_surv_ours_nm']} of {T['nm_sig_surv_ours']} ({T['nm_sig_share']}%) |

Left out of the class: duplicates whose partners are some with and some without a segment match
({T['nm_bg_mixed']}, {T['nm_tt_mixed']} and {T['nm_sig_mixed']} in the three samples) and those with a partner beyond
the first five ({T['nm_bg_beyond5']}, {T['nm_tt_beyond5']} and {T['nm_sig_beyond5']}). In background simulation and
`T1000` most of the duplicates that survive ours are of this kind: no segment-based method can remove them, and the
hit-based method keeps them too.

### How to read the next figure

Fraction of truth duplicates whose good PF muon has no DT or CSC segment match, against the generated Lxy of the
muon, for the five collimated signal files and `T1000`; 68% Clopper-Pearson intervals, bins with no entry omitted
(one entry per partner PF muon among the first five).
"""),
code(r"""lx = R5[(R5.part == "A3") & (R5.item == "signal_no_match_vs_lxy") & (R5.denominator > 0)].copy()
lx["lo"] = lx.bin.str.split("-").str[0].astype(float); lx["hi"] = lx.bin.str.split("-").str[1].astype(float)
fig, ax = plt.subplots(figsize=(16, 8), layout="constrained")
for (s, lab), col, mk, f in ((("signal5", "five collimated signal files"), "tab:red", "o", 0.94), (("T1000", "TTALPto2Mu, cτ 1000 mm"), "tab:blue", "s", 1.06)):
    d = lx[lx["sample"] == s]
    xc = np.sqrt(np.maximum(d.lo, 0.03) * d.hi) * f
    ax.errorbar(xc, 100 * d.value, yerr=[100 * (d.value - d.low), 100 * (d.high - d.value)], fmt=mk, color=col, ms=11, label=lab)
ax.set_xscale("log"); L.log_minor(ax, "x"); ax.set_xlim(0.02, 1500); ax.set_ylim(-3, 80)
ax.set_xlabel("generated Lxy [cm]"); ax.set_ylabel("duplicates without a segment match [%]")
L.opaque_legend(ax, loc="upper left", fontsize=17)
L.labels([ax], data=False)
L.save(fig, "nb11_nomatch_lxy")
plt.show()
lx.assign(count=lx.numerator.astype(int).astype(str) + " / " + lx.denominator.astype(int).astype(str)).pivot_table(
    index="bin", columns="sample", values="count", aggfunc="first", sort=False).rename_axis("generated Lxy [cm]")
"""),
md(f"""### J/ψ → μμ: removal of the other muon's DSA muon

In a J/ψ → μμ decay (`HLT_Dimuon25_Jpsi`, 2.9 < m < 3.3 GeV, both PF muons and the DSA muon above 10 GeV) the two
muons are distinct. For each ordered pair (i, j), the rate counts DSA muons of muon i that the cut removes because of
PF muon j: a false removal of a sibling. The DSA muon must belong to i (ownership): (a) it shares at least one segment
with i, or its outer direction is within ΔR 0.1 of i's; (b) 0.67 < pT(DSA) / pT(i) < 1.5; (c) it is at least twice as
close to i as to j at the vertex. With all three (the selection of every J/ψ number below unless stated):
{T['jp_nom_Ours_d_pct']}% in data ({T['jp_nom_Ours_d_k']} of {T['jp_nom_d_n']}) and {T['jp_nom_Ours_s_pct']}% in
simulation ({T['jp_nom_Ours_s_k']} of {T['jp_nom_s_n']}), ratio {T['jov_nom']} [{T['jov_nom_lo']}, {T['jov_nom_hi']}];
intervals from a bootstrap over events.

The ratio depends on the ownership requirements: {T['jov_noa']} [{T['jov_noa_lo']}, {T['jov_noa_hi']}] without (a),
{T['jov_nob']} [{T['jov_nob_lo']}, {T['jov_nob_hi']}] without (b), {T['jov_noc']} [{T['jov_noc_lo']},
{T['jov_noc_hi']}] without (c). With only "the DSA muon is nearer to i than to j" the rate is {T['jp_r3_Ours_d_pct']}%
in data ({T['jp_r3_Ours_d_k']} of {T['jp_r3_d_n']}) against {T['jp_r3_Ours_s_pct']}% in simulation
({T['jp_r3_Ours_s_k']} of {T['jp_r3_s_n']}); {T['jp_r3_noshare_d']} of those {T['jp_r3_removed_d']} data DSA muons
share no segment with their own muon i, so they are not i's. The next figure drops the requirements in turn.

### How to read the next figure

Rate at which ours (left) and the identity link (right) remove the other muon's DSA muon, data and simulation, for the
three ownership requirements, each one dropped, and "nearer to i than to j" alone; bootstrap 16-84% intervals,
the counts printed below.
"""),
code(r"""SELS = ["nominal (a, b, c)", "without (a)", "without (b)", "without (c)", "nearer to i than to j"]
SLAB = ["(a), (b), (c)", "without (a)", "without (b)", "without (c)", "nearer to i\nthan to j"]
fig, axs = plt.subplots(1, 2, figsize=(18, 8), layout="constrained", sharey=True)
rows = []
for ax, m in zip(axs, ["Ours", "D1"]):
    for s, col, mk, dx, lab in (("data", "k", "o", -0.1, "2022F data"), ("simulation_w", "tab:red", "s", 0.1, "Jpsito2Mu simulation")):
        for i, sel in enumerate(SELS):
            r = r5(part="A1", item="ownership", sample=s, selection=sel, bin="all", quantity=f"sibling_false_removal_{m}")
            ax.errorbar(i + dx, 100 * r.value, yerr=[[100 * (r.value - r.low)], [100 * (r.high - r.value)]], fmt=mk, color=col, ms=11,
                        label=lab if i == 0 else None)
            rows.append((L.LC_LABEL[m], {"data": "data", "simulation_w": "simulation"}[s], SLAB[i].replace("\n", " "), f"{int(r.numerator)}/{int(r.denominator):,}"))
    ax.set_xticks(range(len(SELS)), SLAB, fontsize=18, rotation=20)
    ax.text(0.97, 0.95, L.LC_LABEL[m], transform=ax.transAxes, ha="right", va="top", fontsize=20)
axs[0].set_ylabel("other muon's DSA muon removed [%]"); axs[0].set_ylim(-0.1, 2.45)
L.opaque_legend(axs[0], loc="upper left", fontsize=17)
L.labels(list(axs), data=True)
L.save(fig, "nb11_jpsi_ownership")
plt.show()
pd.DataFrame(rows, columns=["method", "sample", "ownership", "removed"]).pivot_table(index=["method", "ownership"], columns="sample", values="removed", aggfunc="first", sort=False)
"""),
md(f"""### Where a sibling can be lost: two distances

Two distances, both at the first muon station both muons cross, must be kept apart:

- `dist_dsa_j`: from the DSA track of muon i, propagated to that station, to muon j's segment there. It is close to
  the window cut's own variable, and the next figure bins it for all samples.
- `station_dist`: the distance between the two muons themselves at that station.

In `dist_dsa_j`, below 5 cm ours removes {T['sep_sig05_pct']}% [{T['sep_sig05_lo']}, {T['sep_sig05_hi']}] of the
distinct muons of the collimated signal files ({T['sep_sig05_k']} of {T['sep_sig05_n']}) and {T['sep_tt05_pct']}%
[{T['sep_tt05_lo']}, {T['sep_tt05_hi']}] in `T1000`; J/ψ has {T['sep_jd05_n']} data and {T['sep_js05_n']} simulation
entries there, removed in {T['sep_jd05_pct']}% [{T['sep_jd05_lo']}, {T['sep_jd05_hi']}] and {T['sep_js05_pct']}%
[{T['sep_js05_lo']}, {T['sep_js05_hi']}]. At 5-20 cm J/ψ loses {T['sep_j520_lo']}-{T['sep_j520_hi']}% per bin
({T['jq_d520_k']} of the {T['jq_d_k']} data removals and {T['jq_s520_k']} of the {T['jq_s_k']} simulated ones) and the
collimated signal {T['sep_sig520_k']} of {T['sep_sig520_n']}; above 20 cm no sample loses any ({T['sep_far_k']} of
{T['sep_far_n']} entries). In `station_dist`, {T['jsd_d_10_100_k']} of the {T['jq_d_k']} J/ψ removals in data have
the two muons 10 to 100 cm apart and {T['jsd_d_lt10_k']} closer; only {T['jsd_d_lt10_n']} data entries have them
within 10 cm (simulation: {T['jsd_s_lt10_k']}, {T['jsd_s_10_100_k']} and {T['jsd_s_ge100_k']} removals below 10, at
10-100 and above 100 cm). The table after the next figure gives the removals in both distances.

Below 5 cm in `dist_dsa_j`, on the collimated signal, the hit-based method loses nearly the same muons as ours: of the
{T['d05_n']} distinct muons both remove {T['d05_both']}, only the hit-based method {T['d05_reference_only']}, only
ours {T['d05_ours_only']}. That the hit-based method agrees does not show that these are truly siblings lost: section
10 shows signal events where the truth label of such a DSA muon cannot be relied on.

### How to read the next figure

Upper panel: entries per distance bin (J/ψ with the nominal ownership; signal: truth-distinct DSA muons and the good PF
muon of their generated sibling). Lower panel: fraction ours removes because of muon j (J/ψ simulation weighted),
68% intervals (bootstrap over events for J/ψ, Clopper-Pearson for signal), bins with at least one entry.
"""),
code(r"""db = R5[(R5.part == "A2") & (R5.item == "distance_bins")].copy()
bins = list(dict.fromkeys(db.bin))
fig, (a0, a1) = plt.subplots(2, 1, figsize=(16, 13), layout="constrained", sharex=True, height_ratios=[1, 1.2])
fig.get_layout_engine().set(h_pad=0.25)
STY = {"J/psi data": ("J/ψ data", "k", "o"), "J/psi simulation": ("J/ψ simulation", "0.5", "s"),
       "signal5": ("five collimated signal files", "tab:red", "D"), "T1000": ("TTALPto2Mu, cτ 1000 mm", "tab:blue", "^")}
x = np.arange(len(bins))
for i, (s, (lab, col, mk)) in enumerate(STY.items()):
    d = db[db["sample"] == s].set_index("bin").loc[bins]
    a0.plot(x + (i - 1.5) * 0.08, d.denominator, mk, color=col, ms=11, label=lab)
    u = d.denominator > 0
    a1.errorbar((x + (i - 1.5) * 0.08)[u], 100 * d.value[u], yerr=[100 * (d.value - d.low)[u], 100 * (d.high - d.value)[u]], fmt=mk, color=col, ms=11)
a0.set_yscale("log"); L.log_minor(a0); a0.set_ylabel("entries")
a1.set_ylabel("removed because of muon j [%]"); a1.set_ylim(-3, 103)
a0.set_ylim(0.7, 3e5)
a1.set_xticks(x, [b.replace("-inf", "+") for b in bins]); a1.set_xlabel("dist_dsa_j: propagated DSA track to muon j's segment [cm]")
L.opaque_legend(a0, loc="upper left", fontsize=17, ncols=2)
L.labels([a0, a1], data=True)
L.save(fig, "nb11_separation")
plt.show()
JQ = L.lc_jpsi()
tab = []
for n in ("data", "simulation"):
    j = JQ[n][JQ[n].byj]
    a = pd.cut(j.dist_dsa_j, [0, 5, 20, np.inf], right=False, labels=["0-5", "5-20", "20+"]).astype(str)
    b = pd.cut(j.station_dist, [0, 10, 100, np.inf], right=False, labels=["< 10", "10-100", ">= 100"]).astype(str)
    tab.append(pd.crosstab(a.rename("dist_dsa_j [cm]"), b.rename("station_dist [cm]")).assign(sample=n).set_index("sample", append=True))
pd.concat(tab).fillna(0).astype(int)
"""),
md(f"""### J/ψ data against simulation

The inclusive data/simulation ratio, {T['jr_inclusive']} [{T['jr_inclusive_lo']}, {T['jr_inclusive_hi']}] (data
{T['jp_nom_Ours_d_k']} of {T['jp_nom_d_n']}, simulation {T['jp_nom_Ours_s_k']} of {T['jp_nom_s_n']}), mixes two
things: the distribution of `dist_dsa_j`, and the rate at a given `dist_dsa_j`. The J/ψ simulation has a larger share
of entries at small `dist_dsa_j`: {T['jr_frac_sim_0_5']}% of its entries below 5 cm against {T['jr_frac_data_0_5']}% in
data, {T['jr_frac_sim_5_20']}% against {T['jr_frac_data_5_20']}% at 5-20 cm. Compared at the same `dist_dsa_j`:

- *(a) per bin*: below 5 cm {T['jr_data_0_5']}% in data ({T['jq_d05_k']} of {T['jq_d05_n']}) against
  {T['jr_sim_0_5']}% in simulation ({T['jq_s05_k']} of {T['jq_s05_n']}), ratio {T['jov_05']} [{T['jov_05_lo']},
  {T['jov_05_hi']}] (the summary table's value and interval); at 5-20 cm {T['jr_data_5_20']}% ({T['jq_d520_k']} of
  {T['jq_d520_n']}) against {T['jr_sim_5_20']}% ({T['jq_s520_k']} of {T['jq_s520_n']}), ratio {T['jr_ratio_5_20']}
  [{T['jr_ratio_5_20_lo']}, {T['jr_ratio_5_20_hi']}]; within it, at 10-20 cm, {T['sep_jd1020_pct']}% against
  {T['sep_js1020_pct']}%.
- *(b) inclusive, simulation reweighted to the data's distribution* over 0-5 cm, 5-20 cm, above 20 cm and no common
  station: {T['jr_reweighted']} [{T['jr_reweighted_lo']}, {T['jr_reweighted_hi']}].

So the inclusive {T['jr_inclusive']} is the product of {T['jr_spectrum']} from the distribution of `dist_dsa_j`
(inclusive over reweighted) and {T['jr_reweighted']} from the rates at equal `dist_dsa_j`. Of the rate part, the bin
below 5 cm, which holds {T['jq_d05_k']} of the {T['jq_d_k']} data removals, has a ratio compatible with 1; the 5-20 cm
bin, with {T['jq_d520_k']} data and {T['jq_s520_k']} simulation removals, has fewer removals in data. Simulation rates
are weighted (sign of the generator weight and pileup weight). The 5-20 cm and reweighted intervals are the 16-84%
range of 2000 bootstrap replicas over events made here (data and simulation resampled independently); the 0-5 cm
ratio is reproduced here and quoted with the summary table's interval. The next cell prints the numbers.

**What this means for efficiencies.** The loss of a distinct muon to its sibling happens at small `dist_dsa_j`, below
about 20 cm. There J/ψ data and simulation can be compared directly, bin by bin, which is the measurement a scale
factor for this effect would use; no value of such a factor is taken here. In the collimated signal {T['sig20_n']} of
the {T['sig_ndist']} distinct muons have their sibling's segment within 20 cm in `dist_dsa_j`, and ours removes
{T['sig20_removed']} of them, {T['sig20_removed_pct']}% of all distinct muons. Transferring the J/ψ ratio to the signal
assumes that pairs at the same `dist_dsa_j` behave alike in both, although the muons' pT and opening angles differ.
"""),
code(r"""JR = L.lc_jpsi_ratios(JQ)
pd.DataFrame({k: [f"{v[0]:.4f}", f"[{v[1]:.4f}, {v[2]:.4f}]"] for k, v in JR.items()}, index=["value", "16-84%"]).T
"""),
md(f"""## 9. Background simulation through the full selection

Both sets of cross-cleaning columns were run through the analysis selection (`SidmProcessor`) on the
{T['bs_pairs']} background pairs: once with the reference's columns, taken from the LLPNanoAOD file of each pair and
matched to our DSA muons, and once with ours. The two runs read the same ntuple, events and objects and differ only in
the cross-cleaning columns of the DSA muons and the PF muons' outer directions. The per-muon decisions computed from
these files equal those of the per-muon tables on all {T['bs_muons']} selected DSA muons ({T['bs_muons_differ']}
differ). Of {T['bs_none_reference']} events, the base channel keeps {T['bs_base_reference']} with the reference's
columns and {T['bs_base_ours']} with ours, the 4mu channel {T['bs_4mu_reference']} and {T['bs_4mu_ours']}, the 2mu2e
channel {T['bs_2mu2e_reference']} and {T['bs_2mu2e_ours']}; no event passes the signal-region requirements in either
run. {T['bs_differ']} (event, channel) pairs differ; the tables below give the cutflows and the two events.
"""),
code(r"""BS = pd.read_csv(L.lc_path(L.LC_BGSEL + ".csv"), dtype={"bin": str, "selection": str})
cf = BS[(BS.item == "cutflow") & (BS["sample"] == "sum")].copy()
cf["row"] = cf.quantity.str.rsplit("|", n=1).str[0]; cf["side"] = cf.quantity.str.rsplit("|", n=1).str[1]
cf["order"] = cf.bin.astype(int)
for ch in ("base", "4mu", "2mu2e"):
    t = cf[cf.selection == ch].pivot_table(index=["order", "row"], columns="side", values="numerator", aggfunc="first")
    t = t[["reference", "ours"]].astype(int).droplevel(0)
    t["differ"] = np.where(t.reference != t.ours, "yes", "")
    display(t.rename_axis(f"cutflow, {ch} channel, four samples summed"))
EV = [x for x in L.md_tables(open(L.lc_path(L.LC_BGSEL + ".md")).read()) if "run:lumi:event" in x.columns][0]
EV
"""),
md(f"""**What it shows.** The cutflows separate at the requirement of two muons above 26 GeV, where one event of the
TTto2L2Nu sample is lost with ours: ours removes a DSA muon that the truth labels a duplicate (all its partner PF muons
have segment matches) and the reference keeps it, so the event no longer has two muons above threshold. The other
event enters the 2mu2e channel with ours only: ours keeps a DSA muon with no generated muon matched (unmatched) that
the reference removes. Neither event involves a muon the truth labels distinct.

## 10. Signal events whose 4mu decision differs

The {T['ev_chunk_events']} signal events of the further 2024 signal chunks (notebook 04) were run through the
processor with the reference's columns and with ours, with the selection package of the test ("frozen") and with that
of the main branch ("main"). The 4mu channel keeps {T['ev_frozen_events_reference']} events with the reference and
{T['ev_frozen_events_ours']} with ours (frozen; {T['ev_frozen_ours_loses']} lost, {T['ev_frozen_ours_gains']} gained), and
{T['ev_main_events_reference']} and {T['ev_main_events_ours']} (main; {T['ev_main_ours_loses']} lost,
{T['ev_main_ours_gains']} gained).

*What the census can say.* Each DSA muon on which the two methods differ is put in a class (n_pf, n_dsa): the good PF
muons and selected DSA muons assigned to its dark photon, without using the DSA charge. A class has an ideal kept
count ((2, k) → 0 DSA muons, (1, 2) → 1, (0, k) → k); the class (1, 1) has none, because one PF muon and one DSA muon
are either a duplicate pair or the two muons of the decay. Direction: whether our decision moves the kept count toward
or away from the ideal; undetermined when the class has no ideal, or when the PF muon that removes the DSA muon is
assigned to no dark photon. Over all {T['dir_n']} DSA muons of the chunks on which the methods differ: {T['dir_toward']}
toward, {T['dir_away']} away, {T['dir_undetermined_class']} undetermined by class and
{T['dir_undetermined_removing_pf']} by the removing PF muon (on the five collimated files all {T['dir_n5']} are
undetermined by class).

*The lost events.* All {T['ev_frozen_loses_11']} events ours loses with the frozen selection ({T['ev_main_loses_11']}
of the {T['ev_main_ours_loses']} with the main one) are of one kind: a dark photon in the class (1, 1), whose DSA muon
ours removes and the reference keeps; {T['ev_frozen_top_loses']} of them are at the point `4Mu_1000GeV_1p2GeV_0p96mm`.
The charge-based truth label (the generated muon nearest to the DSA muon among those of its reconstructed charge)
calls the DSA muon the sibling (distinct) in {T['ev_frozen_loses_11_distinct']} and a duplicate in
{T['ev_frozen_loses_11_duplicate']}. This is not an established loss of siblings:

- in the class (1, 1) the census cannot tell a duplicate from a sibling, and the label rests on the DSA muon's charge
  (where the class does decide, in (2, k), label and class agree for {T['census_label_agree']} of
  {T['census_label_n']} DSA muons);
- every DSA muon of these events is about equally close to both generated muons of its dark photon (the two ΔR differ
  by at most {T['ev_dRdiff_max']});
- {T['ev_ld_low']} of the {T['ev_ld_n']} lost ones labelled sibling carry {T['ev_ld_low_min']}-{T['ev_ld_low_max']}% of
  the generated pT of the muon the label assigns them: the track does not measure that muon well, and the charge the
  label rests on cannot be taken at face value. The quoted pT error alone does not settle it: its median is
  {T['ev_ld_relerr_median']} of the pT for these {T['ev_ld_n']}, but {T['ev_ld_relerr_small']} have about a tenth;
- {T['ev_frozen_outside']} of the {T['ev_frozen_ours_loses']} lost DSA muons are outside the J/ψ ownership window
  0.67 < pT(DSA) / pT(i) < 1.5, so the J/ψ control of section 8 does not cover them.
"""),
code(r"""CS = pd.read_csv(L.lc_path(L.LC_CENSUS + ".csv"), dtype={"bin": str, "selection": str})
smp = CS[(CS.item == "events_4mu_sample") & (CS.selection == "4mu")]
display(smp.pivot_table(index=["sample", "bin"], columns="quantity", values="numerator", aggfunc="first")[["ours_loses", "ours_gains", "net"]]
        .astype(int).rename_axis(["package", "signal point"]))
cau = CS[(CS.item == "events_4mu_cause") & (CS.selection == "4mu")]
display(cau.pivot_table(index=["sample", "bin"], columns="quantity", values="numerator", aggfunc="first")[["ours_loses", "ours_gains", "net"]]
        .astype(int).rename_axis(["package", "cause"]))
E = L.lc_census_events()
E[(E.channel == "4mu")][["package", "sample", "chunk:event", "ours", "cls", "label", "dsa_pt", "dsa_pterr", "dsa_q", "pt_ratio", "dR_diff"]]
"""),
md(f"""## 11. Upstream of the cut: DSA availability on Z probes

Not a property of the removal: whether a Z probe has a selected DSA muon at all. {T['av_avail_d']}% of the probes do
in data, {T['av_avail_s']}% in simulation. The difference comes from:

- no DSA muon within ΔR 0.2 of the probe: {T['av_c_none_d']}% in data against {T['av_c_none_s']}%;
- the nearest DSA muon failing the displaced ID: {T['av_c_id_d']}% against {T['av_c_id_s']}%. Requirement by
  requirement, ptError / pT < 1 passes {T['av_pterr_d']}% against {T['av_pterr_s']}% and the normalized χ² < 2.5
  {T['av_chi2_d']}% against {T['av_chi2_s']}%: the momentum-error requirement, not χ².

It is not the matching: cones up to ΔR 0.5 at the vertex, or matching by the outer direction, recover at most
{T['av_cone_gain']} percentage points. It depends strongly on |η| of the probe: {T['av_eta_b_d']}% against
{T['av_eta_b_s']}% in the barrel (|η| < 0.9), {T['av_eta_e_d']}% against {T['av_eta_e_s']}% at 1.2-2.1 and
{T['av_eta_f_d']}% against {T['av_eta_f_s']}% above 2.1; by region, the CSC-only one (|η| > 1.2) is the lowest,
{T['av_csc_d']}% against {T['av_csc_s']}%. It is similar in the three data files of the test
({T['av_T22F']}%, {T['av_T23D']}%, {T['av_T24I']}% of their Z probes in 2022F, 2023D, 2024I), and LLPNanoAOD of the 2022F file has the
same DSA muon for {T['av_ref_same']} of its {T['av_ref_n']} probes: it is not a property of the ntuples made from
MiniAOD. It belongs to the factor of the DSA reconstruction and displaced identification, measured separately.

### How to read the next figure

Top: what the probes have (data and simulation, fractions of all probes). Middle: pass rate of each displaced-ID
requirement alone, for probes whose nearest DSA muon within 0.2 has pT > 10 GeV and |η| < 2.4. Bottom: availability per
probe region (DT only |η| < 0.9, overlap 0.9-1.2, CSC only > 1.2). 68% Clopper-Pearson intervals.
"""),
code(r"""fig, axs = plt.subplots(3, 1, figsize=(16, 17), layout="constrained")
fig.get_layout_engine().set(h_pad=0.25)
CL = [("avail", "selected DSA\nwithin 0.2"), ("c_none", "no DSA\nwithin 0.2"), ("c_pt", "nearest:\npT ≤ 10 GeV"), ("c_id", "nearest fails\ndisplaced ID")]
RQ = [("any_req_hits", "DT+CSC\nhits > 12"), ("any_req_dtonly", "DT only:\nDT hits > 18"), ("any_req_chi2", "χ²/ndf\n< 2.5"), ("any_req_pterr", "ptError/pT\n< 1")]
RG = ["probe |eta| < 0.9", "probe |eta| 0.9-1.2", "probe |eta| > 1.2"]
RGL = ["|η| < 0.9 (DT only)", "0.9-1.2 (overlap)", "|η| > 1.2 (CSC only)"]
for j, (s, s2, col, mk, dx, lab) in enumerate((("data", "data", "k", "o", -0.1, "2022F data"), ("simulation_w", "simulation", "tab:red", "s", 0.1, "DYto2Mu simulation"))):
    for i, (q, _) in enumerate(CL):
        r = r5(part="B", item="B1_classes", sample=s, quantity=q)
        axs[0].errorbar(i + dx, 100 * r.value, yerr=[[100 * (r.value - r.low)], [100 * (r.high - r.value)]], fmt=mk, color=col, ms=12, label=lab if i == 0 else None)
    for i, (q, _) in enumerate(RQ):
        r = r5(part="B", item="B1_requirement_alone", sample=s2, quantity=q)
        axs[1].errorbar(i + dx, 100 * r.value, yerr=[[100 * (r.value - r.low)], [100 * (r.high - r.value)]], fmt=mk, color=col, ms=12)
    for i, g in enumerate(RG):
        r = R5[(R5.part == "B") & (R5.item == "B3_region") & (R5["sample"] == s) & (R5.bin == g)].iloc[0]
        axs[2].errorbar(i + dx, 100 * r.value, yerr=[[100 * (r.value - r.low)], [100 * (r.high - r.value)]], fmt=mk, color=col, ms=12)
axs[0].set_xticks(range(len(CL)), [c[1].replace("\n", " ") for c in CL]); axs[0].set_ylabel("fraction of Z probes [%]"); axs[0].set_ylim(-3, 100)
axs[1].set_xticks(range(len(RQ)), [c[1].replace("\n", " ") for c in RQ]); axs[1].set_ylabel("pass rate [%]"); axs[1].set_ylim(80, 100)
axs[2].set_xticks(range(len(RG)), RGL); axs[2].set_ylabel("with a selected DSA [%]"); axs[2].set_ylim(40, 100)
for ax, n in zip(axs, (len(CL), len(RQ), len(RG))):
    ax.set_xlim(-0.5, n - 0.5); ax.minorticks_off()
L.opaque_legend(axs[0], loc="upper right", fontsize=17)
L.labels(list(axs), data=True)
L.save(fig, "nb11_availability")
plt.show()
"""),
md(f"""## 12. Summary

| method | collimated signal: duplicates removed of {T['sig_ndup']} | distinct kept of {T['sig_ndist']} | background: surviving duplicates | distinct kept of {T['bg_ndist']} | data: kept near |
|---|---|---|---|---|---|
| {LB['ref']} | {T['sig_ref_dup']} | {T['sig_ref_dist']} | {T['bg_ref_surv']} | {T['bg_ref_dist']} | {T['data_ref_near']} |
| {LB['Ours']} | {T['sig_Ours_dup']} | {T['sig_Ours_dist']} | {T['bg_Ours_surv']} | {T['bg_Ours_dist']} | {T['data_Ours_near']} |
| {LB['Wnoy']} | {T['sig_Wnoy_dup']} | {T['sig_Wnoy_dist']} | {T['bg_Wnoy_surv']} | {T['bg_Wnoy_dist']} | {T['data_Wnoy_near']} |
| {LB['Wcms_cal']} | {T['sig_Wcms_cal_dup']} | {T['sig_Wcms_cal_dist']} | {T['bg_Wcms_cal_surv']} | {T['bg_Wcms_cal_dist']} | {T['data_Wcms_cal_near']} |
| {LB['D0']} | {T['sig_D0_dup']} | {T['sig_D0_dist']} | {T['bg_D0_surv']} | {T['bg_D0_dist']} | {T['data_D0_near']} |
| {LB['D1']} | {T['sig_D1_dup']} | {T['sig_D1_dist']} | {T['bg_D1_surv']} | {T['bg_D1_dist']} | {T['data_D1_near']} |
| {LB['D2pp_0.1']} | {T['sig_D2pp_0.1_dup']} | {T['sig_D2pp_0.1_dist']} | {T['bg_D2pp_0.1_surv']} | {T['bg_D2pp_0.1_dist']} | {T['data_D2pp_0.1_near']} |
| {LB['D3']} | {T['sig_D3_dup']} | {T['sig_D3_dist']} | {T['bg_D3_surv']} | {T['bg_D3_dist']} | {T['data_D3_near']} |

Full selection, reference's columns against ours: background simulation, base channel {T['bs_base_reference']} and
{T['bs_base_ours']} events, 2mu2e {T['bs_2mu2e_reference']} and {T['bs_2mu2e_ours']}, 4mu {T['bs_4mu_reference']} and
{T['bs_4mu_ours']}; signal chunks, 4mu {T['ev_frozen_events_reference']} and {T['ev_frozen_events_ours']} (frozen
selection), {T['ev_main_events_reference']} and {T['ev_main_events_ours']} (main selection), the lost events all of the
class (1, 1) where no available truth decides (section 10).

Measured in data for ours: on Z → μμ probes with segment matches, removal {T['z_m_all_d']}% against
{T['z_m_all_s']}% in simulation, ratio {T['z_m_all_ratio']} [{T['z_m_all_ratio_lo']}, {T['z_m_all_ratio_hi']}]; on
J/ψ → μμ, removal of the other muon's DSA muon {T['jp_nom_Ours_d_pct']}% against {T['jp_nom_Ours_s_pct']}%, with a
data/simulation ratio of {T['jov_05']} [{T['jov_05_lo']}, {T['jov_05_hi']}] below 5 cm in `dist_dsa_j` and
{T['jr_reweighted']} [{T['jr_reweighted_lo']}, {T['jr_reweighted_hi']}] inclusive after reweighting to the data's
distances. Not measurable with Z: duplicates whose PF muon has no segment match. No segment-based method removes them;
they are {T['nm_bg_share']}% of the duplicates surviving ours in background simulation and their share grows with the
decay length in signal.

## Checks against the files

The next cell checks that the input files are those listed in `SHA256SUMS` of the copies; recounts from the per-muon
and per-entry tables the counts of the comparison's own tables (`results_r2.md` per sample and method, the final
summary table); recomputes every number of the text from the files and compares it with the text written by the
builder; checks that every other number in the markdown is one of the definitions listed in the cell (window sizes,
cut values, bin edges, sample and notebook numbers); and recomputes the J/ψ data/simulation ratios of section 8 with
separate code. It stops on any difference.
"""),
code(r"""# 1. the input files are the recorded copies
SUMS = dict(reversed(l.split(None, 1)) for l in open(L.lc_path(f"{L.LC_DIR}/SHA256SUMS")).read().splitlines() if l.strip())
SUMS = {f"{L.LC_DIR}/" + k.strip().lstrip("*").removeprefix("./"): v for k, v in SUMS.items()}
for f in L.lc_files():
    h = hashlib.sha256(open(L.lc_path(f), "rb").read()).hexdigest()
    assert SUMS.get(f) == h, f
print(f"check 1: {len(L.lc_files())} input files with the checksums of {L.LC_DIR}/SHA256SUMS")

# 2. per-muon recounts against the comparison's tables (part M: per sample and method)
SAMP = dict(**{t: [t] for t in L.LC_SIGNAL + ["T1000"] + L.LC_DATA}, signal5=L.LC_SIGNAL, background=L.LC_BG_ALL, data3=L.LC_DATA,
            **{g: [t for t in L.LC_BG_ALL if t.startswith(g + "_")] for g in ("DY22", "DY23", "TT22", "QCD22")})
MQ = {"agreement": "agree", "kept_near": "near", "duplicates_removed": "dup_removed", "distinct_kept": "dist_kept",
      "surviving_duplicates": "surviving"}
ALLM = pd.concat([SG, BG, DA, TT], ignore_index=True)
MM = R5[R5.part == "M"]
nrow = 0
for (smp, k), g in MM.groupby(["sample", "selection"]):
    if smp not in SAMP or k == "D1dx":   # D1dx: not shown here; the two m(Zd) groupings are sums of the five files
        continue
    c = L.lc_counts(ALLM[ALLM.tag.isin(SAMP[smp])], k)
    for q, ck in MQ.items():
        r = g[g.quantity == q]
        if len(r):
            assert int(r.numerator.iloc[0]) == c[ck], (smp, k, q, r.numerator.iloc[0], c[ck])
            nrow += 1
assert nrow > 500, nrow
for grp, d in (("signal5", SG), ("background", BG), ("T1000", TT)):
    for k in ("Ours", "Wnoy", "Wcms", "Wcms_cal", "D1", "D2pp_0.1"):
        c = L.lc_counts(d, k)
        if k not in ("D1", "D2pp_0.1"):
            assert (r5(part="A5", item="variants", sample=grp, selection=k, quantity="duplicates_removed").numerator,
                    r5(part="A5", item="variants", sample=grp, selection=k, quantity="distinct_kept").numerator) == (c["dup_removed"], c["dist_kept"]), (grp, k)
        if k in ("Ours", "D1", "D2pp_0.1"):
            assert (r5(part="A7", item="truth_d1set", sample=grp, selection=k, bin="truth", quantity="duplicates_removed").numerator,
                    r5(part="A7", item="truth_d1set", sample=grp, selection=k, bin="truth", quantity="distinct_kept").numerator) == (c["dup_removed"], c["dist_kept"]), (grp, k)
for k in ("Ours", "Wnoy", "Wcms", "Wcms_cal"):
    c = L.lc_counts(DA, k)
    assert (r5(part="A5", item="variants", sample="data3", selection=k, quantity="agreement").numerator,
            r5(part="A5", item="variants", sample="data3", selection=k, quantity="kept_near").numerator) == (c["agree"], c["near"]), k
    for t in L.LC_DATA:
        c = L.lc_counts(DA[DA.tag == t], k)
        if k != "Wnoy":
            assert (r5(part="N1", item="per_era", sample=t, selection=k, quantity="agreement").numerator,
                    r5(part="N1", item="per_era", sample=t, selection=k, quantity="kept_near").numerator) == (c["agree"], c["near"]), (t, k)
A5 = R5[(R5.part == "A5") & (R5.item == "variants")].set_index(["sample", "quantity"])
for k in ("Wnoy", "Wcms"):   # without the DT segments measured in z only: the same numbers
    a, b = A5[A5.selection == k], A5[A5.selection == k + "_noz"]
    assert a[["numerator", "denominator", "value"]].equals(b[["numerator", "denominator", "value"]].loc[a.index]), k
assert (L.lc_keep_scan(SG, "maxF", 0.49) == SG.keep_D1).all() and (L.lc_keep_scan(SG, "D2pp", 0.1) == SG["keep_D2pp_0.1"]).all()
assert (L.lc_keep_scan(BG, "maxF", 0.49) == BG.keep_D1).all() and (L.lc_keep_scan(BG, "D2pp", 0.1) == BG["keep_D2pp_0.1"]).all()
for grp, d in (("signal5", SG), ("background", BG)):   # the window scan at k = 1 is ours
    c = L.lc_counts(d, "Ours")
    s_ = lambda q: int(SC[(SC.family == "scaled") & np.isclose(SC.k, 1) & (SC.group == grp) & (SC.quantity == q)].numerator.iloc[0])
    assert (s_("duplicates_removed"), s_("distinct_kept"), s_("surviving_duplicates")) == (c["dup_removed"], c["dist_kept"], c["surviving"]), grp
NAMES3 = {"no-match": "n", "mixed match / no-match": "mixed", "a PF muon beyond the first five": "beyond5"}
for grp, d in (("signal5", SG), ("T1000", TT), ("background", BG)):   # the no-match class of the per-muon flags
    nm, n3 = L.lc_nomatch(d), R5[(R5.part == "N3") & (R5["sample"] == grp)]
    for sel, key in NAMES3.items():
        assert int(L.lc_row(n3, selection=sel, quantity="duplicates").numerator) == nm[key], (grp, sel)
    assert (int(L.lc_row(n3, quantity="removed_by_hit_based").numerator), int(L.lc_row(n3, quantity="removed_by_ours").numerator),
            int(L.lc_row(n3, quantity="share_of_surviving_ours").numerator), int(L.lc_row(n3, quantity="share_of_surviving_ours").denominator)) == (
        nm["ref_removed"], nm["ours_removed"], nm["surv_ours_nm"], nm["surv_ours"]), grp
db = R5[(R5.part == "A2") & (R5.item == "distance_bins")]
Xs = X[X.truth == 1]
for _, r in db[db["sample"] == "signal5"].iterrows():
    lo, hi = (float(v) for v in r.bin.split("-"))
    m = (Xs.dist_dsa_j >= lo) & (Xs.dist_dsa_j < hi)
    assert (int(m.sum()), int((~Xs.keep_Ours[m].astype(bool)).sum())) == (r.denominator, r.numerator), r.bin   # removed by anything = by j here
for n, s in (("data", "J/psi data"), ("simulation", "J/psi simulation")):   # the J/psi entries as the comparison's tables
    for _, r in db[db["sample"] == s].iterrows():
        lo, hi = (float(v) for v in r.bin.split("-"))
        m = (JQ[n].dist_dsa_j >= lo) & (JQ[n].dist_dsa_j < hi)
        assert (int(m.sum()), int(JQ[n].byj[m].sum())) == (r.denominator, r.numerator), (s, r.bin)
    r = r5(part="A1", item="ownership", sample="data" if n == "data" else "simulation_w", selection="nominal (a, b, c)", bin="all",
           quantity="sibling_false_removal_Ours")
    j = JQ[n]
    assert (len(j), int(j.byj.sum())) == (r.denominator, r.numerator) and abs(np.average(j.byj, weights=j.w) - r.value) < 1e-12, n
PTc = json.load(open(L.lc_path(f"{L.LC_TI}/cal.json")))
assert all(f"{c:.4f}" == row["c (sim width 1)"].split()[0] for c, (_, row) in zip(PT.c, PT.iterrows()))
assert [round(PTc[f"{1 if a == 'DT' else 2}_{b}"], 12) for a, b in zip(PT.subdet, PT.station)] == [round(c, 12) for c in PT.c]
BSd = pd.read_csv(L.lc_path(L.LC_BGSEL + ".csv"), dtype={"bin": str, "selection": str})
dif = BSd[BSd.item == "differing_events"]
assert sorted(dif.quantity) == sorted(["event_channel_pairs", "ours removes a muon labelled duplicate", "ours keeps a muon labelled unmatched"])
print(f"check 2: per-muon recounts equal the per-method table ({nrow} counts) and the summary tables (A1, A2, A5, A7, N1, N3), "
      "the window scan at k = 1, the J/psi entries of the per-entry tables, and the pull factors of cal.json")

# 3. the numbers of the text, recomputed from the files
TEXT = __TEXT__
NOW = L.lc_text()
assert NOW == TEXT, {k: (TEXT.get(k), NOW.get(k)) for k in set(TEXT) | set(NOW) if TEXT.get(k) != NOW.get(k)}
print(f"check 3: the {len(TEXT)} numbers of the text, recomputed from the files")

# 4. every other number in the markdown is a definition
DEFS = {
    "window and cut values": ["3", "5", "20", "0.34", "0.1", "0.4", "0.3", "0.2", "0.5", "10", "2.4", "2.5", "12", "18",
                              "1", "1.4826", "0.67", "1.5", "0.83", "2", "0.33"],
    "bin edges and ranges": ["30", "60", "300", "700", "1.2", "2.1", "0.9", "81", "101", "2.9", "3.3", "50", "45", "100",
                             "110", "10-20", "20-30", "1-4", "0.9-1.2", "1.2-2.1", "30-60", "60-300", "300-700", "10-30", "16-84", "16", "84", "68",
                             "0-5", "5-20", "10-100", "26", "52", "2000"],
    "samples, releases, notebooks, sections": ["01", "02", "03", "04", "08", "11", "2022", "2023", "2024", "2022F", "2023D", "2024I",
                                              "1000", "18", "16_0_10", "22", "25", "50-80", "4", "8", "6"],
}
allowed = {v for vs in DEFS.values() for v in vs}
nb = json.load(open("11_overlap_removal_methods.ipynb"))
vals = sorted({v for v in TEXT.values()}, key=len, reverse=True)
left = []
for c in nb["cells"]:
    if c["cell_type"] != "markdown":
        continue
    s = "".join(c["source"])
    for v in vals:
        s = re.sub(rf"(?<![\w.,]){re.escape(v)}(?![\w]|[.,]\d)", " ", s)
    s = re.sub(r"`[^`]*`", " ", s)   # code names (TP1, T1000, muonMatch1, HLT paths)
    for tok in re.findall(r"(?<![\w.])\d[\d,._]*(?:-\d[\d.]*)?", s):
        tok = tok.rstrip(".,")
        if tok not in allowed:
            left.append(tok)
assert not left, sorted(set(left))
print("check 4: every other number in the markdown is a listed definition")

# 5. the J/psi data / simulation comparison, recomputed from the per-entry tables with its own code: per-bin weighted
#    rates by groupby, the reweighting as data fractions times simulation rates (nominal values; the intervals are those
#    of nb_lib.lc_jpsi_ratios, already compared in check 3)
def bins_(j):
    b = pd.cut(j.dist_dsa_j, [0, 5, 20, np.inf], right=False, labels=["0-5", "5-20", "20+"]).astype(str)
    return b.where(j.dist_dsa_j.notna(), "none")
g = {n: JQ[n].assign(b=bins_(JQ[n]), wf=JQ[n].w * JQ[n].byj).groupby("b")[["w", "wf"]].sum() for n in JQ}
rate = {n: g[n].wf / g[n].w for n in g}
frac = {n: g[n].w / g[n].w.sum() for n in g}
again = {"ratio_0_5": rate["data"]["0-5"] / rate["simulation"]["0-5"], "ratio_5_20": rate["data"]["5-20"] / rate["simulation"]["5-20"],
         "inclusive": (rate["data"] * frac["data"]).sum() / (rate["simulation"] * frac["simulation"]).sum(),
         "reweighted": (rate["data"] * frac["data"]).sum() / (rate["simulation"].reindex(frac["data"].index) * frac["data"]).sum()}
for k, v in again.items():
    assert f"{v:.2f}" == TEXT[f"jr_{k}"] and abs(v - JR[k][0]) < 1e-12, (k, v, TEXT[f"jr_{k}"])
assert f"{100 * frac['data']['0-5']:.2f}" == TEXT["jr_frac_data_0_5"] and f"{100 * frac['simulation']['0-5']:.2f}" == TEXT["jr_frac_sim_0_5"]
r05 = r5(part="A1", item="ownership_variants", sample="ratio", selection="(a), (b), (c), 0-5 cm", bin="all", quantity="sibling_false_removal_Ours_ratio")
assert abs(again["ratio_0_5"] - r05.value) < 1e-9, (again["ratio_0_5"], r05.value)   # (a) at 0-5 cm reproduces the summary table
print("check 5: the J/psi ratios per distance bin and reweighted, recomputed from the per-entry tables: "
      + ", ".join(f"{k} {v:.3f}" for k, v in again.items()))
print("all checks passed")
"""),
]
cells[-1].source = cells[-1].source.replace("__TEXT__", pprint.pformat(json.loads(json.dumps(T)), width=116,
                                                                       sort_dicts=False).replace("\n", "\n       "))

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "11_overlap_removal_methods.ipynb")
nbf.write(nb, out)
print("wrote", out)
