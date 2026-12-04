"""Builder of 07_check_2018.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 07_check_2018.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root."""
import os

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell

cells = [
md(r"""# 07. The 2018 cross-check: UL18 MiniAOD against the 2018 LLPNanoAOD data ntuples

**Question.** The 2018 analysis reads LLPNanoAOD made from AOD. On the same events, do the inputs of the DSA
cross-cleaning in those ntuples equal what the central UL18 MiniAOD holds, and what does MiniAOD lack?

This is a check of the inputs only: the 2018 analysis stays on its existing ntuples, and the cross-cleaning columns
that our producer rebuilds from MiniAOD are not computed here (`y2018/README.md`). It checks two points for the Run 3
study: whether the DSA track columns of a 2018 MiniAOD are those of the ntuples (as notebook 01 shows for 2024), and
whether MiniAOD drops the same information in 2018 as in Run 3. UL18 MiniAOD differs from Run 3 MiniAOD in one
respect: it has no `slimmedDisplacedMuons`, so no DSA track hit is reachable at all (study README, section 1).

**Sample** (`y2018/results/inputs.txt`): three files of the `DoubleMuon` 2018C LLPNanoAOD data ntuples and the
three files of the central UL18 MiniAOD (`Run2018C-UL2018_MiniAODv2_GT36-v1`, the MiniAOD of the same RECO pass)
that hold their luminosity blocks. The MiniAOD side was dumped with FWLite to numpy files; the comparison,
`y2018/compare_2018.py`, joins the events and compares row by row. The figures below are drawn from its committed
outputs, `results/compare_2018.json` and `compare_2018.txt`. Data, 13 TeV, object level.

**Terms.**

- *Selected* DSA muon: pT > 10 GeV, |η| < 2.4 and the displaced ID. *Good* PF muon: loose ID, pT > 5 GeV,
  |η| < 2.4, more than three DT plus CSC hits.
- *Cut `all`*: the DSA cross-cleaning cut of the analysis (`sidm/definitions/cuts.py`). It removes a selected DSA
  muon when, for a good PF muon among the first five PF muons of the event, the two share at least one muon segment
  (n ≥ 1) and either n / `nSegments` ≥ 0.34 with their directions at the outermost muon station within ΔR 0.1, or
  n / `nSegments` ≥ 1. `nSegments` is the number of segments of the DSA muon; n is stored in the match columns
  `muonMatch1..5`.
- *Our producer*: the CMSSW package of this study (`cmssw/`), which writes Run 3 ntuples from MiniAOD.
- *NanoAOD Muon selection*: the PF muons NanoAOD writes (pT > 15 GeV, or pT > 3 GeV with one of the loose, soft,
  soft-MVA, high-pT or tracker-high-pT IDs).
- *TrackExtra*: the part of a track that holds its hits and its state at the outermost hit; `outerEta`, `outerPhi`,
  `nSegments` and the match counts need it.
"""),
code(r"""import os, sys, re, json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

sys.path.insert(0, os.getcwd())
import nb_lib as L
L.set_style()
Y = os.path.join(L.STUDY, "y2018")
RES = os.path.join(Y, "results")
J = json.load(open(os.path.join(RES, "compare_2018.json")))
TXT = open(os.path.join(RES, "compare_2018.txt")).read()
YR = " ".join(open(os.path.join(Y, "README.md")).read().split())
README = " ".join(open(os.path.join(L.STUDY, "README.md")).read().split())
print(f"events: ntuple {J['events_ntuple']:,}, MiniAOD {J['events_mini']:,}, common {J['common']:,}; result: {J['result']}")
for c in J["checks"]:
    print(("PASS " if c["pass"] else "FAIL ") + c["name"] + ": " + str(c["value"]))
"""),
md(r"""## 1. Which columns are identical

### How to read the next figure

For every column compared, the fraction of matched rows whose value is identical in the ntuple and in MiniAOD
(integers equal, floats equal in float32; for PF muon η and φ, equal after the 12-bit mantissa reduction NanoAOD
applies). Left: the 18 columns of the DSA muons, 345,722 rows. Right: the PF muon columns, 256,283 rows, including
`outerEta` and `outerPhi`, which are not required to be identical (section 2 explains why). Each bar
carries the number of identical rows.
"""),
code(r"""fig, (a1, a2) = plt.subplots(1, 2, figsize=(17, 10), layout="constrained")
for ax, key, title in ((a1, "dsa", "DSA muons (DSAMuon against displacedStandAloneMuons)"), (a2, "mu", "PF muons (Muon against selected slimmedMuons)")):
    cols = J[key]["columns"]
    names = list(cols)
    frac = [100 * cols[c]["identical"] / cols[c]["n"] for c in names]
    ys = np.arange(len(names))[::-1]
    ax.barh(ys, frac, color=["#2ca02c" if f == 100 else "#bdbdbd" for f in frac])
    for y, f, c in zip(ys, frac, names):
        ax.text(2, y, f"{cols[c]['identical']:,}/{cols[c]['n']:,}", va="center", fontsize=12, color="white" if f > 30 else "black")
        if f < 100:
            ax.text(f + 9, y, "not required to be identical:\nno TrackExtra in MiniAOD", va="center", fontsize=12, color="dimgray")
    ax.set_yticks(ys, names, fontsize=14)
    ax.set_xlim(0, 100); ax.set_xlabel(f"rows identical [%]\n{title}", fontsize=16)
L.labels([a1, a2], data=True, com=13, fontsize=18)
L.save(fig, "nb07_identity")
plt.show()
print("PF muon columns not identical:", {c: f"{v['identical']}/{v['n']}" for c, v in J["mu"]["columns"].items() if v["identical"] != v["n"]})
gp = J["mu"]["good_pf"]
print("good PF muons, without / with the eta-phi veto: ntuple", gp["without eta-phi veto"]["ntuple"], "/", gp["with eta-phi veto"]["ntuple"],
      "| MiniAOD", gp["without eta-phi veto"]["mini"], "/", gp["with eta-phi veto"]["mini"], "| crossing |eta| = 2.4 through the rounding:", gp["without eta-phi veto"]["eta_cross"])
"""),
md(r"""**What it shows.** All 114,133 events are common; every event has the same number of DSA tracks, and every DSA
row matches the MiniAOD track in the same position. All 18 DSA columns are identical in all 345,722 rows (pT, η, φ
and their uncertainties, χ², ndof, impact parameters, vertex, hit counts, and the displaced ID recomputed from the
MiniAOD track). The 13 PF muon columns that must match are identical in all 256,283 rows; η and φ equal the
12-bit reduction of the MiniAOD value. Only `outerEta` and `outerPhi` differ (39,659 of 256,283 rows identical).
The good-PF-muon count differs by 4 (178,944 in the ntuple, 178,940 from MiniAOD): of 11 rows whose η crosses 2.4
through the 12-bit rounding, 4 change the good-PF-muon decision.

## 2. What MiniAOD does not keep, and what the hit pattern gives instead

UL18 MiniAOD keeps the DSA tracks without their TrackExtra (0 of 345,722) and the PF muons' tracks mostly without
theirs, so `outerEta`, `outerPhi` and the DSA `nSegments` and match counts cannot be recomputed exactly. The hit
pattern of a track, which MiniAOD keeps, gives the segment count in part.

### How to read the next figure

Left: per DSA row, the stored `nSegments` (y) against the number of DT plus CSC *stations* with valid hits in the
MiniAOD hit pattern (x). Right: the stored `nSegments` against `nDTSegments + ceil(trkNumCSCHits / 6)` computed in
the ntuple (the correction of notebook 06). Logarithmic colour scale; entries on the diagonal agree. All 345,722
rows; the last bin holds values of 12 and above.
"""),
code(r"""def matrix(title):
    blk = TXT[TXT.index(title):]
    lines = blk.splitlines()
    cols = [int(v) for v in lines[1].split()]
    rows, vals = [], []
    for l in lines[2:]:
        p = l.split()
        if not p or not re.match(r"^\d+$", p[0]) or len(p) != len(cols) + 1:
            break
        rows.append(int(p[0])); vals.append([int(v) for v in p[1:]])
    diag = re.search(r"diagonal (\d+)/(\d+)", lines[0])
    return np.array(rows), np.array(cols), np.array(vals), (int(diag.group(1)), int(diag.group(2)))
MS = matrix("-- nSegments (rows) vs DT+CSC stations with valid hits (MiniAOD hitPattern), all matched DSA rows")
MC = matrix("-- nSegments (rows) vs nDTSegments + ceil(trkNumCSCHits/6) (ntuple), all matched DSA rows")
MCs = matrix("-- nSegments (rows) vs nDTSegments + ceil(trkNumCSCHits/6) (ntuple), selected DSA rows")
MSs = matrix("-- nSegments (rows) vs DT+CSC stations with valid hits (MiniAOD hitPattern), selected DSA rows")
fig, axs = plt.subplots(1, 2, figsize=(17, 8), layout="constrained")
for ax, (r, c, v, d), lab in ((axs[0], MS, "DT + CSC stations with valid hits (MiniAOD)"), (axs[1], MC, "nDTSegments + ceil(CSC hits / 6)")):
    im = ax.imshow(np.where(v > 0, v, np.nan), origin="lower", extent=[c[0] - 0.5, c[-1] + 0.5, r[0] - 0.5, r[-1] + 0.5],
                   norm=LogNorm(vmin=1, vmax=2e5), cmap="Blues", aspect="auto")
    ax.plot([0, 9.5], [0, 9.5], "k--", lw=1)
    ax.set_xlabel(lab, fontsize=18); ax.set_ylabel("stored nSegments")
    ax.text(0.97, 0.05, f"diagonal: {d[0]:,} of {d[1]:,}", transform=ax.transAxes, ha="right", fontsize=16)
fig.colorbar(im, ax=axs, label="DSA rows")
L.labels(axs, data=True, com=13, fontsize=18)
L.save(fig, "nb07_nsegments_from_hit_pattern")
plt.show()
for name, m in (("stations (all)", MS), ("ceil6 (all)", MC), ("stations (selected)", MSs), ("ceil6 (selected)", MCs)):
    print(f"{name}: diagonal {m[3][0]:,} of {m[3][1]:,} ({100*m[3][0]/m[3][1]:.3f}%)")
mu_out = re.search(r"ntuple Muon_outerEta == -5: (\d+)/(\d+) \(([\d.]+)%\); MiniAOD outerEta == -5 \(no TrackExtra in MiniAOD\): (\d+)/(\d+) \(([\d.]+)%\)", TXT)
seg = J["mini"]["PF cuts without eta-phi veto"]
print(f"PF muon outerEta missing (-5): ntuple {mu_out.group(3)}%, MiniAOD {mu_out.group(6)}%; good PF muons from MiniAOD with a segment match: "
      f"{seg['with_segment_match']:,} of {seg['n']:,}; first segment all fields finite: {seg['seg_all_finite']:,}")
"""),
md(r"""**What it shows.** The station count from the hit pattern equals the stored `nSegments` for 92.1% of the rows; it
is too low whenever a CSC station holds more than one segment. `nDTSegments + ceil(trkNumCSCHits / 6)` equals it for
99.47% of all rows and 99.81% of the selected ones (97,797 of 97,987): the count that our producer writes per CSC
station for Run 3 is a good approximation of the count from the hits in 2018 data as well. For the PF muons the outer
direction is missing from MiniAOD for 96.4% of the rows (11.9% in the ntuple), while the chamber and segment matches
that our producer uses are there: 177,014 of 178,940 good PF muons carry at least one DT or CSC segment match, with
all its fields finite.

## 3. The cross-cleaning decisions in the 2018 ntuples

From the columns stored in the ntuples (nothing rebuilt), cut `all` on the selected DSA muons, split by the DSA
eta-phi veto region of the 2018 selection.

### How to read the next figure

For each configuration (PF cuts with and without the 2018 eta-phi veto; DSA muons outside and inside the veto
region), the selected DSA muons, those the cut keeps, those with a good PF muon within 0.4, and those kept with a
good PF muon within 0.4 (logarithmic axis).
"""),
code(r"""X = J["xclean"]
CONF = [("PF cuts with eta-phi veto", "outside the DSA veto region", "PF veto,\nDSA outside\n(analysis)"), ("PF cuts with eta-phi veto", "inside the DSA veto region", "PF veto,\nDSA inside"),
        ("PF cuts without eta-phi veto", "outside the DSA veto region", "no PF veto,\nDSA outside"), ("PF cuts without eta-phi veto", "inside the DSA veto region", "no PF veto,\nDSA inside")]
fig, ax = plt.subplots(figsize=(16, 8.5), layout="constrained")
xs = np.arange(len(CONF))
for off, k, col, lab in ((-0.3, "selected", "#bdbdbd", "selected"), (-0.1, "kept", "#2ca02c", "kept by the cut"), (0.1, "near", "#6baed6", "good PF muon within 0.4"),
                         (0.3, "kept_near", "#d62728", "kept, good PF muon within 0.4")):
    v = [X[a][b][k] for a, b, _ in CONF]
    ax.bar(xs + off, v, 0.19, color=col, label=lab)
    for x, val in zip(xs + off, v):
        ax.text(x, val * 1.15, f"{val:,}", ha="center", fontsize=11, rotation=90, va="bottom")
ax.set_yscale("log"); L.log_minor(ax); ax.set_ylim(10, 2e6)
ax.set_xticks(xs, [c[2] for c in CONF], fontsize=15)
ax.set_ylabel("selected DSA muons")
ax.legend(loc="upper right", fontsize=15, ncols=2)
L.labels([ax], data=True, com=13)
L.save(fig, "nb07_cut_all_2018")
plt.show()
for a, b, lab in CONF:
    d = X[a][b]
    print(f"{a}, {b}: selected {d['selected']}, kept {d['kept']}, near {d['near']}, kept and near {d['kept_near']}, kept near only at Muon row 5 or later {d['kept_near_only_row5plus']}")
"""),
md(r"""**What it shows.** In the analysis configuration (PF muons with the eta-phi veto, DSA muons outside the veto
region) the cut keeps 3,882 of 95,568 selected DSA muons, 1,200 of them with a good PF muon within 0.4. Almost every
selected DSA muon (92,672 of 95,568) has a good PF muon within 0.4 and is removed, as in the Run 3 data of
notebook 01. Inside the veto region the PF muons are vetoed, so the cut keeps 2,169 of 2,419 there; the DSA eta-phi
veto removes those muons afterwards in the analysis. 29 selected DSA muons kept in the analysis configuration have
all their good PF muons within 0.4 at `Muon` row 5 or later, beyond the first five PF muons that the LLPNanoAOD
producer compares. Our producer has the same limit (the first five PF muons, as in the AOD-based producers).

## 4. Controls

Each control is a copy of one MiniAOD dump with one change; the comparison must end "NOT identical". Quoted from
`results/controls.txt` (the change) and `compare_2018_control*.txt` (the conditions that fail):
"""),
code(r"""ctl = open(os.path.join(RES, "controls.txt")).read().splitlines()
CTRL = {}
for name, f in (("dsa_shifted", "compare_2018_control.txt"), ("dsa_pt", "compare_2018_control_dsa_pt.txt"), ("dsa_pterr", "compare_2018_control_dsa_pterr.txt"),
                ("mu_flag", "compare_2018_control_mu_flag.txt"), ("drop_event", "compare_2018_control_drop_event.txt")):
    t = open(os.path.join(RES, f)).read()
    change = [l.split(": ", 1)[1] for l in ctl if f"_{name}.npz" in l][0]
    fails = [l[6:] for l in t.splitlines() if l.startswith("FAIL")]
    res = [l for l in t.splitlines() if l.startswith("RESULT")][-1]
    CTRL[name] = (change, fails, res)
    print(f"{name:12s} change: {change}\n{'':12s} {res}; failing: " + " | ".join(fails))
"""),
md(r"""**What it shows.** Every control is caught, by the condition its change should break: a shift of the DSA rows
by the multiplicity and the row match, a 1% change of one DSA pT by the row match, a 1% change of one DSA pT error by
the column identity, a flipped PF muon flag by the PF column identity, and a removed event by the event sets. The
comparison detects a single changed value.

## Checks against the committed files

- `y2018/results/compare_2018.json` and `compare_2018.txt` (every number drawn) against the result section of
  `y2018/README.md` and the 2018 sentence of section 1 of the study README (345,722 DSA muons in 114,133 events,
  18 columns identical).
- The matrices of `compare_2018.txt`: their sums and diagonals equal the totals the file prints.
- `controls.txt` and `compare_2018_control*.txt` against the control table of `y2018/README.md`.
"""),
code(r"""assert (J["events_ntuple"], J["events_mini"], J["common"], J["result"]) == (114133, 114133, 114133, "identical") and all(c["pass"] for c in J["checks"]) and len(J["checks"]) == 8
d = J["dsa"]
assert (d["rows_nt"], d["rows_mi"], d["rows_in_order_matched"], d["equal_multiplicity"]) == (345722, 345722, 345722, 114133)
assert len(d["columns"]) == 18 and all(v["identical"] == v["n"] == 345722 for v in d["columns"].values())
m = J["mu"]
assert (m["rows_nt"], m["slimmed"], m["slimmed_sel"], m["matched_one_any_position"], m["matched_several_any_position"]) == (256283, 556271, 256283, 256281, 2)
assert all(v["identical"] == v["n"] == 256283 for k, v in m["columns"].items() if k not in ("outerEta", "outerPhi"))
assert m["columns"]["outerEta"]["identical"] == m["columns"]["outerPhi"]["identical"] == 39659
assert (m["good_pf"]["without eta-phi veto"]["ntuple"], m["good_pf"]["without eta-phi veto"]["mini"], m["good_pf"]["with eta-phi veto"]["ntuple"], m["good_pf"]["with eta-phi veto"]["mini"]) == (178944, 178940, 175138, 175134)
for s in ("Events: 114133 in the ntuples, 114133 in the MiniAOD luminosity blocks, 114133 common", "DSA tracks: 345722 rows on each side",
          "256283 `Muon` rows; 556271 `slimmedMuons`", "Good PF muons (`muons` cuts of `ljsource_cuts`): 178944 from the ntuple and 178940 from MiniAOD",
          "11 cross |eta| = 2.4 through it; 4 of them change the good-PF-muon decision"):
    assert s in YR, s
assert "the 18 DSA columns compared are identical for 345,722 DSA muons in 114,133 events of UL18 MiniAOD and the 2018 LLPNanoAOD data ntuples" in README
print("identity: compare_2018.json as in y2018/README.md and the study README")
for M_, tot in ((MS, 345722), (MC, 345722), (MCs, 97987), (MSs, 97987)):
    r, c, v, dg = M_
    assert v.sum() == tot == dg[1], (v.sum(), dg)
    assert sum(v[i, j] for i in range(len(r)) for j in range(len(c)) if r[i] == c[j]) == dg[0]
assert (MS[3][0], MC[3][0], MCs[3][0]) == (318399, 343905, 97797)
assert "`nCSCSegments` equals `cscStationsWithValidHits` in 318399 (92.097%)" in YR and "343905 rows (99.474%; 97797 of the 97987 selected rows, 99.806%)" in YR
assert (mu_out.group(3), mu_out.group(6)) == ("11.913", "96.438") and "`outerEta == -5` in 96.438% of the compared rows from MiniAOD against 11.913%" in YR
assert (seg["n"], seg["with_segment_match"], seg["seg_all_finite"], seg["hasZed_false"]) == (178940, 177014, 177014, 10221)
assert "Of the 178940 slimmedMuons passing the PF cuts, 177014 (98.924%) carry at least one DT or CSC chamber match" in YR
assert re.search(r"MiniAOD DSA tracks with TrackExtra available: 0/345722", TXT)
print("hit-pattern matrices, outer directions and segment matches: as in compare_2018.txt and y2018/README.md")
want = {("PF cuts with eta-phi veto", "outside the DSA veto region"): (95568, 3882, 92672, 1200), ("PF cuts with eta-phi veto", "inside the DSA veto region"): (2419, 2169, 324, 79),
        ("PF cuts without eta-phi veto", "outside the DSA veto region"): (95568, 3634, 92896, 1182), ("PF cuts without eta-phi veto", "inside the DSA veto region"): (2419, 144, 2320, 49)}
for (a, b), w in want.items():
    assert tuple(X[a][b][k] for k in ("selected", "kept", "near", "kept_near")) == w
    assert "| " + " | ".join(f"{v}" for v in w) + " |" in YR, w
assert X["PF cuts with eta-phi veto"]["outside the DSA veto region"]["kept_near_only_row5plus"] == 29 and "29 selected DSA muons kept in the analysis configuration" in YR
print("cut 'all' table: as in y2018/README.md")
yt = open(os.path.join(Y, "README.md")).read()
assert all(r == "RESULT: NOT identical" for _, _, r in CTRL.values())
assert CTRL["dsa_shifted"][1] == ["events with equal DSA multiplicity: 90154/114133", "DSA rows matching in order: 249806/345722"]
assert CTRL["dsa_pt"][1] == ["DSA rows matching in order: 345721/345722"]
assert CTRL["dsa_pterr"][1] == ["DSA columns identical in every matched row (345722 rows): 17/18 columns; not identical: ptErr"]
assert CTRL["mu_flag"][1] == ["Muon rows: charge, pt (float32) and the other 9 MU_INT columns identical: 256282/256283"]
assert CTRL["drop_event"][1] == ["event sets: only in ntuples, only in MiniAOD, duplicated keys ntuples, duplicated keys MiniAOD: 1, 0, 0, 0"]
for s in ("equal DSA multiplicity (90154/114133); DSA rows matching in order (249806/345722)", "DSA rows matching in order (345721/345722)",
          "DSA columns identical (17/18 columns; not identical: ptErr)", "(256282/256283)", "event sets (1, 0, 0, 0: one event only in the ntuples)"):
    assert s in yt, s
print("controls: as in y2018/README.md")
print("all checks passed")
"""),
]

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "07_check_2018.ipynb")
nbf.write(nb, out)
print("wrote", out)
