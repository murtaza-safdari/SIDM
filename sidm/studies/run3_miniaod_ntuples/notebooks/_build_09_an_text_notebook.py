"""Builder of 09_an_text.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 09_an_text.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root.

The markdown cells of section 1 are generated here from an_text/run3_miniaod_appendix.tex by tex_to_md(); the
.tex itself is not edited."""
import html
import os
import re

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "an_text", "run3_miniaod_appendix.tex")

md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell


# ----------------------------------------------------------------------------- .tex -> markdown

def _braced(s, i):
    """Content of the brace group opening at s[i] == '{', and the index after it."""
    assert s[i] == "{"
    depth = 0
    for j in range(i, len(s)):
        depth += {"{": 1, "}": -1}.get(s[j], 0)
        if depth == 0:
            return s[i + 1:j], j + 1
    raise ValueError("unbalanced braces")


def _macro(s, name, f, nargs=1):
    r"""Replace \name{a}...{z} (nargs groups) by f(a, ..., z)."""
    out, i, pat = [], 0, "\\" + name + "{"
    while True:
        j = s.find(pat, i)
        if j < 0:
            return "".join(out) + s[i:]
        out.append(s[i:j])
        k, args = j + len(pat) - 1, []
        for _ in range(nargs):
            a, k = _braced(s, k)
            args.append(a)
        out.append(f(*args))
        i = k


def tex_to_md(s):
    r"""The macros the file uses: \SI{a}{\GeV} -> a GeV, \pt -> p_T, \abs{x} -> |x|, \, ~ \% -> plain characters,
    \ref{label} -> [label], \_ -> _, \subsection{x} -> heading, \label dropped; math stays as $...$ for MathJax."""
    s = _macro(s, "label", lambda a: "")
    s = _macro(s, "subsection", lambda a: "### " + a)
    s = _macro(s, "ref", lambda a: f"[{a}]")
    parts = re.split(r"(\$[^$]*\$)", s)
    out = []
    for p in parts:
        if p.startswith("$"):            # math: MathJax reads it
            p = _macro(p, "SI", lambda a, u: f"{a}\\,\\mathrm{{{u.lstrip(chr(92))}}}", 2)
            p = _macro(p, "abs", lambda a: f"|{a}|")
            p = p.replace("\\pt", "p_T")
        else:
            p = _macro(p, "SI", lambda a, u: f"{a} {u.lstrip(chr(92))}", 2)
            p = _macro(p, "abs", lambda a: f"|{a}|")
            p = p.replace("\\pt", "$p_T$").replace("\\,", "\u2009").replace("~", " ").replace("\\%", "%").replace("\\_", "_")
        out.append(p)
    return "".join(out)


def provenance(lines):
    """The % comment of a paragraph as small italics."""
    t = " ".join(l.lstrip("%").strip() for l in lines if l.strip("% -"))
    t = html.escape(t, quote=False).replace("_", "\\_").replace("*", "\\*")
    return f"<small><i>Sources: {t}</i></small>"


def blocks(tex):
    """Paragraph blocks of the file (separated by blank lines): (comment lines, text lines)."""
    out = []
    for b in re.split(r"\n\s*\n", tex.strip("\n")):
        lines = b.split("\n")
        out.append(([l for l in lines if l.startswith("%")], [l for l in lines if not l.startswith("%")]))
    return out


def text_cells(tex):
    cells = []
    for com, txt in blocks(tex):
        body = "\n".join(txt)
        if not txt:                       # the file's header comment
            cells.append(md("*Header comment of the file:* " + provenance(com)))
            continue
        if "\\begin{table}" in body:
            cap, _ = _braced(body, body.index("\\caption{") + len("\\caption"))
            cells.append(md("**Table [table:run3-miniaod-test]** (rebuilt in section 2). " + tex_to_md(cap) + "\n\n" + provenance(com)))
            continue
        if "\\begin{figure}" in body:
            cap, _ = _braced(body, body.index("\\caption{") + len("\\caption"))
            lab = re.search(r"\\label\{([^}]*)\}", body).group(1)
            where = "section 3" if "data_difference" in lab else "section 4"
            cells.append(md(f"**Figure [{lab}]** (drawn in {where}). " + tex_to_md(cap)
                            + ("\n\n" + provenance(com) if com else "")))
            continue
        cells.append(md(tex_to_md(" ".join(txt)) + ("\n\n" + provenance(com) if com else "")))
    return cells


TEXT = open(TEX).read()

cells = [
md(r"""# 09. Run 3 ntuples from MiniAOD: the proposed text for the analysis note

This notebook holds the text, the table and the two figures proposed for the analysis note on the Run 3 data and
background ntuples made from MiniAOD, and checks every number of the text against the study's files. It is a
proposal: what enters the note is decided there.

- **Section 1** shows the text, one cell per paragraph, converted from `an_text/run3_miniaod_appendix.tex` when the
  notebook is built (never typed by hand), with each paragraph's sources in small italics under it, and the raw
  `.tex` at the end.
- **Section 2** rebuilds the table from its source files and compares it, cell by cell, with the table of the `.tex`.
- **Sections 3 and 4** draw the two figures, written as vector PDF to `figures/run3_miniaod_data_difference.pdf`
  and `figures/run3_miniaod_pf_direction.pdf`.
- **Section 5**, the check cell, extracts every number from the text and asserts it against the file its
  paragraph's comment names, or lists it as a definition or label.

Data are read at the level of DSA and PF muons only. The decisions of cut `all`, the good PF muons and the "near"
flag come from the evaluation code of the test, in `../frozen_test/tools/` (`g_vs_ref.load`, `g_vs_ref.decide`),
imported unchanged.

**Terms.**

- *AOD-level inputs* (the reference): the cross-cleaning columns computed from AOD, where the DSA hits exist.
- *Rebuilt inputs*: the same columns computed from MiniAOD by the study's producer (`cmssw/`), with the
  *pT-scaled windows*: the fixed windows (3 cm by 5 cm) widened by the factor 20 GeV / pT for DSA muons below 20 GeV.
- *Cut `all`*: the DSA cross-cleaning cut (`sidm/definitions/cuts.py`). It removes a selected DSA muon when, for a
  good PF muon among the first five PF muons of the event, the two share at least one segment and either share at
  least 0.34 of the DSA muon's segments with ΔR_outer ≤ 0.1, or share all of them.
- *Selected* DSA muon: pT > 10 GeV, |η| < 2.4 and the displaced ID. *Good* PF muon: loose ID, pT > 5 GeV,
  |η| < 2.4, more than three DT plus CSC hits. *Near*: a good PF muon within ΔR < 0.4.
- *The test*: the comparison of the rebuilt and AOD-level decisions on files not used to choose the definition, with
  the definition and the evaluation code committed before the files were read (notebook 03)."""),
code(r"""import os, re, sys, hashlib, io, contextlib, difflib
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import mplhep as hep
sys.path.insert(0, os.getcwd())
import nb_lib as L
L.set_style()
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
STUDY = L.STUDY
rel = lambda p: os.path.relpath(p, STUDY)
TEX = open(L.AN_TEX).read()
print("an_text/run3_miniaod_appendix.tex:", len(TEX.encode()), "bytes, sha256", hashlib.sha256(TEX.encode()).hexdigest())
assert hashlib.sha256(TEX.encode()).hexdigest() == "c77426542b1b9ba7bcd1bc07afe67b2ce301c6bb64cd09e476af9961de828937"
"""),
md(r"""## 1. The text

Converted from the `.tex` when the notebook is built: the SI macro gives "a GeV", the pt macro gives p_T, the abs
macro gives |x|, a thin-space command, a tilde and an escaped percent sign give the plain characters (a thin space,
a space, %), a reference gives its label in brackets, and math stays as dollar-delimited math. The two figures and the table appear here by their captions."""),
] + text_cells(TEXT) + [
code(r"""print(TEX)"""),
md(r"""## 2. The table

Every cell rebuilt from its source file: the decision rows (`successor`: the reports' name for the pT-scaled
windows) and yields of `../frozen_test/results/report_test_final.txt` and
`../frozen_test/out_of_sample/report_oos_pooled.txt`, and the yields with the current selection of
`../selection_on_main/README.md` (its condor chunks row: reference / fixed / pT-scaled windows). The cells are
formatted as the `.tex` writes them and compared as strings."""),
code(r"""REP = os.path.join(L.RESULTS, "report_test_final.txt")
OOS = os.path.join(L.FROZEN, "out_of_sample", "report_oos_pooled.txt")
SEL = os.path.join(STUDY, "selection_on_main", "README.md")
rows_t, rows_o = L.parse_report(REP), L.parse_report(OOS)
fi = lambda n: f"{n:,}".replace(",", "\\,")          # integers as the .tex writes them
def events_used(path):
    return {m.group(1): int(m.group(4)) for m in (re.match(r"^(\w+) \| (\d+), (\d+), (\d+) \| successor", l) for l in open(path)) if m}
EV = events_used(REP)
def yields(path, nfiles):
    m = re.search(rf"POOLED over {nfiles} files: >=2 LJs .*?; 4mu (\d+) \| (\d+) \| (\d+) .*?; 2mu2e (\d+) \| (\d+) \| (\d+)", open(path).read())
    r = [int(x) for x in m.groups()]
    return dict(mu4_ref=r[0], mu4_G2=r[2], e2_ref=r[3], e2_G2=r[5])
Y_T, Y_O = yields(REP, 5), yields(OOS, 52)
oos_events = int(re.findall(r"events in the files of this group: (\d+)", open(OOS).read())[-1])
sel = re.search(r"\| condor chunks \| 52 \| (\d+) \| (\d+) / (\d+) / (\d+) \| (\d+) / (\d+) / (\d+) \|", open(SEL).read())
SELC = dict(events=int(sel.group(1)), mu4_ref=int(sel.group(2)), mu4_G2=int(sel.group(4)), e2_ref=int(sel.group(5)), e2_G2=int(sel.group(7)))
def dec(r):
    return f"{fi(r['agree'])} of {fi(r['n'])} ({100 * r['agree'] / r['n']:.2f}\\%)", f"{fi(r['NX'])} / {fi(r['Nref'])}"
TAB, TABSRC = [], []
r = rows_t[("test_coll", "POOLED", "G2")]
TAB.append([f"2024 signal, collimated, five files, {fi(sum(EV[t] for t in L.TEST_COLL))} (EXONanoAOD of the same job)", *dec(r),
            f"{Y_T['mu4_G2']} / {Y_T['mu4_ref']}", f"{Y_T['e2_G2']} / {Y_T['e2_ref']}"]); TABSRC.append([REP] * 5)
r = rows_o[("all", "POOLED", "G2")]
TAB.append([f"2024 signal, eight points, {fi(oos_events)} (EXONanoAOD of the same job)", *dec(r),
            f"{Y_O['mu4_G2']} / {Y_O['mu4_ref']} ({SELC['mu4_G2']} / {SELC['mu4_ref']})", f"{Y_O['e2_G2']} / {Y_O['e2_ref']} ({SELC['e2_G2']} / {SELC['e2_ref']})"])
TABSRC.append([OOS, OOS, OOS, OOS + " + " + SEL, OOS + " + " + SEL])
for tag, grp, lab in (("T1000", "test_ttalp", "TTALPto2Mu, $c\\tau = 1000$\\,mm, {} (AODSIM)"), ("T24I", "test_data", "Data 2024I, {} (AOD)"),
                      ("T22F", "test_data", "Data 2022F, {} (private ntuples from AOD)"), ("T23D", "test_data", "Data 2023D, {} (private ntuples from AOD)")):
    TAB.append([lab.format(fi(EV[tag])), *dec(rows_t[(grp, tag, "G2")]), "", ""]); TABSRC.append([REP] * 3 + ["", ""])
assert SELC["events"] == oos_events
# the table of the .tex
body = TEX[TEX.index("\\begin{tabular}"):TEX.index("\\end{tabular}")]
texrows = [[c.strip() for c in re.split(r"\s*&\s*", l.rstrip().rstrip("\\").rstrip())] for l in body.split("\n")
           if " & " in l and not l.startswith("Sample")]
COLS = ["Sample, events (AOD-level reference)", "Same decision", "Kept near PF", "4μ", "2μ2e"]
plain = lambda c: c.replace("\\,", ",").replace("\\%", "%").replace("$c\\tau = 1000$", "cτ = 1000").replace("\\,mm", " mm").replace(",mm", " mm")
display(pd.DataFrame([[plain(c) for c in row] for row in TAB], columns=COLS))
assert len(texrows) == len(TAB), (len(texrows), len(TAB))
for i, (a, b) in enumerate(zip(TAB, texrows)):
    assert len(b) == 5, b
    for j in range(5):
        assert a[j] == b[j], (i, j, a[j], b[j])
print(f"table: {len(TAB)} rows x 5 cells, every cell equal to the .tex")
"""),
md(r"""## 3. Figure 1: the kept DSA muons in the variables of the cross-cleaning (data)

**How to read it.** The three data test samples (2022F, 2023D, 2024I) together. Two populations: the selected DSA
muons that cut `all` keeps and that have a good PF muon within ΔR < 0.4 (momentum directions at the vertex), once
with the AOD-level inputs (black) and once with the rebuilt inputs (red), exactly as `g_vs_ref.decide` defines
"kept", "good PF muon" and "near" for the test's check on the number of these muons. For each muon, the
nearest such PF muon among the PF muons of the five match slots, which are the ones the cut tries: on the left the
distance ΔR_outer between the outer directions of the DSA and PF muon, on the right N_match / N_segments for that
PF muon (0 when they share no segment). Each population is drawn from the columns of its own definition. In a few
events with more than five PF muons, no slot holds a good PF muon within 0.4: there the nearest good PF muon of the
event is used, with N_match = 0, since the cut does not try it (the printout gives how many). Dashed lines: the
cut values of the cross-cleaning, ΔR_outer ≤ 0.1, N_match / N_segments at 0.34 and 1. A muon is removed only when
it shares a segment, its ΔR_outer is at most 0.1 and its fraction is at least 0.34, or its fraction is at least 1.
"""),
code(r"""K = pd.concat([L.kept_near(t) for t in L.TEST_DATA], ignore_index=True)
NK = {(t, s): int(((K.tag == t) & (K.side == s)).sum()) for t in L.TEST_DATA for s in ("ref", "G2")}
assert [NK[(t, s)] for t in L.TEST_DATA for s in ("ref", "G2")] == [345, 386, 292, 308, 62, 65], NK
for t in L.TEST_DATA:   # the same counts as the committed report
    r = rows_t[("test_data", t, "G2")]
    assert (NK[(t, "ref")], NK[(t, "G2")]) == (r["Nref"], r["NX"]), t
NREF, NG2 = (K.side == "ref").sum(), (K.side == "G2").sum()
assert (NREF, NG2) == (699, 759)
assert (K.dro >= 0).all() and np.isfinite(K.dro).all() and np.isfinite(K.frac).all() and (K.frac >= 0).all()
fig, axs = plt.subplots(1, 2, figsize=(12, 5.8), layout="constrained", sharey=True)
SIDES = (("ref", "black", "-", f"AOD level ({NREF})"), ("G2", "#d62728", "--", f"rebuilt ({NG2})"))
E_DRO = np.linspace(0, 0.8, 33); E_FR = np.linspace(0, 1.1, 23)
OVER = {}
for s, col, ls, lab in SIDES:
    d = K[K.side == s]
    OVER[s] = int((d.dro > E_DRO[-1]).sum())
    axs[0].hist(np.clip(d.dro, 0, E_DRO[-1] - 1e-9), E_DRO, histtype="step", color=col, ls=ls, lw=2, label=lab)
    axs[1].hist(np.clip(d.frac, 0, E_FR[-1] - 1e-9), E_FR, histtype="step", color=col, ls=ls, lw=2, label=lab)
axs[0].set_yscale("log"); axs[0].set_ylim(0.7, 3000)
axs[0].set_ylabel("selected DSA muons", fontsize=20)
axs[0].axvline(0.1, ls="--", color="gray", lw=1.5)
for x in (0.34, 1):
    axs[1].axvline(x, ls="--", color="gray", lw=1.5)
axs[0].set_xlabel(r"$\Delta R_{\mathrm{outer}}$(DSA, PF)  (last bin: overflow)", fontsize=20)
axs[1].set_xlabel(r"$N_{\mathrm{match}} / N_{\mathrm{segments}}^{\mathrm{DSA}}$", fontsize=20)
L.opaque_legend(axs[0], loc="upper right", fontsize=17)
L.opaque_legend(axs[1], loc="upper center", bbox_to_anchor=(0.6, 1.0), fontsize=17)
fig.canvas.draw(); fig.set_layout_engine("none")
for ax in axs:
    hep.cms.label("Work in progress", ax=ax, data=True, rlabel="2022-2024 data (13.6 TeV)", loc=0, fontsize=15)
P1 = L.save(fig, "run3_miniaod_data_difference")
plt.show()
print("written:", rel(P1))
print(f"{'sample':6s} | {'AOD-level inputs':>16s} | {'rebuilt inputs':>14s} | nearest PF muon outside the five slots (AOD-level / rebuilt)")
for t in L.TEST_DATA:
    print(f"{t:6s} | {NK[(t, 'ref')]:16d} | {NK[(t, 'G2')]:14d} | "
          f"{int(((K.tag == t) & (K.side == 'ref') & ~K.slot_found).sum())} / {int(((K.tag == t) & (K.side == 'G2') & ~K.slot_found).sum())}")
print(f"{'pooled':6s} | {NREF:16d} | {NG2:14d} | overflow of the left panel (ΔR_outer > {E_DRO[-1]}): {OVER['ref']} / {OVER['G2']}")
for s, _, _, lab in SIDES:
    d = K[K.side == s]
    print(f"{lab:26s}: share no segment with that PF muon {int((d.n < 1).sum())}, ΔR_outer > 0.1 {int((d.dro > 0.1).sum())}, fraction < 0.34 {int((d.frac < 0.34).sum())}")
"""),
md(r"""## 4. Figure 2: the two outer directions of good PF muons (data)

**How to read it.** Good PF muons of the four 2022 and 2023 data samples: 2022D and 2023C (development samples, used
while choosing the definition) and 2022F and 2023D (test samples), tagged `Muon_2022D`, `Muon0_2023C`, `T22F` and
`T23D` in the script, read exactly as `../frozen_test/results/discordant_muons/pf_outer_medians.py` reads them. The
notebook imports `pf_outer_medians_nb.py`, a copy of that script in this directory whose only change is to wrap the
loop over the samples in functions (`one(tag)` returns the pT and dR of the muons it counts, `summary()` prints the two closing
lines); the difference is printed below, and the printout of the copy must equal the committed
`pf_outer_medians.txt` line by line. Quantity: ΔR between the rebuilt outer direction (global track propagated from
the vertex) and the AOD-level one (measured outer track), against the PF muon's pT. Per bin, the median (marker) and
the 16% and 84% quantiles (bar); the marker sits at the median pT of the bin, the horizontal bar spans the bin (the
last bin is open above 100 GeV). Dashed line: the requirement ΔR_outer ≤ 0.1."""),
code(r"""ORIG = os.path.join(L.RESULTS, "discordant_muons", "pf_outer_medians.py")
COPY = os.path.join(os.getcwd(), "pf_outer_medians_nb.py")
print("".join(difflib.unified_diff(open(ORIG).readlines(), open(COPY).readlines(), rel(ORIG), "notebooks/pf_outer_medians_nb.py", n=0)))
import pf_outer_medians_nb as PFOM
# the script imports g_vs_ref from the probe area: the same file as the committed evaluation code
assert open(os.path.join(PFOM.F, "g_vs_ref.py"), "rb").read() == open(os.path.join(L.TOOLS, "g_vs_ref.py"), "rb").read()
PF_TAGS = ["Muon_2022D", "T22F", "Muon0_2023C", "T23D"]
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    print(PFOM.HEADER)
    PT, DRO = zip(*[PFOM.one(t) for t in PF_TAGS])
    PFOM.summary()
OUT = buf.getvalue()
print(OUT)
assert OUT.splitlines() == open(os.path.join(L.RESULTS, "discordant_muons", "pf_outer_medians.txt")).read().splitlines()
PT, DRO = np.concatenate(PT), np.concatenate(DRO)
lo, hi = DRO[PT < 10], DRO[PT >= 10]
assert (len(lo), round(float(np.median(lo)), 4), len(hi), round(float(np.median(hi)), 4), len(PT)) == (30740, 0.0604, 107206, 0.0090, 137946)
EDGES = [5, 7, 10, 15, 20, 30, 50, 100, np.inf]
B = []
for a, b in zip(EDGES[:-1], EDGES[1:]):
    m = (PT >= a) & (PT < b)
    q16, q50, q84 = np.quantile(DRO[m], [0.16, 0.5, 0.84])
    B.append(dict(bin=f"{a}-{b}" if np.isfinite(b) else f">{a}", n=int(m.sum()), pt_med=float(np.median(PT[m])), q16=q16, median=q50, q84=q84, lo=a, hi=b))
B = pd.DataFrame(B)
fig, ax = plt.subplots(figsize=(7.5, 6.2), layout="constrained")
xlo = B.pt_med - B.lo; xhi = np.where(np.isfinite(B.hi), B.hi - B.pt_med, 0)
ax.errorbar(B.pt_med, B["median"], yerr=[B["median"] - B.q16, B.q84 - B["median"]], xerr=[xlo, xhi], fmt="o", ms=8, color="black", lw=1.5, capsize=0)
ax.axhline(0.1, ls="--", color="gray", lw=1.5)
ax.set_xscale("log"); ax.set_yscale("log"); L.log_minor(ax, "x"); L.log_minor(ax, "y")
ax.set_xlim(4.5, 300); ax.set_ylim(1e-3, 1)
ax.set_xlabel("PF muon $p_T$ [GeV]"); ax.set_ylabel(r"$\Delta R$(outer directions)")
L.opaque_legend(ax, handles=[Line2D([], [], marker="o", color="black", ms=8), Line2D([], [], ls="--", color="gray")],
                labels=["median, 16-84% quantiles", r"$\Delta R_{\mathrm{outer}} = 0.1$"], loc="upper right", fontsize=15)
fig.canvas.draw(); fig.set_layout_engine("none")
hep.cms.label("Work in progress", ax=ax, data=True, rlabel="2022-2023 data (13.6 TeV)", loc=0, fontsize=16)
P2 = L.save(fig, "run3_miniaod_pf_direction")
plt.show()
print("written:", rel(P2))
print(B[["bin", "n", "pt_med", "q16", "median", "q84"]].round(4).to_string(index=False))
"""),
md(r"""## 5. The check: every number of the text

Every number in the non-comment lines of the `.tex` is extracted (integers with `\,` separators, decimals,
percentages, both sides of ±; $6\times10^{-8}$ counts as one number; the arguments of the reference and label
commands are names, not numbers). Labels that contain digits (run periods, channel names, Run 3, UL18, the CMSSW release, the cτ
of a sample) are recognised first. Each remaining number must either be asserted against a value read from the
file its paragraph's comment names, formatted as the text writes it, or appear in the allow-list of definitions,
with a reason. The paragraph on the stored segment matches is recomputed with `nb_lib.segmatch`, as notebook 08
does. The cell fails if a number has neither, or if an asserted number is missing from its paragraph."""),
code(r"""def paragraphs(tex):
    out = []
    for b in re.split(r"\n\s*\n", tex.strip("\n")):
        txt = " ".join(l for l in b.split("\n") if not l.startswith("%"))
        if txt.strip():
            out.append(txt)
    return out
LABELS = [(r"CMSSW\\_16\\_0\\_10", "label: the CMSSW release"), (r"Run[~ ]3", "label: Run 3"), (r"UL18", "label: the UL18 campaign"),
          (r"\b20\d\d[A-Z]\b", "label: run period"), (r"[24]\$\\mu\$(?:2e)?", "label: channel name"),
          (r"\$c\\tau = \d+\$", "label: cτ of a sample")]
NUM = re.compile(r"(?<![\w.\\])(?:\d+e-\d+|\d+(?:\\,\d{3})+|\d+(?:\.\d+)?)")
def numbers(p):
    p = re.sub(r"\\(?:ref|label)\{[^}]*\}", " ", p)
    labs = []
    for rx, why in LABELS:
        labs += [(m.group(0), why) for m in re.finditer(rx, p)]
        p = re.sub(rx, " ", p)
    p = re.sub(r"\$(\d+)\\times10\^\{-(\d+)\}\$", r" \1e-\2 ", p)
    return NUM.findall(p), labs
PARS = paragraphs(TEX)
def par(key):
    hit = [i for i, p in enumerate(PARS) if key in p]
    assert len(hit) == 1, (key, hit)
    return hit[0]

# --- values read from the sources
S = lambda *p: os.path.join(STUDY, *p)
PROBE_SUM = S("probes", "miniaod_content", "results", "probe_summary.md")
txt = open(PROBE_SUM).read(); txt = txt[txt.index("### B5c."):]; txt = txt[:txt.index("\n###", 5)]
B5C = {m.group(1): (int(m.group(3)), int(m.group(2))) for m in re.finditer(r"^\| (\w+) \| (\d+) \| [^|]+\| [\d.]+ \[[^]]+\] \((\d+)/\d+\) \|", txt, re.M)}
dat = {k: v for k, v in B5C.items() if k.startswith(("2022_data", "2023_data", "2024_data")) and "run383033" not in k}
sim = {k: v for k, v in B5C.items() if k.startswith(("2022_mc", "2023_mc", "2024_mc"))}
dmin, dmax = min(dat.values(), key=lambda v: v[0] / v[1]), max(dat.values(), key=lambda v: v[0] / v[1])
smin, smax = min(sim.values(), key=lambda v: v[0] / v[1]), max(sim.values(), key=lambda v: v[0] / v[1])
ID = {}
for f in ("c2_ctau-1e2mm-MALP-7.md", "c2_ctau-1e3mm-MALP-7.md"):
    rows = re.findall(r"^- (\w+): n=(\d+), equal after float32 cast=(\d+), max rel diff=([\d.e+-]+)", open(S("probes", "dsa_identity_central", "results", f)).read(), re.M)
    assert len(rows) == 11 and all(n == e for _, n, e, _ in rows), f
    assert len({n for _, n, _, _ in rows}) == 1
    ID[f] = (int(rows[0][1]), max(float(x) for *_, x in rows))
mx = max(v[1] for v in ID.values()); man, ex = f"{mx:.0e}".split("e")
LLP = S("probes", "llpnano_2022_2023", "README.md")
m = re.search(r"\(([\d,]+) events, seven LLPNanoAOD files\) every event and every DSA muon \(([\d,]+)\)", open(LLP).read())
llp_ev, llp_mu = int(m.group(1).replace(",", "")), int(m.group(2).replace(",", ""))
CS = os.path.join(L.RESULTS, "discordant_muons", "cause_split.txt")
cs = open(CS).read().split("== slots_T22F_G2.txt")[1].split("==")[0]
m = re.search(r"reference removes, definition keeps: (\d+) \| count only (\d+), direction only (\d+), either (\d+)", cs); cs_b, cs_c, cs_d, cs_e = map(int, m.groups())
m = re.search(r"below 10 GeV in (\d+) of (\d+)", cs); cs_lo = tuple(map(int, m.groups()))
cs_a = int(re.search(r"reference keeps, definition removes: (\d+)", cs).group(1))
PFM = os.path.join(L.RESULTS, "discordant_muons", "pf_outer_medians.txt")
pf = {m.group(1): (int(m.group(2)), float(m.group(3)), float(m.group(4))) for m in re.finditer(r"all tags, (\S+) GeV: n (\d+), median dR ([\d.]+), fraction > 0.1 ([\d.]+)", open(PFM).read())}
assert set(pf) == {"5-10", ">10"}, pf
tc, t22, t23, t24 = (rows_t[k] for k in (("test_coll", "POOLED", "G2"), ("test_data", "T22F", "G2"), ("test_data", "T23D", "G2"), ("test_data", "T24I", "G2")))
tdp, tdpG, t1000, oos = rows_t[("test_data", "POOLED", "G2")], rows_t[("test_data", "POOLED", "G")], rows_t[("test_ttalp", "T1000", "G2")], rows_o[("all", "POOLED", "G2")]
SAMPLE_ROWS = [tc, t1000, t24, t22, t23]
pc = lambda r: 100 * r["agree"] / r["n"]
g3b = {t: L.parse_g3b(rows_t[("test_data", t, "G2")]["g3b"]) for t in ("T22F", "T23D")}
rep = open(REP).read()
tr_dup = re.search(r"P\(removed \| duplicate\) reference (\d+)/(\d+) = .*?, successor (\d+)/(\d+)", rep).groups()
tr_dis = re.search(r"P\(kept \| distinct\) reference (\d+)/(\d+) = .*?, successor (\d+)/(\d+)", rep).groups()
# stored segment matches, as notebook 08 computes them
SM = {t: L.segmatch(t) for t in L.TEST_COLL + L.TEST_DATA + L.DEV_DATA + L.OOS_TAGS}
smc = pd.concat([SM[t] for t in L.TEST_COLL]); smo = pd.concat([SM[t] for t in L.OOS_TAGS])
smd = pd.concat([SM[t] for t in L.TEST_DATA + L.DEV_DATA])
ty = smd.dispMuType.values.astype(int)
gnt = ((ty & 2) > 0) & ~((ty & 4) > 0) & (smd.dispMuIdx.values >= 0)
dis = (smd.keep_ref != smd.keep_rb3own).values
sm_near_rb = sum(int((SM[t].keep_rb3own & SM[t].near_rb3own).sum()) for t in L.TEST_DATA)
sm_near_ref = sum(int((SM[t].keep_ref & SM[t].near_ref).sum()) for t in L.TEST_DATA)
NB08 = "notebooks/08_stored_segment_matches.ipynb (recomputed: nb_lib.segmatch)"

# --- the assertions: (paragraph key, the number as the text writes it, source)
A = []
def add(key, val, src):
    A.append((par(key), val, src))
k = "It keeps their hits only"
for v in (fi(dmin[0]), fi(dmin[1]), f"{100 * dmin[0] / dmin[1]:.1f}", fi(dmax[0]), fi(dmax[1]), f"{100 * dmax[0] / dmax[1]:.1f}",
          fi(smin[0]), fi(smin[1]), f"{100 * smin[0] / smin[1]:.0f}", fi(smax[0]), fi(smax[1]), f"{100 * smax[0] / smax[1]:.0f}"):
    add(k, v, rel(PROBE_SUM) + " (B5c, Run 3 rows without run 383033: smallest and largest fraction)")
for f, (n, _) in ID.items():
    add(k, fi(n), rel(S("probes", "dsa_identity_central", "results", f)) + " (11 columns, n = equal after float32 cast)")
add(k, f"{int(man)}e-{int(ex[1:])}", "derived: largest max rel diff of the two dsa_identity_central results, %.2e, rounded" % mx)
add(k, fi(llp_mu), rel(LLP)); add(k, fi(llp_ev), rel(LLP))
k = "The decisions agree for"
add(k, f"{min(pc(r) for r in SAMPLE_ROWS):.2f}", rel(REP) + " (smallest agreement of the five samples of the table)")
add(k, f"{max(pc(r) for r in SAMPLE_ROWS):.2f}", rel(REP) + " (largest agreement of the five samples of the table)")
add(k, f"{tc['lo']:.2f}", rel(REP) + " (test_coll POOLED successor, lower end)")
for t in ("T22F", "T23D"):
    kk, nn = g3b[t][:2]
    add(k, fi(kk), rel(REP) + f" ({t} G3b)"); add(k, fi(nn), rel(REP) + f" ({t} G3b)"); add(k, f"{100 * kk / nn:.2f}", rel(REP) + f" ({t} G3b)")
add(k, tr_dup[3], rel(REP) + " (truth, pooled)"); add(k, tr_dup[2], rel(REP) + " (truth, pooled, successor)"); add(k, tr_dup[0], rel(REP) + " (truth, pooled, reference)")
add(k, tr_dis[3], rel(REP) + " (truth, pooled)"); add(k, tr_dis[2], rel(REP) + " (truth, pooled, successor)"); add(k, tr_dis[0], rel(REP) + " (truth, pooled, reference)")
assert Y_T["mu4_ref"] == Y_T["mu4_G2"] and Y_T["e2_ref"] == Y_T["e2_G2"]
add(k, str(Y_T["mu4_G2"]), rel(REP) + " (POOLED over 5 files, 4mu)"); add(k, str(Y_T["e2_G2"]), rel(REP) + " (POOLED over 5 files, 2mu2e)")
add(k, fi(oos_events), rel(OOS)); add(k, fi(oos["agree"]), rel(OOS)); add(k, fi(oos["n"]), rel(OOS)); add(k, f"{pc(oos):.2f}", rel(OOS))
k = "In data the rebuilt inputs keep more"
add(k, str(tdp["NX"]), rel(REP) + " (test_data POOLED successor)"); add(k, str(tdp["Nref"]), rel(REP))
add(k, f"{tdp['ratio']:.3f}", rel(REP)); add(k, f"{tdp['ratio_err']:.3f}", rel(REP)); add(k, str(tdpG["NX"]), rel(REP) + " (test_data POOLED frozen G)")
k = "The ratio is $1.055"
add(k, f"{t23['ratio']:.3f}", rel(REP) + " (T23D)"); add(k, f"{t23['ratio_err']:.3f}", rel(REP) + " (T23D)")
add(k, f"{t22['ratio']:.3f}", rel(REP) + " (T22F)"); add(k, f"{t22['ratio_err']:.3f}", rel(REP) + " (T22F)")
add(k, f"{(t22['ratio'] - 1.10) / t22['ratio_err']:.1f}", "derived: (1.119 - 1.10) / 0.024 of the T22F row of " + rel(REP))
add(k, str(t24["Nref"]), rel(REP) + " (T24I, N(ref))")
k = "In 2022F the AOD-level inputs remove"
assert (t22["b"], t22["a"]) == (cs_b, cs_a)
add(k, str(cs_b), rel(CS) + " and " + rel(REP)); add(k, str(cs_a), rel(CS) + " and " + rel(REP))
add(k, str(cs_b - cs_a), "derived: 76 - 14"); add(k, str(t22["NX"] - t22["Nref"]), "derived: 386 - 345 of " + rel(REP))
k = "Substituting the AOD-level values"
assert cs_lo[0] == cs_lo[1] == cs_d
for v in (cs_c, cs_b, cs_d, cs_e):
    add(k, str(v), rel(CS) + " (slots_T22F_G2)")
k = "For good PF muons the two outer directions"
add(k, f"{pf['5-10'][1]:.3f}", rel(PFM)); add(k, f"{pf['>10'][1]:.3f}", rel(PFM)); add(k, fi(pf["5-10"][0]), rel(PFM)); add(k, fi(pf[">10"][0]), rel(PFM))
add(k, f"{100 * pf['5-10'][2]:.0f}", rel(PFM) + " (fraction > 0.1 at 5-10 GeV, in percent)"); add(k, f"{100 * pf['>10'][2]:.1f}", rel(PFM) + " (fraction > 0.1 above 10 GeV, in percent)")
k = "With the inputs the data have"
add(k, fi(SELC["events"]), rel(SEL))
add(k, str(SELC["mu4_ref"]), rel(SEL)); add(k, f"{100 * (SELC['mu4_ref'] - SELC['mu4_G2']) / SELC['mu4_ref']:.1f}", "derived: (686 - 677) / 686")
add(k, str(SELC["mu4_G2"]), rel(SEL)); assert SELC["e2_ref"] == SELC["e2_G2"]; add(k, str(SELC["e2_G2"]), rel(SEL))
k = "Taking $N_{\\mathrm{match}}$ instead"
ka, na = int((smc.keep_ref == smc.keep_rb3own).sum()), len(smc)
ko, no = int((smo.keep_ref == smo.keep_rb3own).sum()), len(smo)
for v in (fi(ka), fi(na), f"{100 * ka / na:.1f}", fi(ko), fi(no), f"{100 * ko / no:.1f}", fi(sm_near_rb), str(sm_near_ref)):
    add(k, v, NB08)
assert sm_near_ref == tdp["Nref"]
k = "A displaced PAT muon that is global but not a tracker muon"
add(k, fi(int((gnt & dis).sum())), NB08 + " (data, global not tracker)"); add(k, fi(int(dis.sum())), NB08 + " (data, all disagreements)")
k = "\\caption{Test of the rebuilt"
YEARS = {str(y) for y in range(2022, 2027)}
for row, srcs in zip(TAB, TABSRC):
    for cell, src in zip(row, srcs):
        for v in numbers(cell)[0]:
            if v in YEARS:
                continue
            A.append((par(k), v, rel(src.split(" + ")[0]) + (" + " + rel(src.split(" + ")[1]) if " + " in src else "") + " (table, section 2)"))
add(k, fi(oos_events), rel(OOS))
k = "figures/run3_miniaod_data_difference.pdf"
add(k, str(NREF), rel(REP) + " and figure 1"); add(k, str(NG2), rel(REP) + " and figure 1")
NOUT = {s: int(((K.side == s) & ~K.slot_found).sum()) for s in ("ref", "G2")}
assert NOUT["ref"] == NOUT["G2"], NOUT
add(k, str(NOUT["ref"]), "figure 1, section 3: nearest good PF muon outside the five slots, the same number with either set of inputs")
k = "figures/run3_miniaod_pf_direction.pdf"
add(k, fi(pf["5-10"][0] + pf[">10"][0]), rel(PFM) + " (5-10 GeV + above 10 GeV)")

# --- definitions and labels
ALLOW = {"0": "N_match = 0: the value given to a PF muon the cut does not compare", "1": "s = 1 and max(1, ...): the window scaling", "3": "window 3s cm", "5": "window 5s cm; 5 GeV, lower edge of the PF pT range",
         "20": "20 GeV of the window scaling", "0.4": "ΔR < 0.4: 'near a good PF muon'", "0.1": "ΔR_outer ≤ 0.1, requirement of the cut",
         "0.34": "fraction requirement of the cut", "1.10": "requirement G3f, at most 1.10", "1.5": "requirement G3f, failed above 1.5",
         "99": "agreement requirement, 99%", "95": "95% interval", "16": "16% quantile", "84": "84% quantile",
         "10": "10 GeV, boundary of the PF pT ranges", "100": "requirement G3f needs N(ref) of at least 100",
         "0.36": "page layout: column width of the table", "0.6": "page layout: figure width",
         **{y: "year" for y in YEARS}}
REPORT, BAD = [], []
for i, p in enumerate(PARS):
    toks, labs = numbers(p)
    exp = {}
    for j, v, src in A:
        if j == i:
            exp[v] = exp[v] + "; " + src if v in exp and src not in exp[v] else exp.get(v, src)
    for v in exp:
        if v not in toks:
            BAD.append((i, v, "asserted value not found in the paragraph"))
    for v in dict.fromkeys(toks):
        if v in exp:
            REPORT.append((i, v, exp[v], "asserted"))
        elif v in ALLOW:
            REPORT.append((i, v, ALLOW[v], "allow-list"))
        else:
            REPORT.append((i, v, "", "NOT COVERED")); BAD.append((i, v, "neither asserted nor allow-listed"))
    for v, why in dict.fromkeys(labs):
        REPORT.append((i, v, why, "label"))
R_ = pd.DataFrame(REPORT, columns=["paragraph", "number", "source / reason", "status"])
R_["number"] = R_["number"].str.replace("\\,", ",", regex=False)
with pd.option_context("display.max_rows", 400, "display.max_colwidth", 140):
    print(R_.to_string(index=False))
print()
print(R_.status.value_counts().to_string())
assert not BAD, BAD
print("all checks passed")
"""),
]

nb = nbf.v4.new_notebook()
nb["cells"] = cells
nb["metadata"]["kernelspec"] = {"name": "sidm_venv", "display_name": "SIDM (LCG_107 Py3.11)", "language": "python"}
out = os.path.join(HERE, "09_an_text.ipynb")
nbf.write(nb, out)
print("wrote", out)
