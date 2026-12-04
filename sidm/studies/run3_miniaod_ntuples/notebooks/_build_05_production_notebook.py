"""Builder of 05_production.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 05_production.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root."""
import os

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
STUDY = os.path.dirname(HERE)
import sys
sys.path.insert(0, HERE)
import nb_lib as KL   # the sample key
CLOSURE_TAGS = ["S1", "s2a", "s2b", "Muon0_2024D", "Muon_2022D", "Muon0_2023C", "TP1", "TA1", "TB1", "TP2", "TA2", "T1000", "T24I",
                "T22F", "T23D", "era_2022", "era_2022EE", "era_2023", "era_2023BPix"]
md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell

_cm = open(os.path.join(STUDY, "cmssw", "README.md")).read()
_i = _cm.index("| kind | era list | global tag | run on |")
KIND_TABLE = _cm[_i:_cm.index("\n\n", _i)]

cells = [
md(r"""# 05. Production: does the production code write what was tested, and what does it cost?

**Questions.** (1) In the test (notebook 03), the rebuilt cross-cleaning columns were computed by offline evaluation
code from the output of a diagnostic build of our producer. Does our producer, set up as it would run in a
production, write the same columns? (2) Apart from the rebuilt columns, how do the ntuples compare with central
NanoAODv15 of the same events? (3) Which settings does the job script use per era? (4) What does a production cost
in CPU, disk and time?

**Background.** Our producer is a CMSSW package (in `cmssw/`) that runs in the same job as the standard NANO step.
The job script `cmssw/make_nano_job.py` writes one configuration per job; its option `--kind` selects a row of a
table that fixes the era and the global tag. With its default `--layout production`, our producer writes the
definition under the standard column names (`DSAMuon_nSegments`, `muonMatch1..5`, `outerEta`, ...), so the
processor reads it without change; this is called the *production output* below. The *offline evaluation code* is
`frozen_test/tools/g2_make.py`: it recomputes the match slots from the distances stored by the diagnostic build,
with the window as a parameter. Section 1 checks that the production output and the offline evaluation code give
the same columns on the same events.

**Terms.**

- *Our configuration*: the standard NANO step plus our producer, as proposed for a production. *EXO flavour*: the
  central EXONanoAOD step (`NANO:@EXO`). *Trigger filter*: a filter in the job that keeps only events passing the
  analysis trigger paths (measured here, but not yet an option of the job script).
- *pT-scaled windows*: the definition of a shared segment proposed in notebook 02 (windows of 3 cm by 5 cm around
  each segment, times max(1, 20 GeV / pT of the DSA muon)).
- *The test* (notebook 03): the comparison of the rebuilt columns with those computed from AOD, on files not used to
  choose the definition, with the definition and the evaluation code committed before those files were read.
  *Development samples*: the samples used while choosing the definition.
"""),
code(r"""import os, sys, re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.getcwd())
import nb_lib as L
L.set_style()
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 80)
README = " ".join(open(os.path.join(L.STUDY, "README.md")).read().split())
MC = os.path.join(L.FROZEN, "maker_closure")
"""),
md(r"""## 1. Does our producer reproduce the offline evaluation code?

`frozen_test/maker_closure/own_closure2.py` compares, event by event, the production output of our producer
(pT-scaled windows) with the columns of the offline evaluation code on the same events: the event lists, the DSA
and PF muon kinematics, the five match slots with their indices, `nSegments`, and the side of 0.1 on which
`dR_outer` falls for every (DSA muon, slot) pair. It stops with status 1 on any difference. There are three logs:
six development samples, the nine test samples (run through the production output after the test), and the four
200-event signal files of the 2022 to 2023BPix eras, made with the settings for our private signal production
(`*_sidmchain`). Two controls must fail: our producer with a window scale of 30 instead of 20, and a sample with
one of its two output files left out.

### How to read the next figure

Left: per sample, the number of DSA muons compared (bars, logarithmic axis; darker: selected DSA muons), with the
number that differ in a slot or in `nSegments` written at the end of each bar. Right: the two controls, which must
show differences: DSA muons that differ (window scale 30) and events found on one side only (one file left out). The
samples are labelled by their tags:

""" + KL.key_markdown(CLOSURE_TAGS) + r"""
"""),
code(r"""def parse_closure(path):
    out, cur = {}, None
    for line in open(path):
        mm = re.match(r"^== (\S+): maker", line)
        if mm:
            cur = mm.group(1); out[cur] = {}; continue
        if cur is None:
            continue
        d = out[cur]
        if (mm := re.match(r"joined (\d+); maker only (\d+); evaluator only (\d+)", line)):
            d["joined"], d["maker_only"], d["eval_only"] = map(int, mm.groups())
        elif (mm := re.match(r"DSA muons (\d+) \(pt > 10 and \|eta\| < 2.4: (\d+)\)", line)):
            d["dsa"], d["dsa_sel"] = map(int, mm.groups())
        elif (mm := re.match(r"slots or nSegments unequal to the successor columns: (\d+) \(selected (\d+)\)", line)):
            d["unequal"], d["unequal_sel"] = map(int, mm.groups())
        elif (mm := re.match(r"dR_outer over (\d+) \(DSA muon, slot\) pairs: on the other side of 0.1 with the maker's directions: (\d+)", line)):
            d["pairs"], d["other_side"] = map(int, mm.groups())
        elif line.startswith("RESULT"):
            d["result"] = line.split(":", 1)[1].strip()
    return out
CL = {k: parse_closure(os.path.join(MC, f"own_closure2_{k}.log")) for k in ("dev", "test", "era")}
CONTROLS = {n: d for n, d in CL["dev"].items() if "control" in n}
SAMPLES = [(k, n, d) for k in ("dev", "test", "era") for n, d in CL[k].items() if "control" not in n]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(18, 10), width_ratios=[1.8, 1.2], layout="constrained")
ys = np.arange(len(SAMPLES))[::-1]
col = {"dev": "#1f77b4", "test": "#d62728", "era": "#2ca02c"}
for y, (k, n, d) in zip(ys, SAMPLES):
    a1.barh(y, d["dsa"], color=col[k], alpha=0.45)
    a1.barh(y, d["dsa_sel"], color=col[k])
    a1.text(d["dsa"] * 1.15, y, f"{d['unequal']} differ", va="center", fontsize=15)
a1.set_yticks(ys, [n for _, n, _ in SAMPLES], fontsize=17)
a1.set_xscale("log"); L.log_minor(a1, "x"); a1.set_xlim(50, 3e6)   # every sample's selected (darker) segment on the axis
a1.set_xlabel("DSA muons compared (darker: selected)")
a1.legend(handles=[Line2D([], [], color=col[k], lw=10, label=lab) for k, lab in
                   (("dev", "development samples"), ("test", "test samples, after the test"), ("era", "2022-23 era signal files"))],
          loc="lower right", fontsize=15)
cn = list(CONTROLS)
vals = [CONTROLS[cn[0]]["unequal"], CONTROLS[cn[1]]["eval_only"]]
a2.bar([0, 1], vals, color="#7f7f7f")
for x, v in zip([0, 1], vals):
    a2.text(x, v * 1.05, f"{v:,}", ha="center", fontsize=15)
a2.set_xticks([0, 1], ["window scale 30:\nDSA muons differing", "one file left out:\nevents on one side only"], fontsize=14)
a2.set_ylim(0, max(vals) * 1.25)
a2.set_ylabel("differences found by the comparison")
L.labels([a1, a2], data=True, fontsize=18)
L.save(fig, "nb05_closure")
plt.show()
for k in ("dev", "test", "era"):
    ds = [d for n, d in CL[k].items() if "control" not in n]
    print(f"{k}: samples {len(ds)}, events joined {sum(d['joined'] for d in ds):,}, DSA muons {sum(d['dsa'] for d in ds):,}, "
          f"differing in a slot or nSegments {sum(d['unequal'] for d in ds)}, (DSA muon, slot) pairs {sum(d['pairs'] for d in ds):,}, "
          f"on the other side of 0.1 {sum(d['other_side'] for d in ds)}, results {sorted(set(d['result'] for d in ds))}")
for n, d in CONTROLS.items():
    print(f"control {n}: {d['result']}; unequal {d['unequal']} (selected {d['unequal_sel']}), evaluator-only events {d['eval_only']}")
"""),
md(r"""**What it shows.** No DSA muon of any of the 19 samples differs between the production output and the offline
evaluation code in a match slot or in `nSegments`, and no (DSA muon, slot) pair lies on the other side of 0.1 in
`dR_outer`: 182,643 DSA muons of six development samples, 269,422 of the nine test samples (88,120 events) and 3,326
of the four era files (printout). Both controls end "NOT equal", as they must: with a window scale of 30, 1,257 DSA
muons differ (207 of them selected); with one file left out, 11,032 events are found on one side only. The
production code therefore writes the definition that was tested.

The offline evaluation code recomputes only the match slots. Its `nSegments` and its outer directions are copied
from the diagnostic build of our producer (commit d8734740); for these two quantities the check compares two builds
of the same code. Both builds are recorded: the source files of each build area equal those of its commit
(`frozen_test/build/build_snapshot_*.txt`, checked in the last cell).

## 2. The ntuples against central NanoAODv15 of the same events

Everything in the ntuples that our producer does not write comes from the standard NANO step of CMSSW_16_0_10. For
each of the four 2022-23 simulation campaigns, one DYto2Mu MiniAODv4 file was run through the job script (with the
`*_central` settings) and compared branch by branch with the central NanoAODv15 of the same events
(`validation/records/`, `validation/branch_diff.py`). Central NanoAODv15 has no DSA table and no
`Muon_outerEta/Phi`, so those are not compared.

### How to read the next figure

Left: per campaign, the branches present in both files that are equal (grey) and unequal (red). Right: the
unequal branches by collection (prefix), per campaign; a cell is empty when that collection has no unequal branch.
"""),
code(r"""def parse_diff(path):
    t = open(path).read()
    mm = re.search(r"branches in common (\d+): equal (\d+), unequal (\d+)", t)
    rows = {}
    for line in t[t.index("prefix                       common"):].splitlines()[1:]:
        m2 = re.match(r"^(\S+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\S+)", line)
        if m2:
            rows[m2.group(1)] = (int(m2.group(2)), int(m2.group(3)), int(m2.group(4)))
    ev = re.search(r"events: a (\d+), b (\d+), common (\d+)", t)
    return dict(common=int(mm.group(1)), equal=int(mm.group(2)), unequal=int(mm.group(3)), prefixes=rows, events=int(ev.group(3)))
REC = os.path.join(L.STUDY, "validation", "records")
CAMP = ["2022", "2022EE", "2023", "2023BPix"]
DY = {c: parse_diff(os.path.join(REC, f"DY{c}MiniAODv4_vs_central_NanoAODv15.txt")) for c in CAMP}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(18, 9), width_ratios=[1, 1.6], layout="constrained")
xs = np.arange(len(CAMP))
a1.bar(xs, [DY[c]["equal"] for c in CAMP], color="#bdbdbd", label="equal")
a1.bar(xs, [DY[c]["unequal"] for c in CAMP], bottom=[DY[c]["equal"] for c in CAMP], color="#d62728", label="unequal")
for x, c in zip(xs, CAMP):
    a1.text(x, DY[c]["common"] + 20, f"{DY[c]['unequal']} of\n{DY[c]['common']:,}", ha="center", fontsize=14)
a1.set_xticks(xs, [f"DYto2Mu\n{c}" for c in CAMP], fontsize=15)
a1.set_ylim(0, 2600); a1.set_ylabel("branches in both files")
L.opaque_legend(a1, loc="upper center", fontsize=16, ncols=2)
pref = sorted({p for c in CAMP for p, v in DY[c]["prefixes"].items() if v[2] > 0})
M = np.array([[DY[c]["prefixes"].get(p, (0, 0, 0))[2] for c in CAMP] for p in pref])
a2.imshow(np.where(M > 0, M, np.nan), aspect="auto", cmap="Reds", vmin=0, vmax=M.max() * 1.3)
for i, p in enumerate(pref):
    for j, c in enumerate(CAMP):
        if M[i, j]:
            a2.text(j, i, str(M[i, j]), ha="center", va="center", fontsize=13)
a2.set_yticks(range(len(pref)), pref, fontsize=13); a2.set_xticks(range(len(CAMP)), CAMP, fontsize=15)
a2.set_xlabel("campaign (cells: unequal branches per collection)", fontsize=18)
L.labels([a1, a2], data=False)
L.save(fig, "nb05_vs_central_nanoaodv15")
plt.show()
for c in CAMP:
    d = DY[c]
    print(f"{c}: events {d['events']}, branches in common {d['common']}, equal {d['equal']}, unequal {d['unequal']}; Muon: {d['prefixes'].get('Muon')}")
"""),
md(r"""**What it shows.** 24 to 40 of 1,885 to 2,022 shared branches differ per campaign. They are jet quantities
(ParticleNet and other tagger outputs, areas and masses of up to 5% of the jets), tau scores in two of the files, a
generator photon mass and two generator-level collections whose multiplicities differ (`GenProton`,
`TrackGenJetAK4`); the release is newer than that of the central production (study README, section 5). The
`Muon` collection, which the analysis reads, has 77 shared branches, all equal in 2022 and 2022EE; in 2023 and
2023BPix one branch each differs, in one value of `Muon_pnScore_prompt` (2023) and four of `Muon_pnScore_tau`
(2023BPix), by less than 1e-37 according to the README (printout: the `Muon` row as branches in common, equal,
unequal).

## 3. Settings per era and the data global tag

The job script takes the era and the global tag from its table `KINDS`, selected with the option `--kind`, which has
no default. Quoted from `cmssw/README.md` (the last cell checks it against `KINDS` in `make_nano_job.py`):

""" + KIND_TABLE + r"""

For 2022-23 data the test ran with the release's default tag `150X_dataRun3_v8`; the `data2022` and `data2023`
settings now name `150X_dataRun3_v5`, the tag of central NanoAODv15. The two tags differ in two jet-correction
records only, and the two data test samples made with either tag are equal in every branch:
"""),
code(r"""KM = open(os.path.join(L.STUDY, "cmssw", "make_nano_job.py")).read()
KINDS = dict((k, (e, g, d)) for k, e, g, d in re.findall(r'"(\w+)": \("([^"]+)", "([^"]+)", "(\w+)"\)', KM))
for k, (e, g, d) in KINDS.items():
    print(f"{k:22s} {d:5s} era {e:30s} global tag {g}")
TAGS = {t: parse_diff(os.path.join(REC, f"{t}_tag_v8_vs_v5_branches.txt")) for t in ("T22F", "T23D")}
for t, d in TAGS.items():
    print(f"{t} made with 150X_dataRun3_v8 and with 150X_dataRun3_v5: {d['events']:,} events, branches in common {d['common']:,}, equal {d['equal']:,}, unequal {d['unequal']}")
cd = open(os.path.join(REC, "conddb_diff_150X_dataRun3_v5_v8.txt")).read()
print("records that differ between the two tags (conddb diff):", sorted(set(re.findall(r"(JetCorrectionsRecord)\s+(\w+)", cd))))
"""),
md(r"""## 4. Cost per event and size per event

### How to read the next figure

Left: CPU per event on one thread, initialisation excluded, per input file, for the standard NANO step, our
configuration (the standard NANO step plus our producer) and our configuration with a trigger filter on the four
analysis paths, from the per-job table of `probes/production_cost/README.md` (logarithmic axis). The EXO flavour on
the 2024 data file is drawn for comparison. Right: bytes per event of AOD and of the MiniAOD made from it, for four
datasets (`probes/aod_location/README.md`), with the 2.4 kB per data event of our ntuples.
"""),
code(r"""pc = open(os.path.join(L.STUDY, "probes", "production_cost", "README.md")).read()
blk = pc[pc.index("| input (events read) | `std` |"):]
COST = {}
for line in blk.splitlines()[2:]:
    if not line.startswith("|"):
        break
    c = [x.strip() for x in line.strip("|").split("|")]
    name = re.match(r"`([^`]+)`", c[0]).group(1)
    f = lambda s: float(re.match(r"`?\w*`?:?\s*([\d.]+)", s).group(1)) if re.match(r"`?\w*`?:?\s*([\d.]+)", s) else None
    COST[name] = dict(std=f(c[1]) if c[1] else None, lean=f(c[2]) if c[2] else None, trigC=f(c[3]) if c[3] else None)
exo = [float(v) for v in re.findall(r"([\d.]+)", blk[blk.index("`exo`:"):].splitlines()[0].split("`exo`:")[1])]
INPUTS = [("d24", "2024 data"), ("tt24", "2024 TTto2L2Nu"), ("qcd24", "2024 QCD\nMuEnriched"), ("sig24", "2024 SIDM\nsignal"),
          ("data22", "2022D data"), ("data23", "2023C data"), ("tt23", "2023 TTto2L2Nu")]
aod = open(os.path.join(L.STUDY, "probes", "aod_location", "README.md")).read()
SZ = re.findall(r"\| `?([^|`]+?)`?[^|]*\| (\d+) \| (\d+) \| ([\d.]+) \| ([\d.]+) \|", aod[aod.index("## Size per event"):])
lean_bytes = int(re.search(r"([\d,]+) bytes per written lean event", " ".join(pc.split())).group(1).replace(",", ""))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(18, 8.5), width_ratios=[1.6, 1], layout="constrained")
xs = np.arange(len(INPUTS))
for off, key, colr, lab in ((-0.27, "std", "#bdbdbd", "standard NANO"), (0, "lean", "#2ca02c", "our configuration (proposed)"), (0.27, "trigC", "#9ecae1", "our configuration + trigger filter")):
    v = [COST[i][key] if COST[i][key] is not None else np.nan for i, _ in INPUTS]
    a1.bar(xs + off, v, 0.26, color=colr, label=lab)
a1.plot([0.0], [np.mean(exo)], "*", color="#fd8d3c", ms=22, label=f"EXO flavour on the same file ({min(exo):.2f}-{max(exo):.2f} s)")
a1.set_yscale("log"); L.log_minor(a1); a1.set_ylim(3e-3, 3)
a1.set_xticks(xs, [lab for _, lab in INPUTS], fontsize=13)
a1.set_ylabel("CPU per event [s]"); a1.legend(loc="upper left", fontsize=14, ncols=2)
names = ["2022F data", "2024F data", "QCD 2022EE", "TTto2L2Nu 2024"]
for i, (_, a, m, r, tb) in enumerate(SZ):
    a2.bar(i - 0.18, int(a), 0.35, color="#969696", label="AOD" if i == 0 else None)
    a2.bar(i + 0.18, int(m), 0.35, color="#6baed6", label="MiniAOD" if i == 0 else None)
a2.axhline(lean_bytes / 1000, ls="--", color="#2ca02c", label=f"our ntuples, 2024 data ({lean_bytes / 1000:.1f} kB)")
a2.set_xticks(range(4), [n.replace(" ", "\n") for n in names], fontsize=13)
a2.set_ylabel("size per event [kB]"); a2.set_yscale("log"); L.log_minor(a2); a2.set_ylim(1, 3000)
a2.legend(loc="upper left", fontsize=14)
L.labels([a1, a2], data=True)
L.save(fig, "nb05_cost_size")
plt.show()
for i, lab in INPUTS:
    print(f"{i:7s} {lab.replace(chr(10), ' '):22s} std {COST[i]['std']}  lean {COST[i]['lean']}  lean+filter {COST[i]['trigC']}")
print("EXO flavour on d24:", exo, "| lean bytes per written 2024 data event:", lean_bytes)
"""),
md(r"""**What it shows.** On 2024 inputs our configuration costs little more than the standard NANO step (0.0304
against 0.0261 s on the data file, 0.0533 against 0.0513 s on TTto2L2Nu), and about 33 times less than the EXO
flavour on the same file. The 2022 and 2023 inputs (22Sep2023 MiniAOD) cost four to five times more, 0.123 to
0.221 s, because the era modifier needed to read them in this release (`run3_nanoAOD_pre142X`) runs PUPPI, the jet
clustering and the taggers again (study README, section 4). A trigger filter divides the cost by 4 to 11 on data
and background, since our producer's tables are made only for the events kept; on signal, where most events pass,
it saves little. Our ntuples take 2.4 kB per data event, 20 to 25 times less than the data MiniAOD (53 and 59 kB)
and 160 to 190 times less than AOD (392 and 452 kB).

## 5. What a production costs

### How to read the next figure

Days of a production at 500 condor slots (bars) for the scenarios of `probes/production_cost/results/sizing.md`,
with the requirement set before the measurement: met within about two weeks (dashed line, 14 days), failed beyond
two months (dotted line, 61 days). The CPU-hours and output size are written on each bar. The days assume 500
slots held throughout, a wall-clock to CPU ratio of 1.10 and 120 s of overhead per job (study README, section 4).
"""),
code(r"""sz = open(os.path.join(L.STUDY, "probes", "production_cost", "results", "sizing.md")).read()
SING, COMB = {}, {}
for line in sz.splitlines():
    c = [x.strip() for x in line.strip("|").split("|")]
    if len(c) == 13 and c[0] not in ("sample", "---"):
        SING[(c[0], c[1])] = dict(cpuh=int(c[6].replace(",", "")), tb=float(c[7]), days=float(c[8]))
    elif len(c) == 10 and c[0] not in ("combined (gate quantity)", "---"):
        COMB[(c[0], c[1])] = dict(cpuh=int(c[2].replace(",", "")), tb=float(c[3]), days=float(c[5]))
d24 = SING[("2024 muon data", "(b) lean, unfiltered")]
SCEN = [("2024 muon data,\nunfiltered", d24),
        ("2024 data + background,\nunfiltered", COMB[("2024 data + 2024 background simulation", "data (b) lean, unfiltered ; simulation (b) lean, unfiltered")]),
        ("2024 data + background,\nfilter on 4 paths", COMB[("2024 data + 2024 background simulation", "data (c) lean + filter 4 paths ; simulation (c) lean + filter 4 paths + weights path")]),
        ("2024 data + background,\nfilter HLT_DoubleL2Mu*", COMB[("2024 data + 2024 background simulation", "data (d) lean + filter HLT_DoubleL2Mu* ; simulation (d) lean + filter HLT_DoubleL2Mu* + weights path")]),
        ("Run 3 data + background,\nfilter on 4 paths", COMB[("Run 3 data + Run 3 background simulation", "data (c) lean + filter 4 paths ; simulation (c) lean + filter 4 paths + weights path")]),
        ("Run 3 data + background,\nunfiltered", COMB[("Run 3 data + Run 3 background simulation", "data (b) lean, unfiltered ; simulation (b) lean, unfiltered")])]
fig, ax = plt.subplots(figsize=(16, 9), layout="constrained")
for i, (lab, s) in enumerate(SCEN):
    ax.bar(i, s["days"], color="#6baed6")
    ax.text(i, s["days"] + 1.0, f"{s['days']:g} d\n{s['cpuh']:,} CPU-h\n{s['tb']:g} TB", ha="center", va="bottom", fontsize=13,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.9), zorder=5)
ax.axhline(14, ls="--", color="green"); ax.axhline(61, ls=":", color="red")
ax.set_xticks(range(len(SCEN)), [s[0] for s in SCEN], fontsize=13)
ax.set_ylabel("days at 500 slots"); ax.set_ylim(0, 85)
ax.legend(handles=[Line2D([], [], ls="--", color="green", label="met: within about two weeks"),
                   Line2D([], [], ls=":", color="red", label="failed: beyond two months")], loc="upper left", fontsize=16)
L.save(fig, "nb05_production_days")   # a projection, no measurement: no CMS label
plt.show()
for lab, s in SCEN:
    print(f"{lab.replace(chr(10), ' '):55s} {s['cpuh']:>8,} CPU-hours, {s['tb']:6.2f} TB, {s['days']:5.1f} days at 500 slots")
DY_CPUH, DY_TB = 3300, 1.3   # the README's DYto2Mu increment for the filtered 2024 production
c4, cd = SCEN[2][1], SCEN[3][1]
print(f"filtered 2024 production with the DYto2Mu increment: {c4['cpuh'] + DY_CPUH:,} to {cd['cpuh'] + DY_CPUH:,} CPU-hours, "
      f"{c4['tb'] + DY_TB:.1f} to {cd['tb'] + DY_TB:.1f} TB")
"""),
md(r"""**What it shows.** All 2024 muon data, unfiltered, take 30,205 CPU-hours: 2.9 days at 500 slots and 8.06 TB of
output (the number quoted in section 7 of the study README). The 2024 data and background simulation together take
165,626 CPU-hours unfiltered (16.1 days, between the two lines of the requirement) and 40,692 to 43,008 with a
trigger filter on both (4.6 to 4.8 days). The README adds about 3,300 CPU-hours and 1.3 TB for the DYto2Mu samples,
which pass the filter more often than the TTto2L2Nu used for every background sample: 44,000 to 46,000 CPU-hours and
6.1 to 6.8 TB in total. All of Run 3 unfiltered (58.5 days) is close to the failure line; with the filter it takes
about 10 to 11 days. The read rate was not measured, and it can limit a production where the CPU does not: reading
the 997 TB of 2024 input once takes 11.5 days at 1 GB/s.

What a filter needs before it can be used is listed in the study README (section 4): it is not yet an option of the
job script, and on simulation the processor would have to take the generator-weight sum from the Runs tree.

## Checks against the committed files

- `frozen_test/maker_closure/own_closure2_{dev,test,era}.log` against the study README and `frozen_test/README.md`
  (182,643; 269,422 and 88,120 events; 555,858 pairs; 3,326, 800 events and 11,116 pairs; the two controls).
- `frozen_test/build/build_snapshot_{diag,frozen}.txt`: every source file of the two build areas has the checksum of
  its commit.
- `validation/records/DY*_vs_central_NanoAODv15.txt` against the table of the study README, section 5, and the
  `Muon` statements; `T22F_tag_v8_vs_v5_branches.txt`, `T23D_...` (1,853 and 1,934 branches, all equal).
- The table of `--kind` values quoted from `cmssw/README.md` against `KINDS` in `cmssw/make_nano_job.py`.
- `probes/production_cost/README.md` (per-job CPU, bytes per event), `probes/aod_location/README.md` (sizes),
  `results/sizing.md` (scenarios) against the statements of sections 4 and 7 of the study README.
"""),
code(r"""ft = " ".join(open(os.path.join(L.FROZEN, "README.md")).read().split())
dev = [d for n, d in CL["dev"].items() if "control" not in n]; tst = list(CL["test"].values()); era = list(CL["era"].values())
assert all(d["result"] == "equal" and d["unequal"] == 0 and d["other_side"] == 0 and d["maker_only"] == d["eval_only"] == 0 for d in dev + tst + era)
assert (len(dev), sum(d["dsa"] for d in dev)) == (6, 182643) and "none of 182,643 DSA muons" in ft
assert (len(tst), sum(d["joined"] for d in tst), sum(d["dsa"] for d in tst), sum(d["pairs"] for d in tst)) == (9, 88120, 269422, 555858)
assert "88,120 events, all joined, 269,422 DSA muons" in ft and "none of 555,858 (DSA muon, slot) pairs" in ft
assert (len(era), sum(d["joined"] for d in era), sum(d["dsa"] for d in era), sum(d["pairs"] for d in era)) == (4, 800, 3326, 11116)
assert "800 events, all joined, 3,326 DSA muons" in ft and "none of 11,116 pairs" in ft
c30, c1 = CONTROLS["Muon_2022D_control_window_scale_30"], CONTROLS["Muon_2022D_control_one_file_left_out"]
assert c30["result"].startswith("NOT equal") and (c30["unequal"], c30["unequal_sel"]) == (1257, 207) and "1,257 muons differ, 207 of them selected" in ft
assert c1["result"].startswith("NOT equal") and c1["eval_only"] == 11032 and "(11,032 events missing)" in ft
assert "none of 269,422 of the nine test samples (88,120 events)" in README
for f in ("build_snapshot_diag.txt", "build_snapshot_frozen.txt"):
    rows = [l.split() for l in open(os.path.join(L.FROZEN, "build", f)) if re.match(r"^[0-9a-f]{32} [0-9a-f]{32} ", l)]
    assert rows and all(r[0] == r[1] for r in rows), f
print("closure logs, controls and build snapshots: as stated in the READMEs")
want = {"2022": (743, 2022, 1985, 37), "2022EE": (2000, 1885, 1859, 26), "2023": (2000, 1968, 1944, 24), "2023BPix": (2000, 1968, 1928, 40)}
for c in CAMP:
    d = DY[c]
    assert (d["events"], d["common"], d["equal"], d["unequal"]) == want[c], c
    assert f"| `mc{c}_central` | {want[c][0]:,} | {want[c][1]:,} | {want[c][2]:,} | {want[c][3]} |" in README, c
assert DY["2022"]["prefixes"]["Muon"] == (77, 77, 0) and DY["2022EE"]["prefixes"]["Muon"] == (77, 77, 0)
assert DY["2023"]["prefixes"]["Muon"][2] == 1 and DY["2023BPix"]["prefixes"]["Muon"][2] == 1   # one branch each
mu = {c: re.search(r"^Muon\s.*$", open(os.path.join(REC, f"DY{c}MiniAODv4_vs_central_NanoAODv15.txt")).read(), re.M).group(0) for c in ("2023", "2023BPix")}
assert "Muon_pnScore_prompt (1)" in mu["2023"] and "Muon_pnScore_tau (4)" in mu["2023BPix"]   # unequal values per branch
assert "one value of `Muon_pnScore_prompt` (2023) and four of `Muon_pnScore_tau` (2023BPix) differ" in README
assert "The 77 shared `Muon` branches are equal in 2022 and 2022EE" in README
assert (TAGS["T22F"]["common"], TAGS["T22F"]["unequal"], TAGS["T23D"]["common"], TAGS["T23D"]["unequal"]) == (1853, 0, 1934, 0)
assert "equal in every branch (1,853 and 1,934 branches)" in README
print("central NanoAODv15 comparisons and the two data tags: as in the study README, section 5")
cmtable = open(os.path.join(L.STUDY, "cmssw", "README.md")).read()
for line in cmtable[cmtable.index("| kind | era list | global tag | run on |"):].splitlines()[2:]:
    if not line.startswith("|"):
        break
    c = [x.strip() for x in line.strip("|").split("|")]
    kinds = [k.strip("` ") for k in c[0].split("/")]
    tags = [t.strip("` ") for t in c[2].split("/")]
    for k, t in zip(kinds, tags):
        if k not in KINDS:
            continue
        era_ok = KINDS[k][0] == c[1].strip("`")
        tag_ok = KINDS[k][1] == t or t.startswith("...") and KINDS[k][1].endswith(t.lstrip("."))
        assert era_ok and tag_ok, (k, c, KINDS[k])
assert len(KINDS) == 12
print("kinds table of cmssw/README.md: era and global tag equal to make_nano_job.py for every kind it names")
assert (COST["d24"]["lean"], COST["d24"]["std"], COST["d24"]["trigC"]) == (0.0304, 0.0261, 0.0063) and exo == [0.9896, 1.0371, 1.0042]
assert (COST["tt24"]["lean"], COST["tt24"]["std"]) == (0.0533, 0.0513) and COST["data22"]["lean"] == 0.1230 and COST["data23"]["lean"] == 0.1427
assert "| 2024 data (two files, 20,000 and 10,000 events) | 0.026, 0.020 s | 0.030, 0.025 s |" in README
assert "| 2022D and 2023C data, 22Sep2023 MiniAOD | | 0.123, 0.143 s |" in README
assert lean_bytes == 2377 and "Our output is 2.4 kB per data event" in README
assert [(int(a), int(m)) for _, a, m, r, _ in SZ] == [(392, 53), (452, 59), (408, 58), (491, 84)]
assert (d24["cpuh"], d24["days"], d24["tb"]) == (30205, 2.9, 8.06)
assert "all 2024 muon data unfiltered take 30,000 CPU-hours (2.9 days, 8 TB)" in README and "unfiltered 2024 data take 2.9 days at 500 slots" in README
s = [x[1] for x in SCEN]
assert (s[1]["cpuh"], s[1]["days"]) == (165626, 16.1) and "166,000 CPU-hours unfiltered (16 days)" in README
assert (s[2]["cpuh"], s[3]["cpuh"], s[2]["tb"], s[3]["tb"]) == (40692, 43008, 4.80, 5.54)
assert round((s[2]["cpuh"] + DY_CPUH) / 1000) == 44 and round((s[3]["cpuh"] + DY_CPUH) / 1000) == 46 and "44,000 to 46,000 with a trigger filter on both (about 5 days, 6.1 to 6.8 TB)" in README
assert round(s[2]["tb"] + DY_TB, 1) == 6.1 and round(s[3]["tb"] + DY_TB, 1) == 6.8 and "adds about 3,300 CPU-hours and 1.3 TB" in README
assert (s[4]["cpuh"], s[5]["days"]) == (96615, 58.5) and "97,000 to 107,000 CPU-hours" in README
assert "takes 11.5 days at 1 GB/s" in README
print("cost, size and production numbers: as in probes/production_cost/, probes/aod_location/, sizing.md and the study README")
print("all checks passed")
"""),
]

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "05_production.ipynb")
nbf.write(nb, out)
print("wrote", out)
