"""Builder of 10_exonanoaod_nsegments.ipynb: writes the notebook (unexecuted). Execute with
    jupyter nbconvert --to notebook --execute --inplace 10_exonanoaod_nsegments.ipynb
with the sidm_venv kernel and PYTHONPATH set to the repository root.

The numbers of the text are read here from the committed results of probes/exonano_nsegments/ and from the
per-muon tables it wrote (copies listed in inputs.txt); the last cell of the notebook recomputes them."""
import json
import os
import re
import sys

import nbformat as nbf
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import nb_lib as KL

OUT = os.path.join(KL.PROBE_OUT, "exonano_nsegments")   # copies of the probe's committed files, and its per-muon tables
po = lambda rel: KL.probe_output("exonano_nsegments/" + rel)
SUM = pd.read_csv(po("results/central_summary.csv")[1])
CHK = json.loads(po("results/rerun_checks.json")[0])
QDATE = re.search(r"run (\d{4}-\d{2}-\d{2})T", po("das/queries.txt")[0]).group(1)
SCAN = po("results/release_scan.txt")[0]
# the parser of release_scan.txt, also written into the notebook
SCAN_ROWS = r'''def scan_rows(scan):
    # release_scan.txt: one row per release with the file, then cms-sw/cmssw master, then the control (the patched
    # CMSSW_16_0_10 file); each row "source | md5 | what the two counters count | verdict | architectures"
    rows = [l.split(" | ") for l in scan.splitlines() if l and not l.startswith("#")]
    rel = [r for r in rows if r[0].startswith("CMSSW_")]
    master = [r for r in rows if r[0].startswith("cms-sw/cmssw master")]
    ctrl = [r for r in rows if r[0].startswith("control:")]
    assert len(rows) == len(rel) + 2 and len(master) == len(ctrl) == 1 and all(len(r) == 5 for r in rows)
    assert len(rel) == int(re.search(r"the file is in (\d+) releases", scan).group(1))
    assert all(r[2:4] == ["nHitsDT counts DT; nHitsCSC counts DT", "BUG"] for r in rel + master)
    assert ctrl[0][2:4] == ["nHitsDT counts DT; nHitsCSC counts CSC", "OK"]
    assert len({r[1] for r in rel + master}) == 1   # one and the same file everywhere
    when = re.search(r"scanned (\d{4}-\d{2}-\d{2})T(\d{2}:\d{2})Z", scan)
    return rows, dict(n_rel=len(rel), n_dirs=int(re.search(r"(\d+) release directories", scan).group(1)),
                      md5=rel[0][1], first=rel[0][0], last=rel[-1][0], patch=[r[0] for r in rel if "_patch" in r[0]],
                      scanned=f"{when.group(1)} {when.group(2)} UTC")
'''
exec(SCAN_ROWS)
SCN = scan_rows(SCAN)[1]
and_join = lambda xs: xs[0] if len(xs) == 1 else ", ".join(xs[:-1]) + " and " + xs[-1]
PATCHES = (f", the patch release{'s' if len(SCN['patch']) > 1 else ''} {and_join(SCN['patch'])} among them"
           if SCN["patch"] else "")
NUMW = {1: "one", 2: "two", 3: "three", 4: "four"}
PATCH_NOTE = (f", {NUMW.get(len(SCN['patch']), str(len(SCN['patch'])))} of them patch release"
              f"{'s' if len(SCN['patch']) > 1 else ''}" if SCN["patch"] else "")

# --- the central files
COLS = ["eta", "nSegments", "nDTSegments", "nCSCSegments", "trkNumDTHits", "trkNumCSCHits", "muonMatch1",
        "muonDTMatch1", "muonCSCMatch1"]
CEN = {t: pd.read_parquet(os.path.join(OUT, "central", f"{t}.parquet"), columns=COLS) for t in SUM.tag}
RUN3 = [t for t in SUM.tag if not t.startswith("UL18")]
C = pd.concat([CEN[t] for t in RUN3], ignore_index=True)   # the Run 3 datasets pooled: the figures of section 2
CA = pd.concat(list(CEN.values()), ignore_index=True)        # all datasets
ae = C.eta.abs()
nohit = (C.trkNumDTHits == 0) & (C.trkNumCSCHits == 0)
REG = {"barrel": ae < 0.9, "overlap": (ae >= 0.9) & (ae < 1.2), "endcap": (ae >= 1.2) & (ae < 2.4), "forward": ae >= 2.4}
reg = {k: dict(n=int(m.sum()), csc=int((m & (C.trkNumCSCHits > 0)).sum()), zero=int((m & (C.nSegments == 0)).sum()),
               zero_csc=int((m & (C.nSegments == 0) & (C.trkNumCSCHits > 0)).sum()), nohit=int((m & nohit).sum()))
       for k, m in REG.items()}
# the DSA muons stored with nSegments = 0 and without CSC hits are those with no DT and no CSC hit: 0 is right for them
assert ((C.nSegments == 0) & (C.trkNumCSCHits == 0)).equals(nohit) and (C.nSegments[nohit] == 0).all()
# and those stored with nSegments = 0 and with CSC hits are exactly those with CSC hits and no DT hit
assert ((C.nSegments == 0) & (C.trkNumCSCHits > 0)).equals((C.trkNumCSCHits > 0) & (C.trkNumDTHits == 0))
wc = int((CA.muonMatch1 > CA.nDTSegments + np.ceil(CA.trkNumCSCHits / 6)).sum())
n_ev = int(SUM.events_read.max())   # read_central.py reads the first 5,000 events of each file, or all if fewer
tot = SUM[["events_read", "dsa_muons", "csc_eq_dt", "nseg_eq_2dt", "trk_csc_hits_gt0", "trk_csc_hits_gt0_and_ncsc_eq0",
           "csc_match_gt_ncsc", "match_gt_nseg", "dt_match_gt_ndt"]].sum().astype(int)
assert tot.csc_eq_dt == tot.nseg_eq_2dt == tot.dsa_muons and tot.dt_match_gt_ndt == 0 and SUM.error.isna().all()
n1610 = int((SUM.release == "CMSSW_16_0_10").sum())
pct = lambda a, b: f"{100 * a / b:.1f}"

# --- the rerun
c1, c2 = CHK["check1_asis_vs_central"], CHK["check2_fixed_vs_asis"]
c3, c4 = CHK["check3_fixed_match_le_segments"], CHK["check4_fixed_nCSCSegments_vs_ceil_trkNumCSCHits_over_6"]
c5 = CHK["check5_workaround_vs_fixed_nSegments"]
assert c1["pass"] and c2["pass"] and c3["pass"]
R = pd.read_parquet(os.path.join(OUT, "rerun", "dsamuon_central_asis_fixed.parquet"))
ndt, ncsc = R.nDTSegments_fixed, R.nCSCSegments_fixed
CAT = {"DT only": (ndt > 0) & (ncsc == 0), "CSC only": (ndt == 0) & (ncsc > 0), "DT and CSC": (ndt > 0) & (ncsc > 0),
       "none": (ndt == 0) & (ncsc == 0)}
cat = {k: dict(n=int(m.sum()), right=int((m & (R.nSegments_central == R.nSegments_fixed)).sum()))
       for k, m in CAT.items()}
right_all = int((R.nSegments_central == R.nSegments_fixed).sum())
# with the fix, the DSA muons with no segment are those with no DT and no CSC hit
assert ((R.trkNumDTHits == 0) & (R.trkNumCSCHits == 0)).equals(CAT["none"])
h20 = dict(n=int((R.trkNumCSCHits >= 20).sum()), zero=int(((R.trkNumCSCHits >= 20) & (R.nCSCSegments_central == 0)).sum()))
bad0 = (R.muonMatch1 > R.nSegments_central) & (R.nSegments_central == 0)
assert (R.nDTSegments_fixed[bad0] == 0).all() and (R.nCSCSegments_fixed[bad0] > 0).all()
imp = dict(n=int((R.muonMatch1 > R.nSegments_central).sum()), zero=int(bad0.sum()),
           zero_endcap=int((bad0 & (R.eta.abs() >= 1.2) & (R.eta.abs() < 2.4)).sum()))
ceil6 = np.ceil(R.trkNumCSCHits / 6)
hc = R.trkNumCSCHits > 0
wsplit = dict(csc_n=int(hc.sum()), csc_equal=int((hc & (R.nCSCSegments_fixed == ceil6)).sum()),
              csc_larger=int((hc & (R.nCSCSegments_fixed > ceil6)).sum()), nocsc_n=int((~hc).sum()))
assert (R.nCSCSegments_fixed[~hc] == 0).all() and not (R.nCSCSegments_fixed < ceil6).any()
wr = int((R.muonMatch1 > R.nDTSegments_central + ceil6).sum())   # the correction of section 4 below muonMatch1
dist = {int(k): v for k, v in c5["difference_workaround_minus_fixed"].items() if int(k) != 0}
assert all(k < 0 for k in dist)
parts = [f"by {-k} for {v:,}" for k, v in sorted(dist.items(), reverse=True)]
parts[0] += " DSA muons"
LOWER = parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " and " + parts[-1]

# --- the branches outside the DSAMuon table
OBR = {"as is vs central": c1["other_branches"], "fixed vs as is": c2["other_branches"],
       "fixed vs central": c2["other_branches_fixed_vs_central"]}
ob = {k: dict(compared=o["branches_compared"], events=o["events_matched"], differ=len(o["branches_with_differences"]))
      for k, o in OBR.items()}
d1, d2, d3 = (o["branches_with_differences"] for o in OBR.values())
bt_events = sorted({e for d in d2.values() for e in d["first_events"]})
# fixed vs as is: boostedTau columns of one event only; there the fixed rerun agrees with the central file
assert len(bt_events) == 1 and all(b.startswith("boostedTau_") and d["events"] == 1 for b, d in d2.items())
assert all(b not in d3 or (d3[b]["events"] <= 3 and bt_events[0] not in d3[b]["first_events"]) for b in d2)
nonbt = lambda d: {b: [x["values"], x["events"]] for b, x in d.items() if not b.startswith("boostedTau_")}
assert nonbt(d3) == nonbt(d1)   # fixed vs central: the same other branches as as is vs central, same counts
bt3 = {b: x["events"] for b, x in d3.items() if b.startswith("boostedTau_")}
assert list(bt3.values()) == [1] and bt_events[0] not in next(iter(d3[b] for b in bt3))["first_events"]
assert all(set(d3[b]["first_events"]) <= set(d1[b]["first_events"]) for b in bt3)   # the rerun without the fix too
ob.update(bt_event=bt_events[0], n_bt2=len(d2), n_nonbt=len(nonbt(d1)), bt3=bt3)

TEXT = dict(qdate=QDATE, n_ev=n_ev, n_ds=len(SUM), n_mu=int(tot.dsa_muons), n_eq=int(tot.csc_eq_dt), n_cschits=int(tot.trk_csc_hits_gt0),
            n_csc0=int(tot.trk_csc_hits_gt0_and_ncsc_eq0), n_m1=int(tot.match_gt_nseg), n_cscm=int(tot.csc_match_gt_ncsc),
            n_r3=len(RUN3), n_c=len(C), n1610=n1610, reg=reg, nohit=int(nohit.sum()), cat=cat, scan=SCN,
            r_events=c1["events_matched"], r_muons=c1["matched_muons"], r_cols=c1["columns_compared"],
            r_diff=c2["columns_with_differences"], r_asis=c3["asis_for_reference"], c4=c4, wsplit=wsplit,
            c5=dict(equal=c5["equal"], different=c5["different"], dist=c5["difference_workaround_minus_fixed"]),
            w_lower=dict(rerun=wr, central=wc), right_all=right_all, h20=h20, imp=imp, ob=ob)
e, fw = reg["endcap"], reg["forward"]
n_out = sum(reg[k]["zero_csc"] for k in ("barrel", "overlap", "forward"))   # with CSC hits, stored 0, outside the endcaps

md = nbf.v4.new_markdown_cell
code = nbf.v4.new_code_cell

cells = [
md(rf"""# 10. `DSAMuon_nSegments` in EXONanoAOD: the error and its one-line fix

This notebook is for anyone who uses the `DSAMuon` table of EXONanoAOD. Two of its columns, `nCSCSegments` and
`nSegments`, are wrong in every central dataset. The notebook shows the error in the code and in the central files,
and a one-line fix of the producer, checked by rerunning the 2024 EXONanoAOD recipe on the same events with and without it.
It was found while comparing EXONanoAOD with the ntuples this study makes from MiniAOD for the SIDM (self-interacting dark matter) analysis.

**In short.**

- `DSAMuonTableProducer::getSegments` (`PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc`) should count the DT
  and the CSC segments of each DSA muon, but both of its tests ask for `MuonSubdetId::DT`. So every DSA muon is
  stored with `nCSCSegments` = `nDTSegments` and `nSegments` = 2 × `nDTSegments`. A DSA muon without DT segments is
  stored with `nSegments` = 0 even when it has CSC segments: in the endcaps, {pct(e["zero_csc"], e["n"])}% of the
  DSA muons of the Run 3 datasets have CSC hits and are stored with `nSegments` = 0 (section 2).
- The fix: the second test asks for `MuonSubdetId::CSC` (section 1).
- All {len(SUM)} central EXONanoAOD datasets in DAS on {QDATE} have the error: in the first {n_ev:,} events of one
  file of each (all of them when the file has fewer), all {tot.dsa_muons:,} DSA muons have `nCSCSegments` =
  `nDTSegments` (section 2). The producer is the same file, with the error, in all {SCN["n_rel"]} releases on cvmfs
  that have it ({SCN["first"]} to {SCN["last"].replace("CMSSW_", "")}{PATCH_NOTE}) and on the master branch of
  cms-sw/cmssw (section 1).
- The 2024 EXONanoAOD recipe, rerun on {c1["events_matched"]:,} events of a central AOD file (section 3): without the
  fix it reproduces the central `DSAMuon` table of these events in all {c1["columns_compared"]} columns. With the
  fix only `nCSCSegments` and `nSegments` change, and the table no longer contradicts itself: as stored,
  {imp["n"]:,} of its {c1["matched_muons"]:,} DSA muons share more segments with a muon (`muonMatch1`) than their
  `nSegments`; with the fix, none.
- For files already produced, `nDTSegments + ceil(trkNumCSCHits / 6)` gives the fixed `nSegments` for every DSA
  muon of the rerun without CSC hits and for {pct(wsplit["csc_equal"], wsplit["csc_n"])}% of those with CSC hits;
  for the others it is one or two too low (section 4).

**Terms.**

- *DSA muon*: a displaced standalone muon, from the AOD track collection `displacedStandAloneMuons`; one row of the
  `DSAMuon` table.
- *Segment*: the track stub fitted in one DT or CSC chamber from the hits of its layers (a CSC chamber has six
  layers). A DSA track is fitted from the segments of the chambers it crosses, and from RPC hits (in Run 3 also
  GEM hits), and keeps them as its hits; `getSegments` should count its DT and its CSC segments.
- `trkNumDTHits`, `trkNumCSCHits`: the valid DT and CSC layer hits of the DSA track (its hit pattern). These are
  right. A CSC segment holds at most six CSC layer hits, so a DSA muon with `trkNumCSCHits` > 0 has at least
  ceil(`trkNumCSCHits` / 6) CSC segments.
- `muonMatch1`: the producer compares each DSA muon with each of the first five muons of the event's `Muon` table.
  For each of them it counts the DSA segments that coincide with one of that muon's segments (same chamber, local
  x and y within 1e-6 cm); `muonMatch1` is the largest count, and −1 when the event has no muon. `muonDTMatch1` is the
  largest of the five counts of DT segments alone and `muonCSCMatch1` the largest of the five counts of CSC segments
  alone; each is taken on its own, so the two can come from different muons. Every segment counted is one of the
  DSA muon's own, so `muonMatch1` cannot exceed the true `nSegments`, nor `muonDTMatch1` the true `nDTSegments`,
  nor `muonCSCMatch1` the true `nCSCSegments`. These columns are right too.

**Files.** The measurement is `probes/exonano_nsegments/`: its README gives the recipe and the results, and the
scripts are on the author's development branch of the study, not on this branch. This notebook reads
copies of its result files, and the per-muon tables it wrote, from the directory the next cell prints (listed in
`inputs.txt`).
"""),
code(r"""import os, sys, re, json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from IPython.display import display

sys.path.insert(0, os.getcwd())
import nb_lib as L
L.set_style()
OUT = os.path.join(L.PROBE_OUT, "exonano_nsegments")   # copies of the probe's committed files, and its per-muon tables
po = lambda rel: L.probe_output("exonano_nsegments/" + rel)   # (text, path) of a copy
SUMMARY = pd.read_csv(po("results/central_summary.csv")[1])
CHECKS = json.loads(po("results/rerun_checks.json")[0])
SCAN = po("results/release_scan.txt")[0]
QDATE = re.search(r"run (\d{4}-\d{2}-\d{2})T", po("das/queries.txt")[0]).group(1)   # date of the DAS queries
__SCAN_ROWS__
SCAN_ROWS, SCAN_SUMMARY = scan_rows(SCAN)
COLS = ["eta", "nSegments", "nDTSegments", "nCSCSegments", "trkNumDTHits", "trkNumCSCHits", "muonMatch1",
        "muonDTMatch1", "muonCSCMatch1"]
CEN = {t: pd.read_parquet(os.path.join(OUT, "central", f"{t}.parquet"), columns=COLS) for t in SUMMARY.tag}
RUN3 = [t for t in SUMMARY.tag if not t.startswith("UL18")]
C = pd.concat([CEN[t] for t in RUN3], ignore_index=True)   # the Run 3 datasets pooled: the figures of section 2
R = pd.read_parquet(os.path.join(OUT, "rerun", "dsamuon_central_asis_fixed.parquet"))   # section 3
print("per-muon tables read from:", OUT)
print(f"central files: {len(SUMMARY)} datasets, {sum(map(len, CEN.values())):,} DSA muons; the figures of section 2 "
      f"pool the {len(RUN3)} Run 3 datasets, {len(C):,} DSA muons. Rerun: {len(R):,} DSA muons.")


def count_map(ax, x, y, nx, ny, numbers=True, vmax=None, fontsize=15):
    # DSA muons per cell of integer x (0..nx) and y (0..ny); the last column and row also hold larger values
    bx, by = np.arange(-0.5, nx + 1), np.arange(-0.5, ny + 1)
    h, _, _ = np.histogram2d(np.clip(x, 0, nx), np.clip(y, 0, ny), [bx, by])
    im = ax.imshow(h.T, origin="lower", extent=[bx[0], bx[-1], by[0], by[-1]], aspect="auto", cmap="Blues",
                   norm=LogNorm(vmin=1, vmax=vmax or max(h.max(), 10)))
    if numbers:
        for i, j in zip(*np.nonzero(h)):
            ax.text(i, j, f"{int(h[i, j]):,}", ha="center", va="center", fontsize=fontsize, zorder=4,
                    color="white" if h[i, j] > (vmax or h.max()) ** 0.7 else "black")
    ax.minorticks_off()
    return im, h


def int_ticks(ax, axis, n, step=1, over=False):
    # integer ticks 0..n; the last one reads ">= n" when it also holds larger values
    t = list(range(0, n + 1, step))
    lab = [str(v) for v in t]
    if over:
        lab[-1] = "≥" + lab[-1]
    (ax.set_xticks if axis == "x" else ax.set_yticks)(t, lab)
"""),
md(rf"""## 1. The code

The next cell prints `getSegments` from CMSSW_16_0_10 on cvmfs, the release of the NANO step of {n1610} of the
{len(SUM)} central datasets, and the lines of `produce` that fill the three columns. The loop runs over the valid
muon-system hits of the DSA track: its DT and CSC segments, and its RPC and GEM hits, which neither test counts.
The two tests should pick one subdetector each, DT and CSC; both pick DT.
"""),
code(r"""CC = "PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc"
src = open("/cvmfs/cms.cern.ch/el8_amd64_gcc13/cms/cmssw/CMSSW_16_0_10/src/" + CC).read()
i = src.index("std::tuple<int, int> DSAMuonTableProducer::getSegments")
GETSEG = src[i:src.index("\n}\n", i) + 2]
j = src.index("    auto [nDTSegments_, nCSCSegments_] = getSegments(dsaMuon);")
FILL = src[j:src.index("\n", src.index("nCSCSegments.push_back", j))]
print("CMSSW_16_0_10, " + CC + "\n")
print(GETSEG)
print("... and in DSAMuonTableProducer::produce, for each DSA muon:\n")
print(FILL)
"""),
md(r"""**The fix** changes the second test from `MuonSubdetId::DT` to `MuonSubdetId::CSC`. The next cell prints the
patch (`probes/exonano_nsegments/fix/DSAMuonTableProducer_nCSCSegments.patch`) and the difference between the
release and the CMSSW area built with it for section 3 (`fix/diff_vs_release.txt`): this one line.
"""),
code(r"""PATCH = po("fix/DSAMuonTableProducer_nCSCSegments.patch")[0]
print(PATCH)
print(po("fix/diff_vs_release.txt")[0])
"""),
md(rf"""**Releases.** `probes/exonano_nsegments/release_scan.sh` walks every release and patch-release directory of
series 15 and later on cvmfs, in every architecture ({SCN["n_dirs"]} directories, scanned {SCN["scanned"]}), and
reads the master branch of cms-sw/cmssw. For each copy of the producer it records the md5 of the file and what the
two counters of `getSegments` count. The file is in {SCN["n_rel"]} releases, {SCN["first"]} to {SCN["last"]}{PATCHES},
and it is the same file (md5 starting {SCN["md5"]}) in all of them and on master; a control applies the patch above
to the CMSSW_16_0_10 file and finds the two counters right. The next cell prints the scan, without the
architectures (all of it: `results/release_scan.txt`).

The producer entered CMSSW with cms-sw/cmssw#48502 ("EXOnanoAODv1 producers and setup", merged into master on
2026-04-30), whose merged version already tests DT twice, and was backported to CMSSW_16_0_X (#51472, merged
2026-08-10) and CMSSW_16_1_X (#51695, merged 2026-09-01). A search of the cms-sw/cmssw issues and pull requests on
2026-12-03 found no report of the error.
"""),
code(r"""print("\n".join(l for l in SCAN.splitlines() if l.startswith("#") and not l.startswith(("# columns", "# ("))))
ROWS = pd.DataFrame([r[:4] for r in SCAN_ROWS], columns=["source", "md5 of the file", "what the two counters count",
                                                        "verdict"]).set_index("source")
with pd.option_context("display.max_rows", None, "display.max_colwidth", None):
    display(ROWS)
"""),
md(rf"""## 2. The central files

**The datasets.** The DAS queries of `probes/exonano_nsegments/das_inventory.sh` (run {QDATE}, listed in
`das/queries.txt`) find {len(SUM)} central EXONanoAOD datasets, all VALID and all TTALPto2Mu simulation; there is no
data (NANOAOD) dataset yet. Their NANO step ran in CMSSW_16_0_10 ({n1610} datasets), CMSSW_16_0_11 (the 2018 pilot)
and CMSSW_16_0_9 (the first 2024 pilot). From each dataset `read_central.py` read the first file in DAS order over
xrootd: its first {n_ev:,} events, or all of them when it has fewer.

### How to read the next table

One row per campaign and processing string, summed over its datasets (the table per dataset is in
`probes/exonano_nsegments/README.md`). After the datasets, their NANO release and the events read, the columns count
DSA muons:
- all of them;
- those with `nCSCSegments` = `nDTSegments`, and those with `nSegments` = 2 × `nDTSegments`: all of them, if the
  error is there;
- those with CSC hits, and among them those stored with `nCSCSegments` = 0;
- the three impossible cases: more segments shared with a muon than the DSA muon is stored with, in all, in CSC
  and in DT. The DT case stays at 0 because `nDTSegments` is right.
"""),
code(r"""S = SUMMARY.copy()
S["campaign"] = S.dataset.str.split("/").str[2].str.replace(r"_\d+X_.*", "", regex=True)
ORDER = ["RunIISummer20UL18NanoAODv15-EXONanoV15_pilot", "Run3Summer22NanoAODv12-EXONanoV12_pilot",
         "Run3Summer22EENanoAODv12-EXONanoV12_pilot", "Run3Summer23NanoAODv12-EXONanoV12_pilot",
         "Run3Summer23BPixNanoAODv12-EXONanoV12_pilot", "RunIII2024Summer24NanoAODv15-pilot",
         "RunIII2024Summer24NanoAODv15-EXONanoV15_pilot", "RunIII2024Summer24NanoAODv15-EXONanoV15"]
assert set(S.campaign) == set(ORDER)
NUMS = {"events read": "events_read", "DSA muons": "dsa_muons", "nCSCSegments = nDTSegments": "csc_eq_dt",
        "nSegments = 2 × nDTSegments": "nseg_eq_2dt", "with CSC hits": "trk_csc_hits_gt0",
        "with CSC hits, nCSCSegments = 0": "trk_csc_hits_gt0_and_ncsc_eq0", "muonMatch1 > nSegments": "match_gt_nseg",
        "muonCSCMatch1 > nCSCSegments": "csc_match_gt_ncsc", "muonDTMatch1 > nDTSegments": "dt_match_gt_ndt"}
rows = []
for camp in ORDER + ["all datasets"]:
    s = S if camp == "all datasets" else S[S.campaign == camp]
    rows.append([camp, len(s), ", ".join(sorted(set(s.release))) if len(s) < len(S) else ""]
                + [f"{int(s[v].sum()):,}" for v in NUMS.values()])
G = pd.DataFrame(rows, columns=["campaign and processing string", "datasets", "NANO release"] + list(NUMS))
with pd.option_context("display.max_columns", None):
    display(G.set_index("campaign and processing string"))
"""),
md(rf"""**What it shows.** In every dataset, every DSA muon has `nCSCSegments` = `nDTSegments` and `nSegments` =
2 × `nDTSegments`. Of the {tot.trk_csc_hits_gt0:,} DSA muons with CSC hits, {tot.trk_csc_hits_gt0_and_ncsc_eq0:,}
are stored with no CSC segment. {tot.match_gt_nseg:,} DSA muons share more segments with one of the first five muons
than they are stored with, and {tot.csc_match_gt_ncsc:,} share more CSC segments than their stored `nCSCSegments`; in
DT, where the count is right, none does.

### How to read the next figure

The {len(RUN3)} Run 3 datasets pooled ({len(C):,} DSA muons; the 2018 pilot is in the table only). Left: the number
of DSA muons in each cell of `nCSCSegments` against `nDTSegments`, as stored (colour on a logarithmic scale).
Right: against |η| of the DSA muon, the fraction of DSA muons with CSC hits (blue) and the fraction stored with
`nSegments` = 0 (red), with 68% Clopper-Pearson intervals; dotted lines at |η| = 0.9 and 1.2 separate barrel,
overlap and endcap. The table below the figure gives the counts per region. The figure stops at |η| = 2.4, where the
CSCs end; the {fw["n"]:,} DSA muons with |η| ≥ 2.4 ({pct(fw["n"], len(C))}%) are in the last row of the table.
Their η is the direction of the DSA track, not the position of its hits, which is why {pct(fw["csc"], fw["n"])}% of
them have CSC hits.
"""),
code(r"""fig, (a1, a2) = plt.subplots(1, 2, figsize=(18, 7.5), layout="constrained", gridspec_kw=dict(width_ratios=[1, 1.2]))
im, _ = count_map(a1, C.nDTSegments, C.nCSCSegments, 4, 4)
int_ticks(a1, "x", 4); int_ticks(a1, "y", 4)
a1.set_xlabel("nDTSegments, as stored"); a1.set_ylabel("nCSCSegments, as stored")
fig.colorbar(im, ax=a1, label="DSA muons")
ae = C.eta.abs().to_numpy()
edges = np.round(np.arange(0, 2.45, 0.1), 2); mid = 0.5 * (edges[1:] + edges[:-1])
k = np.digitize(ae, edges) - 1; ok = (k >= 0) & (k < len(mid))
n = np.bincount(k[ok], minlength=len(mid))
for mask, lab, col, mk in [(C.trkNumCSCHits > 0, "with CSC hits", "#1f77b4", "o"),
                           (C.nSegments == 0, "stored nSegments = 0", "#d62728", "s")]:
    m = np.bincount(k[ok], weights=mask.to_numpy()[ok].astype(float), minlength=len(mid))
    p, lo, hi = L.cp(m, n, 0.68)
    a2.errorbar(mid, p, yerr=[p - lo, hi - p], xerr=0.05, fmt=mk, ms=7, color=col, label=lab)
for b in (0.9, 1.2):
    a2.axvline(b, color="grey", lw=1.5, ls=":")
for x, t in ((0.45, "barrel"), (1.05, "overlap"), (1.8, "endcap")):
    a2.text(x, 1.07, t, ha="center", fontsize=18)
a2.set_xlabel("|η| of the DSA muon"); a2.set_ylabel("fraction of DSA muons")
a2.set_xlim(0, 2.4); a2.set_ylim(0, 1.15)
L.opaque_legend(a2, loc="upper left", bbox_to_anchor=(0, 0.91), fontsize=17)
L.labels([a1, a2], data=False)
L.save(fig, "nb10_central_columns")
plt.show()

REG = {"barrel, |η| < 0.9": ae < 0.9, "overlap, 0.9 ≤ |η| < 1.2": (ae >= 0.9) & (ae < 1.2),
       "endcap, 1.2 ≤ |η| < 2.4": (ae >= 1.2) & (ae < 2.4), "|η| ≥ 2.4": ae >= 2.4}
nohit = ((C.trkNumDTHits == 0) & (C.trkNumCSCHits == 0)).to_numpy()
TREG = pd.DataFrame([[name, int(m.sum()), int((m & (C.trkNumCSCHits > 0)).sum()), int((m & (C.nSegments == 0)).sum()),
                      int((m & (C.nSegments == 0) & (C.trkNumCSCHits > 0)).sum()), int((m & nohit).sum())]
                     for name, m in REG.items()],
                    columns=["region", "DSA muons", "with CSC hits", "stored nSegments = 0",
                             "stored nSegments = 0, with CSC hits", "no DT and no CSC hit"]).set_index("region")
display(TREG.map(lambda v: f"{v:,}"))
"""),
md(rf"""**What it shows.** Left: every DSA muon sits on the diagonal, so `nCSCSegments` is a copy of `nDTSegments`.
Right and table: in the barrel almost no DSA muon has CSC hits, and few are stored with `nSegments` = 0. In the
endcaps {pct(e["csc"], e["n"])}% have CSC hits, and {pct(e["zero_csc"], e["n"])}% have CSC hits and are stored with
`nSegments` = 0: they have no DT segment, and the copy gives them no CSC segment either. The same happens to every
DSA muon with CSC hits and no DT hit, outside the endcaps too ({n_out:,} in the barrel, the overlap and beyond
|η| = 2.4). The DSA muons stored with `nSegments` = 0 and without CSC hits have no DT hit either ({nohit.sum():,}
of the {len(C):,}, {pct(nohit.sum(), len(C))}%), and for them 0 is right. They are why the red points lie above the
blue ones in most of the barrel and in the endcaps.

## 3. The fix, on the same events

To show the fix at work, the 2024 EXONanoAOD recipe is rerun on the events of four lumi sections of one AOD file
of a central dataset, once in the CMSSW_16_0_10 release as it is and once in an area built with the patch of
section 1 (`probes/exonano_nsegments/fix/`).

- AOD: one file of `/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e2mm-MALP-7_TuneCP5_13p6TeV_madgraph-pythia8/RunIII2024Summer24DRPremix-140X_mcRun3_2024_realistic_v26-v2/AODSIM`
  (`.../2520000/e0da859e-9580-4ee4-adf4-5908077daab6.root`, which holds 7,950 events in eight lumi sections of run 1
  according to DAS): the {c1["events_matched"]:,} events of lumi sections {", ".join(map(str, CHK["inputs"]["lumis"][:-1]))}
  and {CHK["inputs"]["lumis"][-1]} (the other four are 848, 867, 946 and 970). One condor job per lumi section and version.
- The central EXONanoAOD file that holds these events: `.../2520000/91a2867c-6ff0-465a-8ace-dc0f27a77414.root` of
  `/TTALPto2Mu_Fil-MuVtxR7Z10-MuFromALP_Par-ctau-1e2mm-MALP-7_TuneCP5_13p6TeV_madgraph-pythia8/RunIII2024Summer24NanoAODv15-EXONanoV15_150X_mcRun3_2024_realistic_v2-v1/NANOAODSIM`.
- The recipe: the 2024 EXONanoAOD step with the release and global tag of the central dataset (CMSSW_16_0_10 in
  DAS, 150X_mcRun3_2024_realistic_v2 in its name) and the 2024 era, as this study's production script runs it
  (`s4/chain_job_keep_tiers.sh`), then the merge into a flat NanoAOD file. Per lumi section (838 here), from
  `fix/run_rerun.sh`:

```bash
cmsDriver.py step3 --scenario pp --mc --step PAT,NANO:@EXO --datatier NANOAODSIM --eventcontent NANOEDMAODSIM1 \
  --era Run3_2024 --conditions 150X_mcRun3_2024_realistic_v2 \
  --customise Configuration/DataProcessing/Utils.addMonitoring --nThreads 4 \
  --filein file:input_AODSIM.root --fileout file:step4_nanoedm.root -n -1 \
  --customise_commands "process.source.lumisToProcess = cms.untracked.VLuminosityBlockRange('1:838-1:838')" \
  --python_filename nano_cfg.py --no_exec
cmsRun nano_cfg.py
python3 - <<'PYEOF'
from Configuration.DataProcessing.Merge import mergeProcess
p = mergeProcess("file:step4_nanoedm.root", output_file="step5_nano.root", mergeNANO=True)
open("merge_cfg.py", "w").write(p.dumpPython())
PYEOF
cmsRun merge_cfg.py
```

Check 1 below shows that, without the fix, the recipe gives back the central `DSAMuon` table of these events (all
{c1["columns_compared"]} columns, every DSA muon). `compare_rerun.py` matches the DSA muons of the three versions
(the central file, the rerun without the fix, "as is", and the rerun with the fix, "fixed") by run, lumi section,
event and position in the event; it also compares every other branch
of the files on the same events. The next cell prints its checks (`results/rerun_checks.json`).
"""),
code(r"""c1, c2, c3 = (CHECKS[k] for k in ("check1_asis_vs_central", "check2_fixed_vs_asis", "check3_fixed_match_le_segments"))
ref = c3["asis_for_reference"]
diff = lambda d: ", ".join(f"{k} ({v:,} DSA muons)" for k, v in d.items()) or "none"
T = pd.DataFrame([
    ["1. rerun without the fix against the central file: DSAMuon columns that differ", "none",
     f"{diff(c1['columns_with_differences'])}; {c1['columns_compared']} columns, {c1['matched_muons']:,} DSA muons of "
     f"{c1['events_matched']:,} events, the same number of DSA muons in every event"],
    ["2. rerun with the fix against without: DSAMuon columns that differ", "nCSCSegments and nSegments",
     diff(c2["columns_with_differences"])],
    ["3. with the fix: muonMatch1 > nSegments, muonDTMatch1 > nDTSegments, muonCSCMatch1 > nCSCSegments", "0, 0, 0",
     f"{c3['muonMatch1_gt_nSegments']}, {c3['muonDTMatch1_gt_nDTSegments']}, {c3['muonCSCMatch1_gt_nCSCSegments']} "
     f"(without the fix: {ref['muonMatch1_gt_nSegments']:,}, {ref['muonDTMatch1_gt_nDTSegments']:,}, "
     f"{ref['muonCSCMatch1_gt_nCSCSegments']:,})"]], columns=["check", "expected", "result"]).set_index("check")
with pd.option_context("display.max_colwidth", None):
    display(T)

# every branch outside the DSAMuon table, compared value by value on the same events
OB = {"as is vs central": c1["other_branches"], "fixed vs as is": c2["other_branches"],
      "fixed vs central": c2["other_branches_fixed_vs_central"]}
for k, o in OB.items():
    print(f"{k}: {o['branches_compared']:,} branches compared on {o['events_matched']:,} events, "
          f"{len(o['branches_with_differences'])} differ")


def cell(d):
    # values and events that differ, the largest difference, and the events (run:lumi:event) when at most three
    num = lambda n, w: f"{n:,} {w}" + ("" if n == 1 else "s")
    big = "" if d["max_abs_difference"] is None else f", by at most {d['max_abs_difference']:.3g}"
    ev = f" ({'event' if d['events'] == 1 else 'events'} {', '.join(d['first_events'])})" if d["events"] <= 3 else ""
    return f"{num(d['values'], 'value')} in {num(d['events'], 'event')}{big}{ev}"


B = pd.DataFrame({k: {b: cell(d) for b, d in o["branches_with_differences"].items()} for k, o in OB.items()}).fillna("equal")
B.index.name = "branch"
with pd.option_context("display.max_rows", None, "display.max_colwidth", None):
    display(B)
"""),
md(rf"""**What it shows.** Without the fix, the rerun gives back every `DSAMuon` column of the central file; with the
fix only `nCSCSegments` and `nSegments` change, and no DSA muon shares more segments with a muon than it has.

Outside the `DSAMuon` table, the rerun without the fix differs from the central file in {ob["as is vs central"]["differ"]}
of {ob["as is vs central"]["compared"]:,} branches: small differences in the `DeepMET`, `DeepTau` and displaced-tau
(`disTauTag`) outputs, and the boosted tau of one event ({ob["bt_event"]}), reconstructed with another decay mode
and momentum. The rerun with the fix differs from the central file in the same {ob["n_nonbt"]} `DeepMET`, `DeepTau`
and `disTauTag` branches, with the same counts, and, like the rerun without the fix, in `{list(ob["bt3"])[0]}` of
one other event; in the boosted tau of event {ob["bt_event"]} it agrees with the central file. Compared with each
other, the two reruns differ only in the {ob["n_bt2"]} `boostedTau` columns of that event, and there the rerun
without the fix is the one that departs from the central file, although both are CMSSW_16_0_10 without the fix. The
difference between the two reruns is not an effect of the fix. The fix could not reach it anyway: the `DSAMuon`
producer writes only its own table, and no other producer reads it.
"""),
md(rf"""### How to read the next figure

Each DSA muon of the rerun once: the number of segments stored in the central file against the number with the
fix (numbers in the cells: DSA muons). On the dotted line the stored value is right; on the dashed line it is twice
the right value. The table below the figure splits the DSA muons by the segments they have with the fix.
"""),
code(r"""fig, ax = plt.subplots(figsize=(12, 9), layout="constrained")
im, _ = count_map(ax, R.nSegments_fixed, R.nSegments_central, 10, 8)
int_ticks(ax, "x", 10, over=bool((R.nSegments_fixed > 10).any())); int_ticks(ax, "y", 8)
xx = np.arange(0, 9)
ax.plot(xx, xx, color="black", ls=":", lw=1.5, alpha=0.45, zorder=3, label="stored = right")
ax.plot(xx[:5], 2 * xx[:5], color="#d62728", ls="--", lw=1.5, alpha=0.45, zorder=3, label="stored = 2 × right")
ax.set_xlabel("nSegments with the fix"); ax.set_ylabel("nSegments in the central file")
ax.set_ylim(-0.5, 10.5)   # room for the legend above the cells
fig.colorbar(im, ax=ax, label="DSA muons")
L.opaque_legend(ax, loc="upper left", fontsize=17, ncols=2)
L.labels([ax], data=False)
L.save(fig, "nb10_rerun_nsegments")
plt.show()

ndt, ncsc = R.nDTSegments_fixed, R.nCSCSegments_fixed
CAT = {"DT segments only": (ndt > 0) & (ncsc == 0), "CSC segments only": (ndt == 0) & (ncsc > 0),
       "DT and CSC segments": (ndt > 0) & (ncsc > 0), "no segment": (ndt == 0) & (ncsc == 0)}
st, fx = R.nSegments_central, R.nSegments_fixed
TCAT = pd.DataFrame([[name, int(m.sum()), int((m & (st == fx)).sum()), int((m & (st > fx)).sum()),
                      int((m & (st < fx)).sum())] for name, m in CAT.items()],
                    columns=["segments, with the fix", "DSA muons", "stored nSegments right", "too large",
                             "too small"]).set_index("segments, with the fix")
display(TCAT.map(lambda v: f"{v:,}"))
"""),
md(rf"""**What it shows.** A DSA muon with only DT segments ({cat["DT only"]["n"]:,}) is stored with twice its
segments. A DSA muon with only CSC segments ({cat["CSC only"]["n"]:,}) is stored with none. A DSA muon with both
({cat["DT and CSC"]["n"]:,}) is stored with 2 × `nDTSegments` instead of `nDTSegments` + `nCSCSegments`, right only
when the two are equal ({cat["DT and CSC"]["right"]:,}). These and the {cat["none"]["n"]:,} DSA muons with no segment
at all (they have no DT and no CSC hit either) are the {right_all:,} of {c1["matched_muons"]:,} DSA muons stored right.

### How to read the next figure

The same DSA muons. The number of CSC segments against the number of valid CSC layer hits, as stored in the central
file (left) and with the fix (right), same colour scale. The dashed steps are ceil(`trkNumCSCHits` / 6), the
fewest CSC segments that many hits need.
"""),
code(r"""hits = np.arange(0, 37)
H = [np.histogram2d(np.clip(R.trkNumCSCHits, 0, 36), np.clip(R[c], 0, 6), [np.arange(-0.5, 37), np.arange(-0.5, 7)])[0].max()
     for c in ("nCSCSegments_central", "nCSCSegments_fixed")]
fig, axes = plt.subplots(1, 2, figsize=(18, 7.5), layout="constrained", sharey=True)
for ax, c, title in zip(axes, ["nCSCSegments_central", "nCSCSegments_fixed"], ["central file", "with the fix"]):
    im, _ = count_map(ax, R.trkNumCSCHits, R[c], 36, 6, numbers=False, vmax=max(H))
    ax.step(hits, np.ceil(hits / 6), where="mid", color="#d62728", lw=2, ls="--", label="ceil(trkNumCSCHits / 6)")
    int_ticks(ax, "x", 36, step=6, over=bool((R.trkNumCSCHits > 36).any()))
    int_ticks(ax, "y", 6, over=bool((R[["nCSCSegments_central", "nCSCSegments_fixed"]] > 6).any().any()))
    ax.set_ylim(-0.5, 8.5)   # room for the legend above the cells
    ax.set_xlabel("trkNumCSCHits (valid CSC layer hits)")
    L.opaque_legend(ax, loc="upper left", fontsize=17, title=title, title_fontsize=18)
axes[0].set_ylabel("nCSCSegments")
fig.colorbar(im, ax=list(axes), label="DSA muons")
L.labels(list(axes), data=False)
L.save(fig, "nb10_rerun_ncscsegments")
plt.show()
c4 = CHECKS["check4_fixed_nCSCSegments_vs_ceil_trkNumCSCHits_over_6"]
ceil6, hc, fcsc = np.ceil(R.trkNumCSCHits / 6), R.trkNumCSCHits > 0, R.nCSCSegments_fixed
print(f"with the fix, the {hc.sum():,} DSA muons with CSC hits: nCSCSegments = ceil(trkNumCSCHits / 6) for "
      f"{(hc & (fcsc == ceil6)).sum():,}, larger for {(hc & (fcsc > ceil6)).sum():,}, smaller for "
      f"{(hc & (fcsc < ceil6)).sum():,}; the {(~hc).sum():,} without CSC hits: nCSCSegments = 0 for "
      f"{(~hc & (fcsc == 0)).sum():,}")
"""),
md(rf"""**What it shows.** In the central file the CSC count does not follow the CSC hits: it only takes the values of
`nDTSegments`, and {h20["zero"]:,} of the {h20["n"]:,} DSA muons with 20 or more CSC hits are stored with no CSC
segment. With the fix every DSA muon with CSC hits has CSC segments, on or just above the steps: of the
{wsplit["csc_n"]:,} DSA muons with CSC hits, {wsplit["csc_equal"]:,} ({pct(wsplit["csc_equal"], wsplit["csc_n"])}%) have
exactly ceil(`trkNumCSCHits` / 6) CSC segments and {wsplit["csc_larger"]:,} have more; none has fewer. The
{wsplit["nocsc_n"]:,} without CSC hits have none. A CSC chamber has six layers, so a segment holds at most six hits;
the count is larger where the segments hold so few hits that the hits would fit in fewer chambers (for example two
segments with six hits between them).

### How to read the next figure

The same DSA muons, those in events with at least one muon (`muonMatch1` ≥ 0). The largest number of segments
shared with one muon, `muonMatch1`, against `nSegments`, in the central file (left) and with the fix (right), same
colour scale. The hatched cells, where `muonMatch1` > `nSegments`, are impossible: a DSA muon cannot share more
segments than it has. The box gives the number of DSA muons in them.
"""),
code(r"""M = R[R.muonMatch1 >= 0]
H = [np.histogram2d(np.clip(M[c], 0, 10), np.clip(M.muonMatch1, 0, 9), [np.arange(-0.5, 11), np.arange(-0.5, 10)])[0].max()
     for c in ("nSegments_central", "nSegments_fixed")]
xs = np.arange(-0.5, 11)
fig, axes = plt.subplots(1, 2, figsize=(18, 7.5), layout="constrained", sharey=True)
for ax, c, title in zip(axes, ["nSegments_central", "nSegments_fixed"], ["central file", "with the fix"]):
    im, _ = count_map(ax, M[c], M.muonMatch1, 10, 9, numbers=False, vmax=max(H))
    nbad = int((M.muonMatch1 > M[c]).sum())
    ax.fill_between(xs, np.minimum(xs + 1, 9.5), 9.5, step="post", facecolor="none", edgecolor="#d62728", hatch="//",
                    lw=0, zorder=3, label=f"muonMatch1 > nSegments:\n{nbad:,} DSA muons")
    int_ticks(ax, "x", 10, over=bool((M[c] > 10).any())); int_ticks(ax, "y", 9, over=bool((M.muonMatch1 > 9).any()))
    ax.set_ylim(-0.5, 12.5)   # room for the legend above the cells
    ax.set_xlabel(f"nSegments, {title}")
    L.opaque_legend(ax, loc="upper left", fontsize=17, title=title, title_fontsize=18)
axes[0].set_ylabel("muonMatch1")
fig.colorbar(im, ax=list(axes), label="DSA muons")
L.labels(list(axes), data=False)
L.save(fig, "nb10_rerun_muonmatch")
plt.show()
"""),
md(rf"""**What it shows.** In the central file {imp["n"]:,} DSA muons sit in the impossible cells, {imp["zero"]:,} of
them at `nSegments` = 0: DSA muons with CSC segments only ({imp["zero_endcap"]:,} of them in the endcaps,
1.2 ≤ |η| < 2.4), whose CSC segments are shared with a muon but not counted. With the fix none does, and the same
holds for DT and CSC alone (check 3 above).

## 4. Files already produced

Files made before a fix keep the error, but they hold what is needed to undo most of it: `nDTSegments` is right,
and `trkNumCSCHits` gives the CSC segments as ceil(`trkNumCSCHits` / 6) for most DSA muons (section 3). The
correction, per DSA muon, for example with coffea:

```python
nSegments = events.DSAMuon.nDTSegments + np.ceil(events.DSAMuon.trkNumCSCHits / 6)
```

### How to read the next figure

The DSA muons of the rerun: the correction, computed from the columns of the central file, minus `nSegments` with
the fix
(numbers above the bars: DSA muons, logarithmic scale). At 0 the two agree.
"""),
code(r"""W = R.nDTSegments_central + np.ceil(R.trkNumCSCHits / 6)
D = (W - R.nSegments_fixed).astype(int)
vals, cnts = np.unique(D, return_counts=True)
fig, ax = plt.subplots(figsize=(11, 7.5), layout="constrained")
ax.bar(vals, cnts, width=0.8, color="#1f77b4")
for v, c in zip(vals, cnts):
    ax.text(v, c * 1.2, f"{c:,}", ha="center", va="bottom", fontsize=17)
ax.set_yscale("log"); ax.set_ylim(0.5, cnts.max() * 20); L.log_minor(ax)
ax.set_xticks(vals)
ax.set_xlabel("nDTSegments + ceil(trkNumCSCHits / 6) − nSegments with the fix")
ax.set_ylabel("DSA muons")
L.labels([ax], data=False)
L.save(fig, "nb10_workaround")
plt.show()
print({int(v): int(c) for v, c in zip(vals, cnts)})
"""),
md(rf"""**What it shows.** The correction gives the fixed `nSegments` for {c5["equal"]:,} of {c5["dsa_muons"]:,} DSA
muons ({pct(c5["equal"], c5["dsa_muons"])}%): all {wsplit["nocsc_n"]:,} without CSC hits, and {wsplit["csc_equal"]:,} of
the {wsplit["csc_n"]:,} with CSC hits. Where it differs it is lower, {LOWER}: these are the DSA muons above the steps
in the CSC figure of section 3, whose segments hold so few hits that ceil(`trkNumCSCHits` / 6) counts too few of
them. The correction is therefore a lower bound on `nSegments`, and a few DSA muons still share more segments with a
muon than it gives them (`muonMatch1` larger): {wr:,} of the {c5["dsa_muons"]:,} here, and {wc:,} of the
{tot.dsa_muons:,} in the central files of section 2.

## 5. Consistency checks (for maintainers)

The next cell recounts from the per-muon tables the DSA-muon counts of `results/central_summary.csv` and of
`results/rerun_checks.json`, checks the code excerpts, the patch and the release scan, and checks the counts and
dates quoted in the text above against these files. Taken from the files without a recount: the events read per
file (`results/central_summary.csv`), and what needs the NanoAOD files themselves (`results/rerun_checks.json`):
the comparison of all 56 `DSAMuon` columns in checks 1 and 2 (the per-muon table keeps only the three segment
counts of each version), the event matching, and the comparison of the branches outside the `DSAMuon` table. Not
checked here: the 7,950 events and the lumi sections of the AOD file (from DAS), and the pull requests and the
issue search of section 1 (from GitHub).
"""),
code(r"""# 1. the summary of every central file, recounted from its per-muon table
for _, r in SUMMARY.iterrows():
    d = CEN[r.tag]
    got = {"dsa_muons": len(d), "csc_eq_dt": (d.nCSCSegments == d.nDTSegments).sum(),
           "nseg_eq_2dt": (d.nSegments == 2 * d.nDTSegments).sum(), "trk_csc_hits_gt0": (d.trkNumCSCHits > 0).sum(),
           "trk_csc_hits_gt0_and_ncsc_eq0": ((d.trkNumCSCHits > 0) & (d.nCSCSegments == 0)).sum(),
           "csc_match_gt_ncsc": (d.muonCSCMatch1 > d.nCSCSegments).sum(), "match_gt_nseg": (d.muonMatch1 > d.nSegments).sum(),
           "dt_match_gt_ndt": (d.muonDTMatch1 > d.nDTSegments).sum()}
    assert all(int(r[k]) == int(v) for k, v in got.items()), r.tag
    assert pd.isna(r.error) and r.csc_eq_dt == r.nseg_eq_2dt == r.dsa_muons and r.dt_match_gt_ndt == 0, r.tag
INV = pd.read_csv(po("das/inventory.csv")[1])
assert sorted(INV.dataset) == sorted(SUMMARY.dataset) and (INV.status == "VALID").all()
assert (SUMMARY.release == INV.set_index("dataset").release.loc[SUMMARY.dataset].to_numpy()).all()
print(f"check 1: {len(SUMMARY)} central files as in central_summary.csv and the DAS inventory")

# 2. the code, the patch and the release scan
assert re.search(r"if \(id\.subdetId\(\) == MuonSubdetId::DT\)\s*nHitsDT\+\+;\s*if \(id\.subdetId\(\) == MuonSubdetId::DT\)\s*nHitsCSC\+\+;", GETSEG)
minus = [l for l in PATCH.splitlines() if l.startswith("-") and not l.startswith("---")]
plus = [l for l in PATCH.splitlines() if l.startswith("+") and not l.startswith("+++")]
assert len(minus) == len(plus) == 1 and plus[0] == minus[0].replace("-", "+", 1).replace("MuonSubdetId::DT", "MuonSubdetId::CSC")
import hashlib
md5_1610 = hashlib.md5(open("/cvmfs/cms.cern.ch/el8_amd64_gcc13/cms/cmssw/CMSSW_16_0_10/src/" + CC, "rb").read()).hexdigest()
assert md5_1610[:12] == SCAN_SUMMARY["md5"] and "CMSSW_16_0_10" in [r[0] for r in SCAN_ROWS]   # scan_rows checked the rest
print(f"check 2: getSegments of CMSSW_16_0_10 tests DT twice; the patch changes that one test; the scan finds this "
      f"file (md5 {md5_1610[:12]}) in all {SCAN_SUMMARY['n_rel']} releases that have it and on master, and the patched file right")

# 3. the rerun, recounted from the matched per-muon table
SEG = ["nSegments", "nDTSegments", "nCSCSegments"]
assert not R.isna().any().any() and len(R) == c1["matched_muons"] == c1["muons_central"] == c2["matched_muons"]
assert all((R[s + "_asis"] == R[s + "_central"]).all() for s in SEG) and (R.nDTSegments_fixed == R.nDTSegments_asis).all()
assert {s: int((R[s + "_fixed"] != R[s + "_asis"]).sum()) for s in ("nCSCSegments", "nSegments")} == c2["columns_with_differences"]
assert (R.nSegments_fixed == R.nDTSegments_fixed + R.nCSCSegments_fixed).all() and (R.nCSCSegments_central == R.nDTSegments_central).all()
assert [int((R.muonMatch1 > R.nSegments_fixed).sum()), int((R.muonDTMatch1 > R.nDTSegments_fixed).sum()),
        int((R.muonCSCMatch1 > R.nCSCSegments_fixed).sum())] == [0, 0, 0] == [
    c3[k] for k in ("muonMatch1_gt_nSegments", "muonDTMatch1_gt_nDTSegments", "muonCSCMatch1_gt_nCSCSegments")]
assert {k: int(v) for k, v in zip(["muonMatch1_gt_nSegments", "muonDTMatch1_gt_nDTSegments", "muonCSCMatch1_gt_nCSCSegments"],
        [(R.muonMatch1 > R.nSegments_asis).sum(), (R.muonDTMatch1 > R.nDTSegments_asis).sum(),
         (R.muonCSCMatch1 > R.nCSCSegments_asis).sum()])} == c3["asis_for_reference"]
ceil6 = np.ceil(R.trkNumCSCHits / 6)
assert dict(dsa_muons=len(R), equal=int((R.nCSCSegments_fixed == ceil6).sum()), fixed_larger=int((R.nCSCSegments_fixed > ceil6).sum()),
            fixed_smaller=int((R.nCSCSegments_fixed < ceil6).sum())) == c4
c5 = CHECKS["check5_workaround_vs_fixed_nSegments"]
assert {str(int(v)): int(c) for v, c in zip(vals, cnts)} == c5["difference_workaround_minus_fixed"] and c5["equal"] == int((D == 0).sum())
assert c1["muons_asis"] == c2["muons_asis"] == c2["muons_fixed"] == c3["dsa_muons"] == c5["dsa_muons"] == len(R)
print(f"check 3: rerun_checks.json as recounted from {len(R):,} matched DSA muons")

# 4. the numbers quoted in the text (written into it by the builder from the same files)
TEXT = __TEXT__
reg = {k: dict(n=int(m.sum()), csc=int((m & (C.trkNumCSCHits > 0)).sum()), zero=int((m & (C.nSegments == 0)).sum()),
               zero_csc=int((m & (C.nSegments == 0) & (C.trkNumCSCHits > 0)).sum()), nohit=int((m & nohit).sum()))
       for k, m in zip(("barrel", "overlap", "endcap", "forward"), REG.values())}
cat = {k: dict(n=int(m.sum()), right=int((m & (st == fx)).sum()))
       for k, m in zip(("DT only", "CSC only", "DT and CSC", "none"), CAT.values())}
hc = R.trkNumCSCHits > 0
wsplit = dict(csc_n=int(hc.sum()), csc_equal=int((hc & (R.nCSCSegments_fixed == ceil6)).sum()),
              csc_larger=int((hc & (R.nCSCSegments_fixed > ceil6)).sum()), nocsc_n=int((~hc).sum()))
CA = pd.concat(list(CEN.values()), ignore_index=True)
w_lower = dict(rerun=int((R.muonMatch1 > R.nDTSegments_central + ceil6).sum()),
               central=int((CA.muonMatch1 > CA.nDTSegments + np.ceil(CA.trkNumCSCHits / 6)).sum()))
d1, d2, d3 = (o["branches_with_differences"] for o in OB.values())
ob = {k: dict(compared=o["branches_compared"], events=o["events_matched"], differ=len(o["branches_with_differences"]))
      for k, o in OB.items()}
ob.update(bt_event=sorted({e for d in d2.values() for e in d["first_events"]})[0], n_bt2=len(d2),
          n_nonbt=len([b for b in d1 if not b.startswith("boostedTau_")]),
          bt3={b: x["events"] for b, x in d3.items() if b.startswith("boostedTau_")})
NOW = dict(qdate=QDATE, n_ev=int(SUMMARY.events_read.max()), n_ds=len(SUMMARY), n_mu=int(SUMMARY.dsa_muons.sum()), n_eq=int(SUMMARY.csc_eq_dt.sum()),
           n_cschits=int(SUMMARY.trk_csc_hits_gt0.sum()), n_csc0=int(SUMMARY.trk_csc_hits_gt0_and_ncsc_eq0.sum()),
           n_m1=int(SUMMARY.match_gt_nseg.sum()), n_cscm=int(SUMMARY.csc_match_gt_ncsc.sum()), n_r3=len(RUN3), n_c=len(C),
           n1610=int((SUMMARY.release == "CMSSW_16_0_10").sum()), reg=reg, nohit=int(nohit.sum()), cat=cat,
           scan=SCAN_SUMMARY, r_events=c1["events_matched"], r_muons=len(R), r_cols=c1["columns_compared"],
           r_diff=c2["columns_with_differences"], r_asis=c3["asis_for_reference"], c4=c4, wsplit=wsplit,
           c5=dict(equal=int((D == 0).sum()), different=int((D != 0).sum()), dist=c5["difference_workaround_minus_fixed"]),
           w_lower=w_lower, right_all=int((st == fx).sum()),
           h20=dict(n=int((R.trkNumCSCHits >= 20).sum()), zero=int(((R.trkNumCSCHits >= 20) & (R.nCSCSegments_central == 0)).sum())),
           imp=dict(n=int((R.muonMatch1 > st).sum()), zero=int(((R.muonMatch1 > st) & (st == 0)).sum()),
                    zero_endcap=int(((R.muonMatch1 > st) & (st == 0) & (R.eta.abs() >= 1.2) & (R.eta.abs() < 2.4)).sum())),
           ob=ob)
assert NOW == TEXT, {k: (NOW[k], TEXT[k]) for k in TEXT if NOW[k] != TEXT[k]}
print("check 4: the numbers quoted in the text")
print("all checks passed")
"""),
]
import pprint
cells[-1].source = cells[-1].source.replace("__TEXT__", pprint.pformat(json.loads(json.dumps(TEXT)), width=116,
                                                                       sort_dicts=False).replace("\n", "\n       "))
setup = [c for c in cells if "__SCAN_ROWS__" in c.source]
assert len(setup) == 1
setup[0].source = setup[0].source.replace("__SCAN_ROWS__", SCAN_ROWS.rstrip("\n"))

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "SIDM (LCG_107 Py3.11)", "language": "python", "name": "sidm_venv"},
    "language_info": {"name": "python"}})
out = os.path.join(HERE, "10_exonanoaod_nsegments.ipynb")
nbf.write(nb, out)
print("wrote", out)
