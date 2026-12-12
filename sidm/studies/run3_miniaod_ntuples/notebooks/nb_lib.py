"""Shared reading, caching and plotting helpers of the explainer notebooks of the Run 3 MiniAOD ntuple study.

The decisions of cut "all" are taken from the evaluation code of the test, `../frozen_test/tools/` (imported
unchanged: `g_vs_ref.load`, `g_vs_ref.decide`, `g2lib.window_xy`, `g2lib.WINDOWS`). This module only reads files,
joins the two sides of a comparison the way `g2_report.py` does, flattens the result to one row per selected DSA
muon and caches it. Nothing here defines a quantity differently from the tools; where a quantity is not in the
tools (generator matching, nearest good PF muon), the definition is that of `truth_g3d.py` and `g_vs_ref.py` and is
stated at the function.

Derived tables go to $RUN3_MINIAOD_NB_DATA (default /uscms_data/d3/murtazas/run3_miniaod_notebooks/cache) as
parquet files; a missing table is rebuilt from the input files.
"""
import os
import re
import sys

import awkward as ak
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import pandas as pd
import uproot
from scipy.stats import beta

HERE = os.path.dirname(os.path.abspath(__file__))
STUDY = os.path.dirname(HERE)
FROZEN = os.path.join(STUDY, "frozen_test")
TOOLS = os.path.join(FROZEN, "tools")
RESULTS = os.path.join(FROZEN, "results")
WINRULE = os.path.join(FROZEN, "window_rule")
CACHE = os.environ.get("RUN3_MINIAOD_NB_DATA", "/uscms_data/d3/murtazas/run3_miniaod_notebooks/cache")
FIG_DIR = os.path.join(HERE, "figures")

# input areas on cmslpc (inputs.txt lists every file)
PROBE = "/uscms_data/d3/murtazas/miniaod_probe"
G5_OUT = PROBE + "/verify/g5/out"                 # diagnostic build of our producer, one file per sample
G2_DIR = PROBE + "/verify/g_frozen/g2"            # g2_make.py outputs: fixed and pT-scaled windows per sample
PROC_DIR = G2_DIR + "/proc"                       # processor outputs and cutflows of the test
PKG = PROBE + "/verify/g4/pkg"                    # sidm package of the test (needed to unpickle .coffea files)
PROTO_WORK = PROBE + "/proto_work"   # <PROTO_WORK> of samples/refs.txt: copy of the prototype's development files

DEV_SIGNAL = ["S1", "P1", "P2", "PA", "PB", "PC", "PD", "era_2022", "era_2022EE", "era_2023", "era_2023BPix", "era_2024"]
DEV_TTALP = ["s2a", "s2b"]
DEV_DATA = ["Muon_2022D", "Muon0_2023C", "Muon0_2024D"]
DEV_ALL = DEV_SIGNAL + DEV_TTALP + DEV_DATA
TEST_COLL = ["TP1", "TA1", "TB1", "TP2", "TA2"]
TEST_TTALP = ["T1000"]
TEST_DATA = ["T22F", "T23D", "T24I"]
TEST_ALL = TEST_COLL + TEST_TTALP + TEST_DATA
DATA_TAGS = set(DEV_DATA + TEST_DATA)

NAMES = {
    "TP1": "4mu, m(Zd) 1.2 GeV, file 1", "TP2": "4mu, m(Zd) 1.2 GeV, file 2",
    "TA1": "4mu, m(Zd) 0.25 GeV, file 1", "TA2": "4mu, m(Zd) 0.25 GeV, file 2",
    "TB1": "2mu2e, m(Zd) 0.25 GeV, file 1", "T1000": "TTALPto2Mu, cτ 1000 mm",
    "T22F": "2022F data", "T23D": "2023D data", "T24I": "2024I data",
    "S1": "4mu, 200 GeV, 1.2 GeV, 4.8 mm", "P1": "4mu, 1000 GeV, 0.25 GeV, 2.0 mm", "P2": "4mu, 1000 GeV, 1.2 GeV, 0.96 mm",
    "PA": "4mu, 1000 GeV, 0.25 GeV, 0.2 mm", "PD": "4mu, 500 GeV, 0.25 GeV, 4.0 mm",
    "PB": "2mu2e, 1000 GeV, 0.25 GeV, 0.2 mm", "PC": "2mu2e, 1000 GeV, 0.25 GeV, 2.0 mm",
    "era_2022": "4mu, 2022 era file", "era_2022EE": "4mu, 2022EE era file", "era_2023": "4mu, 2023 era file",
    "era_2023BPix": "4mu, 2023BPix era file", "era_2024": "4mu, 2024 era file",
    "s2a": "TTALPto2Mu, cτ 100 mm", "s2b": "TTALPto2Mu, cτ 1000 mm",
    "Muon_2022D": "2022D data", "Muon0_2023C": "2023C data", "Muon0_2024D": "2024D data",
}
DEFS = {"G": "fixed windows", "G2": "pT-scaled windows"}
COLORS = {"ref": "black", "G": "#1f77b4", "G2": "#d62728"}


# ----------------------------------------------------------------------------- tools

def tools():
    """The modules g_vs_ref and g2lib of frozen_test/tools/, imported unchanged."""
    if TOOLS not in sys.path:
        sys.path.insert(0, TOOLS)
    import g2lib
    import g_vs_ref
    return g_vs_ref, g2lib


def ref_args(tag):
    """Reference line of a sample: the last line of frozen_test/samples/refs.txt for the tag (as in g2_report.py), or of
    frozen_test/out_of_sample/oos_refs.txt for the chunks of further events read after the test (tags O...), with
    <PROTO_WORK> replaced by the development area."""
    rf = os.path.join(FROZEN, "out_of_sample", "oos_refs.txt") if tag.startswith("O") else os.path.join(FROZEN, "samples", "refs.txt")
    lines = [l.split() for l in open(rf) if l.split() and l.split()[0] == tag]
    if not lines:
        raise KeyError(tag)
    toks = [t.replace("<PROTO_WORK>", PROTO_WORK) for t in lines[-1][1:]]
    out = {"ref": [], "dsa_table": "DSAMuon", "prefix": "", "mu_table": "Muon", "mu_outer": ("outerEta", "outerPhi"),
           "nseg_ceil6": False}
    i = 0
    while i < len(toks):
        t = toks[i]
        if t == "--ref":
            i += 1
            while i < len(toks) and not toks[i].startswith("--"):
                out["ref"].append(toks[i])
                i += 1
            continue
        if t == "--ref-dsa-table":
            out["dsa_table"] = toks[i + 1]; i += 2; continue
        if t == "--ref-prefix":
            out["prefix"] = toks[i + 1]; i += 2; continue
        if t == "--ref-mu-table":
            out["mu_table"] = toks[i + 1]; i += 2; continue
        if t == "--ref-mu-outer":
            out["mu_outer"] = (toks[i + 1], toks[i + 2]); i += 3; continue
        if t == "--ref-nseg-ceil6":
            out["nseg_ceil6"] = True; i += 1; continue
        raise ValueError(f"{tag}: unknown token {t}")
    return out


def g2_file(tag):
    return os.path.join(G2_DIR, f"{tag}_g2.root")


# ----------------------------------------------------------------------------- statistics

def cp(k, n, cl=0.95):
    """Clopper-Pearson interval, as in g2_report.py (two-sided, 95% by default). Returns (k/n, low, high)."""
    k, n = np.asarray(k, float), np.asarray(n, float)
    a = (1 - cl) / 2
    with np.errstate(invalid="ignore", divide="ignore"):
        lo = np.where(k == 0, 0.0, beta.ppf(a, k, n - k + 1))
        hi = np.where(k == n, 1.0, beta.ppf(1 - a, k + 1, n - k))
        p = k / n
    return p, lo, hi


def dphi(x, y):
    return (x - y + np.pi) % (2 * np.pi) - np.pi


# ----------------------------------------------------------------------------- caching

def cached(name, build, rebuild=False):
    """DataFrame `name` from the cache, or build() it and store it."""
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, name + ".parquet")
    if os.path.exists(path) and not rebuild:
        return pd.read_parquet(path)
    df = build()
    df.to_parquet(path, index=False)
    return df


# ----------------------------------------------------------------------------- per-muon tables

GEN = ["GenPart_pdgId", "GenPart_status", "GenPart_eta", "GenPart_phi", "GenPart_vx", "GenPart_vy", "DSAMuon_charge"]


def _gen_lxy(R, X, base):
    """Generated Lxy of the muon each selected DSA muon is matched to, by the rule of truth_g3d.py: the nearest
    generated final-state muon (|pdgId| 13, status 1) of the same charge within dR < 0.3 of the reconstructed
    direction; NaN without a match. One value per row of `base` (True entries, event order)."""
    out = []
    for ie in range(len(R)):
        b = ak.to_numpy(base[ie])
        if not b.any():
            continue
        pdg = ak.to_numpy(X.GenPart_pdgId[ie]); st = ak.to_numpy(X.GenPart_status[ie])
        gi = np.flatnonzero((abs(pdg) == 13) & (st == 1))
        deta, dph, dq = ak.to_numpy(R.DSAMuon_eta[ie]), ak.to_numpy(R.DSAMuon_phi[ie]), ak.to_numpy(X.DSAMuon_charge[ie])
        if len(gi) == 0:
            out += [np.nan] * int(b.sum())
            continue
        geta = ak.to_numpy(X.GenPart_eta[ie])[gi]; gphi = ak.to_numpy(X.GenPart_phi[ie])[gi]
        gq = -np.sign(pdg[gi])
        lxy = np.hypot(ak.to_numpy(X.GenPart_vx[ie])[gi], ak.to_numpy(X.GenPart_vy[ie])[gi])
        for i in np.flatnonzero(b):
            dr = np.hypot(deta[i] - geta, dphi(dph[i], gphi))
            dr = np.where(gq == dq[i], dr, np.inf)
            j = int(np.argmin(dr))
            out.append(lxy[j] if dr[j] < 0.3 else np.nan)
    return np.array(out, float)


def _load_three(tag):
    """Reference, fixed windows and pT-scaled windows of one sample, joined as g2_report.three() joins them."""
    gv, _ = tools()
    a = ref_args(tag)
    R = gv.load(a["ref"], a["dsa_table"], a["prefix"], a["mu_table"], a["mu_outer"], a["nseg_ceil6"])
    f = [g2_file(tag)]
    X = {"G": gv.load(f, "DSAMuon", "G_", "Muon", ("gOuterEta", "gOuterPhi")),
         "G2": gv.load(f, "DSAMuon", "G2_", "Muon", ("g2OuterEta", "g2OuterPhi"))}
    nref, ng = len(R), len(X["G"])
    _, iR, iG = np.intersect1d(gv.keyrec(R), gv.keyrec(X["G"]), return_indices=True)
    R, X = R[iR], {k: v[iG] for k, v in X.items()}
    same = ak.to_numpy(ak.num(R.DSAMuon_pt) == ak.num(X["G"].DSAMuon_pt))
    R, X = R[same], {k: v[same] for k, v in X.items()}
    meta = {"events_ref": nref, "events_g": ng, "events_common": int(len(iR)), "events_used": int(same.sum())}
    return R, X, a, iR[same], meta


def build_tables(tag):
    """Three tables of one sample (reference against the two definitions, same muons as g2_report.py):
    muons: one row per selected DSA muon (both sides select it, kinematics within 1e-3), with the decisions
        (keep_*) and near flags (near_*: a good PF muon within dR < 0.4) of reference, fixed and pT-scaled windows, the
        distance to the nearest good PF muon (dr_pf, momentum directions at the vertex; inf without one), the
        outer directions of both sides, and on simulation the generated Lxy of the matched muon (cm);
    pairs: one row per (selected DSA muon, match slot) whose PF muon is valid and good, on the reference side: the
        quantities cut "all" reads (shared count n, nSegments, outer dR) and on both rebuilt sides the shared count of
        the same PF muon;
    pf: one row per good PF muon (reference side), with the outer direction of the reference and of the rebuilt
        columns (the two definitions share it)."""
    gv, _ = tools()
    R, X, a, iR, meta = _load_three(tag)
    g = X["G"]
    close = ((abs(R.DSAMuon_pt - g.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - g.DSAMuon_eta) < 1e-3)
             & (abs(gv.dphi(R.DSAMuon_phi, g.DSAMuon_phi)) < 1e-3))
    dR, dX = gv.decide(R), {k: gv.decide(v) for k, v in X.items()}
    base = dR["sel"] & dX["G"]["sel"] & close
    fl = lambda x: ak.to_numpy(ak.flatten(x[base]))
    nd = ak.num(R.DSAMuon_pt)
    bc = lambda x: ak.broadcast_arrays(x, R.DSAMuon_pt)[0]
    good = ((R.Muon_looseId > 0) & (R.Muon_pt > 5) & (abs(R.Muon_eta) < 2.4)
            & (R.Muon_trkNumDTHits + R.Muon_trkNumCSCHits > 3))
    pairs = ak.cartesian({"d": ak.zip({"eta": R.DSAMuon_eta, "phi": R.DSAMuon_phi}),
                          "m": ak.zip({"eta": R.Muon_eta, "phi": R.Muon_phi, "good": good})}, nested=True)
    dr = np.sqrt((pairs.d.eta - pairs.m.eta) ** 2 + gv.dphi(pairs.d.phi, pairs.m.phi) ** 2)
    dr_pf = ak.fill_none(ak.min(ak.where(pairs.m.good, dr, np.inf), axis=2), np.inf)
    idx_in_event = ak.local_index(R.DSAMuon_pt)
    m = pd.DataFrame({
        "tag": tag, "run": fl(bc(R.run)), "lumi": fl(bc(R.luminosityBlock)), "event": fl(bc(R.event)),
        "idx": fl(idx_in_event), "pt": fl(R.DSAMuon_pt), "eta": fl(R.DSAMuon_eta), "phi": fl(R.DSAMuon_phi),
        "nseg_ref": fl(R.DSAMuon_nSegments), "nseg_def": fl(g.DSAMuon_nSegments),
        "outer_eta_ref": fl(R.DSAMuon_outerEta), "outer_phi_ref": fl(R.DSAMuon_outerPhi),
        "outer_eta_def": fl(g.DSAMuon_outerEta), "outer_phi_def": fl(g.DSAMuon_outerPhi),
        "keep_ref": fl(dR["keep_nv"]), "keep_G": fl(dX["G"]["keep_nv"]), "keep_G2": fl(dX["G2"]["keep_nv"]),
        "near_ref": fl(dR["near_nv"]), "near_G": fl(dX["G"]["near_nv"]), "near_G2": fl(dX["G2"]["near_nv"]),
        "dr_pf": fl(dr_pf).astype(float)})
    if tag not in DATA_TAGS:
        Xg = ak.concatenate([uproot.open(f)["Events"].arrays(GEN) for f in a["ref"]])[iR]
        m["lxy"] = _gen_lxy(R, Xg, base)
    for k, v in meta.items():
        m.attrs[k] = v
    # pairs: reference slots with a valid, good PF muon
    nmu = ak.num(R.Muon_pt)
    pad = lambda x: ak.fill_none(ak.pad_none(x, 1, clip=False), 0)
    rows = []
    for k in range(1, 6):
        idx = ak.values_astype(R[f"DSAMuon_muonMatch{k}idx"], np.int64)
        valid = (idx >= 0) & (idx < nmu)
        safe = ak.where(valid, idx, 0)
        gd = ak.where(valid, pad(good)[safe] > 0, False)
        use = base & valid & gd
        moe, mop = pad(R.Muon_outerEta)[safe], pad(R.Muon_outerPhi)[safe]
        miss = ((R.DSAMuon_outerEta == -5) & (R.DSAMuon_outerPhi == -5)) | ((moe == -5) & (mop == -5))
        dro = ak.where(miss, np.inf, np.sqrt((R.DSAMuon_outerEta - moe) ** 2 + gv.dphi(R.DSAMuon_outerPhi, mop) ** 2))
        cnt = {}
        for x, rec in X.items():   # the rebuilt count of the same PF muon, whatever its slot
            c = ak.zeros_like(R.DSAMuon_pt)
            for kk in range(1, 6):
                c = ak.where(ak.values_astype(rec[f"DSAMuon_muonMatch{kk}idx"], np.int64) == idx, rec[f"DSAMuon_muonMatch{kk}"], c)
            cnt[x] = c
        f2 = lambda x: ak.to_numpy(ak.flatten(x[use]))
        rows.append(pd.DataFrame({
            "tag": tag, "event": f2(bc(R.event)), "idx": f2(idx_in_event), "slot": k, "pf": f2(idx),
            "pf_pt": f2(pad(R.Muon_pt)[safe]), "dsa_pt": f2(R.DSAMuon_pt),
            "n_ref": f2(R[f"DSAMuon_muonMatch{k}"]), "nseg_ref": f2(R.DSAMuon_nSegments), "dro_ref": f2(dro).astype(float),
            "n_G": f2(cnt["G"]), "n_G2": f2(cnt["G2"]), "keep_ref": f2(dR["keep_nv"])}))
    p = pd.concat(rows, ignore_index=True)
    # PF muons: the rebuilt side has the same PF muons in the same order (pt checked)
    same_pt = ak.all(abs(R.Muon_pt - X["G2"].Muon_pt) <= 1e-3 * abs(R.Muon_pt), axis=1)
    gm = good & same_pt
    fm = lambda x: ak.to_numpy(ak.flatten(x[gm]))
    pf = pd.DataFrame({"tag": tag, "pt": fm(R.Muon_pt), "eta": fm(R.Muon_eta),
                       "outer_eta_ref": fm(R.Muon_outerEta), "outer_phi_ref": fm(R.Muon_outerPhi),
                       "outer_eta_def": fm(X["G2"].Muon_outerEta), "outer_phi_def": fm(X["G2"].Muon_outerPhi)})
    pf.attrs["events_with_unequal_pf"] = int((~ak.to_numpy(same_pt)).sum())
    return m, p, pf


def tables(tag, rebuild=False):
    """(muons, pairs, pf) of one sample, from the cache or rebuilt (build_tables)."""
    names = [f"{tag}_{w}" for w in ("muons", "pairs", "pf")]
    paths = [os.path.join(CACHE, n + ".parquet") for n in names]
    if rebuild or not all(os.path.exists(p) for p in paths):
        os.makedirs(CACHE, exist_ok=True)
        for df, p in zip(build_tables(tag), paths):
            df.to_parquet(p, index=False)
    return tuple(pd.read_parquet(p) for p in paths)


def counts(m, x):
    """The counts g2_report.py prints for definition x on a muon table (selected DSA muons, no eta-phi veto)."""
    kr, kx = m.keep_ref.values, m["keep_" + x].values
    inR, inX = kr & m.near_ref.values, kx & m["near_" + x].values
    c = lambda v: int(np.sum(v))
    return dict(n=len(kr), kk=c(kr & kx), a=c(kr & ~kx), b=c(~kr & kx), rr=c(~kr & ~kx), Nref=c(inR), NX=c(inX),
                an=c(inR & ~inX), bn=c(inX & ~inR))


# ----------------------------------------------------------------------------- reading the committed reports

ROWRE = re.compile(r"^(\S+) \| ([\d, ]*) \| (frozen G|successor) \| (\d+) \| (\d+) \| (\d+) \| (\d+)/(\d+) = [\d.]+% "
                   r"\[([\d.]+), ([\d.]+)\] \| ([^|]+) \| ([^|]+) \| (\d+)/(\d+) = ([\d.]+) \+- ([\d.]+)\s+([^|]*) \|")


def parse_report(path):
    """Decision rows of a g2_report.py printout: {(group, tag, 'G'|'G2'): dict}. tag 'POOLED' for the pooled lines."""
    out, group = {}, None
    for line in open(path):
        if line.startswith("===== group "):
            group = line.split()[2]
            continue
        mm = ROWRE.match(line.strip())
        if not mm:
            continue
        tag, _, d, n, a, b, ok, n2, lo, hi, g3a, g3b, nx, nref, ratio, err, g3f = mm.groups()
        x = "G" if d == "frozen G" else "G2"
        out[(group, tag, x)] = dict(n=int(n), a=int(a), b=int(b), agree=int(ok), lo=float(lo), hi=float(hi),
                                    g3a=g3a.strip(), g3b=g3b.strip(), NX=int(nx), Nref=int(nref), ratio=float(ratio),
                                    ratio_err=float(err), g3f=g3f.strip())
    return out


def parse_g3b(text):
    """'k/n = p% [lo, hi]  verdict' of the G3b column -> (k, n, lo, hi, verdict)."""
    mm = re.match(r"(\d+)/(\d+) = [\d.]+% \[([\d.]+), ([\d.]+)\]\s+(.*)", text)
    return int(mm.group(1)), int(mm.group(2)), float(mm.group(3)), float(mm.group(4)), mm.group(5)


def parse_lxy_bins(path=os.path.join(RESULTS, "g3a_lxy_bins.txt")):
    """{('G'|'G2', tag or 'collimated'): [(label, n, discordant), ...]} of g3a_lxy_bins.txt."""
    out, x, tag = {}, None, None
    for line in open(path):
        if line.startswith("====="):
            x = "G" if "(G)" in line else "G2"
        elif re.match(r"^(T\w+):", line):
            tag = line.split(":")[0]
        elif line.startswith("collimated files added together"):
            tag = "collimated"
        elif "Lxy" in line and "|" in line:
            mm = re.match(r"\s+Lxy\s+(\S+) cm \| muons\s+(\d+) \| discordant\s+(\d+)", line)
            out.setdefault((x, tag), []).append((mm.group(1), int(mm.group(2)), int(mm.group(3))))
    return out


def parse_cutflow(path):
    """{channel: [(step, raw events)]} of a <TAG>_<def>_cutflow.txt (same reading as g2_report.cutflow)."""
    out, ch = {}, None
    for l in open(path):
        if l.startswith("== "):
            ch = l[3:].strip()
            out[ch] = []
        elif " raw " in l and ch is not None:
            name, val = l.rsplit(" raw ", 1)
            out[ch].append((name.strip(), int(float(val))))
    return out


# ----------------------------------------------------------------------------- figures

def set_style():
    plt.style.use(hep.style.CMS)
    plt.rcParams["savefig.bbox"] = "tight"
    plt.rcParams["figure.dpi"] = 80


def labels(axes, data=False, com=13.6, fontsize=None):
    """CMS label on every panel of a finished figure, once, after every artist exists (as an_style.cms_sim_labels:
    the canvas is drawn and the layout frozen first). data=True (or one flag per panel, True for
    any panel holding data, alone or with simulation): "CMS Work in progress", no luminosity."""
    axes = list(np.ravel(np.asarray(axes, dtype=object)))
    flags = list(data) if isinstance(data, (list, tuple)) else [data] * len(axes)
    fig = axes[0].figure
    while getattr(fig, "figure", fig) is not fig:   # a subfigure: its root figure holds the layout engine
        fig = fig.figure
    fig.canvas.draw()
    if fig.get_layout_engine() is not None:
        fig.set_layout_engine("none")
    for ax, d in zip(axes, flags):
        fs = fontsize or ax.xaxis.label.get_fontsize()
        if d:   # any panel holding data, alone or with simulation
            hep.cms.label("Work in progress", ax=ax, data=True, com=com, loc=0, fontsize=fs)
        else:
            hep.cms.label(ax=ax, data=False, com=com, loc=0, fontsize=fs)


def save(fig, name):
    """Vector PDF into notebooks/figures/ (untracked)."""
    os.makedirs(FIG_DIR, exist_ok=True)
    path = os.path.join(FIG_DIR, f"{name}.pdf")
    fig.savefig(path)
    return path


def opaque_legend(ax, **kw):
    kw.setdefault("frameon", True)
    leg = ax.legend(facecolor="white", edgecolor="none", framealpha=0.92, **kw)
    return leg


def log_minor(ax, axis="y"):
    from matplotlib.ticker import LogLocator
    loc = LogLocator(base=10, subs=np.arange(2, 10) * 0.1, numticks=100)
    (ax.yaxis if axis == "y" else ax.xaxis).set_minor_locator(loc)


def eff_points(x, passed, edges, min_n=20):
    """Per bin of x: (centres, half-widths, k, n, p, lo, hi) for bins with at least min_n entries (95% CP)."""
    x, passed = np.asarray(x, float), np.asarray(passed, bool)
    n, _ = np.histogram(x, edges)
    k, _ = np.histogram(x[passed], edges)
    c, w = 0.5 * (edges[1:] + edges[:-1]), 0.5 * (edges[1:] - edges[:-1])
    use = n >= min_n
    p, lo, hi = cp(k[use], n[use])
    return c[use], w[use], k[use], n[use], p, lo, hi


def draw_eff(ax, x, passed, edges, min_n=20, **kw):
    c, w, k, n, p, lo, hi = eff_points(x, passed, edges, min_n)
    ax.errorbar(c, p, xerr=w, yerr=[p - lo, hi - p], fmt="o", ms=6, capsize=0, **kw)
    return k, n


# ----------------------------------------------------------------------------- notebook 01: identity of the DSA columns

IDENTITY_PAIRS = {
    # name: (production-layout ntuple made by our producer from MiniAOD,
    #        central or same-job EXONanoAOD of the same events)
    "ttalp_ctau100": (PROTO_WORK + "/condor_r4/out/s2a_production_ws20.root",
                      PROBE + "/C2/data/nano_ctau-1e2mm-MALP-7_91a2867c.root"),
    "ttalp_ctau1000": (PROTO_WORK + "/condor_r4/out/s2b_production_ws20.root",
                       PROBE + "/C2/data/nano_ctau-1e3mm-MALP-7_1526d8aa.root"),
    "signal_S1": (PROTO_WORK + "/r4s1f/S1_production_ws20.root",
                  PROBE + "/C1/out/exo16_inNANOAODSIM.root"),
}
IDENTITY_TITLES = {"ttalp_ctau100": "TTALPto2Mu, cτ 100 mm (central 2024)",
                   "ttalp_ctau1000": "TTALPto2Mu, cτ 1000 mm (central 2024)",
                   "signal_S1": "SIDM 4mu, 200 GeV, 1.2 GeV, 4.8 mm (private 2024)"}
# columns written from the track alone; the cross-cleaning columns (nSegments, muonMatch*, outerEta/Phi) are not
# compared here: the EXONanoAOD ones come from the hits, those of our producer from the definition of section 2
IDENTITY_COLS = ["pt", "eta", "phi", "charge", "ptErr", "etaErr", "phiErr", "dxy", "dz", "vx", "vy", "vz", "chi2",
                 "ndof", "normChi2", "trkNumHits", "trkNumDTHits", "trkNumCSCHits", "trkNumPlanes", "displacedID",
                 "dzPV", "dzPVErr", "dxyPVTraj", "dxyPVTrajErr", "dxyPVSigned", "dxyPVSignedErr", "ip3DPVSigned",
                 "ip3DPVSignedErr"]


def _read_events(path, cols, keys=None):
    t = uproot.open(path)["Events"]
    k = t.arrays(["run", "luminosityBlock", "event"])
    rec = np.rec.fromarrays([ak.to_numpy(k.run).astype(np.int64), ak.to_numpy(k.luminosityBlock).astype(np.int64),
                             ak.to_numpy(k.event).astype(np.int64)], names="run,lumi,event")
    if keys is None:
        return rec, t.arrays(cols), np.arange(len(rec))
    sel = np.flatnonzero(np.isin(rec, keys))
    lo, hi = int(sel.min()), int(sel.max()) + 1
    a = t.arrays(cols, entry_start=lo, entry_stop=hi)
    return rec[sel], a[sel - lo], sel


def build_identity(name):
    """One row per DSA muon of the events both files hold, rows joined by position after checking that the event has
    the same number of DSA muons on both sides: the columns of both files (mini_<c>, nano_<c>)."""
    mini_path, nano_path = IDENTITY_PAIRS[name]
    cols = [f"DSAMuon_{c}" for c in IDENTITY_COLS]
    kM, aM, _ = _read_events(mini_path, cols)
    kN, aN, _ = _read_events(nano_path, cols, keys=kM)
    _, iM, iN = np.intersect1d(kM, kN, return_indices=True)
    aM, aN = aM[iM], aN[iN]
    same = ak.to_numpy(ak.num(aM.DSAMuon_pt) == ak.num(aN.DSAMuon_pt))
    df = pd.DataFrame({"run": np.repeat(kM[iM].run[same], ak.to_numpy(ak.num(aM.DSAMuon_pt[same]))),
                       "event": np.repeat(kM[iM].event[same], ak.to_numpy(ak.num(aM.DSAMuon_pt[same])))})
    for c in IDENTITY_COLS:
        df["mini_" + c] = ak.to_numpy(ak.flatten(aM["DSAMuon_" + c][same]))
        df["nano_" + c] = ak.to_numpy(ak.flatten(aN["DSAMuon_" + c][same]))
    df.attrs.update(events_mini=int(len(kM)), events_nano_in_range=int(len(kN)), events_joined=int(len(iM)),
                    events_same_count=int(same.sum()))
    return df, dict(events_mini=int(len(kM)), events_joined=int(len(iM)), events_dsa_count_differs=int((~same).sum()))


def identity(name, rebuild=False):
    path = os.path.join(CACHE, f"identity_{name}.parquet")
    meta_path = os.path.join(CACHE, f"identity_{name}.json")
    if rebuild or not (os.path.exists(path) and os.path.exists(meta_path)):
        import json
        os.makedirs(CACHE, exist_ok=True)
        df, meta = build_identity(name)
        df.to_parquet(path, index=False)
        json.dump(meta, open(meta_path, "w"))
    import json
    return pd.read_parquet(path), json.load(open(meta_path))


# ----------------------------------------------------------------------------- notebook 02: segment-level table

# Development samples whose reference columns come from the AOD-based producer, run by a development version of our
# producer's package on the AOD of the same events, side by side with the definition (tables DSAMuonMA, MuonMA,
# DSAMuonMASeg). Only these files carry, per segment match of a PF muon, the reference's own decision: isRef = 1 when
# the segment is one of the DSA track's own segments (from its hits, which AOD keeps). The diagnostic files that our
# producer writes from MiniAOD have isRef = -1 everywhere.
SEG_TAGS = ["S1", "s2a", "s2b", "Muon0_2024D"]
SEG_COLS = ["dsaIdx", "muIdx", "rawId", "subdet", "station", "dx", "dy", "hasPhi", "hasZed", "hitStation", "propOk",
            "isRef", "shared"]


def seg_files(tag):
    return ref_args(tag)["ref"]


def build_segments(tag):
    """Two tables of one development sample, from its reference files (made from AOD).
    rows: one row per (selected DSA muon, PF muon among the first five, segment match of that PF muon) with
        the residuals dx, dy (cm) of the propagated DSA track at the segment, whether x and y are measured (xt, yt:
        a DT segment without a phi or z projection is not tested in that coordinate), live (the DSA track has hits
        in that station and the propagation reached the chamber), isRef (the reference counts the segment as shared),
        shared_G (the stored flag of the fixed windows) and pass_G, pass_G2 (the windows of g2lib applied to dx, dy);
    pairs: one row per (selected DSA muon, PF muon among the first five) with the number of chambers counted as
        shared, per subdetector and in total, by the reference (chambers with an isRef segment), the fixed and the
        pT-scaled windows, and the stored match columns of the reference and of the fixed windows for the same PF
        muon."""
    _, g2lib = tools()
    files = seg_files(tag)
    br = (["run", "luminosityBlock", "event", "DSAMuon_pt", "DSAMuon_eta", "DSAMuon_displacedID", "Muon_pt", "Muon_eta",
           "Muon_looseId", "MuonMA_trkNumDTHits", "MuonMA_trkNumCSCHits"]
          + [f"DSAMuonMASeg_{c}" for c in SEG_COLS]
          + [f"DSAMuonMA_{p}muonMatch{k}{s}" for p in ("ref_", "G_") for k in range(1, 6) for s in ("", "idx")])
    A = ak.concatenate([uproot.open(f)["Events"].arrays(br) for f in files])
    fl = lambda x: ak.to_numpy(ak.flatten(x))
    nd = ak.to_numpy(ak.num(A.DSAMuon_pt))
    nm = ak.to_numpy(ak.num(A.Muon_pt))
    nx = ak.to_numpy(ak.num(A.DSAMuonMASeg_dsaIdx))
    off = np.concatenate([[0], np.cumsum(nd)[:-1]]).astype(np.int64)
    moff = np.concatenate([[0], np.cumsum(nm)[:-1]]).astype(np.int64)
    g = lambda c: fl(A[f"DSAMuonMASeg_{c}"])
    ev = np.repeat(np.arange(len(A)), nx)
    rd = np.repeat(off, nx) + g("dsaIdx").astype(np.int64)
    rmu = g("muIdx").astype(np.int64)
    dpt, deta, did = fl(A.DSAMuon_pt), fl(A.DSAMuon_eta), fl(A.DSAMuon_displacedID)
    sel = (dpt > 10) & (abs(deta) < 2.4) & (did > 0)
    mgood = ((fl(A.Muon_looseId) > 0) & (fl(A.Muon_pt) > 5) & (abs(fl(A.Muon_eta)) < 2.4)
             & (fl(A.MuonMA_trkNumDTHits) + fl(A.MuonMA_trkNumCSCHits) > 3))
    sub = g("subdet").astype(np.int64)
    isdt = sub == 1
    rows = pd.DataFrame({
        "ev": ev, "dsa": rd, "mu": rmu, "raw": g("rawId").astype(np.int64) & 0xffffffff, "subdet": sub,
        "station": g("station").astype(np.int64), "dx": g("dx").astype(float), "dy": g("dy").astype(float),
        "xt": ~isdt | (g("hasPhi") > 0), "yt": ~isdt | (g("hasZed") > 0),
        "live": (g("hitStation") > 0) & (g("propOk") > 0), "isRef": g("isRef").astype(np.int64),
        "shared_G": g("shared") > 0, "dsa_pt": dpt[rd], "dsa_eta": deta[rd], "sel": sel[rd],
        "mu_pt": fl(A.Muon_pt)[np.repeat(moff, nx) + rmu], "mu_good": mgood[np.repeat(moff, nx) + rmu]})
    for x, name in (("G", g2lib.FROZEN), ("G2", "(3 x 5) * max(1, 20/pT)")):
        wx, wy = g2lib.window_xy(g2lib.WINDOWS[name], rows.dsa_pt.values)
        rows["pass_" + x] = (rows.live & (~rows.xt | (rows.dx.abs() < wx)) & (~rows.yt | (rows.dy.abs() < wy))).values
    rows["tag"] = tag
    # pairs (DSA muon, PF muon 0-4) of selected DSA muons
    nsel = np.flatnonzero(sel)
    dsa_ev = np.repeat(np.arange(len(A)), nd)
    pr = []
    for j in range(5):
        has = nm[dsa_ev[nsel]] > j
        pr.append(pd.DataFrame({"ev": dsa_ev[nsel][has], "dsa": nsel[has], "mu": j}))
    pairs = pd.concat(pr, ignore_index=True)
    pairs["mu_good"] = mgood[moff[pairs.ev.values] + pairs.mu.values]
    pairs["mu_pt"] = fl(A.Muon_pt)[moff[pairs.ev.values] + pairs.mu.values]
    pairs["dsa_pt"] = dpt[pairs.dsa.values]
    key = lambda d: d.dsa.values * 8 + d.mu.values
    r = rows[rows.sel]
    for x, m in (("ref", r.isRef.values == 1), ("G", r.pass_G.values), ("G2", r.pass_G2.values)):
        for s, sm in (("DT", r.subdet.values == 1), ("CSC", r.subdet.values == 2), ("all", np.ones(len(r), bool))):
            u = np.unique(np.stack([key(r)[m & sm], r.raw.values[m & sm]]), axis=1)
            cnt = pd.Series(1, index=u[0]).groupby(level=0).sum() if u.size else pd.Series(dtype=int)
            pairs[f"n_{x}_{s}"] = cnt.reindex(key(pairs), fill_value=0).values
    for p in ("ref_", "G_"):
        stored = np.zeros(len(pairs))
        for k in range(1, 6):
            c = fl(A[f"DSAMuonMA_{p}muonMatch{k}"])[pairs.dsa.values]
            i = fl(A[f"DSAMuonMA_{p}muonMatch{k}idx"])[pairs.dsa.values]
            stored = np.where(i == pairs.mu.values, c, stored)
        pairs[f"stored_{p}"] = stored
    pairs["tag"] = tag
    rows.attrs["events"] = len(A)
    return rows, pairs


def segments(tag, rebuild=False):
    paths = [os.path.join(CACHE, f"{tag}_seg_{w}.parquet") for w in ("rows", "pairs")]
    if rebuild or not all(os.path.exists(p) for p in paths):
        os.makedirs(CACHE, exist_ok=True)
        for df, p in zip(build_segments(tag), paths):
            df.to_parquet(p, index=False)
    return tuple(pd.read_parquet(p) for p in paths)


SEG_CHECK_DIAG = ["s2a"]   # diagnostic file from MiniAOD whose rows are compared with the reference files (AOD)


def seg_rows_vs_diag(tag="s2a"):
    """Rows of the auxiliary table in the reference files (made from AOD) against those of the diagnostic file that our
    producer wrote from MiniAOD for the same events (g5): number of events joined, rows compared, rows whose dx, dy or
    stored flag differ."""
    files = seg_files(tag)
    cols = ["dsaIdx", "muIdx", "rawId", "dx", "dy", "shared"]
    keys = ["run", "luminosityBlock", "event"]
    a = ak.concatenate([uproot.open(f)["Events"].arrays(keys + [f"DSAMuonMASeg_{c}" for c in cols]) for f in files])
    b = uproot.open(f"{G5_OUT}/{tag}_diag.root")["Events"].arrays(keys + [f"DSAMuonSeg_{c}" for c in cols])
    rec = lambda x: np.rec.fromarrays([ak.to_numpy(x[k]).astype(np.int64) for k in keys], names="r,l,e")
    _, ia, ib = np.intersect1d(rec(a), rec(b), return_indices=True)
    a, b = a[ia], b[ib]
    same_n = ak.to_numpy(ak.num(a.DSAMuonMASeg_dx) == ak.num(b.DSAMuonSeg_dx))
    out = dict(events_joined=int(len(ia)), events_row_count_differs=int((~same_n).sum()),
               rows=int(ak.sum(ak.num(a.DSAMuonMASeg_dx[same_n]))))
    for c in cols:
        x = ak.to_numpy(ak.flatten(a[f"DSAMuonMASeg_{c}"][same_n])).astype(float)
        y = ak.to_numpy(ak.flatten(b[f"DSAMuonSeg_{c}"][same_n])).astype(float)
        d = x != y
        out[f"{c}_differ"] = int(d.sum())
        out[f"{c}_max_abs_diff"] = float(np.abs(x - y)[d].max()) if d.any() else 0.0
    return out


# ----------------------------------------------------------------------------- notebook 00: files of the study

PR_BRANCH = "run3-miniaod-ntuples-pr"   # read with git show when a study file is missing from the working tree
PROBE_OUT = PROBE + "/probe_outputs"     # copies of probe outputs kept only on the study's development branch


def study_file(rel, branch=None):
    """Text of a file of the study (path relative to run3_miniaod_ntuples/) and where it was read: "this branch: <rel>"
    if the file is in the working tree, else `git show <branch>:<path>` of this repository (branch: PR_BRANCH by
    default)."""
    import subprocess
    path = os.path.join(STUDY, rel)
    if os.path.exists(path):
        return open(path).read(), "this branch: " + rel
    repo = STUDY[:STUDY.index("/sidm/studies")]
    spec = f"{branch or PR_BRANCH}:sidm/studies/run3_miniaod_ntuples/{rel}"
    text = subprocess.run(["git", "-C", repo, "show", spec], check=True, capture_output=True, text=True).stdout
    return text, "git show " + spec


def probe_output(rel):
    """Text and path of a probe output (path relative to probes/) that is kept only on the study's development
    branch: a copy of the committed file is read from PROBE_OUT (listed in inputs.txt)."""
    path = os.path.join(PROBE_OUT, rel)
    return open(path).read(), path


# ----------------------------------------------------------------------------- one naming of the samples

# tag -> (what it is). Signal points: channel, m(Bs), m(Zd), ctau. The 2024 signal points of the further events read
# after the test are a to h (the groups of frozen_test/out_of_sample/), with the two collimated test points named after
# their test files; 2018 signal samples are R01 to R18 in the order of probes/signal_columns/.
_SIG = lambda ch, mbs, mzd, ct: f"{ch}, m(Bs) = {mbs} GeV, m(Zd) = {mzd} GeV, cτ = {ct} mm"
KEY = {
    "S1": "2024 SIDM signal, " + _SIG("4mu", 200, 1.2, 4.8) + ", 300 events (development)",
    "era_2024": "2024 SIDM signal, " + _SIG("4mu", 200, 1.2, 4.8) + ", 200 events, test file of the signal production (development)",
    "P1": "2024 SIDM signal, " + _SIG("4mu", 1000, 0.25, 2.0) + ", file L000 (development)",
    "P2": "2024 SIDM signal, " + _SIG("4mu", 1000, 1.2, 0.96) + ", file L000 (development)",
    "PA": "2024 SIDM signal, " + _SIG("4mu", 1000, 0.25, 0.2) + ", file L000 (development)",
    "PB": "2024 SIDM signal, " + _SIG("2mu2e", 1000, 0.25, 0.2) + ", file L000 (development)",
    "PC": "2024 SIDM signal, " + _SIG("2mu2e", 1000, 0.25, 2.0) + ", file L000 (development)",
    "PD": "2024 SIDM signal, " + _SIG("4mu", 500, 0.25, 4.0) + ", file L000 (development)",
    "TP1": "2024 SIDM signal, " + _SIG("4mu", 1000, 1.2, 0.96) + ", file L001 (test)",
    "TP2": "2024 SIDM signal, " + _SIG("4mu", 1000, 1.2, 0.96) + ", file L002 (test)",
    "TA1": "2024 SIDM signal, " + _SIG("4mu", 1000, 0.25, 0.2) + ", file L001 (test)",
    "TA2": "2024 SIDM signal, " + _SIG("4mu", 1000, 0.25, 0.2) + ", file L002 (test)",
    "TB1": "2024 SIDM signal, " + _SIG("2mu2e", 1000, 0.25, 0.2) + ", file L001 (test)",
    "s2a": "central TTALPto2Mu 2024, m(ALP) = 7 GeV, cτ = 100 mm, 3,973 events (development)",
    "s2b": "central TTALPto2Mu 2024, m(ALP) = 7 GeV, cτ = 1000 mm, 4,178 events (development)",
    "T1000": "central TTALPto2Mu 2024, m(ALP) = 7 GeV, cτ = 1000 mm, four other lumi sections (test)",
    "Muon_2022D": "data, Muon Run2022D, one file pair (development)", "Muon0_2023C": "data, Muon0 Run2023C, one file pair (development)",
    "Muon0_2024D": "data, Muon0 Run2024D, run 380624, lumi sections 616-617 (development)",
    "T22F": "data, Muon Run2022F, one file (test)", "T23D": "data, Muon0 Run2023D, three files (test)",
    "T24I": "data, Muon0 Run2024I, run 386604, lumi section 223 (test)",
    "era_2022": "2022 SIDM signal, " + _SIG("4mu", 200, 1.2, 4.8) + ", 200 events (development)",
    "era_2022EE": "2022EE SIDM signal, " + _SIG("4mu", 200, 1.2, 4.8) + ", 200 events (development)",
    "era_2023": "2023 SIDM signal, " + _SIG("4mu", 200, 1.2, 4.8) + ", 200 events (development)",
    "era_2023BPix": "2023BPix SIDM signal, " + _SIG("4mu", 200, 1.2, 4.8) + ", 200 events (development)",
    "a": "2024 SIDM signal point " + _SIG("2mu2e", 1000, 0.25, 2.0), "b": "2024 SIDM signal point " + _SIG("2mu2e", 500, 1.2, 19),
    "c": "2024 SIDM signal point " + _SIG("4mu", 1000, 0.25, 2.0), "d": "2024 SIDM signal point " + _SIG("4mu", 1000, 1.2, 0.96),
    "e": "2024 SIDM signal point " + _SIG("4mu", 1000, 5.0, 40), "f": "2024 SIDM signal point " + _SIG("4mu", 200, 1.2, 48),
    "g": "2024 SIDM signal point " + _SIG("4mu", 500, 0.25, 4.0), "h": "2024 SIDM signal point " + _SIG("4mu", 500, 5.0, 80),
    "TA": "2024 SIDM signal point " + _SIG("4mu", 1000, 0.25, 0.2) + " (the point of TA1, TA2)",
    "TB": "2024 SIDM signal point " + _SIG("2mu2e", 1000, 0.25, 0.2) + " (the point of TB1)",
}
# the 2024 sample names of the processor (selection_on_main/flags_2024_by_sample.txt) -> tag
SAMPLE_TAG_2024 = {"2Mu2E_1000GeV_0p25GeV_0p2mm": "TB", "2Mu2E_1000GeV_0p25GeV_2p0mm": "a", "2Mu2E_500GeV_1p2GeV_19p0mm": "b",
                   "4Mu_1000GeV_0p25GeV_0p2mm": "TA", "4Mu_1000GeV_0p25GeV_2p0mm": "c", "4Mu_1000GeV_1p2GeV_0p96mm": "d",
                   "4Mu_1000GeV_5p0GeV_40p0mm": "e", "4Mu_200GeV_1p2GeV_48p0mm": "f", "4Mu_500GeV_0p25GeV_4p0mm": "g",
                   "4Mu_500GeV_5p0GeV_80p0mm": "h"}


def sample_2018(name):
    """'4Mu_150_MDp-0p25_ctau-6p7' -> its description with units."""
    mm = re.match(r"(4Mu|2Mu2e)_(\d+)_MDp-([\dp]+)_ctau-([\dp]+)", name)
    ch = {"4Mu": "4mu", "2Mu2e": "2mu2e"}[mm.group(1)]
    f = lambda s: s.replace("p", ".")
    return "2018 SIDM signal, " + _SIG(ch, mm.group(2), f(mm.group(3)), f(mm.group(4)))


def key_markdown(tags, descr=None):
    """A markdown table 'tag | sample' for the tags given (descr: tag -> description, default KEY)."""
    d = descr or KEY
    return "| tag | sample |\n|---|---|\n" + "\n".join(f"| `{t}` | {d[t]} |" for t in tags)


# ----------------------------------------------------------------------------- notebook 08: the displaced muon's segment matches

OOS_TAGS = [l.split()[0] for l in open(os.path.join(FROZEN, "out_of_sample", "oos_refs.txt")) if l.strip()]
SEGMATCH_COLS = ["dispMuIdx", "dispMuType", "cls", "rb3_nSegments", "G_nSegments", "rb_outerEta", "rb_outerPhi"]


def build_segmatch(tag):
    """One row per selected DSA muon (reference side, kinematics within 1e-3 of the rebuilt side, as in g2_report.py)
    with the decisions of cut all for the reference, the fixed windows G (diagnostic file), the pT-scaled windows
    (g2 file) and the method that uses the displaced PAT muon's stored segment matches: the match columns
    rb3_muonMatch1..5(idx) of the diagnostic file put in place of G's, everything else as in G (nSegments from the hit
    pattern, G's outer directions); variant rb3own: the method's own segment count rb3_nSegments and its outer
    positions rb_outerEta/Phi (DSA) and Muon_rbOuterEta/Phi (PF), as in the first version of the method. The
    decisions are those of g_vs_ref.decide, unchanged; only the input columns are swapped."""
    gv, _ = tools()
    a = ref_args(tag)
    R = gv.load(a["ref"], a["dsa_table"], a["prefix"], a["mu_table"], a["mu_outer"], a["nseg_ceil6"])
    dfile = [f"{G5_OUT}/{tag}_diag.root"]
    G = gv.load(dfile, "DSAMuon", "G_", "Muon", ("gOuterEta", "gOuterPhi"))
    X = uproot.open(dfile[0])["Events"].arrays([f"DSAMuon_{c}" for c in SEGMATCH_COLS] + ["Muon_rbOuterEta", "Muon_rbOuterPhi"]
                                                + [f"DSAMuon_rb3_muonMatch{k}{s_}" for k in range(1, 6) for s_ in ("", "idx")])
    G2 = gv.load([g2_file(tag)], "DSAMuon", "G2_", "Muon", ("g2OuterEta", "g2OuterPhi"))
    RB = G
    for k in range(1, 6):
        for s_ in ("", "idx"):
            RB = ak.with_field(RB, X[f"DSAMuon_rb3_muonMatch{k}{s_}"], f"DSAMuon_muonMatch{k}{s_}")
    RO = ak.with_field(RB, ak.values_astype(X.DSAMuon_rb3_nSegments, np.float32), "DSAMuon_nSegments")
    RO = ak.with_field(RO, X.DSAMuon_rb_outerEta, "DSAMuon_outerEta")
    RO = ak.with_field(RO, X.DSAMuon_rb_outerPhi, "DSAMuon_outerPhi")
    RO = ak.with_field(RO, X.Muon_rbOuterEta, "Muon_outerEta")
    RO = ak.with_field(RO, X.Muon_rbOuterPhi, "Muon_outerPhi")
    # join reference, diagnostic file and g2 file on the event keys
    kR, kG, k2 = gv.keyrec(R), gv.keyrec(G), gv.keyrec(G2)
    common = np.intersect1d(np.intersect1d(kR, kG), k2)
    iR = np.searchsorted(np.sort(kR), common); iR = np.argsort(kR)[iR]
    iG = np.argsort(kG)[np.searchsorted(np.sort(kG), common)]
    i2 = np.argsort(k2)[np.searchsorted(np.sort(k2), common)]
    R, G, RB, RO, X, G2 = R[iR], G[iG], RB[iG], RO[iG], X[iG], G2[i2]
    same = ak.to_numpy((ak.num(R.DSAMuon_pt) == ak.num(G.DSAMuon_pt)) & (ak.num(G2.DSAMuon_pt) == ak.num(G.DSAMuon_pt)))
    R, G, RB, RO, X, G2 = R[same], G[same], RB[same], RO[same], X[same], G2[same]
    close = ((abs(R.DSAMuon_pt - G.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - G.DSAMuon_eta) < 1e-3)
             & (abs(gv.dphi(R.DSAMuon_phi, G.DSAMuon_phi)) < 1e-3))
    d = {k: gv.decide(v) for k, v in (("ref", R), ("G", G), ("G2", G2), ("rb3", RB), ("rb3own", RO))}
    base = d["ref"]["sel"] & d["G"]["sel"] & close
    fl = lambda x: ak.to_numpy(ak.flatten(x[base]))
    bc = lambda x: ak.broadcast_arrays(x, R.DSAMuon_pt)[0]
    good = ((R.Muon_looseId > 0) & (R.Muon_pt > 5) & (abs(R.Muon_eta) < 2.4) & (R.Muon_trkNumDTHits + R.Muon_trkNumCSCHits > 3))
    pm = ak.cartesian({"d": ak.zip({"eta": R.DSAMuon_eta, "phi": R.DSAMuon_phi}),
                       "m": ak.zip({"eta": R.Muon_eta, "phi": R.Muon_phi, "good": good})}, nested=True)
    drm = np.sqrt((pm.d.eta - pm.m.eta) ** 2 + gv.dphi(pm.d.phi, pm.m.phi) ** 2)
    selr = d["ref"]["sel"]
    pd_ = ak.cartesian({"a": ak.zip({"eta": R.DSAMuon_eta, "phi": R.DSAMuon_phi}),
                        "b": ak.zip({"eta": R.DSAMuon_eta, "phi": R.DSAMuon_phi, "sel": selr, "i": ak.local_index(R.DSAMuon_pt)})}, nested=True)
    drd = np.sqrt((pd_.a.eta - pd_.b.eta) ** 2 + gv.dphi(pd_.a.phi, pd_.b.phi) ** 2)
    other = pd_.b.sel & (pd_.b.i != ak.local_index(R.DSAMuon_pt))
    out = {"tag": tag, "run": fl(bc(R.run)), "lumi": fl(bc(R.luminosityBlock)), "event": fl(bc(R.event)),
           "idx": fl(ak.local_index(R.DSAMuon_pt)), "pt": fl(R.DSAMuon_pt), "eta": fl(R.DSAMuon_eta), "phi": fl(R.DSAMuon_phi),
           "dr_pf": fl(ak.fill_none(ak.min(ak.where(pm.m.good, drm, np.inf), axis=2), np.inf)).astype(float),
           "dr_pf_any": fl(ak.fill_none(ak.min(drm, axis=2), np.inf)).astype(float),
           "dr_dsa": fl(ak.fill_none(ak.min(ak.where(other, drd, np.inf), axis=2), np.inf)).astype(float)}
    for k in d:
        out["keep_" + k] = fl(d[k]["keep_nv"]); out["near_" + k] = fl(d[k]["near_nv"])
    for c in SEGMATCH_COLS:
        out[c] = fl(X["DSAMuon_" + c])
    for k in range(1, 6):
        for nm, rec in (("ref", R), ("G", G), ("G2", G2), ("rb3", RB)):
            out[f"m{k}_{nm}"] = fl(rec[f"DSAMuon_muonMatch{k}"]); out[f"m{k}idx_{nm}"] = fl(rec[f"DSAMuon_muonMatch{k}idx"])
    out["nseg_ref"] = fl(R.DSAMuon_nSegments)
    df = pd.DataFrame(out)
    if tag not in DATA_TAGS:
        a2 = ref_args(tag)
        Xg = ak.concatenate([uproot.open(f)["Events"].arrays(GEN) for f in a2["ref"]])
        kx = gv.keyrec(ak.concatenate([uproot.open(f)["Events"].arrays(["run", "luminosityBlock", "event"]) for f in a2["ref"]]))
        ix = np.argsort(kx)[np.searchsorted(np.sort(kx), gv.keyrec(R))]
        df["lxy"] = _gen_lxy(R, Xg[ix], base)
    return df


def segmatch(tag, rebuild=False):
    return cached(f"{tag}_segmatch", lambda: build_segmatch(tag), rebuild)


# ----------------------------------------------------------------------------- notebook 09

AN_TEX = os.path.join(HERE, "an_text", "run3_miniaod_appendix.tex")


def build_kept_near(tag):
    """Notebook 09, first figure: one row per selected DSA muon of the sample (the muons of build_tables) that cut all
    keeps with a good PF muon within dR < 0.4 (keep_nv & near_nv of g_vs_ref.decide), once for the reference's
    columns (side "ref") and once for the pT-scaled-window columns (side "G2"). For each row, the nearest good PF muon
    within 0.4 (momentum directions at the vertex) among the PF muons of the five match slots, the ones cut all tries:
    its slot's shared count n, the DSA muon's nSegments, the outer dR and n / nSegments (0 when n = 0), computed as
    decide computes them from the columns of the same side. When no slot holds such a PF muon (slot_found False),
    the nearest good PF muon of the event within 0.4 is used, with n = 0: the cut does not try it."""
    gv, _ = tools()
    R, X, a, iR, meta = _load_three(tag)
    g = X["G"]
    close = ((abs(R.DSAMuon_pt - g.DSAMuon_pt) <= 1e-3 * abs(R.DSAMuon_pt)) & (abs(R.DSAMuon_eta - g.DSAMuon_eta) < 1e-3)
             & (abs(gv.dphi(R.DSAMuon_phi, g.DSAMuon_phi)) < 1e-3))
    base = gv.decide(R)["sel"] & gv.decide(g)["sel"] & close
    pad = lambda x: ak.fill_none(ak.pad_none(x, 1, clip=False), 0)
    out = []
    for side, A in (("ref", R), ("G2", X["G2"])):
        d = gv.decide(A)
        use = base & d["keep_nv"] & d["near_nv"]
        nmu = ak.num(A.Muon_pt)
        good = (A.Muon_looseId > 0) & (A.Muon_pt > 5) & (abs(A.Muon_eta) < 2.4) & (A.Muon_trkNumDTHits + A.Muon_trkNumCSCHits > 3)
        best = ak.ones_like(A.DSAMuon_pt) * np.inf
        bn, bdro, bpt = ak.zeros_like(A.DSAMuon_pt), ak.ones_like(A.DSAMuon_pt) * np.inf, ak.zeros_like(A.DSAMuon_pt)
        for k in range(1, 6):
            idx = ak.values_astype(A[f"DSAMuon_muonMatch{k}idx"], np.int64)
            valid = (idx >= 0) & (idx < nmu)
            safe = ak.where(valid, idx, 0)
            gd = ak.where(valid, pad(good)[safe] > 0, False)
            drv = np.sqrt((A.DSAMuon_eta - pad(A.Muon_eta)[safe]) ** 2 + gv.dphi(A.DSAMuon_phi, pad(A.Muon_phi)[safe]) ** 2)
            moe, mop = pad(A.Muon_outerEta)[safe], pad(A.Muon_outerPhi)[safe]
            miss = ((A.DSAMuon_outerEta == -5) & (A.DSAMuon_outerPhi == -5)) | ((moe == -5) & (mop == -5))
            dro = ak.where(miss, np.inf, np.sqrt((A.DSAMuon_outerEta - moe) ** 2 + gv.dphi(A.DSAMuon_outerPhi, mop) ** 2))
            cand = valid & gd & (drv < 0.4) & (drv < best)
            best = ak.where(cand, drv, best)
            bn = ak.where(cand, A[f"DSAMuon_muonMatch{k}"], bn)
            bdro = ak.where(cand, dro, bdro)
            bpt = ak.where(cand, pad(A.Muon_pt)[safe], bpt)
        # no slot holds a good PF muon within 0.4 (events with more than five PF muons): the nearest good PF muon of the
        # event within 0.4, which the cut does not try (shared count 0)
        j = ak.local_index(A.Muon_pt)
        pr = ak.cartesian({"d": ak.zip({"eta": A.DSAMuon_eta, "phi": A.DSAMuon_phi, "oe": A.DSAMuon_outerEta, "op": A.DSAMuon_outerPhi}),
                           "m": ak.zip({"eta": A.Muon_eta, "phi": A.Muon_phi, "oe": A.Muon_outerEta, "op": A.Muon_outerPhi,
                                        "pt": A.Muon_pt, "good": good, "j": j})}, nested=True)
        drall = ak.where(pr.m.good, np.sqrt((pr.d.eta - pr.m.eta) ** 2 + gv.dphi(pr.d.phi, pr.m.phi) ** 2), np.inf)
        am = ak.argmin(drall, axis=2, keepdims=True)
        nearest = ak.firsts(pr[am], axis=2)
        dmin = ak.fill_none(ak.firsts(drall[am], axis=2), np.inf)
        nm_ = nearest.m
        miss = ((A.DSAMuon_outerEta == -5) & (A.DSAMuon_outerPhi == -5)) | ((nm_.oe == -5) & (nm_.op == -5))
        dro_all = ak.fill_none(ak.where(miss, np.inf, np.sqrt((A.DSAMuon_outerEta - nm_.oe) ** 2 + gv.dphi(A.DSAMuon_outerPhi, nm_.op) ** 2)), np.inf)
        found = np.isfinite(best)
        fb = ~found & (dmin < 0.4)
        bdro = ak.where(fb, dro_all, bdro)
        bpt = ak.where(fb, ak.fill_none(nm_.pt, 0), bpt)
        best = ak.where(fb, dmin, best)
        fl = lambda x: ak.to_numpy(ak.flatten(x[use]))
        n, nseg = fl(bn).astype(float), fl(A.DSAMuon_nSegments).astype(float)
        frac = np.where(n < 1, 0.0, np.where(nseg > 0, n / np.where(nseg > 0, nseg, 1), np.inf))
        out.append(pd.DataFrame({"tag": tag, "side": side, "pt": fl(A.DSAMuon_pt), "pf_pt": fl(bpt), "dr_vertex": fl(best),
                                 "n": n, "nseg": nseg, "dro": fl(bdro).astype(float), "frac": frac,
                                 "slot_found": fl(found)}))
    return pd.concat(out, ignore_index=True)


def kept_near(tag, rebuild=False):
    return cached(f"{tag}_keptnear", lambda: build_kept_near(tag), rebuild)


# ----------------------------------------------------------------------------- notebook 11: removing DSA muons that duplicate a PF muon

# Copies of the tables of the comparison of the ways to remove DSA muons duplicating a PF muon (code:
# ../link_comparison/ and cmssw/SIDMNano/MiniAODDSA/plugins/ArbitratedLinkTableProducer.cc); README.md there lists them.
# LC_DIR holds the committed results of the comparison (results_committed/), every per-entry table they are built from
# (tables_inputs/) and the processor outputs of the background selection and of the signal events; SHA256SUMS lists them.
LINKCMP = "/uscms_data/d3/murtazas/run3_miniaod_notebooks/linkcmp"
LC_DIR = "final_9dacffb0"
LC_RES = LC_DIR + "/results_committed"
LC_TI = LC_DIR + "/tables_inputs"
LC_R5 = LC_RES + "/results_final.csv"   # every number of the comparison (long format)
LC_R5_MD = LC_RES + "/results_tables.md"   # the same as tables
LC_CENSUS = LC_RES + "/pair_census"   # .csv and .md: census per dark photon and the signal events whose 4mu decision differs
LC_BGSEL = LC_RES + "/background_selection"   # .csv and .md: the full selection on the background pairs, both column sets
LC_SIGNAL = TEST_COLL
LC_BG = {"DY 2022": ["DY22_0", "DY22_1"], "DY 2023": ["DY23_0", "DY23_1", "DY23_2", "DY23_3"],
         "TTto2L2Nu 2022": [f"TT22_{i}" for i in range(6)], "QCD MuEnriched 50-80 2022": [f"QCD22_{i}" for i in range(6)]}
LC_BG_ALL = [t for v in LC_BG.values() for t in v]
LC_DATA = ["T22F", "T23D", "T24I"]
LC_ERA = {"T22F": "2022F", "T23D": "2023D", "T24I": "2024I"}
# internal tag -> label of notebook 11
LC_LABEL = {"ref": "hit-based (reference)", "Ours": "windows (ours)", "Wnoy": "windows, no y cut",
            "Wcms_cal": "CMSSW-style matching", "Wcms": "CMSSW-style, uncalibrated", "D0": "stored matches",
            "D1": "segment identity", "D2pp_0.1": "segment identity + proximity (ΔR 0.1)",
            "D3": "segment identity, our candidates"}
LC_COLOR = {"ref": "black", "Ours": "#d62728", "Wnoy": "#ff7f0e", "Wcms_cal": "#8c564b", "Wcms": "#bcbd22",
            "D0": "#9467bd", "D1": "#1f77b4", "D2pp_0.1": "#17becf", "D3": "#2ca02c"}
LC_MARKER = {"ref": "*", "Ours": "o", "Wnoy": "s", "Wcms_cal": "D", "Wcms": "d", "D0": "v", "D1": "^", "D2pp_0.1": "P",
             "D3": "X"}
MAXF_SCAN = [0.0, 0.1, 0.2, 0.3, 0.4, 0.49, 0.6, 0.7, 0.8, 0.9, 0.99]
D2PP_SCAN = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5]
JPSI_EDGES = [0, 5, 20, np.inf]   # distance bins of the J/psi data / simulation comparison; no common station: own bin
NBOOT, BOOT_SEED = 2000, 12345    # bootstrap over events (the comparison's tables use 2000 replicas)


def lc_path(rel):
    return os.path.join(LINKCMP, rel)


def lc_muons(tags):
    """One row per selected DSA muon (both sides selected, as in the test), every method's decision keep_<tag> and
    near_<tag> (kept with a good PF muon within dR < 0.4), the link quantities (maxF: largest fraction of the DSA
    muon's arbitrated segments identical to arbitrated segments of one prompt candidate, -1 without a link; minDRpp:
    smallest position-to-position dR to a prompt candidate, 999 without one) and the truth class (0 duplicate,
    1 distinct, -1 not matched, -2 data). Joined: keep_Wcms_cal (the calibrated CMSSW-style matching of tables_inputs/vrows;
    near_Wcms_cal is near_Ours, as in the comparison's tables) and, for simulation, nomatch_class of tables_inputs/muons
    (-1 not a duplicate, 0 every partner PF muon matched to segments, 1 none, 2 mixed, 3 a partner beyond the first five)."""
    k = ["run", "lumi", "event", "idx"]
    out = []
    for t in tags:
        d = pd.read_parquet(lc_path(f"{LC_TI}/export/{t}_muons.parquet"))
        v = pd.read_parquet(lc_path(f"{LC_TI}/vrows/{t}_vrows.parquet"), columns=["run", "lumi", "event", "dsa", "keep_Wcms_cal"])
        d = d.merge(v.rename(columns={"dsa": "idx"}), on=k, how="left", validate="one_to_one")
        assert d.keep_Wcms_cal.notna().all(), t
        d["keep_Wcms_cal"] = d.keep_Wcms_cal.astype(bool)
        d["near_Wcms_cal"] = d.near_Ours
        f = lc_path(f"{LC_TI}/muons/{t}_muons_final.parquet")
        if os.path.exists(f):
            m = pd.read_parquet(f, columns=k + ["truth", "nomatch_class"])
            d = d.merge(m, on=k, how="left", validate="one_to_one", suffixes=("", "_m"))
            assert (d.truth == d.truth_m).all(), t
            d = d.drop(columns="truth_m")
        out.append(d)
    return pd.concat(out, ignore_index=True)


def lc_r5():
    """The long table of the comparison (part, item, sample, selection, bin, quantity, numerator, denominator,
    value, low, high)."""
    R = pd.read_csv(lc_path(LC_R5), dtype={"bin": str, "selection": str})
    for c in ("numerator", "denominator", "value", "low", "high"):   # rows of part A1 "claim" hold text
        R[c] = pd.to_numeric(R[c], errors="coerce")
    return R


def lc_row(R, **kw):
    """The one row of the long table R with the given column values (None: empty in the file)."""
    m = np.ones(len(R), bool)
    for k, v in kw.items():
        m &= R[k].isna().to_numpy() if v is None else (R[k] == v).to_numpy()
    assert m.sum() == 1, (kw, int(m.sum()))
    return R[m].iloc[0]


def lc_scan(R=None):
    """Part W of the long table, the window-size scan of the frozen-test and background samples, as (family, k, group,
    quantity, numerator, denominator, value); the Z and J/psi columns of the scan are part N2 (lc_scan_cz)."""
    R = lc_r5() if R is None else R
    d = R[(R.part == "W") & (R.item == "window_scan")].copy()
    d["family"] = d.selection.str.rsplit("_", n=1).str[0]
    d["k"] = d.selection.str.rsplit("_", n=1).str[1].astype(float)
    return d.rename(columns={"sample": "group"})[["family", "k", "group", "quantity", "numerator", "denominator", "value"]]


def lc_scan_cz(R):
    """Part N2 of the long table as (family, k, sample, bin, quantity, value, low, high): the Z removal and the J/psi
    sibling removal (ownership (a, b, c)) on the full statistics."""
    d = R[R.part == "N2"].copy()
    d["family"] = d.selection.str.rsplit("_", n=1).str[0]
    d["k"] = d.selection.str.rsplit("_", n=1).str[1].astype(float)
    return d


def md_tables(text):
    """Every markdown table of a text, as DataFrames of strings (header from the first row)."""
    out, cur = [], []
    for line in text.splitlines() + [""]:
        if line.startswith("|"):
            cur.append([c.strip() for c in re.split(r"\|(?![^()]*\))", line.strip().strip("|"))])   # not inside ( )
        elif cur:
            out.append(pd.DataFrame([r for r in cur[2:] if len(r) == len(cur[0])], columns=cur[0]))
            cur = []
    return out


def lc_counts(d, k):
    """Counts of method k on the rows d: same decision as the reference, duplicates removed, distinct kept,
    surviving duplicates, kept near a good PF muon."""
    kv = np.asarray(d["keep_" + k], bool)
    near = np.asarray(d["near_" + k], bool)
    dup, dis = (d.truth == 0).to_numpy(), (d.truth == 1).to_numpy()
    return dict(n=len(d), agree=int((kv == d.keep_ref.to_numpy(bool)).sum()), n_dup=int(dup.sum()),
                dup_removed=int((dup & ~kv).sum()), n_dist=int(dis.sum()), dist_kept=int((dis & kv).sum()),
                surviving=int((dup & kv).sum()), near=int((kv & near).sum()))


def lc_keep_scan(d, kind, x):
    """Decision of the identity link with a threshold: kind "maxF": removed when maxF > x; kind "D2pp": removed when
    maxF > 0.49 or minDRpp < x (D1 is maxF > 0.49, D2pp_0.1 is x = 0.1)."""
    if kind == "maxF":
        return ~(d.maxF > x).to_numpy()
    return ~((d.maxF > 0.49) | (d.minDRpp < x)).to_numpy()


def lc_pull_table():
    """The pull widths and calibration factors per station (pull_calib.py on all Z files), with the factors of
    cal.json; columns as in the file plus label and c."""
    import json
    t = md_tables(open(lc_path(f"{LC_TI}/pull_widths.md")).read())[0]
    cal = json.load(open(lc_path(f"{LC_TI}/cal.json")))
    t["label"] = t.subdet + " " + t.station
    t["c"] = [cal[f"{1 if s == 'DT' else 2}_{st}"] for s, st in zip(t.subdet, t.station)]
    for c in ("pull width data", "pull width sim", "sim width, segment error alone", "width data after c"):
        t[c] = t[c].astype(float)
    return t


def lc_sib(tags=None):
    """Truth-distinct and duplicate selected DSA muons of the collimated signal files (or `tags`) with the good PF
    muon of the generated sibling or partner (j) and their distance at the first station both cross, joined with the
    decisions."""
    tags = tags or LC_SIGNAL
    S = pd.concat([pd.read_parquet(lc_path(f"{LC_TI}/entries/{t}_sib5.parquet")) for t in tags], ignore_index=True)
    M = lc_muons(tags)
    X = S.merge(M.drop(columns=["truth"]), on=["tag", "run", "lumi", "event", "idx"], how="left", validate="many_to_one")
    assert X.keep_ref.notna().all()
    return X


def lc_ratio_tables(R=None):
    """Data / simulation removal ratios of the Z probes with their bootstrap intervals (ratio rows of parts A3 and A4):
    {("at least one match", bin) or (variable, bin): (value, low, high, note)} for the class "at least one match" by
    DSA pT and for the variables dsa_dr and dsa_ptratio (all probes). An unbounded upper end is inf, with its note."""
    R = lc_r5() if R is None else R
    d = R[(R["sample"] == "ratio") & (((R.part == "A3") & (R.item == "eff_by_class") & (R.selection == "at least one match"))
                                      | ((R.part == "A4") & (R.item == "eff_bins")))]
    return {(r.selection, r.bin): (r.value, r.low, r.high, r.note) for r in d.itertuples()}


def lc_nomatch(d):
    """The no-match class of the truth duplicates of d (nomatch_class of tables_inputs/muons), and the decisions of the
    hit-based method and ours on it."""
    dup = d[d.truth == 0]
    nm = dup[dup.nomatch_class == 1]
    return dict(n_dup=len(dup), n=len(nm), mixed=int((dup.nomatch_class == 2).sum()),
                beyond5=int((dup.nomatch_class == 3).sum()), ref_removed=int((~nm.keep_ref.astype(bool)).sum()),
                ours_removed=int((~nm.keep_Ours.astype(bool)).sum()), surv_ours=int(dup.keep_Ours.astype(bool).sum()),
                surv_ours_nm=int(nm.keep_Ours.astype(bool).sum()))


def _pu_weights(dnpv, snpv, sgw):
    """Pileup weight of the comparison's tables: data over simulation normalized PV_npvs (simulation counted with the
    sign of genWeight), 100 bins of one vertex."""
    b = np.arange(0, 101)
    hd, _ = np.histogram(np.clip(dnpv, 0, 99), b)
    hs, _ = np.histogram(np.clip(snpv, 0, 99), b, weights=np.sign(sgw))
    hd, hs = hd / max(hd.sum(), 1), hs / max(hs.sum(), 1e-12)
    r = np.where(hs > 0, hd / np.where(hs > 0, hs, 1), 0.0)
    return lambda npv: r[np.clip(np.asarray(npv, int), 0, 99)]


def lc_jpsi():
    """J/psi -> mumu entries (ordered pairs (i, j) of HLT_Dimuon25_Jpsi candidates, 2.9 < m < 3.3 GeV, both PF muons and
    the DSA muon of i above 10 GeV) with the ownership (a, b, c) of the DSA muon by i, as the comparison's tables
    select them: {"data": df, "simulation": df} with byj (ours removes the DSA muon because of PF muon j: the match slot
    holding j fails), ev (event index for the bootstrap), w (simulation: sign of genWeight x pileup weight to the
    data's PV_npvs of the events with an entry before the ownership requirements) and cat (distance bin of JPSI_EDGES
    at the first station both cross; the last category: no common station)."""
    import glob
    J = {}
    for n, pre in (("data", "Data"), ("simulation", "Jpsi")):
        j = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(lc_path(f"{LC_TI}/entries/{pre}_*_jpsi5.parquet")))],
                      ignore_index=True)
        j = j[(j.mass > 2.9) & (j.mass < 3.3) & (j.pt_i > 10) & (j.pt_j > 10) & (j.dsa >= 0)]
        j = j[j.dsa_pt > 10]
        cols = ["run", "lumi", "event", "dsa"] + [f"slot{x}_Ours_{k}" for x in ("idx", "fail", "n") for k in range(5)]
        j = pd.concat([j[j["sample"] == s].merge(pd.read_parquet(lc_path(f"{LC_TI}/vrows/{s}_vrows.parquet"), columns=cols),
                                                 on=["run", "lumi", "event", "dsa"], how="left", validate="many_to_one")
                       for s in sorted(set(j["sample"]))], ignore_index=True)
        byj, withi = np.zeros(len(j), bool), np.zeros(len(j), bool)
        for k in range(5):
            si = j[f"slotidx_Ours_{k}"].to_numpy()
            byj |= (si == j.j.to_numpy()) & j[f"slotfail_Ours_{k}"].astype(bool).to_numpy()
            withi |= (si == j.i.to_numpy()) & (j[f"slotn_Ours_{k}"].to_numpy() >= 1)
        j["byj"], j["withi"] = byj, withi
        j["ev"] = pd.factorize(j.run.astype(str) + ":" + j.lumi.astype(str) + ":" + j.event.astype(str))[0]
        J[n] = j.drop(columns=cols[4:])
    ed, es = (J[n].drop_duplicates(["run", "lumi", "event"]) for n in ("data", "simulation"))
    pu = _pu_weights(ed.npv.to_numpy(), es.npv.to_numpy(), es.genWeight.to_numpy())
    J["data"]["w"] = 1.0
    J["simulation"]["w"] = np.sign(J["simulation"].genWeight.to_numpy()) * pu(J["simulation"].npv.to_numpy())
    for n, j in J.items():
        own = ((j.withi | (j.dro_dsa_i < 0.1)) & (j.ptratio > 0.67) & (j.ptratio < 1.5) & (j.dr_dsa_i < 0.5 * j.dr_dsa_j))
        j = j[own].copy()
        c = np.digitize(j.dist_dsa_j.fillna(0), JPSI_EDGES) - 1
        j["cat"] = np.where(j.dist_dsa_j.isna(), len(JPSI_EDGES) - 1, c)
        J[n] = j
    return J


def _jpsi_stats(J, cd, cs):
    """Per distance category: data rate, simulation rate (weighted), and the fractions of entries per category, with
    the event multiplicities cd, cs of a bootstrap replica (ones for the nominal values)."""
    def per_cat(j, c):
        w = j.w.to_numpy() * c
        cat, f = j.cat.to_numpy(), j.byj.to_numpy()
        n = np.array([(w * (cat == k)).sum() for k in range(len(JPSI_EDGES))])
        r = np.array([(w * f * (cat == k)).sum() for k in range(len(JPSI_EDGES))]) / np.where(n != 0, n, np.nan)
        return r, n / w.sum()
    rd, fd = per_cat(J["data"], cd)
    rs, fs = per_cat(J["simulation"], cs)
    use = fd > 0
    with np.errstate(divide="ignore", invalid="ignore"):   # a replica with no simulated removal in a bin: ratio inf
            return dict(ratio_0_5=rd[0] / rs[0], ratio_5_20=rd[1] / rs[1],
                    inclusive=np.nansum(rd * fd) / np.nansum(rs * fs),
                    reweighted=np.nansum((rd * fd)[use]) / np.nansum((rs * fd)[use]),
                    data_0_5=rd[0], sim_0_5=rs[0], data_5_20=rd[1], sim_5_20=rs[1],
                    frac_data_0_5=fd[0], frac_sim_0_5=fs[0], frac_data_5_20=fd[1], frac_sim_5_20=fs[1])


def lc_jpsi_ratios(J=None):
    """The J/psi data / simulation comparison of the removal of the other muon's DSA muon: the ratio per distance bin
    (0-5 cm, 5-20 cm), the inclusive ratio, and the inclusive ratio with the simulation reweighted to the data's
    distribution over the distance bins (and the no-common-station category). Values and the 16-84% range of NBOOT
    bootstrap replicas over events (data and simulation resampled independently, seed BOOT_SEED):
    {name: (value, low, high)}."""
    J = J or lc_jpsi()
    nom = _jpsi_stats(J, np.ones(len(J["data"])), np.ones(len(J["simulation"])))
    rng = np.random.default_rng(BOOT_SEED)
    draws = {n: (lambda u, inv: lambda: np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u))[inv])(
        *np.unique(J[n].ev.to_numpy(), return_inverse=True)) for n in J}
    B = [_jpsi_stats(J, draws["data"](), draws["simulation"]()) for _ in range(NBOOT)]
    return {k: (v, *np.nanpercentile([b[k] for b in B], [16, 84])) for k, v in nom.items()}


def lc_census_events():
    """The table of signal events whose 4mu decision differs (pair_census.md, last section), one row per (package,
    channel, event), with the DSA muon's truth split into columns: dsa_pt, dsa_pterr, dsa_q, the charge label,
    pt_ratio (pT(DSA) / pT of the label's generated muon) and dR_diff (difference of the two dR to the generated muons)."""
    t = [x for x in md_tables(open(lc_path(LC_CENSUS + ".md")).read()) if "truth of the DSA muon" in x.columns]
    assert len(t) == 1
    t = t[0].copy()
    m = t["truth of the DSA muon"].str.extract(r"DSA ([\d.]+) \+- ([\d.]+) \(([+-]1)\)")
    t["dsa_pt"], t["dsa_pterr"], t["dsa_q"] = m[0].astype(float), m[1].astype(float), m[2].astype(int)
    t["label"] = t["DSA muons whose decision differs"].str.extract(r"\], (duplicate|distinct|unmatched),")[0]
    t["cls"] = t["DSA muons whose decision differs"].str.extract(r"(\(\d, [^)]*\))")[0]
    t["direction"] = t["DSA muons whose decision differs"].str.extract(r"(ours removes, reference keeps|ours keeps, reference removes)")[0]
    t["pt_ratio"], t["dR_diff"] = t["pT ratio"].astype(float), t["dR diff"].astype(float)
    return t


def lc_files():
    """Every input file of notebook 11 (relative to LINKCMP)."""
    import glob
    tags = LC_SIGNAL + ["T1000"] + LC_BG_ALL + LC_DATA
    out = [f"{LC_TI}/export/{t}_muons.parquet" for t in tags] + [f"{LC_TI}/vrows/{t}_vrows.parquet" for t in tags]
    out += [f"{LC_TI}/muons/{t}_muons_final.parquet" for t in tags if t not in LC_DATA]
    out += [f"{LC_TI}/entries/{t}_{x}.parquet" for t in LC_SIGNAL for x in ("sib5", "truthd1")]
    out += [f"{LC_TI}/entries/{t}_truthd1.parquet" for t in LC_BG_ALL]
    for p in (f"{LC_TI}/entries/Data_*_jpsi5.parquet", f"{LC_TI}/entries/Jpsi_*_jpsi5.parquet",
              f"{LC_TI}/vrows/Data_*_vrows.parquet", f"{LC_TI}/vrows/Jpsi_*_vrows.parquet"):
        out += sorted(os.path.relpath(f, LINKCMP) for f in glob.glob(lc_path(p)))
    out += [LC_R5, LC_R5_MD, LC_CENSUS + ".csv", LC_CENSUS + ".md", LC_BGSEL + ".csv", LC_BGSEL + ".md",
            f"{LC_TI}/pull_widths.md", f"{LC_TI}/cal.json"]
    return out


def lc_text():
    """Every number of the text of notebook 11, formatted as the text shows it, read from the files of LINKCMP.
    The builder writes the text from it; the notebook's last cell recomputes it and compares."""
    I = lambda n: f"{int(n):,}"
    P = lambda k, n, d=2: f"{100 * k / n:.{d}f}"
    F = lambda x, d=2: f"{x:.{d}f}"
    T = {}
    R5 = lc_r5()
    SC = lc_scan(R5)
    r5 = lambda **kw: lc_row(R5, **kw)

    # --- signal, background, data: decisions per muon
    SG, BG, DA, TT = lc_muons(LC_SIGNAL), lc_muons(LC_BG_ALL), lc_muons(LC_DATA), lc_muons(["T1000"])
    meth = ["ref", "Ours", "Wnoy", "Wcms_cal", "D0", "D1", "D2pp_0.1", "D3"]
    for name, d in (("sig", SG), ("bg", BG), ("data", DA), ("tt", TT)):
        for k in meth:
            c = lc_counts(d, k)
            T[f"{name}_n"], T[f"{name}_ndup"], T[f"{name}_ndist"] = I(c["n"]), I(c["n_dup"]), I(c["n_dist"])
            T[f"{name}_{k}_agree"], T[f"{name}_{k}_agree_pct"] = I(c["agree"]), P(c["agree"], c["n"])
            T[f"{name}_{k}_dup"], T[f"{name}_{k}_dist"] = I(c["dup_removed"]), I(c["dist_kept"])
            T[f"{name}_{k}_surv"], T[f"{name}_{k}_near"] = I(c["surviving"]), I(c["near"])
            if c["n_dist"]:
                T[f"{name}_{k}_dist_pct"] = P(c["dist_kept"], c["n_dist"], 1)
                T[f"{name}_{k}_distloss_pct"] = P(c["n_dist"] - c["dist_kept"], c["n_dist"], 0)
    for t in LC_DATA:
        d = DA[DA.tag == t]
        for k in ("ref", "Ours", "Wnoy", "Wcms_cal"):
            c = lc_counts(d, k)
            T[f"{t}_{k}_near"], T[f"{t}_{k}_agree_pct"] = I(c["near"]), P(c["agree"], c["n"])
        T[f"{t}_n"] = I(len(d))
    exc = {t: lc_counts(DA[DA.tag == t], "Ours")["near"] - lc_counts(DA[DA.tag == t], "ref")["near"] for t in LC_DATA}
    T["data_excess"] = I(sum(exc.values()))
    T["data_excess_max_era"] = LC_ERA[max(exc, key=exc.get)]
    T["data_excess_max"] = I(max(exc.values()))
    for name in ("sig", "bg"):
        dup = [int(T[f"{name}_{k}_dup"].replace(",", "")) for k in ("Ours", "Wnoy", "Wcms_cal")]
        dist = [int(T[f"{name}_{k}_dist"].replace(",", "")) for k in ("Ours", "Wnoy", "Wcms_cal")]
        T[f"{name}_win_dup_lo"], T[f"{name}_win_dup_hi"] = I(min(dup)), I(max(dup))
        T[f"{name}_win_dist_lo"], T[f"{name}_win_dist_hi"] = I(min(dist)), I(max(dist))
    T["bg_files"] = I(len(LC_BG_ALL))
    T["bg_D3_over_Ours"] = f"{lc_counts(BG, 'D3')['surviving'] / lc_counts(BG, 'Ours')['surviving']:.1f}"

    # --- scans of the identity links on signal
    ds = SG.truth == 1
    T["sig_maxF_best_dist"] = I(max(int((lc_keep_scan(SG, "maxF", x) & ds).sum()) for x in MAXF_SCAN))
    T["maxF_lo"], T["maxF_hi"] = f"{MAXF_SCAN[0]:g}", f"{MAXF_SCAN[-1]:g}"
    T["d2pp_lo"], T["d2pp_hi"] = f"{D2PP_SCAN[0]:g}", f"{D2PP_SCAN[-1]:g}"
    T["sig_d2pp_best_dist"] = I(max(int((lc_keep_scan(SG, "D2pp", x) & ds).sum()) for x in D2PP_SCAN))

    # --- the identity link against its own candidate set (A7), and on J/psi
    for m in ("Ours", "D1"):
        g = r5(part="A7", item="truth_d1set", sample="signal5", selection=m, bin="truth_d1set", quantity="distinct_kept")
        T[f"a7_{m}_dist"], T["a7_ndist"] = I(g.numerator), I(g.denominator)
        g = r5(part="A7", item="truth_d1set", sample="signal5", selection=m, bin="truth_d1set", quantity="duplicates_removed")
        T[f"a7_{m}_dup"], T["a7_ndup"] = I(g.numerator), I(g.denominator)
    TD = pd.concat([pd.read_parquet(lc_path(f"{LC_TI}/entries/{t}_truthd1.parquet")) for t in LC_SIGNAL], ignore_index=True)
    T["a7_dist_to_dup"] = I(((TD.truth == 1) & (TD.truth_d1set == 0)).sum())
    own = lambda s, sel, m: r5(part="A1", item="ownership", sample=s, selection=sel, bin="all",
                               quantity=f"sibling_false_removal_{m}")
    NOM, R3 = "nominal (a, b, c)", "nearer to i than to j"
    for m in ("Ours", "D1"):
        for s, key in (("data", "d"), ("simulation_w", "s")):
            for sel, sk in ((NOM, "nom"), (R3, "r3")):
                r = own(s, sel, m)
                T[f"jp_{sk}_{m}_{key}_k"], T[f"jp_{sk}_{key}_n"] = I(r.numerator), I(r.denominator)
                T[f"jp_{sk}_{m}_{key}_pct"] = F(100 * r.value)
    rr = R5[(R5.part == "A1") & (R5.item == "removed_rows")]
    T["jp_r3_removed_d"] = I(lc_row(rr, sample="data", quantity="removed").numerator)
    T["jp_r3_noshare_d"] = I(lc_row(rr, sample="data", quantity="0_with_i").numerator)

    # --- window size and form: frozen-test and background samples from the scan, Z and J/psi from part N2
    sc = lambda fam, k, grp, q: SC[(SC.family == fam) & np.isclose(SC.k, k) & (SC.group == grp) & (SC.quantity == q)].iloc[0]
    CZ = lc_scan_cz(R5)
    cz = lambda fam, k, s, b: CZ[(CZ.family == fam) & np.isclose(CZ.k, k) & (CZ["sample"] == s) & (CZ.bin == b)].iloc[0]
    for k in (0.5, 0.67, 0.83, 1, 2, 3, 5):
        ks = f"{k:g}".replace(".", "p")
        T[f"k{ks}_near"] = I(sc("scaled", k, "data3", "kept_near").numerator)
        T[f"k{ks}_sigdist"] = I(sc("scaled", k, "signal5", "distinct_kept").numerator)
        T[f"k{ks}_zratio"] = F(cz("scaled", k, "Z_ratio", "all").value, 4)
        T[f"k{ks}_zr1020"] = F(cz("scaled", k, "Z_ratio", "dsa_pt_10_20").value, 4)
        T[f"k{ks}_zdata"] = F(100 * cz("scaled", k, "Z_data", "all").value)
        T[f"k{ks}_jd"] = F(100 * cz("scaled", k, "Jpsi_data", "nominal ownership").value)
        T[f"k{ks}_js"] = F(100 * cz("scaled", k, "Jpsi_simulation_w", "nominal ownership").value)
    ks_ = [0.83, 1, 1.33, 1.67, 2]
    T["kp83_2_zdata_lo"] = F(100 * min(cz("scaled", k, "Z_data", "all").value for k in ks_))
    T["kp83_2_zdata_hi"] = F(100 * max(cz("scaled", k, "Z_data", "all").value for k in ks_))
    jr = CZ[(CZ["sample"] == "Jpsi_ratio")].value
    T["k_jratio_lo"], T["k_jratio_hi"] = F(jr.min()), F(jr.max())
    T["ref_near"] = I(sc("scaled", 1, "data3", "kept_near_reference").numerator)
    PT = lc_pull_table()
    raw = list(PT["pull width data"]) + list(PT["pull width sim"])
    T["pull_raw_lo"], T["pull_raw_hi"] = F(min(raw), 3), F(max(raw), 3)
    T["pull_cal_data_lo"], T["pull_cal_data_hi"] = F(PT["width data after c"].min()), F(PT["width data after c"].max())
    T["pull_csc1_sim"] = F(PT[PT.label == "CSC 1"]["sim width, segment error alone"].iloc[0])
    for m in ("Ours", "Wcms", "Wcms_cal"):
        T[f"z_{m}_data"] = F(100 * r5(part="A5", item="variants", sample="Z_data", selection=m, quantity="removal").value)
        T[f"z_{m}_sim"] = F(100 * r5(part="A5", item="variants", sample="Z_simulation_w", selection=m, quantity="removal").value)
    T["sig_Wcms_dup_r5"] = I(r5(part="A5", item="variants", sample="signal5", selection="Wcms", quantity="duplicates_removed").numerator)
    T["sig_Wcms_dist_r5"] = I(r5(part="A5", item="variants", sample="signal5", selection="Wcms", quantity="distinct_kept").numerator)
    zo = r5(part="A5", item="zonly", quantity="zonly_rows_live")
    T["zonly"], T["zonly_rows"] = I(zo.numerator), I(zo.denominator)
    T["zonly_wnoy"] = I(r5(part="A5", item="zonly", quantity="zonly_rows_counted_by_Wnoy_not_by_Ours").numerator)

    # --- Z -> mumu
    RT = lc_ratio_tables()
    ec = lambda s, cl, b: r5(part="A3", item="eff_by_class", sample=s, selection=cl, bin=b, quantity="removal_Ours")
    for b, bk in (("all", "all"), ("10-20", "1020")):
        d_, s_ = ec("data", "at least one match", b), ec("simulation_w", "at least one match", b)
        T[f"z_m_{bk}_d"], T[f"z_m_{bk}_s"] = F(100 * d_.value), F(100 * s_.value)
        v, lo, hi, _ = RT[("at least one match", b)]
        assert abs(v - d_.value / s_.value) < 6e-5, b
        T[f"z_m_{bk}_ratio"], T[f"z_m_{bk}_ratio_lo"], T[f"z_m_{bk}_ratio_hi"] = F(v, 4), F(lo, 4), F(hi, 4)
        T[f"z_m_{bk}_dk"], T[f"z_m_{bk}_dn"] = I(d_.numerator), I(d_.denominator)
        T[f"z_m_{bk}_sk"], T[f"z_m_{bk}_sn"] = I(s_.numerator), I(s_.denominator)
    for sel, key in (("Z removal, all", "all"), ("Z removal, DSA pT 10-20 GeV", "1020")):
        r = r5(part="A6", item="weights", sample="ratio", selection=sel)
        T[f"z_a_{key}_ratio"], T[f"z_a_{key}_lo"], T[f"z_a_{key}_hi"] = F(r.value, 4), F(r.low, 4), F(r.high, 4)
    T["z_a_rew_ratio"] = F(r5(part="A4", item="reweighted", quantity="ratio_data_reweighted_to_sim_dr").value, 4)
    for s, key in (("data", "d"), ("simulation", "s")):
        r = r5(part="A3", item="classes", sample=s, quantity="no_segmatch_probes")
        T[f"z_nomatch_{key}"], T[f"z_probes_{key}"], T[f"z_nomatch_{key}_pct"] = I(r.numerator), I(r.denominator), P(r.numerator, r.denominator)
        T[f"z_nomatch_rem_{key}"] = I(ec("data" if key == "d" else "simulation_w", "no segment match", "all").numerator)
        f_ = r5(part="A3", item="classes", sample=s, quantity="failures_no_segmatch")
        T[f"z_fail_{key}"], T[f"z_fail_nm_{key}"] = I(f_.denominator), I(f_.numerator)
    for s, key in (("data", "d"), ("simulation_w", "s")):
        r = r5(part="A3", item="surviving", sample=s)
        T[f"z_surv_{key}"], T[f"z_surv_{key}_pct"] = I(r.numerator), F(100 * r.value)
    r = r5(part="A3", item="surviving", sample="ratio")
    T["z_surv_ratio"], T["z_surv_ratio_lo"], T["z_surv_ratio_hi"] = F(r.value), F(r.low), F(r.high)
    lx = R5[(R5.part == "A3") & (R5.item == "signal_no_match_vs_lxy") & (R5.denominator > 0)].copy()
    lx["lo"] = lx.bin.str.split("-").str[0].astype(float)
    lx["hi"] = lx.bin.str.split("-").str[1].astype(float)
    rng = lambda m: (f"{100 * lx[m].value.min():.0f}", f"{100 * lx[m].value.max():.0f}")
    T["lxy_lt30_max"] = f"{100 * lx[lx.hi <= 30].value.max():.1f}"
    T["lxy_30_60_lo"], T["lxy_30_60_hi"] = rng((lx.lo == 30))
    T["lxy_60_300_lo"], T["lxy_60_300_hi"] = rng((lx.lo >= 60) & (lx.hi <= 300))
    T["lxy_300_700"] = f"{100 * lx[lx.lo == 300].value.max():.0f}"
    for name, d in (("sig", SG), ("tt", TT), ("bg", BG)):
        nm = lc_nomatch(d)
        for key, v in nm.items():
            T[f"nm_{name}_{key}"] = I(v)
        T[f"nm_{name}_share"] = P(nm["surv_ours_nm"], nm["surv_ours"], 1)

    # --- where a sibling can be lost: distance bins (A2), J/psi data / simulation (per-entry tables)
    db = R5[(R5.part == "A2") & (R5.item == "distance_bins")]
    for s, key in (("J/psi data", "jd"), ("J/psi simulation", "js"), ("signal5", "sig"), ("T1000", "tt")):
        r = lc_row(db, sample=s, bin="0-5")
        T[f"sep_{key}05_n"], T[f"sep_{key}05_k"] = I(r.denominator), I(r.numerator)
        T[f"sep_{key}05_pct"], T[f"sep_{key}05_lo"], T[f"sep_{key}05_hi"] = F(100 * r.value, 1), F(100 * r.low, 1), F(100 * r.high, 1)
    mid = db[db.bin.isin(["5-10", "10-20"])]
    jm = mid[mid["sample"].str.startswith("J/psi")].value
    T["sep_j520_lo"], T["sep_j520_hi"] = f"{100 * jm.min():.0f}", f"{100 * jm.max():.0f}"
    T["sep_sig520_k"] = I(mid[mid["sample"] == "signal5"].numerator.sum())
    T["sep_sig520_n"] = I(mid[mid["sample"] == "signal5"].denominator.sum())
    far = db[~db.bin.isin(["0-5", "5-10", "10-20"])]
    T["sep_far_k"], T["sep_far_n"] = I(far.numerator.sum()), I(far.denominator.sum())
    ov = db.pivot_table(index="bin", columns="sample", values="denominator", sort=False)
    ov = ov[(ov["J/psi data"] >= 10) & ((ov["signal5"] >= 10) | (ov["T1000"] >= 10))]   # bins both populate
    edges = [float(x) for b in ov.index for x in b.split("-")]
    T["sep_overlap_lo"], T["sep_overlap_hi"] = f"{min(edges):g}", f"{max(edges):g}"
    X = lc_sib()
    b = (X.truth == 1) & (X.dist_dsa_j < 5)
    T["sep_ref05"] = I((~X.keep_ref[b].astype(bool)).sum())
    T["sep_both05"] = I((~X.keep_ref[b].astype(bool) & ~X.keep_Ours[b].astype(bool)).sum())
    T["sep_ref_above5"] = I((~X.keep_ref[(X.truth == 1) & (X.dist_dsa_j >= 5)].astype(bool)).sum())
    T["sep_ours_above5"] = I((~X.keep_Ours[(X.truth == 1) & (X.dist_dsa_j >= 5)].astype(bool)).sum())
    T["sep_ours05"] = I((~X.keep_Ours[b].astype(bool)).sum())
    T["sep_d1_above5"] = I((~X.keep_D1[(X.truth == 1) & (X.dist_dsa_j >= 5)].astype(bool)).sum())
    T["sep_n_above5"] = I(((X.truth == 1) & (X.dist_dsa_j >= 5)).sum())
    # distinct muons of the collimated signal with the sibling's segment within 20 cm, per DSA muon
    k_ = ["tag", "run", "lumi", "event", "idx"]
    near20 = X[(X.truth == 1) & (X.dist_dsa_j < JPSI_EDGES[2])].drop_duplicates(k_)
    T["sig20_n"] = I(len(near20))
    T["sig20_removed"] = I((~near20.keep_Ours.astype(bool)).sum())
    T["sig20_removed_pct"] = P((~near20.keep_Ours.astype(bool)).sum(), (SG.truth == 1).sum(), 1)
    J = lc_jpsi()
    for n, key in (("data", "d"), ("simulation", "s")):
        T[f"jq_{key}_n"] = I(len(J[n]))
        for c, ck in ((0, "05"), (1, "520")):
            m = J[n].cat == c
            T[f"jq_{key}{ck}_n"], T[f"jq_{key}{ck}_k"] = I(m.sum()), I((m & J[n].byj).sum())
    for k, (v, lo, hi) in lc_jpsi_ratios(J).items():
        s_ = 100 if k.startswith(("data_", "sim_", "frac_")) else 1
        T[f"jr_{k}"], T[f"jr_{k}_lo"], T[f"jr_{k}_hi"] = F(s_ * v), F(s_ * lo), F(s_ * hi)

    # --- J/psi: ownership variants, the 0-5 cm ratio of the tables, the two distances
    ov = lambda sel, smp: r5(part="A1", item="ownership_variants", sample=smp, selection=sel, bin="all",
                             quantity="sibling_false_removal_Ours" + ("_ratio" if smp == "ratio" else ""))
    for sel, key in (("(a), (b), (c)", "nom"), ("without (a)", "noa"), ("without (b)", "nob"), ("without (c)", "noc"),
                     ("(a), (b), (c), 0-5 cm", "05")):
        r = ov(sel, "ratio")
        T[f"jov_{key}"], T[f"jov_{key}_lo"], T[f"jov_{key}_hi"] = F(r.value), F(r.low), F(r.high)
    for s, key in (("J/psi data", "jd"), ("J/psi simulation", "js")):
        r = lc_row(db, sample=s, bin="10-20")
        T[f"sep_{key}1020_pct"] = F(100 * r.value, 1)
    for n, key in (("data", "d"), ("simulation", "s")):
        j, sd = J[n], J[n].station_dist
        T[f"jsd_{key}_lt10_n"] = I((sd < 10).sum())
        T[f"jsd_{key}_lt10_k"] = I((j.byj & (sd < 10)).sum())
        T[f"jsd_{key}_10_100_k"] = I((j.byj & (sd >= 10) & (sd < 100)).sum())
        T[f"jsd_{key}_ge100_k"] = I((j.byj & (sd >= 100)).sum())
        T[f"jq_{key}_k"] = I(j.byj.sum())
    nom = _jpsi_stats(J, np.ones(len(J["data"])), np.ones(len(J["simulation"])))
    T["jr_spectrum"] = F(nom["inclusive"] / nom["reweighted"])   # inclusive = spectrum factor x reweighted
    d05 = R5[(R5.part == "A2") & (R5.item == "distinct_0_5cm_removal") & (R5["sample"] == "signal5")]
    for q in ("both", "reference_only", "ours_only", "neither"):
        T[f"d05_{q}"] = I(lc_row(d05, quantity=q).numerator)
    T["d05_n"] = I(lc_row(d05, quantity="both").denominator)

    # --- the identity link's candidate set on background simulation
    TB = pd.concat([pd.read_parquet(lc_path(f"{LC_TI}/entries/{t}_truthd1.parquet")) for t in LC_BG_ALL], ignore_index=True)
    m = (TB.truth == 1) & (TB.truth_d1set == 0)
    T["bg_d1set_dup"], T["bg_d1set_dup_D1rem"] = I(m.sum()), I((~TB.keep_D1[m].astype(bool)).sum())
    g = r5(part="A7", item="truth_d1set", sample="background", selection="D1", bin="truth_d1set", quantity="distinct_kept")
    T["bg_a7_D1_dist"], T["bg_a7_ndist"] = I(g.numerator), I(g.denominator)

    # --- background selection: the full selection with both column sets
    BS = pd.read_csv(lc_path(LC_BGSEL + ".csv"), dtype={"bin": str, "selection": str})
    bs = lambda **kw: lc_row(BS, **kw)
    for ch in ("base", "4mu", "2mu2e"):
        for side in ("reference", "ours"):
            T[f"bs_{ch}_{side}"] = I(bs(item="events", sample="sum", selection=ch, quantity=side).numerator)
    for side in ("reference", "ours"):
        T[f"bs_none_{side}"] = I(bs(item="cutflow", sample="sum", selection="base", bin="0", quantity=f"None|{side}").numerator)
    T["bs_pairs"] = I(len(LC_BG_ALL))
    T["bs_differ"] = I(bs(item="differing_events", selection="all channels", quantity="event_channel_pairs").numerator)
    T["bs_muons"] = I(bs(item="files", quantity="muons").numerator)
    T["bs_muons_differ"] = I(bs(item="files", quantity="differ_Ours").numerator + bs(item="files", quantity="differ_ref").numerator)

    # --- signal events whose 4mu decision differs
    CS = pd.read_csv(lc_path(LC_CENSUS + ".csv"), dtype={"bin": str, "selection": str})
    cs = lambda **kw: lc_row(CS, part="census", **kw)
    for pk in ("frozen", "main"):
        for q in ("events_reference", "events_ours", "ours_loses", "ours_gains", "net"):
            T[f"ev_{pk}_{q}"] = I(cs(item="events_4mu", sample=pk, selection="4mu", quantity=q).numerator)
        c11 = CS[(CS.item == "events_4mu_cause") & (CS["sample"] == pk) & (CS.selection == "4mu")
                 & CS.bin.str.startswith("class (1, 1)") & (CS.quantity == "ours_loses")]
        T[f"ev_{pk}_loses_11"] = I(c11.numerator.sum())
        for lab in ("distinct", "duplicate"):
            T[f"ev_{pk}_loses_11_{lab}"] = I(cs(item="events_4mu_cause", sample=pk, selection="4mu",
                                                bin=f"class (1, 1), charge label {lab}", quantity="ours_loses").numerator)
        T[f"ev_{pk}_top_loses"] = I(cs(item="events_4mu_sample", sample=pk, selection="4mu", bin="4Mu_1000GeV_1p2GeV_0p96mm",
                                       quantity="ours_loses").numerator)
        T[f"ev_{pk}_outside"] = I(cs(item="events_4mu_ptratio_window", sample=pk, selection="4mu", bin="loses",
                                     quantity="outside").numerator)
        T[f"ev_{pk}_median_relerr"] = F(cs(item="events_4mu_truth", sample=pk, selection="4mu", quantity="median_rel_pt_error").value)
    T["ev_chunk_events"] = I(cs(item="events_4mu", sample="frozen", selection="4mu", quantity="events_reference").denominator)
    lab_ = cs(item="charge_labels", sample="all", selection="(2, k>=1)", quantity="duplicate")
    T["census_label_agree"], T["census_label_n"] = I(lab_.numerator), I(lab_.denominator)
    E = lc_census_events()
    e = E[(E.package == "frozen") & (E.channel == "4mu")]
    lost = e[e.ours == "ours loses it"]
    assert (lost.cls == "(1, 1)").all() and (lost.direction == "ours removes, reference keeps").all()
    ld = lost[lost.label == "distinct"]
    low = ld[ld.pt_ratio < 0.67]
    T["ev_ld_n"], T["ev_ld_low"] = I(len(ld)), I(len(low))
    T["ev_ld_low_min"], T["ev_ld_low_max"] = f"{100 * low.pt_ratio.min():.0f}", f"{100 * low.pt_ratio.max():.0f}"
    T["ev_dRdiff_max"] = F(e.dR_diff.abs().max(), 3)
    rel = ld.dsa_pterr / ld.dsa_pt
    T["ev_ld_relerr_median"] = F(rel.median())
    T["ev_ld_relerr_small"] = I((rel < 0.2).sum())
    for k_ in ("toward", "away", "undetermined_class", "undetermined_removing_pf"):
        T[f"dir_{k_}"] = I(sum(cs(item="disagreements_summary", sample="52 chunks", quantity=f"ours_{w}_{k_}").numerator
                               for w in ("removes", "keeps")))
    T["dir_n"] = I(cs(item="checks", sample="52 chunks", quantity="ref_ours_differ").numerator)
    T["dir_n5"] = I(cs(item="checks", sample="five files", quantity="ref_ours_differ").numerator)

    # --- DSA availability on Z probes
    for s, key in (("data", "d"), ("simulation_w", "s")):
        for q in ("avail", "c_none", "c_id"):
            T[f"av_{q}_{key}"] = F(100 * r5(part="B", item="B1_classes", sample=s, quantity=q).value)
        for q, qk in (("any_req_pterr", "pterr"), ("any_req_chi2", "chi2")):
            s2 = "simulation" if key == "s" else "data"
            T[f"av_{qk}_{key}"] = F(100 * r5(part="B", item="B1_requirement_alone", sample=s2, quantity=q).value)
        for sel, ek in (("probe |eta| 0-0.9", "b"), ("probe |eta| 1.2-2.1", "e"), ("probe |eta| 2.1-2.4", "f")):
            T[f"av_eta_{ek}_{key}"] = F(100 * r5(part="B", item="B_eta_pt_bins", sample=s, selection=sel).value)
        r = R5[(R5.part == "B") & (R5.item == "B3_region") & (R5["sample"] == s) & (R5.bin == "probe |eta| > 1.2")].iloc[0]
        T[f"av_csc_{key}"] = F(100 * r.value)
    m = R5[(R5.part == "B") & (R5.item == "B2_matching")]
    gain = lambda s: 100 * (m[m["sample"] == s].value.max() - lc_row(m, sample=s, selection="vertex dR < 0.2").value)
    T["av_cone_gain"] = f"{max(gain('data'), gain('simulation_w')):.1f}"
    for t in LC_DATA:
        T[f"av_{t}"] = F(100 * r5(part="B", item="B4_era", sample=t).value)
    b5 = R5[(R5.part == "B") & (R5.item == "B5_reference")]
    T["av_ref_same"] = I(lc_row(b5, quantity="probes_same_dsa").numerator)
    T["av_ref_n"] = I(lc_row(b5, quantity="probes_same_dsa").denominator)
    return T
