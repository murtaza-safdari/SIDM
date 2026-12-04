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
