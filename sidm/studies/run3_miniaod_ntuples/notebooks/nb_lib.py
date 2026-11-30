"""Shared reading, caching and plotting helpers of the explainer notebooks of the Run 3 MiniAOD ntuple study.

The decisions of cut "all" are taken from the fixed evaluation tools of `../frozen_test/tools/` (imported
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
G5_OUT = PROBE + "/verify/g5/out"                 # diagnostic build of the maker, one file per sample
G2_DIR = PROBE + "/verify/g_frozen/g2"            # g2_make.py outputs: fixed and scaled windows per sample
PROC_DIR = G2_DIR + "/proc"                       # processor outputs and cutflows of the test
PKG = PROBE + "/verify/g4/pkg"                    # sidm package of the test (needed to unpickle .coffea files)
PROTO_WORK = "/uscms_data/d3/murtazas/agent-handoff/miniaod-proto/work"   # <PROTO_WORK> of samples/refs.txt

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
DEFS = {"G": "fixed windows", "G2": "scaled windows"}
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
    """Reference line of a sample: the last line of frozen_test/samples/refs.txt for the tag (as in g2_report.py),
    with <PROTO_WORK> replaced by the development area."""
    lines = [l.split() for l in open(os.path.join(FROZEN, "samples", "refs.txt")) if l.split() and l.split()[0] == tag]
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
    """Reference, fixed windows and scaled windows of one sample, joined as g2_report.three() joins them."""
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
        (keep_*) and near flags (near_*: a good PF muon within dR < 0.4) of reference, fixed and scaled windows, the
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
    the canvas is drawn and the layout frozen first). data=True (or one flag per panel): data label, no luminosity."""
    axes = list(np.ravel(np.asarray(axes, dtype=object)))
    flags = list(data) if isinstance(data, (list, tuple)) else [data] * len(axes)
    fig = axes[0].figure
    while getattr(fig, "figure", fig) is not fig:   # a subfigure: its root figure holds the layout engine
        fig = fig.figure
    fig.canvas.draw()
    if fig.get_layout_engine() is not None:
        fig.set_layout_engine("none")
    for ax, d in zip(axes, flags):
        hep.cms.label(ax=ax, data=d, com=com, loc=0, fontsize=fontsize or ax.xaxis.label.get_fontsize())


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
    # name: (production-layout ntuple made by the maker from MiniAOD, central or same-job EXONanoAOD of the same events)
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
# compared here: the EXONanoAOD ones come from the hits, the maker's from the definition of section 2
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
