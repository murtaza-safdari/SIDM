#!/usr/bin/env python3
"""AN versions (vector PDF, CMS Simulation label) of the three gen-level draft figures of
run3_signal_validation.ipynb, computed with the same helpers and inputs as the notebook cells:

  run3_ctau_representative.pdf  measured vs nominal proper ctau, six 2022 points (notebook section 2)
  run3_ctau_grid.pdf            measured/nominal proper ctau over the 180-point GEN scan (section 4)
  run3_vs_2018_gen.pdf          2022 vs 2018 v10 at 4mu 200 GeV / 1.2 GeV / 4.8 mm (section 6), with
                                the 2018 generator-level requirement emulated per event on 2022

run3_study_plots has no functions for these and no saved arrays exist, so the inputs are recomputed
(V.analyze over EOS, V.load_grid_scan) and cached in notebook_figures.npz; --replot redraws from it.
The 180-point scan is a standalone LHE+GEN job (500 events per point) with 2022 conditions, not a
read of the produced samples (SampleFactory sidm_run3_production/gen_validate_job.sh).
--production v1|v2|miniaod (default v2) selects the Run 3 samples read (the 2022 era of that production),
the cache and summary names (v2: notebook_figures_v2.npz, gen_comparison_summary_v2.json; miniaod: _miniaod)
and the figure directory (figures_v2/, figures_miniaod/). run3_ctau_grid does not read the produced samples
and is drawn for v1 only. miniaod has no MBs 100 and 150 GeV samples: in run3_ctau_representative its two
such points are replaced by the MBs 200 GeV, MDp 0.25 GeV point of the same channel.
Run from the worktree root with the notebook venv.
"""
import argparse, json, os, sys
import numpy as np
import awkward as ak
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)
sys.path.insert(0, os.path.join(_DIR, "..", "truth_kinematics_forAN"))
import run3_signal_validation as V
import gen_requirement
import an_style  # pylint: disable=import-error  # found through the sys.path entry above



def _here(*parts):
    """Path under the study directory: relative when the process runs from that directory (the notebook),
    so printed paths carry no machine-specific prefix; absolute otherwise."""
    path = os.path.join(_DIR, *parts)
    return os.path.relpath(path) if os.path.samefile(os.getcwd(), _DIR) else path


POINTS_NOTEBOOK = ["4Mu_100GeV_0p25GeV_2p0mm", "4Mu_200GeV_1p2GeV_4p8mm", "4Mu_1000GeV_5p0GeV_4p0mm",   # section 2
                   "2Mu2E_150GeV_0p25GeV_1p3mm", "2Mu2E_500GeV_5p0GeV_8p0mm", "2Mu2E_1000GeV_1p2GeV_0p96mm"]
POINTS_MBS200 = {"4Mu_100GeV_0p25GeV_2p0mm": "4Mu_200GeV_0p25GeV_1p0mm",            # miniaod: MBs >= 200 GeV
                 "2Mu2E_150GeV_0p25GeV_1p3mm": "2Mu2E_200GeV_0p25GeV_1p0mm"}
POINTS = POINTS_NOTEBOOK


def _set_production(production):
    global PRODUCTION, NPZ, GEN_JSON, POINTS
    PRODUCTION, tag = production, V.output_tag(production)
    POINTS = [POINTS_MBS200.get(s, s) for s in POINTS_NOTEBOOK] if production == "miniaod" else POINTS_NOTEBOOK
    an_style.FIG_DIR = _here("figures" if production == "v1" else f"figures_{production}")
    NPZ = _here(f"notebook_figures{tag}.npz")
    GEN_JSON = _here(f"gen_comparison_summary{tag}.json")


# Imported (the notebook run3_signal_validation.ipynb, which describes the first production), the module is
# on v1; main() switches to --production, whose default is v2.
_set_production("v1")


def _loc(sample, era="2022"):
    return V.run3_location(sample.split("_")[0], era, PRODUCTION)
CMP = "4Mu_200GeV_1p2GeV_4p8mm"
LEG = dict(frameon=True, facecolor="white", edgecolor="none", framealpha=0.92)
N22, N18 = 24, 10                                               # files read for the comparison
GBR = sorted(set(["GenPart_pdgId", "GenPart_genPartIdxMother", "GenPart_pt", "GenPart_eta", "GenPart_phi",
                  "GenPart_mass", "GenPart_vx", "GenPart_vy", "GenPart_vz"] + gen_requirement.BRANCHES))


def gen_events(sample, era, cfg, nfiles):
    """Per dark photon (mass, pT, proper ctau, dilepton dR) and per lepton (pT, |eta|) from the
    GenPart table, each tagged with whether its event passes the 2018 v10 generator filter
    (gen_requirement.passes: >= 4 prompt final-state e/mu, pT > 4 GeV, |eta| < 2.4, vertex cuts)."""
    dp = {k: [] for k in ("mass", "pt", "proper_mm", "dR", "req")}
    lp = {k: [] for k in ("pt", "abseta", "req")}
    nev = npass = 0
    for u in V._fileset_files(sample, era, cfg, nfiles):
        a = uproot.open(u)["Events"].arrays(GBR)
        for ev, ok in zip(ak.to_list(a), gen_requirement.passes(a)):
            ok = bool(ok)
            pid, mom = ev["GenPart_pdgId"], ev["GenPart_genPartIdxMother"]
            pt, eta, phi = ev["GenPart_pt"], ev["GenPart_eta"], ev["GenPart_phi"]
            vx, vy, vz = ev["GenPart_vx"], ev["GenPart_vy"], ev["GenPart_vz"]
            daus = {}
            for i, (q, m) in enumerate(zip(pid, mom)):
                if abs(q) in (11, 13) and m >= 0 and abs(pid[m]) == 32:
                    daus.setdefault(m, []).append(i)
            leps = [i for d in daus.values() for i in d]
            nev += 1; npass += ok
            for i in leps:
                lp["pt"].append(pt[i]); lp["abseta"].append(abs(eta[i])); lp["req"].append(ok)
            for m, d in daus.items():
                mass = ev["GenPart_mass"][m]
                bg = pt[m] * np.cosh(eta[m]) / mass if mass > 0 else 0
                dl = np.sqrt((vx[d[0]] - vx[m]) ** 2 + (vy[d[0]] - vy[m]) ** 2 + (vz[d[0]] - vz[m]) ** 2)
                dr = np.nan
                if len(d) == 2:
                    dphi = (phi[d[0]] - phi[d[1]] + np.pi) % (2 * np.pi) - np.pi
                    dr = np.hypot(eta[d[0]] - eta[d[1]], dphi)
                dp["mass"].append(mass); dp["pt"].append(pt[m]); dp["req"].append(ok)
                dp["proper_mm"].append(dl / bg * 10.0 if bg > 0 else np.nan); dp["dR"].append(dr)
    out = {f"dp_{k}": np.array(v) for k, v in dp.items()}
    out.update({f"lep_{k}": np.array(v) for k, v in lp.items()})
    out["nev"], out["npass"] = nev, npass
    return out


def compute():
    D = {}
    for s in POINTS:                                          # nfiles=4, as the notebook
        r = V.analyze(s, *_loc(s))
        p = r["proper_mm"]
        D[f"rep_{s}"] = np.array([r["nom"], p.mean(), p.std() / np.sqrt(len(p)), len(p)])
        print(f"{s:30s} nom {r['nom']:g} meas {p.mean():.3f} +- {p.std() / np.sqrt(len(p)):.3f} (N={len(p)})")
    if PRODUCTION == "v1":                                    # the GEN scan: no produced samples read
        rows = V.load_grid_scan()
        D["grid"] = np.array([x["meas_over_nom"] for x in rows])
        D["grid_chan"] = np.array([x["chan"] for x in rows])
        D["grid_ndecays"] = np.array([x["n_decays"] for x in rows])
        assert len({x["name"] for x in rows}) == 180, "expected 180 unique scan points"
    for tag, era, cfg, nf in (("r18", "llpNanoAOD_v2", "signal_4mu_v10.yaml", N18),
                              ("r22", *_loc(CMP), N22)):
        for k, v in gen_events(CMP, era, cfg, nf).items():
            D[f"{tag}_{k}"] = v
        print(f"{tag}: {D[f'{tag}_nev']} events, {D[f'{tag}_npass']} pass the 2018 requirement")
    D["code_commit"] = np.array(V.code_commit())
    np.savez_compressed(NPZ, **D)
    print(f"wrote {NPZ}")
    return D


def fig_ctau_representative(D):
    fig, ax = plt.subplots(figsize=(10, 9), layout="constrained")
    lo, hi = 0.5, 12
    ax.plot([lo, hi], [lo, hi], "k--", alpha=0.6, label="measured = nominal")
    for chan, mk, col, lab in (("4Mu", "o", "C0", r"4$\mu$"), ("2Mu2E", "s", "C1", r"2$\mu$2e")):
        v = np.array([D[f"rep_{s}"] for s in POINTS if s.startswith(chan + "_")])
        ax.errorbar(v[:, 0], v[:, 1], yerr=v[:, 2], fmt=mk, color=col, ms=11, capsize=3, label=lab, zorder=3)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel(r"nominal proper $c\tau$  [mm]"); ax.set_ylabel(r"measured proper $c\tau$  [mm]")
    ax.legend(loc="upper left", fontsize=16, title="2022, six grid points", title_fontsize=16, **LEG)
    an_style.cms_sim_labels([ax], com=13.6)
    return an_style.save(fig, "run3_ctau_representative")


def fig_ctau_grid(D):
    fig, ax = plt.subplots(figsize=(10, 7.5), layout="constrained")
    g = D["grid"]
    edges = np.linspace(0.85, 1.15, 31)
    ax.hist(g, bins=edges, histtype="stepfilled", color="C0", alpha=0.35)
    ax.hist(g, bins=edges, histtype="step", color="C0", lw=2,
            label=rf"{len(g)} grid points: mean {g.mean():.3f} $\pm$ {g.std() / np.sqrt(len(g)):.3f}, std {g.std():.3f}")
    ndp = int(np.median(D["grid_ndecays"]))          # decays per point, from the RESULT lines
    x = np.linspace(edges[0], edges[-1], 300); sig = 1 / np.sqrt(ndp)
    ax.plot(x, len(g) * np.diff(edges)[0] * np.exp(-0.5 * ((x - 1) / sig) ** 2) / (sig * np.sqrt(2 * np.pi)),
            "k--", lw=1.8, label=rf"statistical expectation ($\sigma$ = 1/$\sqrt{{{ndp}}}$)")
    ax.set_xlabel(r"measured / nominal proper $c\tau$"); ax.set_ylabel("grid points / 0.01")
    ax.set_xlim(edges[0], edges[-1]); ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
    ax.legend(loc="upper left", fontsize=15, title=r"GEN, 500 events per point, 2022 conditions",
              title_fontsize=15, **LEG)
    an_style.cms_sim_labels([ax], com=13.6)
    return an_style.save(fig, "run3_ctau_grid")


def _sel(D, tag, kind, k, req=False):
    x = D[f"{tag}_{kind}_{k}"]
    return x[D[f"{tag}_{kind}_req"].astype(bool)] if req else x


def fig_vs_2018(D):
    fig, axs = plt.subplots(3, 2, figsize=(15, 17), layout="constrained")
    # room for the CMS labels, placed after the layout freezes: between the rows (hspace) and above the top row (rect)
    fig.get_layout_engine().set(hspace=0.1, rect=(0, 0, 1, 0.965))
    axs = axs.ravel()
    panels = [("dp", "mass", np.linspace(1.0, 1.4, 50), "gen dark-photon mass  [GeV]", False),
              ("dp", "proper_mm", np.logspace(np.log10(0.05), 2, 40), r"proper $c\tau$  [mm]", True),
              ("lep", "abseta", np.linspace(0, 4, 40), r"gen lepton $|\eta|$", False),
              ("lep", "pt", np.linspace(0, 150, 40), r"gen lepton $p_{T}$  [GeV]", False),
              ("dp", "dR", np.linspace(0, 0.2, 40), r"gen lepton-pair $\Delta R$", False)]
    for ax, (kind, k, bins, xl, logx) in zip(axs, panels):
        ax.hist(_sel(D, "r18", kind, k), bins=bins, density=True, histtype="step", lw=2.2, color="k",
                label="2018 (13 TeV)")
        ax.hist(_sel(D, "r22", kind, k), bins=bins, density=True, histtype="step", lw=2.2, color="#d62728",
                label="2022 (13.6 TeV)")
        ax.hist(_sel(D, "r22", kind, k, req=True), bins=bins, density=True, histtype="step", lw=2.2,
                color="#1f77b4", ls="--", label="2022, 2018 requirement")
        if logx:
            ax.set_xscale("log")
        ax.set_xlabel(xl); ax.set_ylabel("a.u.")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
    axs[5].axis("off")
    h, l = axs[2].get_legend_handles_labels()
    axs[5].legend(h, l, loc="center", fontsize=19,
                  title=r"4$\mu$, $m_{\chi\bar{\chi}}$ = 200 GeV" "\n"
                        r"$m_{Z_d}$ = 1.2 GeV, $c\tau$ = 4.8 mm" "\n"
                        "2018 requirement:\n" + gen_requirement.TEXT,
                  title_fontsize=19, **LEG)
    an_style.cms_sim_labels(list(axs[:5]), com="13 / 13.6 TeV")
    return an_style.save(fig, "run3_vs_2018_gen")


def summary(D):
    """2022 vs 2018 gen comparison at 4mu 200 GeV / 1.2 GeV / 4.8 mm, with and without the 2018 filter
    applied to each sample: per quantity mean +- stat (std/sqrt(N)), median, N and the relative
    differences. Printed and written to gen_comparison_summary.json (every number the note cites)."""
    samples = {"2018_raw": ("r18", False), "2018_filter": ("r18", True),
               "2022_raw": ("r22", False), "2022_filter": ("r22", True)}
    out = dict(point=CMP, production=PRODUCTION, files=dict(run3_2022_chunks=N22, v10_2018_files=N18),
               filter=gen_requirement.TEXT.replace("$", "").replace("\\", ""),
               data_commit=str(D.get("code_commit", "unknown")), code_commit=V.code_commit(),
               pass_fraction={"2022": dict(num=int(D["r22_npass"]), den=int(D["r22_nev"]),
                                           frac=round(float(D["r22_npass"] / D["r22_nev"]), 5)),
                              "2018": dict(num=int(D["r18_npass"]), den=int(D["r18_nev"]),
                                           frac=round(float(D["r18_npass"] / D["r18_nev"]), 5))},
               quantities={})
    for kind, k in (("lep", "pt"), ("lep", "abseta"), ("dp", "dR"), ("dp", "pt"), ("dp", "mass"), ("dp", "proper_mm")):
        q = {}
        for lab, (t, r) in samples.items():
            x = _sel(D, t, kind, k, r); x = x[np.isfinite(x)]
            q[lab] = dict(mean=round(float(x.mean()), 5), stat=round(float(x.std() / np.sqrt(len(x))), 5),
                          median=round(float(np.median(x)), 5), n=int(len(x)))
        rel = lambda a, b: round(q[a]["mean"] / q[b]["mean"] - 1, 5)
        q["reldiff_raw"] = rel("2022_raw", "2018_raw")                 # 2022 / 2018 - 1, no filter
        q["reldiff_filter"] = rel("2022_filter", "2018_filter")        # both samples filtered
        q["reldiff_filter_err"] = round(float(np.hypot(q["2022_filter"]["stat"] / q["2022_filter"]["mean"],
                                                       q["2018_filter"]["stat"] / q["2018_filter"]["mean"])), 5)
        out["quantities"][f"{kind}_{k}"] = q
    json.dump(out, open(GEN_JSON, "w"), indent=1)
    print(f"wrote {GEN_JSON}")
    pf = out["pass_fraction"]
    print(f"filter pass: 2022 {pf['2022']['num']}/{pf['2022']['den']} = {pf['2022']['frac']}, "
          f"2018 {pf['2018']['num']}/{pf['2018']['den']} = {pf['2018']['frac']}")
    for name, q in out["quantities"].items():
        print(f"{name:13s}" + "  ".join(f"{lab}: {q[lab]['mean']:.4g}+-{q[lab]['stat']:.2g} (med {q[lab]['median']:.4g})"
                                         for lab in samples) +
              f"  rel raw {q['reldiff_raw']:+.4f} filter {q['reldiff_filter']:+.4f}+-{q['reldiff_filter_err']:.4f}")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--production", choices=V.PRODUCTIONS, default="v2")
    ap.add_argument("--replot", action="store_true", help="redraw from the production's npz, no EOS")
    args = ap.parse_args()
    _set_production(args.production)
    an_style.set_style()
    D = dict(np.load(NPZ, allow_pickle=True)) if args.replot else compute()
    summary(D)
    fig_ctau_representative(D); fig_vs_2018(D)
    if "grid" in D:
        fig_ctau_grid(D)


if __name__ == "__main__":
    main()
