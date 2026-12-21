#!/usr/bin/env python3
"""Era conditions of a Run 3 production against those of its reference production, and the pass criteria B1-B6 of
the README (section "Third production"). Default: the MiniAOD-route production (miniaod) against v2. Both ran
with the same era settings and are independent samples, so a difference beyond statistics is a finding.

Reads the committed result files of both productions in this directory: era_fingerprint<tag>.csv and .npz,
era_fingerprint_regions<tag>.json, gen_comparison_summary<tag>.json and the per-point lj_eff_{geom,real}<tag>_<era>.json.
Writes <old>_vs_<new>.md (--out to change). No EOS access. An era is pending until both productions have it
complete: an era_fingerprint row over every chunk (120 files per sample, 200,000 events) and both LJ files with all
their points (12 common points per channel), every chunk and every 2018 file read; the reason is listed. For a
complete era a missing region, a missing LJ point or 2018 numbers that differ between the productions stop the script.
Run from this directory with the notebook venv:  python compare_productions.py [--old v2 --new miniaod]

Uncertainties (statistical), as in v1_vs_v2.py:
  * fractions: binomial sqrt(p(1-p)/N) with the N of each number;
  * means: std/sqrt(N); standard deviations: std/sqrt(2N); GenVtx x, y means are rounded in the CSV, so they are
    compared through the pulls vtx_pull_x, _y (unit error each; not for 2024, whose beam spot comes from the
    conditions database and has no VtxSmeared parameters to pull against);
  * region averages of efficiencies: binomial with the region's denominator; of the mean number of tracker
    layers: s/sqrt(n) with the per-muon spread s measured over the same bins (layers_std_<bins> of the regions
    JSON; exclusive matching, whose second moment is stored, also for the non-exclusive rows); every muon is
    taken as independent (the two muons of a dark photon mostly share bins: errors up to sqrt(2) larger); the
    two 2024 tracker regions carry their own statistical errors;
  * LJ efficiencies: over the points both productions have, the mean of the per-point Run 3 - 2018 differences
    (the 2018 files are the same in both, so they cancel) with binomial errors of the Run 3 efficiencies, and
    the chi2 of the per-point differences of the Run 3 efficiencies, one per mode and efficiency (inclusive,
    exclusive: they share events, so they are not summed), with the variance p(1-p)(1/n0 + 1/n1) of the pooled
    efficiency p; a point at 0 or at 1 in both productions carries no information and is no degree of freedom.
Counted in the B5 test: every row with an n sigma on a Run 3 era, except the region averages over the bins
that the reference flagged in the era that defined them (2022EE: ECAL endcap; 2023BPix: pixel sector; 2024:
the two 2024 tracker regions), whose reference values carry the selection of those bins on its own fluctuations;
rows exactly 0 in both productions, the 2024 vertex pulls (no VtxSmeared parameters) and the pulls of GenVtx z
(the same numbers as its mean and width) are listed, not counted. A counted row without an error stops the script.
Many counted rows repeat each other (matching variants and nested bins of one region, the inclusive and exclusive
efficiency, the 2022 generator means with and without the 2018 filter). Such copies raise the number of rows N and
with it the number beyond 2 sigma that passes, so they can hide a shift seen in few rows: the same test is therefore
also made on a reduced set with one row per measurement (reduced(), chosen after the results were read).
"""
import argparse, ast, csv, json, os, types
import numpy as np
from scipy import stats

S = os.path.dirname(os.path.abspath(__file__))


def _registry():
    """ERAS_BY_PRODUCTION and output_tag of run3_signal_validation.py, read with ast (no coffea needed here)."""
    path = os.path.join(S, "run3_signal_validation.py")
    tree = ast.parse(open(path).read(), path)
    keep = [x for x in tree.body if (isinstance(x, ast.FunctionDef) and x.name == "output_tag") or
            (isinstance(x, ast.Assign) and any(getattr(t, "id", "") == "ERAS_BY_PRODUCTION" for t in x.targets))]
    ns = {}
    exec(compile(ast.Module(keep, []), path, "exec"), ns)  # pylint: disable=exec-used
    return types.SimpleNamespace(ERAS_BY_PRODUCTION=ns["ERAS_BY_PRODUCTION"], output_tag=ns["output_tag"])


V = _registry()

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--old", default="v2")
ap.add_argument("--new", default="miniaod")
ap.add_argument("--out", default=None)
A = ap.parse_args()
TO, TN = V.output_tag(A.old), V.output_tag(A.new)
OUT = A.out or os.path.join(S, f"{A.old}_vs_{A.new}.md")
EXPECTED_CHUNKS = 120                    # chunks of a column point: era_fingerprint and the LJ scans read all
EXPECTED_EVENTS = 200000                 # era_fingerprint: both channels' column points, 100,000 events each
COMMON_POINTS = 12                       # LJ points per channel that both productions have
REGION_ERAS = {"eedp": ("2022", "2022EE", "2024"), "ee": ("2022", "2022EE", "2024"), "bp": ("2023", "2023BPix", "2024")}
SQRTS_STEP = 0.5 / 200 * 13600          # one stored-mass step at 200 GeV, in m/sqrt(x1 x2): 34 GeV
DEFINING = {"eedp": "2022EE", "ee": "2022EE", "bp": "2023BPix"}   # era whose deficit defined the flagged bins
NSIG_MAX, P_MIN = 4.0, 0.01

rows = []        # (section, quantity, era, old, s_old, new, s_new, note, counted)


def add(sec, q, era, a, sa, b, sb, note="", counted=True):
    rows.append((sec, q, era, a, sa, b, sb, note, counted))


def binom(p, n):
    return float(np.sqrt(p * (1 - p) / n)) if n else None


def load_csv(tag):
    return {r["era"]: r for r in csv.DictReader(open(os.path.join(S, f"era_fingerprint{tag}.csv")))}


C0, C1 = load_csv(TO), load_csv(TN)


def incomplete(era):
    """Why the era is not yet complete in both productions (empty: complete)."""
    why = []
    for tag, C in ((TO, C0), (TN, C1)):
        r = C.get(era)
        if r is None:
            why.append(f"no row in era_fingerprint{tag}.csv"); continue
        if int(r["files_per_sample"]) != EXPECTED_CHUNKS or int(r["events"]) != EXPECTED_EVENTS:
            why.append(f"era_fingerprint{tag}.csv: {r['files_per_sample']} files per sample, {r['events']} events")
        for mode in ("geom", "real"):
            p = os.path.join(S, f"lj_eff_{mode}{tag}_{era}.json")
            if not os.path.exists(p):
                why.append(f"no lj_eff_{mode}{tag}_{era}.json"); continue
            pts = json.load(open(p))
            short = [x["key"] for x in pts if x["r3_chunks_read"] != EXPECTED_CHUNKS or x["v10_files_read"] != x["v10_files"]]
            few = [c for c in ("4Mu", "2Mu2E") if sum(x["chan"] == c for x in pts) < COMMON_POINTS]
            if few:
                why.append(f"lj_eff_{mode}{tag}_{era}.json: fewer than {COMMON_POINTS} points in {', '.join(few)}")
            if short:
                why.append(f"lj_eff_{mode}{tag}_{era}.json: {len(short)} points not read in full")
    return why


WHY = {e: incomplete(e) for e in V.ERAS_BY_PRODUCTION[A.new]}
ERAS = [e for e in V.ERAS_BY_PRODUCTION[A.new] if not WHY[e]]
PENDING = [e for e in V.ERAS_BY_PRODUCTION[A.new] if WHY[e]]
if not ERAS:
    raise SystemExit("no era is complete in both productions:\n  " + "\n  ".join(f"{e}: {'; '.join(w)}" for e, w in WHY.items()))


def csv_err(r, col):
    N = int(r["events"]); x = r.get(col, "")
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    if col in ("sqrt_s_frac_below_tail_cut", "frac_events_pass_2018_req"):
        return binom(v, N)
    if col == "sqrt_s_frac_below_tail_cut_after_2018_req":
        return binom(v, N * float(r["frac_events_pass_2018_req"]))
    if col == "lhe_frac_with_outgoing_parton_tail":
        return binom(v, N * float(r["sqrt_s_frac_below_tail_cut"]))
    if col == "lhe_frac_with_outgoing_parton_core":
        return binom(v, N * (1 - float(r["sqrt_s_frac_below_tail_cut"])))
    if col == "pileup_nTrueInt_mean":
        return float(r["pileup_nTrueInt_std"]) / np.sqrt(N)
    if col == "pileup_nTrueInt_std":
        return float(r["pileup_nTrueInt_std"]) / np.sqrt(2 * N)
    if col == "genvtx_z_mean_cm":
        return float(r["genvtx_z_std_cm"]) / np.sqrt(N)
    if col in ("genvtx_z_std_cm", "pv_z_std_cm"):
        return v / np.sqrt(2 * N)
    if col.startswith("vtx_pull_") and r["era"] != "2024":
        return 1.0
    return None


# ---------------------------------------------------------------- B1-B4: exact properties of each era
EXACT = {}       # era -> {check: (ok, detail)}
for era in ERAS:
    a, b = C0[era], C1[era]
    chk = EXACT[era] = {}
    steps = [c[:-len("_release")] for c in b if c.endswith("_release") and b[c]]
    same = [p for p in steps if p in [c[:-len("_release")] for c in a if c.endswith("_release") and a[c]]]
    extra = [p for p in steps if p not in same]
    ok1 = all(a[f"{p}_release"] == b[f"{p}_release"] and a[f"{p}_globaltag"] == b[f"{p}_globaltag"] for p in same)
    ok1 &= {c[:-len("_release")] for c in a if c.endswith("_release") and a[c]} <= set(steps)   # none of old's missing
    # the ntuple step runs in the release and on the global tag of the EXONanoAOD step of the same job
    ok1 &= all(b[f"{p}_release"] == b["NANO_release"] and b[f"{p}_globaltag"] == b["NANO_globaltag"] for p in extra)
    ok1 &= b["provenance_first_last_file_match"] == "True" and b["provenance_same_all_channels"] == "True"
    ok1 &= float(b["SIM_comEnergy_GeV"]) == 13600.0
    ok1 &= all(a[c] == b[c] for c in ("HLT_hlt_menu", "SIM_vtxsmear_X0_Y0_Z0_SigmaZ_cm", "SIM_vtxsmear_readDB"))
    rel = {p: f"{b[p + '_release']} {b[p + '_globaltag']}" for p in extra}
    chk["B1"] = (ok1, f"processes {', '.join(steps)}" + "".join(f"; {p} {r}" for p, r in rel.items()))
    d = [abs(float(b[c]) - float(a[c])) for c in ("sqrt_s_median_GeV", "sqrt_s_lhe_median_GeV")]
    chk["B2"] = (max(d) <= SQRTS_STEP, f"differences {d[0]:.2f}, {d[1]:.2f} GeV (step {SQRTS_STEP:.0f})")
    chk["B3"] = ((b["vtx_match"] == "True") if era != "2024" else True,
                 b["vtx_check_vs_generator_process"] if era != "2024" else "not applicable (readDB)")
    paths = [c for c in sorted(set(a) | set(b)) if c.startswith("HLT_Double")]     # displaced-muon paths: present or not
    chk["B4"] = (a["n_hlt_branches"] == b["n_hlt_branches"] and all(a.get(c) == b.get(c) for c in paths),
                 f"{b['n_hlt_branches']} vs {a['n_hlt_branches']}" +
                 "".join(f"; {c} {b.get(c)} vs {a.get(c)}" for c in paths if a.get(c) != b.get(c)))
    for c in sorted(set(a) | set(b)):
        if c.endswith(("_release", "_globaltag")) or c in ("HLT_hlt_menu", "SIM_comEnergy_GeV", "n_hlt_branches",
                                                            "SIM_vtxsmear_X0_Y0_Z0_SigmaZ_cm", "SIM_vtxsmear_readDB") \
                or c.startswith("HLT_Double"):
            add("provenance and content (exact)", c, era, a.get(c, ""), None, b.get(c, ""), None,
                "" if a.get(c, "") == b.get(c, "") else ("new process" if not a.get(c) else "differs"), counted=False)

# ---------------------------------------------------------------- B5: era_fingerprint.csv statistics
STATCOLS = ["sqrt_s_frac_below_tail_cut", "frac_events_pass_2018_req", "sqrt_s_frac_below_tail_cut_after_2018_req",
            "lhe_frac_with_outgoing_parton_tail", "lhe_frac_with_outgoing_parton_core", "pileup_nTrueInt_mean",
            "pileup_nTrueInt_std", "genvtx_z_mean_cm", "genvtx_z_std_cm", "pv_z_std_cm",
            "vtx_pull_x", "vtx_pull_y", "vtx_pull_z0", "vtx_pull_sigmaz"]
for era in ERAS:
    a, b = C0[era], C1[era]
    for c in STATCOLS:
        na = c.startswith("vtx_pull_") and era == "2024"
        copy = c in ("vtx_pull_z0", "vtx_pull_sigmaz") and not na
        zero = not na and float(a[c]) == 0.0 == float(b[c])
        add("era_fingerprint.csv", c, era, a[c], csv_err(a, c), b[c], csv_err(b, c),
            "not applicable (readDB): not counted" if na else ("0 in both: not counted" if zero else
            ("repeats the GenVtx z mean or width: not counted" if copy else
             ("pull against VtxSmeared" if c.startswith("vtx_pull_") else ""))), counted=not (na or zero or copy))
    for c in ("genvtx_x_mean_cm", "genvtx_y_mean_cm", "sqrt_s_median_GeV", "sqrt_s_lhe_median_GeV", "m35_over_lhe_sqrt_shat_median_tail",
              "m35_over_lhe_sqrt_shat_median_core"):
        add("era_fingerprint.csv", c, era, a[c], None, b[c], None, "stored precision", counted=False)

# ---------------------------------------------------------------- B5, B6: regions
R0 = json.load(open(os.path.join(S, f"era_fingerprint_regions{TO}.json")))
R1 = json.load(open(os.path.join(S, f"era_fingerprint_regions{TN}.json")))


def reg_sigma(key, lab, era, v, r):
    n = r.get(f"denominators_{lab}", {}).get(era)
    if n is None or v is None:
        return None
    if not key.startswith("bp"):
        return binom(v, n)
    s = r.get(f"layers_std_{lab}", {}).get(era)
    return None if s is None else s / np.sqrt(n)


REG = {}         # (key, lab, era) -> (value, sigma) of the new production over the reference's bins
for key in ("eedp_per-dark-photon", "ee_exclusive", "ee_non-exclusive", "bp_exclusive", "bp_non-exclusive"):
    r0, rb = R0.get(key), R1.get(f"{key}_in_{A.old}_bins")
    kind = key.split("_")[0]
    need = [e for e in REGION_ERAS[kind] if e in ERAS]
    lost = [f"{t} {lab} {e}" for t, r in ((A.old, r0), (A.new, rb)) for lab in ("flagged", "rectangle", "outside_rectangle")
            for e in need if e not in ((r or {}).get(f"{lab}_avg") or {})]
    if lost:
        raise SystemExit(f"region {key}: missing averages: {', '.join(lost)} (era_fingerprint.py --replot)")
    if not need:
        continue
    for lab in ("flagged", "rectangle", "outside_rectangle"):
        for era in sorted(set(r0.get(f"{lab}_avg", {})) & set(rb.get(f"{lab}_avg", {})) & set(ERAS)):
            va, vb = r0[f"{lab}_avg"][era], rb[f"{lab}_avg"][era]
            sb = reg_sigma(key, lab, era, vb, rb); REG[(key, lab, era)] = (vb, sb)
            biased = era == DEFINING[kind] and lab != "outside_rectangle"
            add(f"regions ({A.old} bins)", f"{key}.{lab}_avg", era, va, reg_sigma(key, lab, era, va, r0), vb, sb,
                f"{A.old}'s value selected on its own fluctuations: not counted" if biased else "", counted=not biased)
    if kind == "bp":
        for lab in ("flagged", "rectangle"):
            for era in need:                            # a missing era stops the script (KeyError)
                va, vb = r0[f"pf_eff_{lab}"][era], rb[f"pf_eff_{lab}"][era]
                biased = era == DEFINING[kind]
                add(f"regions ({A.old} bins)", f"{key}.pf_eff_{lab}", era, va,
                    binom(va, r0.get(f"pf_denominators_{lab}", {}).get(era)), vb,
                    binom(vb, rb[f"pf_denominators_{lab}"][era]), "selected bins: not counted" if biased else "",
                    counted=not biased)
for key in ("bp_fixed_2024_A", "bp_fixed_2024_B"):
    r0, r1 = R0.get(key, {}), R1.get(key, {})
    lost = [f"{t} {e}" for t, r in ((A.old, r0), (A.new, r1)) for e in REGION_ERAS["bp"] if e in ERAS and e not in r]
    if lost:
        raise SystemExit(f"region {key}: missing: {', '.join(lost)} (era_fingerprint.py --replot)")
    for era in [e for e in ERAS if e in r0 and e in r1]:
        for q, s in (("mean_layers", "mean_layers_stat"), ("pf_eff", "pf_eff_stat")):
            biased = era == "2024"
            add("2024 tracker regions", f"{key}.{q}", era, r0[era][q], r0[era][s], r1[era][q], r1[era][s],
                f"region chosen on {A.old}'s 2024 maps: not counted" if biased else "", counted=not biased)
    for era in [e for e in ERAS if e in r1]:
        REG[(key, "mean_layers", era)] = (r1[era]["mean_layers"], r1[era]["mean_layers_stat"])


def deficit(k1, k2):
    """(value of k1 - value of k2) / combined error, in the new production."""
    (a, sa), (b, sb) = REG[k1], REG[k2]
    return (a - b) / np.hypot(sa, sb)


B6 = []          # (statement, n sigma, condition, pass)
def b6(text, k1, k2, cond):
    if k1 in REG and k2 in REG:
        z = deficit(k1, k2)
        ok = z < -cond if cond > 0 else abs(z) < -cond
        B6.append((text, z, (f"< -{cond:g}" if cond > 0 else f"abs(z) < {-cond:g}"), ok))
    else:
        B6.append((text, None, "", None))


E, Bk = "eedp_per-dark-photon", "bp_exclusive"
b6("ECAL endcap rectangle: 2022EE - 2022", (E, "rectangle", "2022EE"), (E, "rectangle", "2022"), 5)
b6("ECAL endcap rectangle: 2024 - 2022", (E, "rectangle", "2024"), (E, "rectangle", "2022"), -3)
b6("pixel-sector rectangle: 2023BPix - 2023", (Bk, "rectangle", "2023BPix"), (Bk, "rectangle", "2023"), 5)
b6("pixel-sector rectangle: 2024 - 2023", (Bk, "rectangle", "2024"), (Bk, "rectangle", "2023"), 5)
b6("pixel-sector rectangle: 2024 - 2023BPix", (Bk, "rectangle", "2024"), (Bk, "rectangle", "2023BPix"), -3)
for reg in ("bp_fixed_2024_A", "bp_fixed_2024_B"):
    for ref in ("2023", "2023BPix"):
        b6(f"{reg}: 2024 - {ref}", (reg, "mean_layers", "2024"), (reg, "mean_layers", ref), 3)
    b6(f"{reg}: 2023BPix - 2023", (reg, "mean_layers", "2023BPix"), (reg, "mean_layers", "2023"), -3)

# ---------------------------------------------------------------- B5: generator comparison with 2018
G0 = json.load(open(os.path.join(S, f"gen_comparison_summary{TO}.json")))
G1 = json.load(open(os.path.join(S, f"gen_comparison_summary{TN}.json")))
a, b = G0["pass_fraction"]["2022"], G1["pass_fraction"]["2022"]
IN22 = "2022" in ERAS
add("gen_comparison_summary.json", "pass_fraction.2022", "2022", a["frac"], binom(a["frac"], a["den"]),
    b["frac"], binom(b["frac"], b["den"]), counted=IN22)
for qn, q0 in G0["quantities"].items():
    q1 = G1["quantities"][qn]
    for lab in ("2022_raw", "2022_filter"):
        add("gen_comparison_summary.json", f"{qn}.{lab}.mean", "2022", q0[lab]["mean"], q0[lab]["stat"],
            q1[lab]["mean"], q1[lab]["stat"], counted=IN22)
    for lab in ("2018_raw", "2018_filter"):       # the same 2018 files in both: must be identical
        if q0[lab]["mean"] != q1[lab]["mean"]:
            raise SystemExit(f"gen_comparison_summary: {qn}.{lab} of 2018 differs between the productions")
        add("gen_comparison_summary.json", f"{qn}.{lab}.mean", "2018", q0[lab]["mean"], None, q1[lab]["mean"], None,
            "same files", counted=False)

# ---------------------------------------------------------------- B5: LJ efficiencies over the common points
CHI2 = {}        # mode -> [chi2, points]


def pooled(a, b):
    """Squared difference of two efficiencies in units of its error, with the pooled efficiency's variance; None when
    both are 0 or both are 1."""
    p = (a["p"] * a["n"] + b["p"] * b["n"]) / (a["n"] + b["n"])
    if a["p"] == b["p"] and p in (0.0, 1.0):
        return None
    return (a["p"] - b["p"]) ** 2 / (p * (1 - p) * (1 / a["n"] + 1 / b["n"]))


for mode in ("geom", "real"):
    for era in ERAS:
        p0, p1 = (os.path.join(S, f"lj_eff_{mode}{t}_{era}.json") for t in (TO, TN))
        r0 = {r["key"]: r for r in json.load(open(p0))}; r1 = {r["key"]: r for r in json.load(open(p1))}
        keys = [k for k in r1 if k in r0]
        for chan in ("4Mu", "2Mu2E"):
            for fld in ("incl_acc", "excl_acc") if mode == "real" else ("incl_acc",):
                ks = [k for k in keys if r1[k]["chan"] == chan]
                if len(ks) != COMMON_POINTS:
                    raise SystemExit(f"LJ {mode} {era} {chan}: {len(ks)} common points, {COMMON_POINTS} expected")
                d0 = [100 * (r0[k]["run3"][fld]["p"] - r0[k]["v10"][fld]["p"]) for k in ks]
                d1 = [100 * (r1[k]["run3"][fld]["p"] - r1[k]["v10"][fld]["p"]) for k in ks]
                s0 = [100 * binom(r0[k]["run3"][fld]["p"], r0[k]["run3"][fld]["n"]) for k in ks]
                s1 = [100 * binom(r1[k]["run3"][fld]["p"], r1[k]["run3"][fld]["n"]) for k in ks]
                if any(r0[k]["v10"][fld] != r1[k]["v10"][fld] for k in ks):
                    raise SystemExit(f"LJ {mode} {era} {chan} {fld}: the 2018 numbers differ between the productions")
                add(f"LJ efficiency ({mode})", f"{chan}_{fld} mean Run 3 - 2018 over {len(ks)} points (%)", era,
                    float(np.mean(d0)), float(np.sqrt(np.sum(np.square(s0))) / len(ks)),
                    float(np.mean(d1)), float(np.sqrt(np.sum(np.square(s1))) / len(ks)))
                terms = [x for x in (pooled(r0[k]["run3"][fld], r1[k]["run3"][fld]) for k in ks) if x is not None]
                chi2, dof = sum(terms), len(terms)
                c = CHI2.setdefault(f"{mode} {fld.split('_')[0]}", [0.0, 0]); c[0] += chi2; c[1] += dof
                add(f"LJ efficiency ({mode})", f"{chan}_{fld}: chi2 of per-point Run 3 differences", era, "", None,
                    round(chi2, 1), None, f"{dof} dof", counted=False)


# ---------------------------------------------------------------- verdicts and render
def fmt(x):
    if x is None or x == "":
        return ""
    return f"{x:.6g}" if isinstance(x, float) else str(x)


def nsig(a, sa, b, sb):
    try:
        x, y = float(a), float(b)
    except (TypeError, ValueError):
        return None, None
    if sa is None or sb is None:
        return y - x, None
    s = float(np.hypot(sa, sb))
    return y - x, ((y - x) / s if s > 0 else None)


def reduced(r):
    """One row per measurement: exclusive matching over the rectangle and the rest of the map (the e/gamma efficiency
    per dark photon only), inclusive LJ efficiencies, the 2022 generator means without the filter; no PV z width."""
    sec, q = r[0], r[1]
    if sec.startswith("regions"):
        return "flagged" not in q and "non-exclusive" not in q and not q.startswith("ee_")
    return q != "pv_z_std_cm" and "excl_acc" not in q and "2022_filter" not in q


counted = [(r, nsig(r[3], r[4], r[5], r[6])[1]) for r in rows if r[8]]
noerr = [f"{r[0]}: {r[1]} {r[2]}" for r, z in counted if z is None]
if noerr:
    raise SystemExit("counted rows without an error (a denominator or spread is missing):\n  " + "\n  ".join(noerr))
N = len(counted); big = [(r, z) for r, z in counted if abs(z) > 2]; k = len(big)
p_k = float(stats.binom.sf(k - 1, N, 0.0455)) if N else 1.0
zmax = max((abs(z) for _, z in counted), default=0.0)
red = [z for r, z in counted if reduced(r)]; k_r = sum(abs(z) > 2 for z in red)
p_r = float(stats.binom.sf(k_r - 1, len(red), 0.0455))
p_chi = {m: float(stats.chi2.sf(c[0], c[1])) for m, c in CHI2.items()}
b5 = zmax < NSIG_MAX and p_k >= P_MIN and p_r >= P_MIN and all(p >= P_MIN for p in p_chi.values())
b6ok = [x[3] for x in B6 if x[3] is not None]

L = [f"# {A.old} against {A.new}: era conditions (criteria B1-B6)", "",
     f"Written by `compare_productions.py --old {A.old} --new {A.new}` in this directory; uncertainty definitions and "
     "the counting rule in its docstring. Criteria: README, section \"Third production\"." +
     (" Pending: " + "; ".join(f"{e} ({', '.join(WHY[e])})" for e in PENDING) + "." if PENDING else ""), ""]
L += ["## Verdict", "", "| era | B1 provenance | B2 sqrt(s) medians | B3 beam spot | B4 HLT branches |", "|---|---|---|---|---|"]
for era in V.ERAS_BY_PRODUCTION[A.new]:
    if era in EXACT:
        L.append(f"| {era} | " + " | ".join(f"{'PASS' if ok else 'FAIL'}: {det}" for ok, det in
                                            (EXACT[era][c] for c in ("B1", "B2", "B3", "B4"))) + " |")
    else:
        L.append(f"| {era} | pending | pending | pending | pending |")
L += ["", f"**B5 ({'PASS' if b5 else 'FAIL'}{', over ' + ', '.join(ERAS) if PENDING else ''}).** "
      f"{N} counted quantities with an n σ; {k} beyond 2σ "
      f"(expected {0.0455 * N:.1f}; P(K ≥ {k}) = {p_k:.3f}, required ≥ {P_MIN}); largest |n σ| {zmax:.2f} "
      f"(required < {NSIG_MAX:g}). Reduced set, one row per measurement: {k_r} of {len(red)} beyond 2σ "
      f"(expected {0.0455 * len(red):.1f}; P = {p_r:.3f}, required ≥ {P_MIN}). LJ per-point χ²: " +
      "; ".join(f"{m} {c[0]:.1f} / {c[1]} (p = {p_chi[m]:.3f})" for m, c in CHI2.items()) + ".", ""]
if big:
    L += ["Beyond 2σ:", "", "| section | quantity | era | " + A.old + " | " + A.new + " | n σ |", "|---|---|---|---|---|---|"]
    L += [f"| {r[0]} | {r[1]} | {r[2]} | {fmt(r[3])} | {fmt(r[5])} | {z:+.1f} |" for r, z in big] + [""]
L += [f"**B6 ({'PASS' if b6ok and all(b6ok) and len(b6ok) == len(B6) else ('pending' if all(b6ok) else 'FAIL')}).** "
      f"Known detector effects in {A.new}, read over {A.old}'s regions (z = difference / combined error):", "",
      "| comparison | z | required | result |", "|---|---|---|---|"]
L += [f"| {t} | {'' if z is None else f'{z:+.1f}'} | {c} | {'pending' if ok is None else ('PASS' if ok else 'FAIL')} |"
      for t, z, c, ok in B6] + [""]
sec0 = None
for sec, q, era, a, sa, b, sb, note, cnt in rows:
    if sec != sec0:
        L += ["", f"## {sec}", "", f"| quantity | era | {A.old} | σ | {A.new} | σ | {A.new} − {A.old} | n σ | note |",
              "|---|---|---|---|---|---|---|---|---|"]
        sec0 = sec
    d, z = nsig(a, sa, b, sb)
    L.append(f"| {q} | {era} | {fmt(a)} | {fmt(sa)} | {fmt(b)} | {fmt(sb)} | "
             f"{fmt(round(d, 6)) if d is not None else ''} | {f'{z:+.1f}' if z is not None else ''} | {note} |")
open(OUT, "w").write("\n".join(L) + "\n")
print("\n".join(L[:L.index("| comparison | z | required | result |") + len(B6) + 2]))
print(f"wrote {OUT}")
