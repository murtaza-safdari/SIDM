#!/usr/bin/env python3
"""Muon objects of the lepton-jet selection near generated muons, against pileup and the place of the decay.
usage: lj_pileup_muons.py scan OUT.json.gz COMMIT [WORKERS]   the events of lj_pileup.py scan: the first four files of each
                                                              of the 48 points per era with 200 or 400 cm, both productions,
                                                              read over xrootd with WORKERS processes (default 6)
       lj_pileup_muons.py report [IN.json.gz]                 results/lj_pileup_muons.md from results/lj_pileup_muons.json.gz
Unit: the positive muon of every dark photon that decays to muons, in the events inside the acceptance of the 2018
generator filter. One muon per dark photon: the two are collimated, and both would count the same objects.
Per muon: the number of true interactions, the class of its production vertex (CLASSES), whether a PF muon and whether a
displaced standalone (DSA) muon of the real selection of run3_lj_eff.lj_counts lies within DR_MATCH of it (v2's segment
count in both productions, as in B9), and properties of the nearest such PF muon. One record per sample: sums over its
muons in bins of true interactions (EDGES) and vertex class, for the quantities QUANT.
No criterion: added after B9 was read (README of the study)."""
import gzip, json, os, re, sys, time
import numpy as np

S = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(S, "results", "lj_pileup_muons.json.gz")
PRODS, ERAS = ("v2", "miniaod"), ("2022", "2022EE", "2023", "2023BPix", "2024")
LENGTHS, EDGES = (200.0, 400.0), (0, 30, 40, 50, 60, 1000)
NAME = {"v2": "v2", "miniaod": "this production"}
BINS = ["< 30", "30-40", "40-50", "50-60", "> 60"]
R_TRK, Z_TRK = 110.0, 280.0            # outer radius and half length of the silicon tracker [cm]
CLASSES = ["ρ < 10 cm", "ρ 10-60 cm", "ρ 60-110 cm", "outside the tracker, ρ < 300 cm", "outside the tracker, ρ ≥ 300 cm"]
QUANT = ["n",        # generated muons
         "pu",       # sum of their true interactions
         "pf",       # with a selected PF muon within DR_MATCH
         "dsa",      # with a selected DSA muon within DR_MATCH
         "dsa_id",   # with a DSA muon that passes pT, |eta| and the ID, before the veto on the segments it shares with a muon
         "pf_dsa",   # with both
         "glb", "pix", "dz", "soft",   # the nearest selected PF muon: global; has pixel hits; |dz| > 0.5 cm; inner-track pT < gen pT / 2
         "layers"]   # sum of its tracker layers
MU = ["pt", "eta", "phi", "looseId", "isGlobal", "numberOfValidPixelHits", "dz", "innerPt", "nTrackerLayers"]
DSA = ["pt", "eta", "phi", "displacedID", "muonMatch1", "nDTSegments", "trkNumCSCHits"]


def need(ok, *what):
    if not ok:
        raise SystemExit("lj_pileup_muons: " + " ".join(map(str, what)))


def vertex_class(rho, z):
    """index into CLASSES: inside the tracker volume by radius, outside it (in radius or in z) by radius"""
    outside = (rho >= R_TRK) | (abs(z) >= Z_TRK)
    return np.where(outside, np.where(rho < 300, 3, 4), np.digitize(rho, (10, 60)))


def one(job):
    import awkward as ak, uproot
    production, era, name, chan, mbs, mdp, x, urls = job
    H, events = np.zeros((len(QUANT), len(BINS), len(CLASSES))), 0

    def nearest(g, r):
        """per generated muon: is an object of r within DR_MATCH, and the nearest object (None without one)"""
        p = ak.cartesian({"g": g, "r": r}, axis=1, nested=True)
        dphi = (p.g.phi - p.r.phi + np.pi) % (2 * np.pi) - np.pi
        d = np.sqrt((p.g.eta - p.r.eta) ** 2 + dphi ** 2)
        i = ak.argmin(d, axis=-1, keepdims=True)
        return ak.fill_none(ak.firsts(d[i], axis=-1) < L.DR_MATCH, False), ak.firsts(p.r[i], axis=-1)

    flat = lambda v: ak.to_numpy(ak.flatten(ak.fill_none(v, 0))).astype(float)
    for u in urls:
        for attempt in range(3):
            try:
                a = uproot.open(u)["Events"].arrays(sorted(set(L.GBR + ["Pileup_nTrueInt"] + ["Muon_" + b for b in MU] + ["DSAMuon_" + b for b in DSA])))
                break
            except Exception as e:  # pylint: disable=broad-except
                err = e
                time.sleep(20 * (attempt + 1))
        else:
            raise RuntimeError(f"{production} {era} {name}: {err}")
        events += len(a)
        a = a[L.gen_acc_mask(a)]
        pid, mom = a.GenPart_pdgId, a.GenPart_genPartIdxMother
        gm = (pid == -13) & (mom >= 0) & (abs(pid[ak.where(mom >= 0, mom, 0)]) == 32)
        g = ak.zip({"eta": a.GenPart_eta[gm], "phi": a.GenPart_phi[gm], "pt": a.GenPart_pt[gm]})
        pf = (a.Muon_pt > 5) & (abs(a.Muon_eta) < L.ETA) & (a.Muon_looseId == 1)
        dsa = (a.DSAMuon_pt > 10) & (abs(a.DSAMuon_eta) < L.ETA) & (a.DSAMuon_displacedID > 0)
        ns = a.DSAMuon_nDTSegments + np.ceil(a.DSAMuon_trkNumCSCHits / 6)
        veto = ak.where(ns > 0, a.DSAMuon_muonMatch1 / ns, 0.0) < 0.34
        obj = lambda coll, sel, fields: ak.zip({b: a[coll + "_" + b][sel] for b in fields})
        has_pf, mu = nearest(g, obj("Muon", pf, MU))
        has_dsa = nearest(g, obj("DSAMuon", dsa & veto, DSA[:3]))[0]
        has_id = nearest(g, obj("DSAMuon", dsa, DSA[:3]))[0]
        k_pf, k_dsa = flat(has_pf) > 0, flat(has_dsa) > 0
        pu = flat(ak.broadcast_arrays(a.Pileup_nTrueInt, g.eta)[0])
        cls = vertex_class(flat(np.hypot(a.GenPart_vx, a.GenPart_vy)[gm]), flat(a.GenPart_vz[gm]))
        w = dict(n=np.ones(len(pu)), pu=pu, pf=k_pf, dsa=k_dsa, dsa_id=flat(has_id) > 0, pf_dsa=k_pf & k_dsa,
                 glb=k_pf & (flat(mu.isGlobal) > 0), pix=k_pf & (flat(mu.numberOfValidPixelHits) > 0),
                 dz=k_pf & (abs(flat(mu.dz)) > 0.5), soft=k_pf & (flat(mu.innerPt) < 0.5 * flat(g.pt)),
                 layers=k_pf * flat(mu.nTrackerLayers))
        ib = np.digitize(pu, EDGES[1:-1])
        for j, q in enumerate(QUANT):
            np.add.at(H[j], (ib, cls), np.asarray(w[q], float))
    return dict(production=production, era=era, name=name, chan=chan, mbs=mbs, mdp=mdp, length=x, events=events,
                h={q: H[j].tolist() for j, q in enumerate(QUANT)})


def scan(out, commit, workers):
    from concurrent.futures import ProcessPoolExecutor
    names = sorted({line.split()[6] for line in open(os.path.join(S, "..", "miniaod_census", "production", "rows.txt"))
                    if line.strip() and not line.startswith("#")})
    jobs = []
    for production in PRODS:
        for era in ERAS:
            L.PRODUCTION, L.ERA = production, era
            for name in names:
                m = re.match(r"SIDM_BsTo2DpTo(\w+?)_MBs-(\d+)_MDp-([\dp]+)_ctau-([\dp]+)$", name)
                mbs, mdp, ctau = int(m[2]), float(m[3].replace("p", ".")), float(m[4].replace("p", "."))
                near = [v for v in LENGTHS if abs(mbs / (2 * mdp) * ctau / 10 / v - 1) < 0.05]
                if near:
                    urls = L.run3_files(name, 4)
                    need(len(urls) == 4, production, era, name, len(urls), "files")
                    jobs.append((production, era, name, m[1], mbs, mdp, near[0], urls))
    need(len(jobs) == len(PRODS) * len(ERAS) * 48, len(jobs), "samples")
    rows, t0 = [], time.time()
    with ProcessPoolExecutor(workers) as pool:
        for r in pool.map(one, jobs):
            rows.append(r)
            if len(rows) % 48 == 0:
                print(f"{len(rows)} of {len(jobs)} samples, {time.time() - t0:.0f} s", flush=True)
    need(all(r["events"] == 2000 for r in rows), "events of a sample")
    with gzip.GzipFile(out, "wb", mtime=0) as f:
        f.write(json.dumps(dict(code_commit=commit, edges=EDGES, classes=CLASSES, quantities=QUANT, samples=rows), separators=(",", ":")).encode())
    print("wrote", out)


def report(path):
    from scipy import stats
    D = json.load(gzip.open(path, "rt"))
    need(tuple(D["edges"]) == EDGES and D["classes"] == CLASSES and D["quantities"] == QUANT
         and len(D["samples"]) == len(PRODS) * len(ERAS) * 48, "content of", path)
    rows = D["samples"]

    def tot(q, **sel):
        """sum over the samples with these values -> array pileup bin x vertex class"""
        t = np.zeros((len(BINS), len(CLASSES)))
        for r in rows:
            if all(r[k] == v for k, v in sel.items()):
                t += r["h"][q]
        return t

    def obj(q, **sel):
        """passes of an object choice: PF muon, DSA muon, or either"""
        return tot("pf", **sel) + tot("dsa", **sel) - tot("pf_dsa", **sel) if q == "either" else tot(q, **sel)

    def slope(k, n, s):
        """weighted least-squares slope of the fraction k / n against the mean pileup s / n of the bins [points per 10 interactions]"""
        ok = (k >= 10) & (n - k >= 10)
        if ok.sum() < 3:
            return None
        x, p = s[ok] / n[ok], k[ok] / n[ok]
        wt = n[ok] / (p * (1 - p))
        xm = (wt * x).sum() / wt.sum()
        sxx = (wt * (x - xm) ** 2).sum()
        return 1000 * (wt * (x - xm) * p).sum() / sxx, 1000 / np.sqrt(sxx)

    def eras_agree(k, n):
        """chi2 of one fraction k / n for the five eras within each pileup bin (bins of an era with at least 100 muons), summed
        over the bins; k, n: era x pileup bin -> chi2, dof, probability of a larger chi2"""
        x2, dof = 0.0, 0
        for b in range(n.shape[1]):
            use = n[:, b] >= 100
            if use.any():
                p = k[use, b].sum() / n[use, b].sum()
                x2 += ((k[use, b] - n[use, b] * p) ** 2 / (n[use, b] * p * (1 - p))).sum(); dof += use.sum() - 1
        return x2, dof, stats.chi2.sf(x2, dof)

    pct = lambda k, n: f"{100 * k / n:.1f} ± {100 * np.sqrt(k / n * (1 - k / n) / n):.1f}" if n >= 100 else "-"
    OBJ = (("pf", "PF muon"), ("dsa", "DSA muon"), ("either", "PF or DSA muon"))
    n, s = tot("n"), tot("pu")
    out = []
    w = out.append
    w("# Muon objects near generated muons at 200 and 400 cm, against pileup and the place of the decay\n")
    w(f"Written by `lj_pileup_muons.py report` from `lj_pileup_muons.json.gz` (code commit {D['code_commit']}): the events of `lj_pileup.md`, "
      f"both productions. Unit: the positive muon of each dark photon that decays to muons, in events inside the acceptance of the 2018 generator "
      f"filter, {int(n.sum()):,} muons. No criterion; added after B9 was read, to find where the rise of the lepton-jet efficiency with pileup comes from.\n")
    w("A muon object is *near* if it lies within ΔR < 0.4 of the generated muon. PF muon and DSA muon: the muon objects of the real selection "
      "(PF: loose ID, pT > 5 GeV; DSA: pT > 10 GeV, displaced ID, and fewer than 34% of its segments shared with its best-matched muon of the "
      "Muon collection, whether or not that muon passes the PF selection; both |η| < 2.4). "
      f"Vertex: where the dark photon decays; ρ is the transverse radius, and *outside the tracker* means ρ ≥ {R_TRK:g} cm or |z| ≥ {Z_TRK:g} cm, "
      "where a muon leaves no hit in the silicon tracker. Fractions in %, errors binomial, both productions together.\n")
    for q, lab in OBJ:
        k = obj(q)
        w(f"\n## Generated muons with a {lab} near, in bins of the number of true interactions\n")
        w("| vertex | generated muons | " + " | ".join(BINS) + " | all | slope [points per 10 interactions] |")
        w("|---|---|" + "---|" * (len(BINS) + 2))
        for c, cl in enumerate(CLASSES):
            sl = slope(k[:, c], n[:, c], s[:, c])
            w(f"| {cl} | {int(n[:, c].sum()):,} | " + " | ".join(pct(k[b, c], n[b, c]) for b in range(len(BINS)))
              + f" | {pct(k[:, c].sum(), n[:, c].sum())} | " + ("{:+.2f} ± {:.2f}".format(*sl) if sl else "-") + " |")
    w("\nA bin with fewer than 100 muons is not shown; a slope needs three bins with at least 10 muons with and 10 without the object.")

    w("\n## The PF muons near the generated muons\n")
    w("Of the generated muons with a PF muon near, the nearest one. A track that points to the primary vertex has |dz| far below 0.5 cm; "
      "the last two columns give the fraction of generated muons with a DSA muon near, among those with and without a PF muon near.\n")
    w("| vertex | with a PF muon near | global [%] | with pixel hits [%] | mean number of tracker layers | \\|dz\\| > 0.5 cm [%] | "
      "inner-track pT below half the generated pT [%] | DSA muon near, with a PF muon [%] | without [%] |")
    w("|---|---|---|---|---|---|---|---|---|")
    pf, dsa, both = tot("pf").sum(0), tot("dsa").sum(0), tot("pf_dsa").sum(0)
    for c, cl in enumerate(CLASSES):
        cells = [pct(tot(q).sum(0)[c], pf[c]) for q in ("glb", "pix")] + [f"{tot('layers').sum(0)[c] / pf[c]:.1f}"] \
            + [pct(tot(q).sum(0)[c], pf[c]) for q in ("dz", "soft")] + [pct(both[c], pf[c]), pct(dsa[c] - both[c], n.sum(0)[c] - pf[c])]
        w(f"| {cl} | {int(pf[c]):,} | " + " | ".join(cells) + " |")

    w("\n## The eras at equal pileup\n")
    w("No criterion; added after the results above were read. For the fraction of generated muons with a PF muon near and the fraction with "
      "a DSA muon near, in each vertex class: χ² of one common fraction for the five eras within each bin of true interactions (bins of an "
      "era with at least 100 muons), summed over the bins. p: probability of a larger χ².\n")
    w("| vertex | PF muon: χ² / dof | p | DSA muon: χ² / dof | p |")
    w("|---|---|---|---|---|")
    NE = np.array([tot("n", era=e) for e in ERAS])                                            # era x pileup bin x vertex class
    KE = {q: np.array([tot(q, era=e) for e in ERAS]) for q in ("pf", "dsa")}
    for c, cl in enumerate(CLASSES):
        w(f"| {cl} | " + " | ".join("{:.1f} / {} | {:.2g}".format(*eras_agree(KE[q][:, :, c], NE[:, :, c])) for q in ("pf", "dsa")) + " |")
    c = CLASSES.index("outside the tracker, ρ < 300 cm")
    w(f"\nGenerated muons with a PF muon near, {CLASSES[c]}, per era:\n")
    w("| era | " + " | ".join(BINS) + " | all |")
    w("|---|" + "---|" * (len(BINS) + 1))
    for e, k, n_ in [(e, KE["pf"][i, :, c], NE[i, :, c]) for i, e in enumerate(ERAS)] + [("five eras", KE["pf"][:, :, c].sum(0), NE[:, :, c].sum(0))]:
        w(f"| {e} | " + " | ".join(pct(k[b], n_[b]) for b in range(len(BINS))) + f" | {pct(k.sum(), n_.sum())} |")

    w("\n## The two productions\n")
    w("Fractions over all pileup, and this production - v2 in units of the binomial error of the pooled fraction. χ²: the same difference in every "
      "bin of true interactions and vertex class with at least 10 muons with and 10 without the object in the two productions together.\n")
    w("| vertex | " + " | ".join(f"{lab}: v2 [%] | this production [%] | n σ" for _, lab in OBJ) + " |")
    w("|---|" + "---|" * (3 * len(OBJ)))
    N = {p: tot("n", production=p) for p in PRODS}
    K = {(p, q): obj(q, production=p) for p in PRODS for q, _ in OBJ}
    for c, cl in enumerate(CLASSES):
        cells = []
        for q, _ in OBJ:
            k1, n1, k2, n2 = K["v2", q][:, c].sum(), N["v2"][:, c].sum(), K["miniaod", q][:, c].sum(), N["miniaod"][:, c].sum()
            p = (k1 + k2) / (n1 + n2)
            cells += [f"{100 * k1 / n1:.2f}", f"{100 * k2 / n2:.2f}", f"{(k2 / n2 - k1 / n1) / np.sqrt(p * (1 - p) * (1 / n1 + 1 / n2)):+.1f}"]
        w(f"| {cl} | " + " | ".join(cells) + " |")
    w("")
    for q, lab in OBJ:
        k1, n1, k2, n2 = K["v2", q], N["v2"], K["miniaod", q], N["miniaod"]
        ok = (k1 + k2 >= 10) & (n1 + n2 - k1 - k2 >= 10)
        p = (k1[ok] + k2[ok]) / (n1[ok] + n2[ok])
        x2 = ((k2[ok] / n2[ok] - k1[ok] / n1[ok]) ** 2 / (p * (1 - p) * (1 / n1[ok] + 1 / n2[ok]))).sum()
        w(f"- {lab}: χ² = {x2:.1f} / {int(ok.sum())}, p = {stats.chi2.sf(x2, ok.sum()):.3g}")

    w("\nThe veto of the DSA muon reads `DSAMuon_muonMatch1`, which the two ntuples define differently: v2 stores the number of segments that the "
      "central algorithm finds shared with the muon, this production the count of the SIDM ntuple's geometric definition (branch description in "
      "the file). The segment count in the denominator is v2's definition in both. Before the veto (a DSA muon with pT, |η| and the ID near), and "
      "the fraction of those generated muons that keep a DSA muon near after it:\n")
    w("| vertex | before the veto: v2 [%] | this production [%] | n σ | of these, after the veto: v2 [%] | this production [%] | n σ |")
    w("|---|---|---|---|---|---|---|")
    ID = {p: tot("dsa_id", production=p).sum(0) for p in PRODS}
    for c, cl in list(enumerate(CLASSES)) + [(slice(None), "all")]:
        cells = []
        for k, n_ in ((ID, {p: N[p].sum(0) for p in PRODS}), ({p: K[p, "dsa"].sum(0) for p in PRODS}, ID)):
            k1, n1, k2, n2 = (float(np.sum(v[c])) for v in (k["v2"], n_["v2"], k["miniaod"], n_["miniaod"]))
            f = (k1 + k2) / (n1 + n2)
            cells += [f"{100 * k1 / n1:.2f}", f"{100 * k2 / n2:.2f}", f"{(k2 / n2 - k1 / n1) / np.sqrt(f * (1 - f) * (1 / n1 + 1 / n2)):+.1f}"]
        w(f"| {cl} | " + " | ".join(cells) + " |")
    with open(os.path.join(S, "results", "lj_pileup_muons.md"), "w") as f:
        f.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    if len(sys.argv) in (4, 5) and sys.argv[1] == "scan":
        args = sys.argv[2:]
        sys.argv = ["run3_lj_eff.py"]                       # its mode is read from the arguments at import: real
        sys.path.insert(0, os.path.join(S, ".."))
        import run3_lj_eff as L  # pylint: disable=wrong-import-position
        scan(args[0], args[1], int(args[2]) if len(args) > 2 else 6)
    elif sys.argv[1:2] == ["report"] and len(sys.argv) <= 3:
        report(sys.argv[2] if len(sys.argv) == 3 else PATH)
    else:
        raise SystemExit(__doc__)
